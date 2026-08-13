/*
 * qsim_gates.c - gate kernels.
 *
 * The single-qubit butterfly
 * --------------------------
 * Applying a 2x2 matrix M to qubit k rewrites every amplitude pair whose indices
 * differ only in bit k:
 *
 *     a'[i]        = m00 * a[i] + m01 * a[i + 2^k]
 *     a'[i + 2^k]  = m10 * a[i] + m11 * a[i + 2^k]
 *
 * for every i whose bit k is 0. This is exactly the radix-2 butterfly of a
 * decimation-in-time FFT with stride 2^k: same access pattern, same pairing,
 * only the coefficients differ (constant here, twiddle factors there). The
 * canonical FFT loop nest therefore applies unchanged:
 *
 *     stride = 1 << k                 // distance between partners
 *     span   = stride << 1            // size of one block
 *     for (block = 0; block < dim; block += span)      // outer: blocks
 *         for (off = 0; off < stride; ++off) {         // inner: offset in block
 *             lo = block + off;
 *             hi = lo + stride;
 *             ... butterfly on (lo, hi) ...
 *         }
 *
 * Why this nest and not a single loop with bit twiddling: the inner loop is
 * `stride` consecutive iterations touching two contiguous runs, `re[lo..]` and
 * `re[hi..]`, which is what makes it unrollable and vectorisable, and what makes
 * the PSRAM case sequential rather than strided. Each gate is one full sweep of
 * the vector, so on the P4 the cost is bandwidth, not arithmetic.
 *
 * Two properties phase 4 depends on:
 *   - blocks are independent, so the outer range splits cleanly between the two
 *     HP cores with one barrier per gate;
 *   - for small k the inner loop is short (k = 0 means stride 1, a single
 *     iteration on an adjacent pair) and vectorising over `off` stops paying.
 *     Low target qubits need the loops swapped or a dedicated path; the
 *     reference kernel here stays in the simple form and is kept as the
 *     cross-check for whatever phase 4 produces.
 *
 * Two-qubit gates
 * ---------------
 * Not "sweep everything and skip blocks whose control bit is 0": when
 * control < target the control bit varies inside the innermost loop, so the test
 * would land in the hottest place. Instead the index is split at both involved
 * bit positions, giving a branch-free three-level nest that is identical for
 * control < target and control > target. See ctrl_nest below.
 *
 * Derived gates all go through the generic primitives, including X and Z, which
 * spend 16 multiplications per pair where a swap or a sign flip would do. That is
 * deliberate for phase 1: one kernel to verify. Specialised permutation and
 * diagonal paths are phase 4, and this file is what they get measured against.
 * Note that the discrete gates are nevertheless exact through the generic path,
 * since every product is by 0, 1 or -1.
 */

#include "qsim_internal.h"

/* -- primitive kernels --------------------------------------------------- */

void qsim_apply_1q(qsim_state *s, unsigned target, const qs_real m[8])
{
    assert(s != NULL);
    assert(target < s->n_qubits);

    const uint64_t dim = s->dim;
    const uint64_t stride = UINT64_C(1) << target;
    const uint64_t span = stride << 1;

    /* Local restrict-qualified copies: the two halves never overlap, and without
     * telling the compiler that, it must assume a store through `re` may alias
     * `im` and reload on every iteration. */
    qs_real *restrict re = s->re;
    qs_real *restrict im = s->im;

    /* Hoisted into registers before the loop; reading them from memory inside the
     * butterfly would double the loads. */
    const qs_real a_re = m[QSIM_M00_RE], a_im = m[QSIM_M00_IM];
    const qs_real b_re = m[QSIM_M01_RE], b_im = m[QSIM_M01_IM];
    const qs_real c_re = m[QSIM_M10_RE], c_im = m[QSIM_M10_IM];
    const qs_real d_re = m[QSIM_M11_RE], d_im = m[QSIM_M11_IM];

    for (uint64_t block = 0; block < dim; block += span) {
        for (uint64_t off = 0; off < stride; ++off) {
            const uint64_t lo = block + off;
            const uint64_t hi = lo + stride;

            const qs_real x_re = re[lo], x_im = im[lo];
            const qs_real y_re = re[hi], y_im = im[hi];

            re[lo] = a_re * x_re - a_im * x_im + b_re * y_re - b_im * y_im;
            im[lo] = a_re * x_im + a_im * x_re + b_re * y_im + b_im * y_re;
            re[hi] = c_re * x_re - c_im * x_im + d_re * y_re - d_im * y_im;
            im[hi] = c_re * x_im + c_im * x_re + d_re * y_im + d_im * y_re;
        }
    }
}

/*
 * Iteration limits for a nest over the two involved bit positions.
 *
 * `base` runs over every index with both bits zero, exactly once, as
 *
 *     base = i + j + k
 *     i in [0, dim)      step 2^(hi+1)     bits above hi
 *     j in [0, 2^hi)     step 2^(lo+1)     bits strictly between lo and hi
 *     k in [0, 2^lo)     step 1            bits below lo
 *
 * which is dim/4 iterations, and the innermost loop walks 2^lo contiguous
 * indices. Nothing here depends on which of the two qubits is the control.
 */
typedef struct {
    uint64_t hi_span;  /* 2^(hi+1) */
    uint64_t hi_limit; /* 2^hi     */
    uint64_t mid_span; /* 2^(lo+1) */
    uint64_t lo_limit; /* 2^lo     */
} ctrl_nest;

static ctrl_nest nest_for(unsigned qa, unsigned qb)
{
    const unsigned hi = qa > qb ? qa : qb;
    const unsigned lo = qa > qb ? qb : qa;

    ctrl_nest n;
    n.hi_span = UINT64_C(1) << (hi + 1u);
    n.hi_limit = UINT64_C(1) << hi;
    n.mid_span = UINT64_C(1) << (lo + 1u);
    n.lo_limit = UINT64_C(1) << lo;
    return n;
}

void qsim_apply_ctrl_1q(qsim_state *s, unsigned control, unsigned target,
                        const qs_real m[8])
{
    assert(s != NULL);
    assert(control < s->n_qubits);
    assert(target < s->n_qubits);
    assert(control != target);

    const uint64_t dim = s->dim;
    const uint64_t cbit = UINT64_C(1) << control;
    const uint64_t tbit = UINT64_C(1) << target;
    const ctrl_nest n = nest_for(control, target);

    qs_real *restrict re = s->re;
    qs_real *restrict im = s->im;

    const qs_real a_re = m[QSIM_M00_RE], a_im = m[QSIM_M00_IM];
    const qs_real b_re = m[QSIM_M01_RE], b_im = m[QSIM_M01_IM];
    const qs_real c_re = m[QSIM_M10_RE], c_im = m[QSIM_M10_IM];
    const qs_real d_re = m[QSIM_M11_RE], d_im = m[QSIM_M11_IM];

    for (uint64_t i = 0; i < dim; i += n.hi_span) {
        for (uint64_t j = 0; j < n.hi_limit; j += n.mid_span) {
            const uint64_t row = i + j;
            for (uint64_t k = 0; k < n.lo_limit; ++k) {
                const uint64_t p = row + k + cbit; /* control 1, target 0 */
                const uint64_t q = p + tbit;       /* control 1, target 1 */

                const qs_real x_re = re[p], x_im = im[p];
                const qs_real y_re = re[q], y_im = im[q];

                re[p] = a_re * x_re - a_im * x_im + b_re * y_re - b_im * y_im;
                im[p] = a_re * x_im + a_im * x_re + b_re * y_im + b_im * y_re;
                re[q] = c_re * x_re - c_im * x_im + d_re * y_re - d_im * y_im;
                im[q] = c_re * x_im + c_im * x_re + d_re * y_im + d_im * y_re;
            }
        }
    }
}

void qsim_apply_mcx(qsim_state *s, const unsigned *controls, unsigned n_ctrl,
                    unsigned target)
{
    assert(s != NULL);
    assert(target < s->n_qubits);
    assert(n_ctrl == 0u || controls != NULL);

    uint64_t mask = 0u;
    for (unsigned c = 0; c < n_ctrl; ++c) {
        assert(controls[c] < s->n_qubits);
        assert(controls[c] != target);
        const uint64_t bit = UINT64_C(1) << controls[c];
        assert((mask & bit) == 0u); /* controls must be distinct */
        mask |= bit;
    }

    const uint64_t dim = s->dim;
    const uint64_t stride = UINT64_C(1) << target;
    const uint64_t span = stride << 1;

    qs_real *restrict re = s->re;
    qs_real *restrict im = s->im;

    /*
     * A masked sweep rather than a nest with one level per control: the general
     * nest would need n_ctrl+1 levels, hence recursion or index compression, for
     * a reference kernel whose job is to be obviously correct. Phase 4 can
     * enumerate only the 2^(n-1-n_ctrl) free patterns instead.
     *
     * The target bit is zero in `lo` and absent from `mask`, so testing `lo`
     * tests exactly the control bits. X is a permutation, so this is an exchange
     * with no arithmetic and no rounding.
     */
    for (uint64_t block = 0; block < dim; block += span) {
        for (uint64_t off = 0; off < stride; ++off) {
            const uint64_t lo = block + off;
            if ((lo & mask) != mask) {
                continue;
            }
            const uint64_t hi = lo + stride;

            const qs_real t_re = re[lo];
            const qs_real t_im = im[lo];
            re[lo] = re[hi];
            im[lo] = im[hi];
            re[hi] = t_re;
            im[hi] = t_im;
        }
    }
}

/* -- gate matrices ------------------------------------------------------- */

/*
 * Layout is { Re(m00), Im(m00), Re(m01), Im(m01),
 *             Re(m10), Im(m10), Re(m11), Im(m11) }.
 * Written out per gate rather than composed through mat_u, so the discrete gates
 * keep exact 0/1/-1 entries instead of picking up cos/sin rounding.
 */

static const qs_real MAT_H[8] = {
    QS_SQRT1_2, QS_C(0.0), QS_SQRT1_2,  QS_C(0.0),
    QS_SQRT1_2, QS_C(0.0), -QS_SQRT1_2, QS_C(0.0)
};

static const qs_real MAT_X[8] = {
    QS_C(0.0), QS_C(0.0), QS_C(1.0), QS_C(0.0),
    QS_C(1.0), QS_C(0.0), QS_C(0.0), QS_C(0.0)
};

static const qs_real MAT_Y[8] = {
    QS_C(0.0), QS_C(0.0), QS_C(0.0), QS_C(-1.0),
    QS_C(0.0), QS_C(1.0), QS_C(0.0), QS_C(0.0)
};

static const qs_real MAT_Z[8] = {
    QS_C(1.0), QS_C(0.0), QS_C(0.0),  QS_C(0.0),
    QS_C(0.0), QS_C(0.0), QS_C(-1.0), QS_C(0.0)
};

static const qs_real MAT_S[8] = {
    QS_C(1.0), QS_C(0.0), QS_C(0.0), QS_C(0.0),
    QS_C(0.0), QS_C(0.0), QS_C(0.0), QS_C(1.0)
};

static const qs_real MAT_SDG[8] = {
    QS_C(1.0), QS_C(0.0), QS_C(0.0), QS_C(0.0),
    QS_C(0.0), QS_C(0.0), QS_C(0.0), QS_C(-1.0)
};

/* T = diag(1, exp(i*pi/4)), and exp(i*pi/4) = (1 + i)/sqrt(2). */
static const qs_real MAT_T[8] = {
    QS_C(1.0), QS_C(0.0), QS_C(0.0),  QS_C(0.0),
    QS_C(0.0), QS_C(0.0), QS_SQRT1_2, QS_SQRT1_2
};

static const qs_real MAT_TDG[8] = {
    QS_C(1.0), QS_C(0.0), QS_C(0.0),  QS_C(0.0),
    QS_C(0.0), QS_C(0.0), QS_SQRT1_2, -QS_SQRT1_2
};

static void mat_rx(qs_real m[8], qs_real theta)
{
    const qs_real c = QS_COS(theta * QS_C(0.5));
    const qs_real sn = QS_SIN(theta * QS_C(0.5));

    m[QSIM_M00_RE] = c;         m[QSIM_M00_IM] = QS_C(0.0);
    m[QSIM_M01_RE] = QS_C(0.0); m[QSIM_M01_IM] = -sn;
    m[QSIM_M10_RE] = QS_C(0.0); m[QSIM_M10_IM] = -sn;
    m[QSIM_M11_RE] = c;         m[QSIM_M11_IM] = QS_C(0.0);
}

static void mat_ry(qs_real m[8], qs_real theta)
{
    const qs_real c = QS_COS(theta * QS_C(0.5));
    const qs_real sn = QS_SIN(theta * QS_C(0.5));

    m[QSIM_M00_RE] = c;   m[QSIM_M00_IM] = QS_C(0.0);
    m[QSIM_M01_RE] = -sn; m[QSIM_M01_IM] = QS_C(0.0);
    m[QSIM_M10_RE] = sn;  m[QSIM_M10_IM] = QS_C(0.0);
    m[QSIM_M11_RE] = c;   m[QSIM_M11_IM] = QS_C(0.0);
}

/* diag(exp(-i*theta/2), exp(+i*theta/2)) - see the note in qsim.h on how this
 * differs from qelib1's rz, which is qsim_p. */
static void mat_rz(qs_real m[8], qs_real theta)
{
    const qs_real c = QS_COS(theta * QS_C(0.5));
    const qs_real sn = QS_SIN(theta * QS_C(0.5));

    m[QSIM_M00_RE] = c;         m[QSIM_M00_IM] = -sn;
    m[QSIM_M01_RE] = QS_C(0.0); m[QSIM_M01_IM] = QS_C(0.0);
    m[QSIM_M10_RE] = QS_C(0.0); m[QSIM_M10_IM] = QS_C(0.0);
    m[QSIM_M11_RE] = c;         m[QSIM_M11_IM] = sn;
}

/* diag(1, exp(i*lambda)) */
static void mat_p(qs_real m[8], qs_real lambda)
{
    m[QSIM_M00_RE] = QS_C(1.0); m[QSIM_M00_IM] = QS_C(0.0);
    m[QSIM_M01_RE] = QS_C(0.0); m[QSIM_M01_IM] = QS_C(0.0);
    m[QSIM_M10_RE] = QS_C(0.0); m[QSIM_M10_IM] = QS_C(0.0);
    m[QSIM_M11_RE] = QS_COS(lambda);
    m[QSIM_M11_IM] = QS_SIN(lambda);
}

static void mat_u(qs_real m[8], qs_real theta, qs_real phi, qs_real lambda)
{
    const qs_real c = QS_COS(theta * QS_C(0.5));
    const qs_real sn = QS_SIN(theta * QS_C(0.5));

    m[QSIM_M00_RE] = c;
    m[QSIM_M00_IM] = QS_C(0.0);
    m[QSIM_M01_RE] = -sn * QS_COS(lambda);
    m[QSIM_M01_IM] = -sn * QS_SIN(lambda);
    m[QSIM_M10_RE] = sn * QS_COS(phi);
    m[QSIM_M10_IM] = sn * QS_SIN(phi);
    m[QSIM_M11_RE] = c * QS_COS(phi + lambda);
    m[QSIM_M11_IM] = c * QS_SIN(phi + lambda);
}

/* -- derived single-qubit gates ------------------------------------------ */

void qsim_h(qsim_state *s, unsigned q) { qsim_apply_1q(s, q, MAT_H); }
void qsim_x(qsim_state *s, unsigned q) { qsim_apply_1q(s, q, MAT_X); }
void qsim_y(qsim_state *s, unsigned q) { qsim_apply_1q(s, q, MAT_Y); }
void qsim_z(qsim_state *s, unsigned q) { qsim_apply_1q(s, q, MAT_Z); }
void qsim_s(qsim_state *s, unsigned q) { qsim_apply_1q(s, q, MAT_S); }
void qsim_sdg(qsim_state *s, unsigned q) { qsim_apply_1q(s, q, MAT_SDG); }
void qsim_t(qsim_state *s, unsigned q) { qsim_apply_1q(s, q, MAT_T); }
void qsim_tdg(qsim_state *s, unsigned q) { qsim_apply_1q(s, q, MAT_TDG); }

void qsim_rx(qsim_state *s, unsigned q, qs_real theta)
{
    qs_real m[8];
    mat_rx(m, theta);
    qsim_apply_1q(s, q, m);
}

void qsim_ry(qsim_state *s, unsigned q, qs_real theta)
{
    qs_real m[8];
    mat_ry(m, theta);
    qsim_apply_1q(s, q, m);
}

void qsim_rz(qsim_state *s, unsigned q, qs_real theta)
{
    qs_real m[8];
    mat_rz(m, theta);
    qsim_apply_1q(s, q, m);
}

void qsim_p(qsim_state *s, unsigned q, qs_real lambda)
{
    qs_real m[8];
    mat_p(m, lambda);
    qsim_apply_1q(s, q, m);
}

void qsim_u(qsim_state *s, unsigned q, qs_real theta, qs_real phi, qs_real lambda)
{
    qs_real m[8];
    mat_u(m, theta, phi, lambda);
    qsim_apply_1q(s, q, m);
}

/* -- derived multi-qubit gates ------------------------------------------- */

void qsim_cx(qsim_state *s, unsigned control, unsigned target)
{
    qsim_apply_ctrl_1q(s, control, target, MAT_X);
}

void qsim_cz(qsim_state *s, unsigned control, unsigned target)
{
    qsim_apply_ctrl_1q(s, control, target, MAT_Z);
}

void qsim_crz(qsim_state *s, unsigned control, unsigned target, qs_real theta)
{
    qs_real m[8];
    mat_rz(m, theta);
    qsim_apply_ctrl_1q(s, control, target, m);
}

void qsim_cp(qsim_state *s, unsigned control, unsigned target, qs_real lambda)
{
    qs_real m[8];
    mat_p(m, lambda);
    qsim_apply_ctrl_1q(s, control, target, m);
}

void qsim_swap(qsim_state *s, unsigned a, unsigned b)
{
    assert(s != NULL);
    assert(a < s->n_qubits);
    assert(b < s->n_qubits);

    if (a == b) {
        return;
    }

    const uint64_t dim = s->dim;
    const uint64_t abit = UINT64_C(1) << a;
    const uint64_t bbit = UINT64_C(1) << b;
    const ctrl_nest n = nest_for(a, b);

    qs_real *restrict re = s->re;
    qs_real *restrict im = s->im;

    /*
     * Same nest as the controlled gates, exchanging the |a=1,b=0> and |a=0,b=1>
     * amplitudes. Done directly rather than as three CNOTs: both are exact, but
     * three CNOTs cost three full sweeps of the vector for the same permutation.
     * The equivalence is used as a test instead.
     */
    for (uint64_t i = 0; i < dim; i += n.hi_span) {
        for (uint64_t j = 0; j < n.hi_limit; j += n.mid_span) {
            const uint64_t row = i + j;
            for (uint64_t k = 0; k < n.lo_limit; ++k) {
                const uint64_t p = row + k + abit;
                const uint64_t q = row + k + bbit;

                const qs_real t_re = re[p];
                const qs_real t_im = im[p];
                re[p] = re[q];
                im[p] = im[q];
                re[q] = t_re;
                im[q] = t_im;
            }
        }
    }
}

void qsim_ccx(qsim_state *s, unsigned c0, unsigned c1, unsigned target)
{
    const unsigned controls[2] = {c0, c1};
    qsim_apply_mcx(s, controls, 2u, target);
}
