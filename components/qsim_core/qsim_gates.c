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
 * Blocks are independent, so the outer range splits cleanly between two cores
 * with one barrier per gate. That split is still to come.
 *
 * What phase 4 changed
 * --------------------
 * Phase 1 sent every gate through one general butterfly: sixteen multiplications
 * and eight additions per pair, whether the matrix was a full U or a sign flip.
 * The benchmark said so plainly - h, z, x and y all cost 0.70 nanoseconds per
 * amplitude, to the third digit. Three things are exploited here instead:
 *
 *   - the *shape of the matrix*. A diagonal matrix leaves the two halves
 *     independent, so each is a contiguous run scaled by a complex constant,
 *     with no pairing and a quarter of the arithmetic. An antidiagonal one
 *     exchanges the halves. X becomes an exchange with no arithmetic at all.
 *   - a *unit entry*. When m00 is exactly 1 the lower half is multiplied by one,
 *     so it is not read and not written. For Z, S, T, P and their controlled
 *     forms that halves the work; for CZ and CP, which already only touch the
 *     control-is-one half, it leaves a quarter of the vector. The saving in
 *     arithmetic is unconditional; the saving in memory traffic only materialises
 *     once a run is at least a cache line long, since below that both halves
 *     share lines.
 *   - the *stride*. With target 0 the partners are adjacent and the inner loop
 *     runs exactly once, so the nest spends its time on loop control. Those
 *     cases get a flat loop over pairs.
 *
 * None of this changes what is computed. The specialisations skip arithmetic
 * that is provably the identity - multiplying by an exact 1, adding an exact 0 -
 * and never reassociate what remains, so they agree with the frozen phase 1
 * kernel in qsim_gates_ref.c to the last bit, which is what
 * host/tests/test_fastpath.c asserts rather than agreement to a tolerance.
 *
 * Two-qubit gates
 * ---------------
 * Not "sweep everything and skip blocks whose control bit is 0": when
 * control < target the control bit varies inside the innermost loop, so the test
 * would land in the hottest place. Instead the index is split at both involved
 * bit positions, giving a branch-free three-level nest that is identical for
 * control < target and control > target. See ctrl_nest below.
 */

#include <string.h>

#include "qsim_internal.h"
#include "qsim_platform.h"

/* -- classification ------------------------------------------------------- */

/*
 * Exact comparisons against 0 and 1 on purpose. The question is not whether a
 * matrix is nearly diagonal, it is whether the arithmetic being skipped is
 * exactly the identity; a matrix that misses by an ulp takes the general path
 * and gets the general answer. The gate constructors below build their zeros and
 * ones as literals, so every gate that should be recognised is.
 */
static int is_zero(qs_real re, qs_real im)
{
    return re == QS_C(0.0) && im == QS_C(0.0);
}

static int is_one(qs_real re, qs_real im)
{
    return re == QS_C(1.0) && im == QS_C(0.0);
}

qsim_gate_class qsim_classify_1q(const qs_real m[8])
{
    const int off_diagonal_zero = is_zero(m[QSIM_M01_RE], m[QSIM_M01_IM])
                                  && is_zero(m[QSIM_M10_RE], m[QSIM_M10_IM]);

    if (off_diagonal_zero) {
        if (is_one(m[QSIM_M00_RE], m[QSIM_M00_IM])
            && is_one(m[QSIM_M11_RE], m[QSIM_M11_IM])) {
            return QSIM_GATE_IDENTITY;
        }
        return QSIM_GATE_DIAGONAL;
    }

    if (is_zero(m[QSIM_M00_RE], m[QSIM_M00_IM])
        && is_zero(m[QSIM_M11_RE], m[QSIM_M11_IM])) {
        return QSIM_GATE_ANTIDIAGONAL;
    }

    return QSIM_GATE_GENERAL;
}

/* -- primitives over contiguous runs -------------------------------------- */

/*
 * Every kernel below is a loop over blocks whose body works on one or two
 * contiguous runs of amplitudes. Keeping that body in its own function is what
 * lets the compiler vectorise it, and what keeps each kernel down to its index
 * arithmetic.
 */

/*
 * Each helper opens with a single-element case. It is not an optimisation of the
 * loop, it is an escape from it: when both qubits of a controlled gate are low,
 * or a single-qubit gate targets qubit 0, the run is one element long and the
 * loop's setup and teardown cost more than the work. Measured at 22 qubits, that
 * one branch is worth about 1.4x on cz and cp with low operands.
 */

/* run *= c */
static inline void scale_run(qs_real *restrict re, qs_real *restrict im, uint64_t n,
                      qs_real c_re, qs_real c_im)
{
    if (n == 1u) {
        const qs_real x_re = re[0], x_im = im[0];
        re[0] = c_re * x_re - c_im * x_im;
        im[0] = c_re * x_im + c_im * x_re;
        return;
    }

    for (uint64_t i = 0; i < n; ++i) {
        const qs_real x_re = re[i], x_im = im[i];
        re[i] = c_re * x_re - c_im * x_im;
        im[i] = c_re * x_im + c_im * x_re;
    }
}

/* a <-> b */
static inline void exchange_runs(qs_real *restrict a_re, qs_real *restrict a_im,
                          qs_real *restrict b_re, qs_real *restrict b_im,
                          uint64_t n)
{
    if (n == 1u) {
        const qs_real t_re = a_re[0], t_im = a_im[0];
        a_re[0] = b_re[0];
        a_im[0] = b_im[0];
        b_re[0] = t_re;
        b_im[0] = t_im;
        return;
    }

    for (uint64_t i = 0; i < n; ++i) {
        const qs_real t_re = a_re[i], t_im = a_im[i];
        a_re[i] = b_re[i];
        a_im[i] = b_im[i];
        b_re[i] = t_re;
        b_im[i] = t_im;
    }
}

/* a, b = p*b, q*a - the antidiagonal case, an exchange carrying coefficients */
static inline void exchange_scaled_runs(qs_real *restrict a_re, qs_real *restrict a_im,
                                 qs_real *restrict b_re, qs_real *restrict b_im,
                                 uint64_t n, qs_real p_re, qs_real p_im,
                                 qs_real q_re, qs_real q_im)
{
    if (n == 1u) {
        const qs_real x_re = a_re[0], x_im = a_im[0];
        const qs_real y_re = b_re[0], y_im = b_im[0];

        a_re[0] = p_re * y_re - p_im * y_im;
        a_im[0] = p_re * y_im + p_im * y_re;
        b_re[0] = q_re * x_re - q_im * x_im;
        b_im[0] = q_re * x_im + q_im * x_re;
        return;
    }

    for (uint64_t i = 0; i < n; ++i) {
        const qs_real x_re = a_re[i], x_im = a_im[i];
        const qs_real y_re = b_re[i], y_im = b_im[i];

        a_re[i] = p_re * y_re - p_im * y_im;
        a_im[i] = p_re * y_im + p_im * y_re;
        b_re[i] = q_re * x_re - q_im * x_im;
        b_im[i] = q_re * x_im + q_im * x_re;
    }
}

/*
 * The butterfly for a matrix whose four entries are real, which is eight
 * multiplications per pair instead of sixteen. H, Ry and every real rotation
 * land here.
 *
 * This is written out rather than left to the compiler on purpose. Phase 1 got
 * the same saving by accident: its gate wrappers passed a static const matrix to
 * a function in the same translation unit, the compiler folded the exact zeros
 * into the loop, and H came out twice as fast as its instruction count
 * suggested. That is a real effect - it was worth 1.4x when measured - but it
 * depends on the inliner's mood, and it vanished the moment a dispatch layer
 * stood between the wrapper and the loop. Better to ask the question directly.
 */
static int matrix_is_real(const qs_real m[8])
{
    return m[QSIM_M00_IM] == QS_C(0.0) && m[QSIM_M01_IM] == QS_C(0.0)
           && m[QSIM_M10_IM] == QS_C(0.0) && m[QSIM_M11_IM] == QS_C(0.0);
}

static inline void butterfly_runs_real(qs_real *restrict a_re,
                                       qs_real *restrict a_im,
                                       qs_real *restrict b_re,
                                       qs_real *restrict b_im, uint64_t n,
                                       qs_real a00, qs_real a01, qs_real a10,
                                       qs_real a11)
{
    for (uint64_t i = 0; i < n; ++i) {
        const qs_real x_re = a_re[i], x_im = a_im[i];
        const qs_real y_re = b_re[i], y_im = b_im[i];

        a_re[i] = a00 * x_re + a01 * y_re;
        a_im[i] = a00 * x_im + a01 * y_im;
        b_re[i] = a10 * x_re + a11 * y_re;
        b_im[i] = a10 * x_im + a11 * y_im;
    }
}

/* the full butterfly over a pair of runs */
static inline void butterfly_runs(qs_real *restrict a_re, qs_real *restrict a_im,
                           qs_real *restrict b_re, qs_real *restrict b_im,
                           uint64_t n, const qs_real *restrict m)
{
    const qs_real a00_re = m[QSIM_M00_RE], a00_im = m[QSIM_M00_IM];
    const qs_real z01_re = m[QSIM_M01_RE], z01_im = m[QSIM_M01_IM];
    const qs_real z10_re = m[QSIM_M10_RE], z10_im = m[QSIM_M10_IM];
    const qs_real z11_re = m[QSIM_M11_RE], z11_im = m[QSIM_M11_IM];

    for (uint64_t i = 0; i < n; ++i) {
        const qs_real x_re = a_re[i], x_im = a_im[i];
        const qs_real y_re = b_re[i], y_im = b_im[i];

        a_re[i] = a00_re * x_re - a00_im * x_im + z01_re * y_re - z01_im * y_im;
        a_im[i] = a00_re * x_im + a00_im * x_re + z01_re * y_im + z01_im * y_re;
        b_re[i] = z10_re * x_re - z10_im * x_im + z11_re * y_re - z11_im * y_im;
        b_im[i] = z10_re * x_im + z10_im * x_re + z11_re * y_im + z11_im * y_re;
    }
}

/* -- slicing work across workers ------------------------------------------ */

/*
 * A gate is a loop over runs: `outer` of them, each `run` amplitudes long. Both
 * numbers depend on which qubit is being acted on, and they trade off against
 * each other - a gate on qubit 0 has dim/2 runs of one element, a gate on the
 * top qubit has one run of dim/2. So a worker gets either a slice of the runs or
 * a slice within them, whichever of the two is big enough to divide, and the
 * kernel body is the same loop in both cases.
 *
 * Slicing the other way round would be wrong rather than slow: two workers
 * writing into the same run would share cache lines on every store.
 */
typedef struct {
    uint64_t outer_first;
    uint64_t outer_count;
    uint64_t off_first;
    uint64_t off_count;
} gate_slice;

static gate_slice slice_all(uint64_t outer, uint64_t run)
{
    gate_slice sl;
    sl.outer_first = 0u;
    sl.outer_count = outer;
    sl.off_first = 0u;
    sl.off_count = run;
    return sl;
}

/* Splits `total` into `n` parts and returns part `worker` as [*first, *first + *count). */
static void split(uint64_t total, unsigned worker, unsigned n, uint64_t *first,
                  uint64_t *count)
{
    const uint64_t base = total / n;
    const uint64_t extra = total % n;
    const uint64_t w = worker;

    *first = base * w + (w < extra ? w : extra);
    *count = base + (w < extra ? 1u : 0u);
}

static gate_slice slice_for(uint64_t outer, uint64_t run, unsigned worker,
                            unsigned n_workers)
{
    gate_slice sl = slice_all(outer, run);

    if (outer >= (uint64_t)n_workers) {
        split(outer, worker, n_workers, &sl.outer_first, &sl.outer_count);
    } else {
        split(run, worker, n_workers, &sl.off_first, &sl.off_count);
    }
    return sl;
}

/* -- single-qubit kernels ------------------------------------------------- */

/*
 * Every kernel below walks `sl->outer_count` runs starting at `sl->outer_first`,
 * touching `sl->off_count` amplitudes from `sl->off_first` within each. Run zero
 * of a single-qubit gate starts at block zero, and the partner run is `stride`
 * further on.
 */

static void general_1q(qsim_state *s, unsigned target, const qs_real *restrict m,
                       const gate_slice *sl)
{
    const uint64_t stride = UINT64_C(1) << target;
    const uint64_t span = stride << 1;
    const uint64_t last = sl->outer_first + sl->outer_count;

    qs_real *restrict re = s->re;
    qs_real *restrict im = s->im;

    const int real_only = matrix_is_real(m);

    if (stride == 1u && real_only) {
        const qs_real a00 = m[QSIM_M00_RE], a01 = m[QSIM_M01_RE];
        const qs_real a10 = m[QSIM_M10_RE], a11 = m[QSIM_M11_RE];

        for (uint64_t b = sl->outer_first; b < last; ++b) {
            const uint64_t i = b << 1;
            const qs_real x_re = re[i], x_im = im[i];
            const qs_real y_re = re[i + 1u], y_im = im[i + 1u];

            re[i] = a00 * x_re + a01 * y_re;
            im[i] = a00 * x_im + a01 * y_im;
            re[i + 1u] = a10 * x_re + a11 * y_re;
            im[i + 1u] = a10 * x_im + a11 * y_im;
        }
        return;
    }

    if (stride == 1u) {
        /* Adjacent partners: the run is one element, so this is a flat loop over
         * pairs and not a loop around a loop that turns once. */
        const qs_real a_re = m[QSIM_M00_RE], a_im = m[QSIM_M00_IM];
        const qs_real b_re = m[QSIM_M01_RE], b_im = m[QSIM_M01_IM];
        const qs_real c_re = m[QSIM_M10_RE], c_im = m[QSIM_M10_IM];
        const qs_real d_re = m[QSIM_M11_RE], d_im = m[QSIM_M11_IM];

        for (uint64_t b = sl->outer_first; b < last; ++b) {
            const uint64_t i = b << 1;
            const qs_real x_re = re[i], x_im = im[i];
            const qs_real y_re = re[i + 1u], y_im = im[i + 1u];

            re[i] = a_re * x_re - a_im * x_im + b_re * y_re - b_im * y_im;
            im[i] = a_re * x_im + a_im * x_re + b_re * y_im + b_im * y_re;
            re[i + 1u] = c_re * x_re - c_im * x_im + d_re * y_re - d_im * y_im;
            im[i + 1u] = c_re * x_im + c_im * x_re + d_re * y_im + d_im * y_re;
        }
        return;
    }

    if (real_only) {
        const qs_real a00 = m[QSIM_M00_RE], a01 = m[QSIM_M01_RE];
        const qs_real a10 = m[QSIM_M10_RE], a11 = m[QSIM_M11_RE];

        for (uint64_t b = sl->outer_first; b < last; ++b) {
            const uint64_t lo = b * span + sl->off_first;
            butterfly_runs_real(re + lo, im + lo, re + lo + stride,
                                im + lo + stride, sl->off_count, a00, a01, a10,
                                a11);
        }
        return;
    }

    for (uint64_t b = sl->outer_first; b < last; ++b) {
        const uint64_t lo = b * span + sl->off_first;
        butterfly_runs(re + lo, im + lo, re + lo + stride, im + lo + stride,
                       sl->off_count, m);
    }
}

static void diagonal_1q(qsim_state *s, unsigned target, const qs_real *restrict m,
                        const gate_slice *sl)
{
    const uint64_t stride = UINT64_C(1) << target;
    const uint64_t span = stride << 1;
    const uint64_t last = sl->outer_first + sl->outer_count;

    qs_real *restrict re = s->re;
    qs_real *restrict im = s->im;

    const qs_real a_re = m[QSIM_M00_RE], a_im = m[QSIM_M00_IM];
    const qs_real d_re = m[QSIM_M11_RE], d_im = m[QSIM_M11_IM];

    /* Z, S, T, P and every other gate whose matrix is diag(1, z) leave the
     * lower half untouched, so it is neither read nor written. */
    const int skip_lo = is_one(a_re, a_im);
    const int skip_hi = is_one(d_re, d_im);

    if (stride == 1u) {
        for (uint64_t b = sl->outer_first; b < last; ++b) {
            const uint64_t i = b << 1;

            if (!skip_lo) {
                const qs_real x_re = re[i], x_im = im[i];
                re[i] = a_re * x_re - a_im * x_im;
                im[i] = a_re * x_im + a_im * x_re;
            }
            if (!skip_hi) {
                const qs_real y_re = re[i + 1u], y_im = im[i + 1u];
                re[i + 1u] = d_re * y_re - d_im * y_im;
                im[i + 1u] = d_re * y_im + d_im * y_re;
            }
        }
        return;
    }

    for (uint64_t b = sl->outer_first; b < last; ++b) {
        const uint64_t lo = b * span + sl->off_first;

        if (!skip_lo) {
            scale_run(re + lo, im + lo, sl->off_count, a_re, a_im);
        }
        if (!skip_hi) {
            scale_run(re + lo + stride, im + lo + stride, sl->off_count, d_re,
                      d_im);
        }
    }
}

static void antidiagonal_1q(qsim_state *s, unsigned target,
                            const qs_real *restrict m, const gate_slice *sl)
{
    const uint64_t stride = UINT64_C(1) << target;
    const uint64_t span = stride << 1;
    const uint64_t last = sl->outer_first + sl->outer_count;

    qs_real *restrict re = s->re;
    qs_real *restrict im = s->im;

    const qs_real b_re = m[QSIM_M01_RE], b_im = m[QSIM_M01_IM];
    const qs_real c_re = m[QSIM_M10_RE], c_im = m[QSIM_M10_IM];

    /* X is the exchange with both coefficients 1: no arithmetic at all. */
    const int plain = is_one(b_re, b_im) && is_one(c_re, c_im);

    if (stride == 1u) {
        for (uint64_t k = sl->outer_first; k < last; ++k) {
            const uint64_t i = k << 1;
            const qs_real x_re = re[i], x_im = im[i];
            const qs_real y_re = re[i + 1u], y_im = im[i + 1u];

            if (plain) {
                re[i] = y_re;
                im[i] = y_im;
                re[i + 1u] = x_re;
                im[i + 1u] = x_im;
            } else {
                re[i] = b_re * y_re - b_im * y_im;
                im[i] = b_re * y_im + b_im * y_re;
                re[i + 1u] = c_re * x_re - c_im * x_im;
                im[i + 1u] = c_re * x_im + c_im * x_re;
            }
        }
        return;
    }

    for (uint64_t b = sl->outer_first; b < last; ++b) {
        const uint64_t lo = b * span + sl->off_first;
        qs_real *lo_re = re + lo, *lo_im = im + lo;
        qs_real *hi_re = lo_re + stride, *hi_im = lo_im + stride;

        if (plain) {
            exchange_runs(lo_re, lo_im, hi_re, hi_im, sl->off_count);
        } else {
            exchange_scaled_runs(lo_re, lo_im, hi_re, hi_im, sl->off_count, b_re,
                                 b_im, c_re, c_im);
        }
    }
}

/* -- two-qubit nest -------------------------------------------------------- */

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
 *
 * For the split, `i` is the outer count and `k` is the run: the same trade-off
 * as for one qubit, and complementary in the same way, since two high operands
 * leave one `i` and a long run while two low ones leave many `i` and a run of
 * one.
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

/*
 * The three controlled kernels are separate functions rather than one nest with
 * a switch inside it: the branch would sit in the middle of the loop, and with
 * both qubits low the innermost run is a single element, so it would be executed
 * once per amplitude pair.
 */

static void ctrl_general(qsim_state *s, unsigned control, unsigned target,
                         const qs_real *restrict m, const gate_slice *sl)
{
    const uint64_t cbit = UINT64_C(1) << control;
    const uint64_t tbit = UINT64_C(1) << target;
    const ctrl_nest n = nest_for(control, target);
    const uint64_t last = sl->outer_first + sl->outer_count;

    qs_real *restrict re = s->re;
    qs_real *restrict im = s->im;

    if (n.lo_limit == 1u) {
        const qs_real a_re = m[QSIM_M00_RE], a_im = m[QSIM_M00_IM];
        const qs_real b_re = m[QSIM_M01_RE], b_im = m[QSIM_M01_IM];
        const qs_real c_re = m[QSIM_M10_RE], c_im = m[QSIM_M10_IM];
        const qs_real d_re = m[QSIM_M11_RE], d_im = m[QSIM_M11_IM];

        for (uint64_t g = sl->outer_first; g < last; ++g) {
            const uint64_t i = g * n.hi_span;
            for (uint64_t j = 0; j < n.hi_limit; j += n.mid_span) {
                const uint64_t p = i + j + cbit;
                const uint64_t q = p + tbit;

                const qs_real x_re = re[p], x_im = im[p];
                const qs_real y_re = re[q], y_im = im[q];

                re[p] = a_re * x_re - a_im * x_im + b_re * y_re - b_im * y_im;
                im[p] = a_re * x_im + a_im * x_re + b_re * y_im + b_im * y_re;
                re[q] = c_re * x_re - c_im * x_im + d_re * y_re - d_im * y_im;
                im[q] = c_re * x_im + c_im * x_re + d_re * y_im + d_im * y_re;
            }
        }
        return;
    }

    for (uint64_t g = sl->outer_first; g < last; ++g) {
        const uint64_t i = g * n.hi_span;
        for (uint64_t j = 0; j < n.hi_limit; j += n.mid_span) {
            const uint64_t p = i + j + cbit + sl->off_first;
            const uint64_t q = p + tbit;

            butterfly_runs(re + p, im + p, re + q, im + q, sl->off_count, m);
        }
    }
}

static void ctrl_diagonal(qsim_state *s, unsigned control, unsigned target,
                          const qs_real *restrict m, const gate_slice *sl)
{
    const uint64_t cbit = UINT64_C(1) << control;
    const uint64_t tbit = UINT64_C(1) << target;
    const ctrl_nest n = nest_for(control, target);
    const uint64_t last = sl->outer_first + sl->outer_count;

    qs_real *restrict re = s->re;
    qs_real *restrict im = s->im;

    const qs_real a_re = m[QSIM_M00_RE], a_im = m[QSIM_M00_IM];
    const qs_real d_re = m[QSIM_M11_RE], d_im = m[QSIM_M11_IM];

    /* CZ and CP are diag(1, z): only the quarter of the vector with both the
     * control and the target set is touched at all. */
    const int skip_lo = is_one(a_re, a_im);
    const int skip_hi = is_one(d_re, d_im);

    if (n.lo_limit == 1u) {
        for (uint64_t g = sl->outer_first; g < last; ++g) {
            const uint64_t i = g * n.hi_span;
            for (uint64_t j = 0; j < n.hi_limit; j += n.mid_span) {
                const uint64_t p = i + j + cbit;
                const uint64_t q = p + tbit;

                if (!skip_lo) {
                    const qs_real x_re = re[p], x_im = im[p];
                    re[p] = a_re * x_re - a_im * x_im;
                    im[p] = a_re * x_im + a_im * x_re;
                }
                if (!skip_hi) {
                    const qs_real y_re = re[q], y_im = im[q];
                    re[q] = d_re * y_re - d_im * y_im;
                    im[q] = d_re * y_im + d_im * y_re;
                }
            }
        }
        return;
    }

    for (uint64_t g = sl->outer_first; g < last; ++g) {
        const uint64_t i = g * n.hi_span;
        for (uint64_t j = 0; j < n.hi_limit; j += n.mid_span) {
            const uint64_t p = i + j + cbit + sl->off_first;
            const uint64_t q = p + tbit;

            if (!skip_lo) {
                scale_run(re + p, im + p, sl->off_count, a_re, a_im);
            }
            if (!skip_hi) {
                scale_run(re + q, im + q, sl->off_count, d_re, d_im);
            }
        }
    }
}

static void ctrl_antidiagonal(qsim_state *s, unsigned control, unsigned target,
                              const qs_real *restrict m, const gate_slice *sl)
{
    const uint64_t cbit = UINT64_C(1) << control;
    const uint64_t tbit = UINT64_C(1) << target;
    const ctrl_nest n = nest_for(control, target);
    const uint64_t last = sl->outer_first + sl->outer_count;

    qs_real *restrict re = s->re;
    qs_real *restrict im = s->im;

    const qs_real b_re = m[QSIM_M01_RE], b_im = m[QSIM_M01_IM];
    const qs_real c_re = m[QSIM_M10_RE], c_im = m[QSIM_M10_IM];
    const int plain = is_one(b_re, b_im) && is_one(c_re, c_im);

    if (n.lo_limit == 1u && plain) {
        for (uint64_t g = sl->outer_first; g < last; ++g) {
            const uint64_t i = g * n.hi_span;
            for (uint64_t j = 0; j < n.hi_limit; j += n.mid_span) {
                const uint64_t p = i + j + cbit;
                const uint64_t q = p + tbit;

                const qs_real t_re = re[p], t_im = im[p];
                re[p] = re[q];
                im[p] = im[q];
                re[q] = t_re;
                im[q] = t_im;
            }
        }
        return;
    }

    for (uint64_t g = sl->outer_first; g < last; ++g) {
        const uint64_t i = g * n.hi_span;
        for (uint64_t j = 0; j < n.hi_limit; j += n.mid_span) {
            const uint64_t p = i + j + cbit + sl->off_first;
            const uint64_t q = p + tbit;

            if (plain) {
                exchange_runs(re + p, im + p, re + q, im + q, sl->off_count);
            } else {
                exchange_scaled_runs(re + p, im + p, re + q, im + q,
                                     sl->off_count, b_re, b_im, c_re, c_im);
            }
        }
    }
}

/*
 * SWAP exchanges |a=1,b=0> with |a=0,b=1>, which is *not* the pair a controlled
 * gate touches - that one is |c=1,t=0> against |c=1,t=1>. Same nest, different
 * two indices, so it gets its own kernel rather than borrowing ctrl_antidiagonal.
 */
static void swap_2q(qsim_state *s, unsigned qa, unsigned qb, const gate_slice *sl)
{
    const uint64_t abit = UINT64_C(1) << qa;
    const uint64_t bbit = UINT64_C(1) << qb;
    const ctrl_nest n = nest_for(qa, qb);
    const uint64_t last = sl->outer_first + sl->outer_count;

    qs_real *restrict re = s->re;
    qs_real *restrict im = s->im;

    if (n.lo_limit == 1u) {
        for (uint64_t g = sl->outer_first; g < last; ++g) {
            const uint64_t i = g * n.hi_span;
            for (uint64_t j = 0; j < n.hi_limit; j += n.mid_span) {
                const uint64_t p = i + j + abit;
                const uint64_t q = i + j + bbit;

                const qs_real t_re = re[p], t_im = im[p];
                re[p] = re[q];
                im[p] = im[q];
                re[q] = t_re;
                im[q] = t_im;
            }
        }
        return;
    }

    for (uint64_t g = sl->outer_first; g < last; ++g) {
        const uint64_t i = g * n.hi_span;
        for (uint64_t j = 0; j < n.hi_limit; j += n.mid_span) {
            const uint64_t p = i + j + abit + sl->off_first;
            const uint64_t q = i + j + bbit + sl->off_first;

            exchange_runs(re + p, im + p, re + q, im + q, sl->off_count);
        }
    }
}

/* -- dispatch, serial or split -------------------------------------------- */

typedef enum {
    JOB_1Q_GENERAL,
    JOB_1Q_DIAGONAL,
    JOB_1Q_ANTIDIAGONAL,
    JOB_CTRL_GENERAL,
    JOB_CTRL_DIAGONAL,
    JOB_CTRL_ANTIDIAGONAL,
    JOB_SWAP
} job_kind;

typedef struct {
    qsim_state *s;
    const qs_real *m;
    unsigned a; /* target, or control */
    unsigned b; /* target of a controlled gate */
    uint64_t outer;
    uint64_t run;
    uint8_t kind;
} gate_job;

static void run_kernel(const gate_job *j, const gate_slice *sl)
{
    switch ((job_kind)j->kind) {
    case JOB_1Q_GENERAL:      general_1q(j->s, j->a, j->m, sl); return;
    case JOB_1Q_DIAGONAL:     diagonal_1q(j->s, j->a, j->m, sl); return;
    case JOB_1Q_ANTIDIAGONAL: antidiagonal_1q(j->s, j->a, j->m, sl); return;
    case JOB_CTRL_GENERAL:    ctrl_general(j->s, j->a, j->b, j->m, sl); return;
    case JOB_CTRL_DIAGONAL:   ctrl_diagonal(j->s, j->a, j->b, j->m, sl); return;
    case JOB_CTRL_ANTIDIAGONAL:
        ctrl_antidiagonal(j->s, j->a, j->b, j->m, sl);
        return;
    case JOB_SWAP:
        swap_2q(j->s, j->a, j->b, sl);
        return;
    }
}

static void gate_worker(void *ctx, unsigned worker, unsigned n_workers)
{
    const gate_job *j = (const gate_job *)ctx;
    const gate_slice sl = slice_for(j->outer, j->run, worker, n_workers);

    if (sl.outer_count != 0u && sl.off_count != 0u) {
        run_kernel(j, &sl);
    }
}

/*
 * How many workers this gate deserves. Policy lives here rather than in the
 * platform layer because it depends on the shape of the work: a gate on a small
 * register is over before a thread can be woken, and a gate whose loop divides
 * into fewer pieces than there are workers would leave some of them idle and
 * others sharing a cache line.
 */
static unsigned workers_for(const qsim_state *s, uint64_t outer, uint64_t run)
{
    unsigned w = s->workers;

    if (w <= 1u || s->dim < QSIM_PARALLEL_MIN_DIM) {
        return 1u;
    }

    const uint64_t divisible = outer >= run ? outer : run;
    if ((uint64_t)w > divisible) {
        w = (unsigned)divisible;
    }
    return w == 0u ? 1u : w;
}

static void dispatch_gate(gate_job *j)
{
    const unsigned w = workers_for(j->s, j->outer, j->run);

    if (w <= 1u) {
        /* Called straight through, not via the trampoline: a constant matrix
         * stays visible to the compiler this way, and that is worth 1.4x. */
        const gate_slice sl = slice_all(j->outer, j->run);
        run_kernel(j, &sl);
        return;
    }
    qsim_plat_parallel(gate_worker, j, w);
}

static void apply_1q_kind(qsim_state *s, unsigned target, const qs_real *m,
                          job_kind kind)
{
    gate_job j;
    j.s = s;
    j.m = m;
    j.a = target;
    j.b = 0u;
    j.outer = s->dim >> (target + 1u); /* number of blocks */
    j.run = UINT64_C(1) << target;     /* amplitudes per run */
    j.kind = (uint8_t)kind;
    dispatch_gate(&j);
}

static void apply_ctrl_kind(qsim_state *s, unsigned control, unsigned target,
                            const qs_real *m, job_kind kind)
{
    const ctrl_nest n = nest_for(control, target);

    gate_job j;
    j.s = s;
    j.m = m;
    j.a = control;
    j.b = target;
    j.outer = s->dim / n.hi_span;
    j.run = n.lo_limit;
    j.kind = (uint8_t)kind;
    dispatch_gate(&j);
}

/*
 * The public entry point classifies at run time, because its caller may pass any
 * matrix at all. The library's own gates do not go through it: they know their
 * class when they are written, and naming the kernel directly is what lets the
 * compiler fold a matrix full of exact zeros and ones into the loop.
 */
void qsim_apply_1q(qsim_state *s, unsigned target, const qs_real m[8])
{
    assert(s != NULL);
    assert(target < s->n_qubits);

    switch (qsim_classify_1q(m)) {
    case QSIM_GATE_IDENTITY:
        return;
    case QSIM_GATE_DIAGONAL:
        apply_1q_kind(s, target, m, JOB_1Q_DIAGONAL);
        return;
    case QSIM_GATE_ANTIDIAGONAL:
        apply_1q_kind(s, target, m, JOB_1Q_ANTIDIAGONAL);
        return;
    case QSIM_GATE_GENERAL:
        break;
    }
    apply_1q_kind(s, target, m, JOB_1Q_GENERAL);
}

/* Run-time classification, for a matrix the caller chose. The library's own
 * controlled gates name their kernel directly - see qsim_apply_1q. */
void qsim_apply_ctrl_1q(qsim_state *s, unsigned control, unsigned target,
                        const qs_real m[8])
{
    assert(s != NULL);
    assert(control < s->n_qubits);
    assert(target < s->n_qubits);
    assert(control != target);

    switch (qsim_classify_1q(m)) {
    case QSIM_GATE_IDENTITY:
        return;
    case QSIM_GATE_DIAGONAL:
        apply_ctrl_kind(s, control, target, m, JOB_CTRL_DIAGONAL);
        return;
    case QSIM_GATE_ANTIDIAGONAL:
        apply_ctrl_kind(s, control, target, m, JOB_CTRL_ANTIDIAGONAL);
        return;
    case QSIM_GATE_GENERAL:
        break;
    }
    apply_ctrl_kind(s, control, target, m, JOB_CTRL_GENERAL);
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
     * a reference kernel whose job is to be obviously correct. Still serial and
     * still unspecialised, because CCX is one gate in a circuit's tail rather
     * than its inner loop; enumerating only the 2^(n-1-n_ctrl) free patterns is
     * the obvious improvement whenever it becomes worth measuring.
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

/* -- an arbitrary matrix under an arbitrary control mask ------------------ */

/*
 * The general case, and the one phase 6 is built on. Blocks are swept as usual
 * and each pair is tested against the mask, which is the same shape as
 * qsim_apply_mcx and costs the same branch per pair; the alternative,
 * enumerating only the 2^(n-1-controls) index patterns that pass, needs a
 * scatter per element and is worth doing when something makes it the hot loop.
 *
 * The classification still applies, so a masked Z still skips the half of the
 * pairs it would multiply by one, and a masked X is still an exchange with no
 * arithmetic.
 */
static void masked_1q(qsim_state *s, uint64_t mask, unsigned target,
                      const qs_real *restrict m, qsim_gate_class kind)
{
    const uint64_t dim = s->dim;
    const uint64_t stride = UINT64_C(1) << target;
    const uint64_t span = stride << 1;

    qs_real *restrict re = s->re;
    qs_real *restrict im = s->im;

    const qs_real a_re = m[QSIM_M00_RE], a_im = m[QSIM_M00_IM];
    const qs_real b_re = m[QSIM_M01_RE], b_im = m[QSIM_M01_IM];
    const qs_real c_re = m[QSIM_M10_RE], c_im = m[QSIM_M10_IM];
    const qs_real d_re = m[QSIM_M11_RE], d_im = m[QSIM_M11_IM];

    const int skip_lo = kind == QSIM_GATE_DIAGONAL && is_one(a_re, a_im);
    const int skip_hi = kind == QSIM_GATE_DIAGONAL && is_one(d_re, d_im);
    const int plain = kind == QSIM_GATE_ANTIDIAGONAL && is_one(b_re, b_im)
                      && is_one(c_re, c_im);

    for (uint64_t block = 0; block < dim; block += span) {
        for (uint64_t off = 0; off < stride; ++off) {
            const uint64_t lo = block + off;
            if ((lo & mask) != mask) {
                continue;
            }
            const uint64_t hi = lo + stride;

            const qs_real x_re = re[lo], x_im = im[lo];
            const qs_real y_re = re[hi], y_im = im[hi];

            switch (kind) {
            case QSIM_GATE_DIAGONAL:
                if (!skip_lo) {
                    re[lo] = a_re * x_re - a_im * x_im;
                    im[lo] = a_re * x_im + a_im * x_re;
                }
                if (!skip_hi) {
                    re[hi] = d_re * y_re - d_im * y_im;
                    im[hi] = d_re * y_im + d_im * y_re;
                }
                break;
            case QSIM_GATE_ANTIDIAGONAL:
                if (plain) {
                    re[lo] = y_re;
                    im[lo] = y_im;
                    re[hi] = x_re;
                    im[hi] = x_im;
                } else {
                    re[lo] = b_re * y_re - b_im * y_im;
                    im[lo] = b_re * y_im + b_im * y_re;
                    re[hi] = c_re * x_re - c_im * x_im;
                    im[hi] = c_re * x_im + c_im * x_re;
                }
                break;
            case QSIM_GATE_IDENTITY:
            case QSIM_GATE_GENERAL:
                re[lo] = a_re * x_re - a_im * x_im + b_re * y_re - b_im * y_im;
                im[lo] = a_re * x_im + a_im * x_re + b_re * y_im + b_im * y_re;
                re[hi] = c_re * x_re - c_im * x_im + d_re * y_re - d_im * y_im;
                im[hi] = c_re * x_im + c_im * x_re + d_re * y_im + d_im * y_re;
                break;
            }
        }
    }
}

void qsim_apply_masked_1q(qsim_state *s, uint64_t controls, unsigned target,
                          const qs_real m[8])
{
    assert(s != NULL);
    assert(target < s->n_qubits);
    assert((controls & (UINT64_C(1) << target)) == 0u);
    assert(s->n_qubits >= 64u || controls < (UINT64_C(1) << s->n_qubits));

    const qsim_gate_class kind = qsim_classify_1q(m);
    if (kind == QSIM_GATE_IDENTITY) {
        return;
    }

    /* No controls, or one: the specialised kernels already handle those, and
     * they are faster than any masked sweep. Only two or more get here. */
    if (controls == 0u) {
        qsim_apply_1q(s, target, m);
        return;
    }
    if ((controls & (controls - 1u)) == 0u) {
        unsigned only = 0u;
        while (((controls >> only) & 1u) == 0u) {
            only++;
        }
        qsim_apply_ctrl_1q(s, only, target, m);
        return;
    }

    masked_1q(s, controls, target, m, kind);
}

/* -- a permutation of a sub-register -------------------------------------- */

void qsim_apply_perm(qsim_state *s, uint64_t controls, unsigned first_target,
                     unsigned n_targets, const uint32_t *perm, uint8_t *visited)
{
    assert(s != NULL);
    assert(perm != NULL && visited != NULL);
    assert(n_targets > 0u && n_targets <= 24u);
    assert(first_target + n_targets <= s->n_qubits);

    const uint32_t size = 1u << n_targets;
    const uint64_t tmask = ((UINT64_C(1) << n_targets) - 1u) << first_target;
    assert((controls & tmask) == 0u);

    const uint64_t dim = s->dim;
    qs_real *restrict re = s->re;
    qs_real *restrict im = s->im;

    /*
     * The permutation's cycles are found once, before the sweep, and `visited`
     * comes out holding one flag per value: set on exactly one member of each
     * ring that actually moves. Doing this inside the sweep instead would
     * multiply the whole gate by the length of a cycle, which is the difference
     * between one pass over the state and two hundred.
     */
    memset(visited, 0, size);
    for (uint32_t v = 0; v < size; ++v) {
        if (visited[v] != 0u || perm[v] == v) {
            continue;
        }
        visited[v] = 2u; /* the representative */
        for (uint32_t w = perm[v]; w != v; w = perm[w]) {
            visited[w] = 1u; /* a member, and not the one to start from */
        }
    }

    /*
     * One pass over the state. Each base index is the part of the index outside
     * the sub-register, so the 2^n_targets amplitudes it names are exactly what
     * the permutation moves among themselves; one saved amplitude rotates a
     * whole ring in place.
     */
    for (uint64_t base = 0; base < dim; ++base) {
        if ((base & tmask) != 0u || (base & controls) != controls) {
            continue;
        }

        for (uint32_t start = 0; start < size; ++start) {
            if (visited[start] != 2u) {
                continue;
            }

            const uint64_t first = base | ((uint64_t)start << first_target);
            qs_real carry_re = re[first];
            qs_real carry_im = im[first];

            uint32_t v = start;
            do {
                const uint32_t next = perm[v];
                const uint64_t at = base | ((uint64_t)next << first_target);

                const qs_real held_re = re[at];
                const qs_real held_im = im[at];
                re[at] = carry_re;
                im[at] = carry_im;
                carry_re = held_re;
                carry_im = held_im;

                v = next;
            } while (v != start);
        }
    }
}

/* -- gate matrices ------------------------------------------------------- */

/*
 * Layout is { Re(m00), Im(m00), Re(m01), Im(m01),
 *             Re(m10), Im(m10), Re(m11), Im(m11) }.
 * Written out per gate rather than composed through mat_u, so the discrete gates
 * keep exact 0/1/-1 entries instead of picking up cos/sin rounding. That
 * exactness is now load-bearing twice over: it is what makes the results exact,
 * and it is what lets qsim_classify_1q recognise the gate at all.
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

/*
 * Two rules here, and the difference between them is worth a paragraph.
 *
 * A gate whose matrix is a compile-time constant calls its specialised kernel
 * directly. The class is known when the line is written, so there is nothing for
 * a run-time classifier to discover, and going through one would hide the matrix
 * behind a call the compiler cannot see through - which costs about 1.4x,
 * because it is constant folding, not the branch, that makes these fast: half of
 * H's matrix is exact zeros and the multiplications by them disappear.
 *
 * A gate whose matrix is computed from an angle goes through qsim_apply_1q and
 * gets classified at run time, because nothing is foldable anyway and the angle
 * may make the gate something cheaper: rx(0) is the identity, rx(pi) is an
 * exchange. The exceptions are rz and p, which are diagonal for every angle, so
 * they can name their kernel without asking.
 */

#define QSIM_ASSERT_1Q(s, q)                                                   \
    do {                                                                       \
        assert((s) != NULL);                                                   \
        assert((q) < (s)->n_qubits);                                           \
    } while (0)

void qsim_h(qsim_state *s, unsigned q)
{
    QSIM_ASSERT_1Q(s, q);
    apply_1q_kind(s, q, MAT_H, JOB_1Q_GENERAL);
}
void qsim_x(qsim_state *s, unsigned q)
{
    QSIM_ASSERT_1Q(s, q);
    apply_1q_kind(s, q, MAT_X, JOB_1Q_ANTIDIAGONAL);
}
void qsim_y(qsim_state *s, unsigned q)
{
    QSIM_ASSERT_1Q(s, q);
    apply_1q_kind(s, q, MAT_Y, JOB_1Q_ANTIDIAGONAL);
}
void qsim_z(qsim_state *s, unsigned q)
{
    QSIM_ASSERT_1Q(s, q);
    apply_1q_kind(s, q, MAT_Z, JOB_1Q_DIAGONAL);
}
void qsim_s(qsim_state *s, unsigned q)
{
    QSIM_ASSERT_1Q(s, q);
    apply_1q_kind(s, q, MAT_S, JOB_1Q_DIAGONAL);
}
void qsim_sdg(qsim_state *s, unsigned q)
{
    QSIM_ASSERT_1Q(s, q);
    apply_1q_kind(s, q, MAT_SDG, JOB_1Q_DIAGONAL);
}
void qsim_t(qsim_state *s, unsigned q)
{
    QSIM_ASSERT_1Q(s, q);
    apply_1q_kind(s, q, MAT_T, JOB_1Q_DIAGONAL);
}
void qsim_tdg(qsim_state *s, unsigned q)
{
    QSIM_ASSERT_1Q(s, q);
    apply_1q_kind(s, q, MAT_TDG, JOB_1Q_DIAGONAL);
}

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
    QSIM_ASSERT_1Q(s, q);
    mat_rz(m, theta);
    apply_1q_kind(s, q, m, JOB_1Q_DIAGONAL);
}

void qsim_p(qsim_state *s, unsigned q, qs_real lambda)
{
    qs_real m[8];
    QSIM_ASSERT_1Q(s, q);
    mat_p(m, lambda);
    apply_1q_kind(s, q, m, JOB_1Q_DIAGONAL);
}

void qsim_u(qsim_state *s, unsigned q, qs_real theta, qs_real phi, qs_real lambda)
{
    qs_real m[8];
    mat_u(m, theta, phi, lambda);
    qsim_apply_1q(s, q, m);
}

/* -- derived multi-qubit gates ------------------------------------------- */

#define QSIM_ASSERT_2Q(s, c, t)                                                \
    do {                                                                       \
        assert((s) != NULL);                                                   \
        assert((c) < (s)->n_qubits);                                           \
        assert((t) < (s)->n_qubits);                                           \
        assert((c) != (t));                                                    \
    } while (0)

void qsim_cx(qsim_state *s, unsigned control, unsigned target)
{
    QSIM_ASSERT_2Q(s, control, target);
    apply_ctrl_kind(s, control, target, MAT_X, JOB_CTRL_ANTIDIAGONAL);
}

void qsim_cz(qsim_state *s, unsigned control, unsigned target)
{
    QSIM_ASSERT_2Q(s, control, target);
    apply_ctrl_kind(s, control, target, MAT_Z, JOB_CTRL_DIAGONAL);
}

void qsim_crz(qsim_state *s, unsigned control, unsigned target, qs_real theta)
{
    qs_real m[8];
    QSIM_ASSERT_2Q(s, control, target);
    mat_rz(m, theta);
    apply_ctrl_kind(s, control, target, m, JOB_CTRL_DIAGONAL);
}

void qsim_cp(qsim_state *s, unsigned control, unsigned target, qs_real lambda)
{
    qs_real m[8];
    QSIM_ASSERT_2Q(s, control, target);
    mat_p(m, lambda);
    apply_ctrl_kind(s, control, target, m, JOB_CTRL_DIAGONAL);
}

void qsim_swap(qsim_state *s, unsigned a, unsigned b)
{
    assert(s != NULL);
    assert(a < s->n_qubits);
    assert(b < s->n_qubits);

    if (a == b) {
        return;
    }

    /*
     * Done directly rather than as three CNOTs: both are exact, but three CNOTs
     * cost three full sweeps of the vector for the same permutation. The
     * equivalence is used as a test instead.
     */
    gate_job j;
    const ctrl_nest n = nest_for(a, b);

    j.s = s;
    j.m = NULL;
    j.a = a;
    j.b = b;
    j.outer = s->dim / n.hi_span;
    j.run = n.lo_limit;
    j.kind = (uint8_t)JOB_SWAP;
    dispatch_gate(&j);
}

void qsim_ccx(qsim_state *s, unsigned c0, unsigned c1, unsigned target)
{
    const unsigned controls[2] = {c0, c1};
    qsim_apply_mcx(s, controls, 2u, target);
}
