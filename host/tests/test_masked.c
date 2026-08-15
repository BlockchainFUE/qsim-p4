/*
 * test_masked.c - an arbitrary matrix under an arbitrary control mask.
 *
 * qsim_apply_masked_1q is the primitive phase 6 is built on: a QCL operator
 * invoked under n controls becomes this, and so the interpreter's whole notion
 * of "run this routine, but only where these qubits are 1" rests on it being
 * right for every mask, not just the ones a gate set happens to use.
 *
 * Three checks, in increasing order of independence:
 *
 *   - against the two existing primitives, where the mask has zero or one bit.
 *     Those cases are delegated, so the test is that the delegation picks the
 *     right one - it is exact, and a mask of one bit landing on the wrong qubit
 *     would show immediately.
 *   - against qsim_apply_mcx for X with any mask, also exact, since both are
 *     permutations.
 *   - against a dense unitary built from its element-by-element definition, for
 *     every mask and every target at n <= 5. That one shares no index arithmetic
 *     with the kernel at all, which is what makes it worth the O(4^n).
 */

#include <stdio.h>
#include <string.h>

#include "qsim.h"
#include "qtest.h"

#define MAX_N 5u
#define MAX_DIM (1u << MAX_N)

static qs_real u_re[MAX_DIM * MAX_DIM];
static qs_real u_im[MAX_DIM * MAX_DIM];
static qs_real ref_re[MAX_DIM];
static qs_real ref_im[MAX_DIM];
static qs_real tmp_re[MAX_DIM];
static qs_real tmp_im[MAX_DIM];

static double worst_deviation = 0.0;

/* Restated here rather than taken from the library, so a wrong constant cannot
 * cancel out. */
#define C QS_C

static const struct {
    const char *name;
    qs_real m[8];
} MATRICES[] = {
    {"x", {C(0.0), C(0.0), C(1.0), C(0.0), C(1.0), C(0.0), C(0.0), C(0.0)}},
    {"z", {C(1.0), C(0.0), C(0.0), C(0.0), C(0.0), C(0.0), C(-1.0), C(0.0)}},
    {"y", {C(0.0), C(0.0), C(0.0), C(-1.0), C(0.0), C(1.0), C(0.0), C(0.0)}},
    {"s", {C(1.0), C(0.0), C(0.0), C(0.0), C(0.0), C(0.0), C(0.0), C(1.0)}},
    {"h", {QS_SQRT1_2, C(0.0), QS_SQRT1_2, C(0.0), QS_SQRT1_2, C(0.0),
           -QS_SQRT1_2, C(0.0)}},
    {"general",
     {C(0.31), C(0.17), C(-0.62), C(0.44), C(0.55), C(-0.28), C(0.19), C(0.73)}},
    {"diag(2,3)", {C(2.0), C(0.0), C(0.0), C(0.0), C(0.0), C(0.0), C(3.0), C(0.0)}}
};

#undef C

#define N_MATRICES (sizeof MATRICES / sizeof MATRICES[0])

/* -- helpers -------------------------------------------------------------- */

static void scramble(qsim_state *s)
{
    const unsigned n = qsim_n_qubits(s);

    for (unsigned q = 0; q < n; ++q) {
        qsim_h(s, q);
        qsim_t(s, q);
        qsim_ry(s, q, QS_C(0.29) + QS_C(0.11) * (qs_real)q);
    }
    for (unsigned q = 0; q + 1u < n; ++q) {
        qsim_cx(s, q, q + 1u);
    }
}

static qsim_state *scrambled(unsigned n)
{
    qsim_state *s = qsim_alloc(n, QSIM_MEM_AUTO);
    if (s != NULL) {
        qsim_set_workers(s, 1u);
        scramble(s);
    }
    return s;
}

static void expect_identical(const qsim_state *got, const qsim_state *want,
                             const char *what, int line)
{
    const uint64_t dim = qsim_dim(got);
    const qs_real *g_re = qsim_re(got), *g_im = qsim_im(got);
    const qs_real *w_re = qsim_re(want), *w_im = qsim_im(want);

    for (uint64_t i = 0; i < dim; ++i) {
        if (g_re[i] != w_re[i] || g_im[i] != w_im[i]) {
            qt_fail(__FILE__, line,
                    "%s: amplitude %" PRIu64 " is (%.9g, %.9g), want (%.9g, %.9g)",
                    what, i, (double)g_re[i], (double)g_im[i], (double)w_re[i],
                    (double)w_im[i]);
            return;
        }
    }
}

/* -- delegation ----------------------------------------------------------- */

/* An empty mask must be exactly qsim_apply_1q, and one bit exactly the
 * controlled form - including when the control is above the target, which is
 * the other branch of the two-qubit nest. */
static void test_delegates(void)
{
    char label[96];

    for (unsigned n = 1; n <= MAX_N; ++n) {
        for (unsigned t = 0; t < n; ++t) {
            for (size_t mi = 0; mi < N_MATRICES; ++mi) {
                qsim_state *got = scrambled(n);
                qsim_state *want = scrambled(n);
                QT_ASSERT_TRUE(got != NULL && want != NULL);

                qsim_apply_masked_1q(got, 0u, t, MATRICES[mi].m);
                qsim_apply_1q_ref(want, t, MATRICES[mi].m);

                (void)snprintf(label, sizeof label, "n=%u %s on q[%u], no mask", n,
                               MATRICES[mi].name, t);
                expect_identical(got, want, label, __LINE__);

                qsim_free(got);
                qsim_free(want);
            }

            for (unsigned c = 0; c < n; ++c) {
                if (c == t) {
                    continue;
                }
                for (size_t mi = 0; mi < N_MATRICES; ++mi) {
                    qsim_state *got = scrambled(n);
                    qsim_state *want = scrambled(n);
                    QT_ASSERT_TRUE(got != NULL && want != NULL);

                    qsim_apply_masked_1q(got, UINT64_C(1) << c, t,
                                         MATRICES[mi].m);
                    qsim_apply_ctrl_1q_ref(want, c, t, MATRICES[mi].m);

                    (void)snprintf(label, sizeof label,
                                   "n=%u %s q[%u] under q[%u]", n,
                                   MATRICES[mi].name, t, c);
                    expect_identical(got, want, label, __LINE__);

                    qsim_free(got);
                    qsim_free(want);
                }
            }
        }
    }
}

/* X under any mask is multi-controlled X, and both are permutations, so this is
 * exact for every control set at once. */
static void test_matches_mcx(void)
{
    static const qs_real MAT_X[8] = {QS_C(0.0), QS_C(0.0), QS_C(1.0), QS_C(0.0),
                                     QS_C(1.0), QS_C(0.0), QS_C(0.0), QS_C(0.0)};
    char label[96];

    for (unsigned n = 1; n <= MAX_N; ++n) {
        const unsigned dim = 1u << n;

        for (unsigned mask = 0; mask < dim; ++mask) {
            for (unsigned t = 0; t < n; ++t) {
                if (((mask >> t) & 1u) != 0u) {
                    continue; /* the target may not be one of its own controls */
                }

                unsigned ctrl[MAX_N];
                unsigned n_ctrl = 0u;
                for (unsigned q = 0; q < n; ++q) {
                    if (((mask >> q) & 1u) != 0u) {
                        ctrl[n_ctrl++] = q;
                    }
                }

                qsim_state *got = scrambled(n);
                qsim_state *want = scrambled(n);
                QT_ASSERT_TRUE(got != NULL && want != NULL);

                qsim_apply_masked_1q(got, mask, t, MAT_X);
                qsim_apply_mcx(want, ctrl, n_ctrl, t);

                (void)snprintf(label, sizeof label, "n=%u mcx mask=%u t=%u", n,
                               mask, t);
                expect_identical(got, want, label, __LINE__);

                qsim_free(got);
                qsim_free(want);
            }
        }
    }
}

/* -- against a dense unitary ---------------------------------------------- */

static unsigned bit_of(unsigned idx, unsigned k)
{
    return (idx >> k) & 1u;
}

/*
 * The unitary acts as m on bit `t` in the subspace where every bit of `mask` is
 * set, and as the identity everywhere else. Written from that sentence rather
 * than from the kernel.
 */
static void dense_masked(unsigned n, unsigned mask, unsigned t, const qs_real m[8])
{
    const unsigned dim = 1u << n;
    const unsigned tbit = 1u << t;

    for (unsigned i = 0; i < dim * dim; ++i) {
        u_re[i] = QS_C(0.0);
        u_im[i] = QS_C(0.0);
    }

    for (unsigned row = 0; row < dim; ++row) {
        if ((row & mask) != mask) {
            u_re[row * dim + row] = QS_C(1.0);
            continue;
        }
        for (unsigned col = 0; col < dim; ++col) {
            if ((col & mask) != mask || (row & ~tbit) != (col & ~tbit)) {
                continue;
            }
            const unsigned e = (bit_of(row, t) * 2u + bit_of(col, t)) * 2u;
            u_re[row * dim + col] = m[e];
            u_im[row * dim + col] = m[e + 1u];
        }
    }
}

static void dense_apply(const qsim_state *start, unsigned n)
{
    const unsigned dim = 1u << n;
    const qs_real *s_re = qsim_re(start);
    const qs_real *s_im = qsim_im(start);

    for (unsigned i = 0; i < dim; ++i) {
        ref_re[i] = s_re[i];
        ref_im[i] = s_im[i];
    }
    for (unsigned i = 0; i < dim; ++i) {
        qs_real acc_re = QS_C(0.0), acc_im = QS_C(0.0);
        for (unsigned j = 0; j < dim; ++j) {
            const qs_real m_re = u_re[i * dim + j];
            const qs_real m_im = u_im[i * dim + j];
            acc_re += m_re * ref_re[j] - m_im * ref_im[j];
            acc_im += m_re * ref_im[j] + m_im * ref_re[j];
        }
        tmp_re[i] = acc_re;
        tmp_im[i] = acc_im;
    }
    for (unsigned i = 0; i < dim; ++i) {
        ref_re[i] = tmp_re[i];
        ref_im[i] = tmp_im[i];
    }
}

/*
 * Tolerance. The dense path sums dim terms per amplitude where the kernel
 * touches two, so the two differ by accumulated rounding and nothing else;
 * measured worst case is 4.5e-08 in single precision. A mask handled wrongly -
 * one bit off, or the wrong half of a pair - misses by order 1e-1.
 */
#define TOL 1e-6

static void test_against_dense(void)
{
    char label[96];

    for (unsigned n = 2; n <= MAX_N; ++n) {
        const unsigned dim = 1u << n;

        for (unsigned mask = 0; mask < dim; ++mask) {
            for (unsigned t = 0; t < n; ++t) {
                if (((mask >> t) & 1u) != 0u) {
                    continue;
                }
                for (size_t mi = 0; mi < N_MATRICES; ++mi) {
                    qsim_state *got = scrambled(n);
                    qsim_state *start = scrambled(n);
                    QT_ASSERT_TRUE(got != NULL && start != NULL);

                    qsim_apply_masked_1q(got, mask, t, MATRICES[mi].m);

                    dense_masked(n, mask, t, MATRICES[mi].m);
                    dense_apply(start, n);

                    const qs_real *g_re = qsim_re(got);
                    const qs_real *g_im = qsim_im(got);

                    for (unsigned i = 0; i < dim; ++i) {
                        const double d_re = (double)g_re[i] - (double)ref_re[i];
                        const double d_im = (double)g_im[i] - (double)ref_im[i];
                        const double dev = (d_re < 0 ? -d_re : d_re)
                                           + (d_im < 0 ? -d_im : d_im);

                        if (dev > worst_deviation) {
                            worst_deviation = dev;
                        }
                        if (dev > TOL) {
                            (void)snprintf(label, sizeof label,
                                           "n=%u %s mask=%u t=%u", n,
                                           MATRICES[mi].name, mask, t);
                            qt_fail(__FILE__, __LINE__,
                                    "%s: amplitude %u got (%.9g, %.9g), dense "
                                    "says (%.9g, %.9g)",
                                    label, i, (double)g_re[i], (double)g_im[i],
                                    (double)ref_re[i], (double)ref_im[i]);
                            i = dim; /* one report per case */
                        }
                    }

                    qsim_free(got);
                    qsim_free(start);
                }
            }
        }
    }
}

int main(void)
{
    QT_RUN(test_delegates);
    QT_RUN(test_matches_mcx);
    QT_RUN(test_against_dense);

    fprintf(stderr, "  worst deviation from the dense reference: %.3g (tol %.3g)\n",
            worst_deviation, (double)TOL);
    return qt_summary("test_masked");
}
