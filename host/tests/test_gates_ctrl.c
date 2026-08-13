/*
 * test_gates_ctrl.c - controlled gates as exact permutations.
 *
 * CX, CZ, SWAP, CCX and MCX are permutations and sign flips, and they stay exact
 * through the generic kernel because every product is by 0, 1 or -1. So these
 * tests assert bit-for-bit equality with tolerance zero, over *every* basis state
 * and *every* qubit pair, which is a much sharper instrument than a tolerance on
 * a superposition.
 *
 * All ordered pairs (control, target) are covered deliberately: control below the
 * target and control above it take different paths through the two-qubit loop
 * nest, and a bug in one would be invisible if only c < t were tested.
 */

#include <stdio.h>

#include "qsim.h"
#include "qtest.h"

static qsim_state *basis_state(unsigned n, uint64_t idx)
{
    qsim_state *s = qsim_alloc(n, QSIM_MEM_AUTO);
    if (s == NULL) {
        return NULL;
    }
    for (unsigned q = 0; q < n; ++q) {
        if (((idx >> q) & 1u) != 0u) {
            qsim_x(s, q);
        }
    }
    return s;
}

/* Asserts the register is exactly sign*|want>, with no other amplitude anywhere
 * and no imaginary part. */
static void expect_exact_basis(const qsim_state *s, uint64_t want, double sign,
                               const char *what)
{
    const qs_real *re = qsim_re(s);
    const qs_real *im = qsim_im(s);

    for (uint64_t i = 0; i < qsim_dim(s); ++i) {
        const qs_real want_re = (i == want) ? QS_C(sign) : QS_C(0.0);
        if (re[i] != want_re || im[i] != QS_C(0.0)) {
            qt_fail(__FILE__, __LINE__,
                    "%s: amplitude %llu is (%.9g, %.9g), want (%.9g, 0)", what,
                    (unsigned long long)i, (double)re[i], (double)im[i],
                    (double)want_re);
            return;
        }
    }
}

static void test_cx_truth_table(void)
{
    const unsigned n = 4u;
    char label[80];

    for (unsigned c = 0; c < n; ++c) {
        for (unsigned t = 0; t < n; ++t) {
            if (c == t) {
                continue;
            }
            for (uint64_t idx = 0; idx < 16u; ++idx) {
                qsim_state *s = basis_state(n, idx);
                QT_ASSERT_TRUE(s != NULL);

                qsim_cx(s, c, t);

                const uint64_t want = ((idx >> c) & 1u) != 0u
                                          ? (idx ^ (UINT64_C(1) << t))
                                          : idx;
                snprintf(label, sizeof label, "cx c=%u t=%u from %llu", c, t,
                         (unsigned long long)idx);
                expect_exact_basis(s, want, 1.0, label);

                qsim_free(s);
            }
        }
    }
}

static void test_cz_truth_table(void)
{
    const unsigned n = 4u;
    char label[80];

    for (unsigned c = 0; c < n; ++c) {
        for (unsigned t = 0; t < n; ++t) {
            if (c == t) {
                continue;
            }
            for (uint64_t idx = 0; idx < 16u; ++idx) {
                qsim_state *s = basis_state(n, idx);
                QT_ASSERT_TRUE(s != NULL);

                qsim_cz(s, c, t);

                /* CZ leaves the index alone and negates only |..1..1..>. It is
                 * symmetric in its two qubits, which the loop also checks by
                 * covering both orders. */
                const int both = (((idx >> c) & 1u) & ((idx >> t) & 1u)) != 0u;
                snprintf(label, sizeof label, "cz c=%u t=%u from %llu", c, t,
                         (unsigned long long)idx);
                expect_exact_basis(s, idx, both ? -1.0 : 1.0, label);

                qsim_free(s);
            }
        }
    }
}

static void test_swap_truth_table(void)
{
    const unsigned n = 4u;
    char label[80];

    for (unsigned a = 0; a < n; ++a) {
        for (unsigned b = 0; b < n; ++b) {
            if (a == b) {
                continue;
            }
            for (uint64_t idx = 0; idx < 16u; ++idx) {
                qsim_state *s = basis_state(n, idx);
                QT_ASSERT_TRUE(s != NULL);

                qsim_swap(s, a, b);

                const uint64_t bit_a = (idx >> a) & 1u;
                const uint64_t bit_b = (idx >> b) & 1u;
                const uint64_t cleared =
                    idx & ~((UINT64_C(1) << a) | (UINT64_C(1) << b));
                const uint64_t want = cleared | (bit_b << a) | (bit_a << b);

                snprintf(label, sizeof label, "swap %u<->%u from %llu", a, b,
                         (unsigned long long)idx);
                expect_exact_basis(s, want, 1.0, label);

                qsim_free(s);
            }
        }
    }
}

static void test_ccx_and_mcx_truth_tables(void)
{
    const unsigned n = 4u;
    char label[96];

    /* Every control subset of {0..3} of size 0 to 3, every target outside it. */
    for (unsigned mask = 0; mask < 16u; ++mask) {
        unsigned ctrl[4];
        unsigned n_ctrl = 0;
        for (unsigned q = 0; q < n; ++q) {
            if (((mask >> q) & 1u) != 0u) {
                ctrl[n_ctrl++] = q;
            }
        }
        if (n_ctrl > 3u) {
            continue;
        }

        for (unsigned t = 0; t < n; ++t) {
            if (((mask >> t) & 1u) != 0u) {
                continue;
            }
            for (uint64_t idx = 0; idx < 16u; ++idx) {
                qsim_state *s = basis_state(n, idx);
                QT_ASSERT_TRUE(s != NULL);

                qsim_apply_mcx(s, ctrl, n_ctrl, t);

                const int fire = (idx & mask) == mask;
                const uint64_t want = fire ? (idx ^ (UINT64_C(1) << t)) : idx;

                snprintf(label, sizeof label, "mcx mask=%u t=%u from %llu", mask, t,
                         (unsigned long long)idx);
                expect_exact_basis(s, want, 1.0, label);

                qsim_free(s);

                /* qsim_ccx must agree with the two-control MCX it wraps. */
                if (n_ctrl == 2u) {
                    qsim_state *w = basis_state(n, idx);
                    QT_ASSERT_TRUE(w != NULL);
                    qsim_ccx(w, ctrl[0], ctrl[1], t);
                    snprintf(label, sizeof label, "ccx %u,%u->%u from %llu", ctrl[0],
                             ctrl[1], t, (unsigned long long)idx);
                    expect_exact_basis(w, want, 1.0, label);
                    qsim_free(w);
                }
            }
        }
    }
}

/* n_ctrl == 0 is documented to degenerate to a plain X. */
static void test_mcx_without_controls_is_x(void)
{
    const unsigned n = 3u;
    char label[64];

    for (unsigned t = 0; t < n; ++t) {
        for (uint64_t idx = 0; idx < 8u; ++idx) {
            qsim_state *s = basis_state(n, idx);
            QT_ASSERT_TRUE(s != NULL);

            qsim_apply_mcx(s, NULL, 0u, t);

            snprintf(label, sizeof label, "mcx0 t=%u from %llu", t,
                     (unsigned long long)idx);
            expect_exact_basis(s, idx ^ (UINT64_C(1) << t), 1.0, label);

            qsim_free(s);
        }
    }
}

/*
 * SWAP is implemented directly rather than as three CNOTs, so the equivalence is
 * a real cross-check between two independent code paths in the kernel: the
 * dedicated exchange loop and the controlled butterfly. Both are exact, hence
 * tolerance zero.
 */
static void test_swap_equals_three_cnots(void)
{
    const unsigned n = 4u;

    for (unsigned a = 0; a < n; ++a) {
        for (unsigned b = 0; b < n; ++b) {
            if (a == b) {
                continue;
            }

            qsim_state *direct = qsim_alloc(n, QSIM_MEM_AUTO);
            qsim_state *decomposed = qsim_alloc(n, QSIM_MEM_AUTO);
            QT_ASSERT_TRUE(direct != NULL && decomposed != NULL);

            /* Generic entangled starting state, identical on both registers. */
            for (unsigned q = 0; q < n; ++q) {
                qsim_h(direct, q);
                qsim_t(direct, q);
                qsim_h(decomposed, q);
                qsim_t(decomposed, q);
            }
            qsim_cx(direct, 0u, 3u);
            qsim_cx(decomposed, 0u, 3u);

            qsim_swap(direct, a, b);

            qsim_cx(decomposed, a, b);
            qsim_cx(decomposed, b, a);
            qsim_cx(decomposed, a, b);

            QT_EXPECT_AMPLITUDES(qsim_re(direct), qsim_im(direct),
                                 qsim_re(decomposed), qsim_im(decomposed), 16u, 0.0);

            qsim_free(direct);
            qsim_free(decomposed);
        }
    }
}

int main(void)
{
    QT_RUN(test_cx_truth_table);
    QT_RUN(test_cz_truth_table);
    QT_RUN(test_swap_truth_table);
    QT_RUN(test_ccx_and_mcx_truth_tables);
    QT_RUN(test_mcx_without_controls_is_x);
    QT_RUN(test_swap_equals_three_cnots);
    return qt_summary("test_gates_ctrl");
}
