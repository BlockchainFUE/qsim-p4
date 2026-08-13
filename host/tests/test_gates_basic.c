/*
 * test_gates_basic.c - the textbook cases, plus a sweep over qubit positions.
 *
 * These assert values a reader can check by hand, which is what the dense
 * cross-check in test_gates_vs_dense.c cannot do: that suite proves the kernel
 * agrees with an independent implementation, not that either matches the physics.
 */

#include <stdio.h>

#include "qsim.h"
#include "qtest.h"

/* Single-precision Hadamard products land within a couple of ulp; 1e-6 is tight
 * enough that a wrong amplitude cannot hide and loose enough never to flake. */
#define TOL 1e-6

static void test_bell_state(void)
{
    qsim_state *s = qsim_alloc(2u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(s != NULL);

    qsim_h(s, 0u);
    qsim_cx(s, 0u, 1u);

    /* (|00> + |11>)/sqrt(2): qubit 0 is bit 0, so |11> is index 3. */
    QT_EXPECT_NEAR(qsim_probability(s, 0), 0.5, TOL);
    QT_EXPECT_NEAR(qsim_probability(s, 1), 0.0, TOL);
    QT_EXPECT_NEAR(qsim_probability(s, 2), 0.0, TOL);
    QT_EXPECT_NEAR(qsim_probability(s, 3), 0.5, TOL);
    QT_EXPECT_NEAR(qsim_norm(s), 1.0, TOL);

    /* Both qubits are individually unbiased. */
    QT_EXPECT_NEAR(qsim_qubit_probability(s, 0), 0.5, TOL);
    QT_EXPECT_NEAR(qsim_qubit_probability(s, 1), 0.5, TOL);

    qsim_free(s);
}

/*
 * All four Bell states. The two Phi states share one probability profile and the
 * two Psi states share another, so probabilities alone cannot tell them apart:
 * the relative sign has to be asserted on the amplitudes. Recipes, with
 * index = q0 + 2*q1:
 *
 *   Phi+ :        H(0), CX(0,1)  -> ( |00> + |11> )/sqrt(2)   idx 0, 3
 *   Phi- :        H(0), Z(0), CX -> ( |00> - |11> )/sqrt(2)   idx 0, 3
 *   Psi+ : X(1),  H(0), CX(0,1)  -> ( |10> + |01> )/sqrt(2)   idx 1, 2
 *   Psi- : X(1),  H(0), Z(0), CX -> ( -|10> + |01> )/sqrt(2)  idx 1, 2
 */
static void test_all_four_bell_states(void)
{
    static const struct {
        const char *name;
        int flip_q1;  /* X on qubit 1, before the Hadamard */
        int phase_q0; /* Z on qubit 0, after the Hadamard - on |0> it would be a no-op */
        uint64_t ia, ib;
        double sign_a, sign_b;
    } cases[] = {
        {"Phi+", 0, 0, 0, 3, +1.0, +1.0},
        {"Phi-", 0, 1, 0, 3, +1.0, -1.0},
        {"Psi+", 1, 0, 1, 2, +1.0, +1.0},
        {"Psi-", 1, 1, 1, 2, -1.0, +1.0},
    };

    const double amp = 0.7071067811865476;

    for (unsigned i = 0; i < sizeof cases / sizeof cases[0]; ++i) {
        qsim_state *s = qsim_alloc(2u, QSIM_MEM_AUTO);
        QT_ASSERT_TRUE(s != NULL);

        if (cases[i].flip_q1) {
            qsim_x(s, 1u);
        }
        qsim_h(s, 0u);
        if (cases[i].phase_q0) {
            qsim_z(s, 0u);
        }
        qsim_cx(s, 0u, 1u);

        for (uint64_t k = 0; k < 4u; ++k) {
            const double want = (k == cases[i].ia || k == cases[i].ib) ? 0.5 : 0.0;
            QT_EXPECT_NEAR(qsim_probability(s, k), want, TOL);
        }
        QT_EXPECT_NEAR(qsim_norm(s), 1.0, TOL);

        const qs_real *re = qsim_re(s);
        const qs_real *im = qsim_im(s);
        QT_EXPECT_NEAR(re[cases[i].ia], cases[i].sign_a * amp, TOL);
        QT_EXPECT_NEAR(re[cases[i].ib], cases[i].sign_b * amp, TOL);
        /* Every Bell state is real: any imaginary part is a phase bug. */
        QT_EXPECT_NEAR(im[cases[i].ia], 0.0, TOL);
        QT_EXPECT_NEAR(im[cases[i].ib], 0.0, TOL);

        qsim_free(s);
    }
}

static void test_ghz_five(void)
{
    qsim_state *s = qsim_alloc(5u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(s != NULL);

    qsim_h(s, 0u);
    for (unsigned q = 0; q + 1u < 5u; ++q) {
        qsim_cx(s, q, q + 1u);
    }

    /* (|00000> + |11111>)/sqrt(2): indices 0 and 31, nothing else. */
    for (uint64_t i = 0; i < 32u; ++i) {
        const double want = (i == 0u || i == 31u) ? 0.5 : 0.0;
        QT_EXPECT_NEAR(qsim_probability(s, i), want, TOL);
    }
    QT_EXPECT_NEAR(qsim_norm(s), 1.0, TOL);

    for (unsigned q = 0; q < 5u; ++q) {
        QT_EXPECT_NEAR(qsim_qubit_probability(s, q), 0.5, TOL);
    }

    qsim_free(s);
}

/* Every self-inverse gate applied twice must return the exact starting state, at
 * every qubit position. X, Z, CNOT and SWAP are permutations or sign flips, so
 * "exact" here means bit-for-bit, tolerance zero. H is not: it carries 1/sqrt(2)
 * rounding, so it gets a tolerance. */
static void test_involutions(void)
{
    const unsigned n = 5u;
    char label[64];

    for (unsigned q = 0; q < n; ++q) {
        qsim_state *s = qsim_alloc(n, QSIM_MEM_AUTO);
        QT_ASSERT_TRUE(s != NULL);

        /* A generic starting state, so the test is not just about |0...0>. */
        for (unsigned k = 0; k < n; ++k) {
            qsim_h(s, k);
            qsim_t(s, k);
        }

        qs_real snapshot_re[32], snapshot_im[32];
        for (uint64_t i = 0; i < 32u; ++i) {
            snapshot_re[i] = qsim_re(s)[i];
            snapshot_im[i] = qsim_im(s)[i];
        }

        qsim_x(s, q);
        qsim_x(s, q);
        qsim_z(s, q);
        qsim_z(s, q);
        qsim_y(s, q);
        qsim_y(s, q);

        for (uint64_t i = 0; i < 32u; ++i) {
            if (qsim_re(s)[i] != snapshot_re[i] || qsim_im(s)[i] != snapshot_im[i]) {
                snprintf(label, sizeof label, "q=%u amplitude %llu", q,
                         (unsigned long long)i);
                qt_fail(__FILE__, __LINE__, "%s: X/Y/Z involution not exact", label);
                break;
            }
        }

        qsim_h(s, q);
        qsim_h(s, q);
        QT_EXPECT_AMPLITUDES(qsim_re(s), qsim_im(s), snapshot_re, snapshot_im, 32u,
                             TOL);

        qsim_free(s);
    }
}

static void test_cnot_and_swap_involutions(void)
{
    const unsigned n = 4u;

    for (unsigned c = 0; c < n; ++c) {
        for (unsigned t = 0; t < n; ++t) {
            if (c == t) {
                continue;
            }
            qsim_state *s = qsim_alloc(n, QSIM_MEM_AUTO);
            QT_ASSERT_TRUE(s != NULL);

            for (unsigned k = 0; k < n; ++k) {
                qsim_h(s, k);
                qsim_t(s, k);
            }

            qs_real snap_re[16], snap_im[16];
            for (uint64_t i = 0; i < 16u; ++i) {
                snap_re[i] = qsim_re(s)[i];
                snap_im[i] = qsim_im(s)[i];
            }

            qsim_cx(s, c, t);
            qsim_cx(s, c, t);
            qsim_cz(s, c, t);
            qsim_cz(s, c, t);
            qsim_swap(s, c, t);
            qsim_swap(s, c, t);

            /* All three are exact: permutations and sign flips only. */
            QT_EXPECT_AMPLITUDES(qsim_re(s), qsim_im(s), snap_re, snap_im, 16u, 0.0);

            qsim_free(s);
        }
    }
}

/* X moves amplitude between the index pairs that differ in exactly one bit, which
 * is the most direct check that qubit k really is bit k. */
static void test_x_maps_basis_states(void)
{
    const unsigned n = 6u;

    for (unsigned q = 0; q < n; ++q) {
        qsim_state *s = qsim_alloc(n, QSIM_MEM_AUTO);
        QT_ASSERT_TRUE(s != NULL);

        qsim_x(s, q);

        const uint64_t expect = UINT64_C(1) << q;
        QT_EXPECT_NEAR(qsim_probability(s, expect), 1.0, 0.0);
        QT_EXPECT_NEAR(qsim_qubit_probability(s, q), 1.0, 0.0);
        for (unsigned other = 0; other < n; ++other) {
            if (other != q) {
                QT_EXPECT_NEAR(qsim_qubit_probability(s, other), 0.0, 0.0);
            }
        }

        qsim_free(s);
    }
}

/* Hadamard on every qubit gives the uniform superposition, and doing it again
 * returns to |0...0>. Exercises every stride from 1 to 2^(n-1). */
static void test_uniform_superposition(void)
{
    for (unsigned n = 1; n <= 10u; ++n) {
        qsim_state *s = qsim_alloc(n, QSIM_MEM_AUTO);
        QT_ASSERT_TRUE(s != NULL);

        for (unsigned q = 0; q < n; ++q) {
            qsim_h(s, q);
        }

        const double want = 1.0 / (double)((uint64_t)1 << n);
        for (uint64_t i = 0; i < qsim_dim(s); ++i) {
            QT_EXPECT_NEAR(qsim_probability(s, i), want, TOL);
        }
        QT_EXPECT_NEAR(qsim_norm(s), 1.0, TOL);

        for (unsigned q = 0; q < n; ++q) {
            qsim_h(s, q);
        }
        QT_EXPECT_NEAR(qsim_probability(s, 0), 1.0, TOL);

        qsim_free(s);
    }
}

int main(void)
{
    QT_RUN(test_bell_state);
    QT_RUN(test_all_four_bell_states);
    QT_RUN(test_ghz_five);
    QT_RUN(test_involutions);
    QT_RUN(test_cnot_and_swap_involutions);
    QT_RUN(test_x_maps_basis_states);
    QT_RUN(test_uniform_superposition);
    return qt_summary("test_gates_basic");
}
