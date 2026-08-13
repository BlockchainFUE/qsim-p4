/*
 * test_rotations.c - rotations and phases against closed-form values.
 *
 * The dense cross-check proves the kernel agrees with an independent
 * implementation of the same matrices. This file checks the matrices themselves
 * against the analytic result, including the global phases that probabilities
 * cannot see - which is exactly what phase 5 will compare against Qiskit.
 */

#include <math.h>

#include "qsim.h"
#include "qtest.h"

#define TOL 1e-6

/* Spelled out rather than taken from math.h: M_PI is a POSIX extension and this
 * build is strict -std=c11 with no GNU extensions. */
static const double PI = 3.14159265358979323846;

/* Amplitude of basis index `i`, as a pair of doubles for the assertions. */
static double amp_re(const qsim_state *s, uint64_t i)
{
    return (double)qsim_re(s)[i];
}

static double amp_im(const qsim_state *s, uint64_t i)
{
    return (double)qsim_im(s)[i];
}

static void test_rz_on_basis_states(void)
{
    const double theta = 0.7;

    /* Rz(theta)|0> = exp(-i*theta/2)|0> */
    qsim_state *s = qsim_alloc(1u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(s != NULL);
    qsim_rz(s, 0u, QS_C(theta));
    QT_EXPECT_NEAR(amp_re(s, 0), cos(theta / 2.0), TOL);
    QT_EXPECT_NEAR(amp_im(s, 0), -sin(theta / 2.0), TOL);
    QT_EXPECT_NEAR(amp_re(s, 1), 0.0, TOL);
    QT_EXPECT_NEAR(amp_im(s, 1), 0.0, TOL);
    qsim_free(s);

    /* Rz(theta)|1> = exp(+i*theta/2)|1> */
    s = qsim_alloc(1u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(s != NULL);
    qsim_x(s, 0u);
    qsim_rz(s, 0u, QS_C(theta));
    QT_EXPECT_NEAR(amp_re(s, 1), cos(theta / 2.0), TOL);
    QT_EXPECT_NEAR(amp_im(s, 1), sin(theta / 2.0), TOL);
    qsim_free(s);
}

static void test_p_on_basis_states(void)
{
    const double lambda = -1.3;

    qsim_state *s = qsim_alloc(1u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(s != NULL);
    qsim_p(s, 0u, QS_C(lambda));
    /* P leaves |0> completely alone, phase included. */
    QT_EXPECT_NEAR(amp_re(s, 0), 1.0, 0.0);
    QT_EXPECT_NEAR(amp_im(s, 0), 0.0, 0.0);
    qsim_free(s);

    s = qsim_alloc(1u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(s != NULL);
    qsim_x(s, 0u);
    qsim_p(s, 0u, QS_C(lambda));
    QT_EXPECT_NEAR(amp_re(s, 1), cos(lambda), TOL);
    QT_EXPECT_NEAR(amp_im(s, 1), sin(lambda), TOL);
    qsim_free(s);
}

/*
 * The convention that matters for phase 5, asserted rather than assumed:
 *
 *     P(theta) == exp(i*theta/2) * Rz(theta)
 *
 * qelib1.inc defines rz in terms of u1, i.e. as P, while Qiskit's RZGate and this
 * library use the symmetric form. The difference is a global phase, invisible in
 * every probability and plainly visible in an amplitude-by-amplitude comparison.
 * If this test ever fails, one of the two functions has drifted.
 */
static void test_p_and_rz_differ_by_global_phase(void)
{
    const double theta = 1.9;

    qsim_state *with_rz = qsim_alloc(2u, QSIM_MEM_AUTO);
    qsim_state *with_p = qsim_alloc(2u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(with_rz != NULL && with_p != NULL);

    /* A state with amplitude on both branches of qubit 0, so both diagonal
     * entries take effect. */
    qsim_h(with_rz, 0u);
    qsim_t(with_rz, 0u);
    qsim_h(with_p, 0u);
    qsim_t(with_p, 0u);

    qsim_rz(with_rz, 0u, QS_C(theta));
    qsim_p(with_p, 0u, QS_C(theta));

    /* exp(i*theta/2) applied to the Rz result must reproduce the P result. */
    const double c = cos(theta / 2.0);
    const double sn = sin(theta / 2.0);

    for (uint64_t i = 0; i < 4u; ++i) {
        const double r = amp_re(with_rz, i);
        const double m = amp_im(with_rz, i);
        QT_EXPECT_NEAR(amp_re(with_p, i), r * c - m * sn, TOL);
        QT_EXPECT_NEAR(amp_im(with_p, i), r * sn + m * c, TOL);
    }

    /* And they are genuinely different states amplitude-wise, so the test above
     * is not vacuously true. */
    QT_EXPECT_TRUE(fabs(amp_re(with_p, 0) - amp_re(with_rz, 0)) > 1e-3);

    qsim_free(with_rz);
    qsim_free(with_p);
}

static void test_rx_and_ry_on_zero(void)
{
    const double theta = 0.85;

    /* Rx(theta)|0> = cos(theta/2)|0> - i sin(theta/2)|1> */
    qsim_state *s = qsim_alloc(1u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(s != NULL);
    qsim_rx(s, 0u, QS_C(theta));
    QT_EXPECT_NEAR(amp_re(s, 0), cos(theta / 2.0), TOL);
    QT_EXPECT_NEAR(amp_im(s, 0), 0.0, TOL);
    QT_EXPECT_NEAR(amp_re(s, 1), 0.0, TOL);
    QT_EXPECT_NEAR(amp_im(s, 1), -sin(theta / 2.0), TOL);
    qsim_free(s);

    /* Ry(theta)|0> = cos(theta/2)|0> + sin(theta/2)|1>, entirely real */
    s = qsim_alloc(1u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(s != NULL);
    qsim_ry(s, 0u, QS_C(theta));
    QT_EXPECT_NEAR(amp_re(s, 0), cos(theta / 2.0), TOL);
    QT_EXPECT_NEAR(amp_re(s, 1), sin(theta / 2.0), TOL);
    QT_EXPECT_NEAR(amp_im(s, 0), 0.0, TOL);
    QT_EXPECT_NEAR(amp_im(s, 1), 0.0, TOL);
    qsim_free(s);
}

static void test_rx_pi_is_minus_i_x(void)
{
    qsim_state *s = qsim_alloc(1u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(s != NULL);

    qsim_rx(s, 0u, QS_PI);

    /* Rx(pi) = -i*X, so |0> -> -i|1>. */
    QT_EXPECT_NEAR(amp_re(s, 0), 0.0, TOL);
    QT_EXPECT_NEAR(amp_im(s, 0), 0.0, TOL);
    QT_EXPECT_NEAR(amp_re(s, 1), 0.0, TOL);
    QT_EXPECT_NEAR(amp_im(s, 1), -1.0, TOL);

    qsim_free(s);
}

static void test_rz_pi_is_minus_i_z(void)
{
    qsim_state *with_rz = qsim_alloc(1u, QSIM_MEM_AUTO);
    qsim_state *with_z = qsim_alloc(1u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(with_rz != NULL && with_z != NULL);

    qsim_h(with_rz, 0u);
    qsim_h(with_z, 0u);
    qsim_rz(with_rz, 0u, QS_PI);
    qsim_z(with_z, 0u);

    /* Rz(pi) = -i*Z: multiply the Z result by -i and the two must agree. */
    for (uint64_t i = 0; i < 2u; ++i) {
        const double r = amp_re(with_z, i);
        const double m = amp_im(with_z, i);
        QT_EXPECT_NEAR(amp_re(with_rz, i), m, TOL);
        QT_EXPECT_NEAR(amp_im(with_rz, i), -r, TOL);
    }

    qsim_free(with_rz);
    qsim_free(with_z);
}

/* T^2 = S, S^2 = Z, T^4 = Z. Composition identities catch a wrong constant in any
 * one of the three. */
static void test_discrete_phase_gate_powers(void)
{
    struct {
        const char *what;
        unsigned t_count;
        unsigned s_count;
        double want_re, want_im;
    } cases[] = {
        {"T^2 == S", 2u, 0u, 0.0, 1.0},
        {"S^2 == Z", 0u, 2u, -1.0, 0.0},
        {"T^4 == Z", 4u, 0u, -1.0, 0.0},
        {"T^8 == I", 8u, 0u, 1.0, 0.0},
    };

    for (unsigned i = 0; i < sizeof cases / sizeof cases[0]; ++i) {
        qsim_state *s = qsim_alloc(1u, QSIM_MEM_AUTO);
        QT_ASSERT_TRUE(s != NULL);
        qsim_x(s, 0u); /* the phase lives on |1> */

        for (unsigned k = 0; k < cases[i].t_count; ++k) {
            qsim_t(s, 0u);
        }
        for (unsigned k = 0; k < cases[i].s_count; ++k) {
            qsim_s(s, 0u);
        }

        QT_EXPECT_NEAR(amp_re(s, 1), cases[i].want_re, TOL);
        QT_EXPECT_NEAR(amp_im(s, 1), cases[i].want_im, TOL);
        qsim_free(s);
    }
}

static void test_dagger_gates_invert(void)
{
    qsim_state *s = qsim_alloc(1u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(s != NULL);

    qsim_h(s, 0u);
    const double r0 = amp_re(s, 0), i0 = amp_im(s, 0);
    const double r1 = amp_re(s, 1), i1 = amp_im(s, 1);

    qsim_t(s, 0u);
    qsim_tdg(s, 0u);
    qsim_s(s, 0u);
    qsim_sdg(s, 0u);

    QT_EXPECT_NEAR(amp_re(s, 0), r0, TOL);
    QT_EXPECT_NEAR(amp_im(s, 0), i0, TOL);
    QT_EXPECT_NEAR(amp_re(s, 1), r1, TOL);
    QT_EXPECT_NEAR(amp_im(s, 1), i1, TOL);

    qsim_free(s);
}

static void test_rotations_compose_additively(void)
{
    const double a = 0.4, b = -1.1;

    for (unsigned axis = 0; axis < 3u; ++axis) {
        qsim_state *split = qsim_alloc(1u, QSIM_MEM_AUTO);
        qsim_state *once = qsim_alloc(1u, QSIM_MEM_AUTO);
        QT_ASSERT_TRUE(split != NULL && once != NULL);

        /* Start off-axis so the identity is not trivially satisfied. */
        qsim_h(split, 0u);
        qsim_t(split, 0u);
        qsim_h(once, 0u);
        qsim_t(once, 0u);

        if (axis == 0u) {
            qsim_rx(split, 0u, QS_C(a));
            qsim_rx(split, 0u, QS_C(b));
            qsim_rx(once, 0u, QS_C(a + b));
        } else if (axis == 1u) {
            qsim_ry(split, 0u, QS_C(a));
            qsim_ry(split, 0u, QS_C(b));
            qsim_ry(once, 0u, QS_C(a + b));
        } else {
            qsim_rz(split, 0u, QS_C(a));
            qsim_rz(split, 0u, QS_C(b));
            qsim_rz(once, 0u, QS_C(a + b));
        }

        QT_EXPECT_AMPLITUDES(qsim_re(split), qsim_im(split), qsim_re(once),
                             qsim_im(once), 2u, TOL);

        qsim_free(split);
        qsim_free(once);
    }
}

/* U(theta,phi,lambda) column by column, straight from the OpenQASM definition. */
static void test_u_matrix_columns(void)
{
    const double th = 0.9, ph = 1.4, la = -0.6;

    qsim_state *from0 = qsim_alloc(1u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(from0 != NULL);
    qsim_u(from0, 0u, QS_C(th), QS_C(ph), QS_C(la));
    QT_EXPECT_NEAR(amp_re(from0, 0), cos(th / 2.0), TOL);
    QT_EXPECT_NEAR(amp_im(from0, 0), 0.0, TOL);
    QT_EXPECT_NEAR(amp_re(from0, 1), sin(th / 2.0) * cos(ph), TOL);
    QT_EXPECT_NEAR(amp_im(from0, 1), sin(th / 2.0) * sin(ph), TOL);
    qsim_free(from0);

    qsim_state *from1 = qsim_alloc(1u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(from1 != NULL);
    qsim_x(from1, 0u);
    qsim_u(from1, 0u, QS_C(th), QS_C(ph), QS_C(la));
    QT_EXPECT_NEAR(amp_re(from1, 0), -sin(th / 2.0) * cos(la), TOL);
    QT_EXPECT_NEAR(amp_im(from1, 0), -sin(th / 2.0) * sin(la), TOL);
    QT_EXPECT_NEAR(amp_re(from1, 1), cos(th / 2.0) * cos(ph + la), TOL);
    QT_EXPECT_NEAR(amp_im(from1, 1), cos(th / 2.0) * sin(ph + la), TOL);
    qsim_free(from1);
}

/* U reproduces the named gates it generalises. */
static void test_u_reproduces_named_gates(void)
{
    struct {
        const char *what;
        double th, ph, la;
        void (*named)(qsim_state *, unsigned);
    } cases[] = {
        {"U(pi,0,pi) == X", PI, 0.0, PI, qsim_x},
        {"U(pi/2,0,pi) == H", PI / 2.0, 0.0, PI, qsim_h},
        {"U(0,0,pi) == Z", 0.0, 0.0, PI, qsim_z},
        {"U(pi,pi/2,pi/2) == Y", PI, PI / 2.0, PI / 2.0, qsim_y},
    };

    for (unsigned i = 0; i < sizeof cases / sizeof cases[0]; ++i) {
        qsim_state *via_u = qsim_alloc(1u, QSIM_MEM_AUTO);
        qsim_state *via_named = qsim_alloc(1u, QSIM_MEM_AUTO);
        QT_ASSERT_TRUE(via_u != NULL && via_named != NULL);

        /* Off-axis start, so both columns of the matrix are exercised. */
        qsim_ry(via_u, 0u, QS_C(0.77));
        qsim_ry(via_named, 0u, QS_C(0.77));

        qsim_u(via_u, 0u, QS_C(cases[i].th), QS_C(cases[i].ph), QS_C(cases[i].la));
        cases[i].named(via_named, 0u);

        QT_EXPECT_AMPLITUDES(qsim_re(via_u), qsim_im(via_u), qsim_re(via_named),
                             qsim_im(via_named), 2u, TOL);

        qsim_free(via_u);
        qsim_free(via_named);
    }
}

/* The controlled rotations must be the identity when the control is 0 and the
 * plain rotation when it is 1. */
static void test_controlled_rotations_respect_the_control(void)
{
    const double theta = 1.05;

    for (unsigned control_value = 0; control_value < 2u; ++control_value) {
        qsim_state *crz = qsim_alloc(2u, QSIM_MEM_AUTO);
        qsim_state *plain = qsim_alloc(2u, QSIM_MEM_AUTO);
        QT_ASSERT_TRUE(crz != NULL && plain != NULL);

        if (control_value != 0u) {
            qsim_x(crz, 0u);
            qsim_x(plain, 0u);
        }
        qsim_h(crz, 1u);
        qsim_h(plain, 1u);

        qsim_crz(crz, 0u, 1u, QS_C(theta));
        if (control_value != 0u) {
            qsim_rz(plain, 1u, QS_C(theta));
        }

        QT_EXPECT_AMPLITUDES(qsim_re(crz), qsim_im(crz), qsim_re(plain),
                             qsim_im(plain), 4u, TOL);

        qsim_free(crz);
        qsim_free(plain);
    }
}

int main(void)
{
    QT_RUN(test_rz_on_basis_states);
    QT_RUN(test_p_on_basis_states);
    QT_RUN(test_p_and_rz_differ_by_global_phase);
    QT_RUN(test_rx_and_ry_on_zero);
    QT_RUN(test_rx_pi_is_minus_i_x);
    QT_RUN(test_rz_pi_is_minus_i_z);
    QT_RUN(test_discrete_phase_gate_powers);
    QT_RUN(test_dagger_gates_invert);
    QT_RUN(test_rotations_compose_additively);
    QT_RUN(test_u_matrix_columns);
    QT_RUN(test_u_reproduces_named_gates);
    QT_RUN(test_controlled_rotations_respect_the_control);
    return qt_summary("test_rotations");
}
