/*
 * test_real.c - the qs_real switch behaves as documented.
 *
 * Built twice: once against qsim_core (float) and once against qsim_core_f64
 * (double). Both executables run in ctest, which is what keeps the phase 5
 * reference configuration from rotting between now and phase 5.
 */

#include "qtest.h"

static void test_width_matches_configuration(void)
{
#if defined(QSIM_REAL_DOUBLE)
    QT_ASSERT_EQ_U64(sizeof(qs_real), 8u);
    QT_ASSERT_TRUE(strcmp(QS_REAL_NAME, "double") == 0);
#else
    QT_ASSERT_EQ_U64(sizeof(qs_real), 4u);
    QT_ASSERT_TRUE(strcmp(QS_REAL_NAME, "float") == 0);
    /* An amplitude is a pair of qs_real: 8 bytes, as the memory budget assumes. */
    QT_ASSERT_EQ_U64(2u * sizeof(qs_real), 8u);
#endif
}

static void test_epsilon_is_the_right_one(void)
{
    /* One plus epsilon must be distinguishable from one, and half of epsilon
     * must not be, at the active width. */
    const qs_real one = QS_C(1.0);
    QT_ASSERT_TRUE(one + QS_C(QS_EPS) != one);
    QT_ASSERT_TRUE(one + QS_C(QS_EPS) * QS_C(0.5) == one);
}

static void test_constants(void)
{
    /* Tolerances are stated at single precision because that is the weaker of
     * the two configurations; the double build passes them comfortably. */
    QT_ASSERT_NEAR(QS_PI, 3.14159265358979323846, 1e-7);
    QT_ASSERT_NEAR(QS_SQRT1_2, 0.70710678118654752440, 1e-7);
    QT_ASSERT_NEAR(QS_SQRT1_2 * QS_SQRT1_2, 0.5, 1e-7);

    /* QS_C must narrow to the active width, not keep the literal's own. */
    QT_ASSERT_EQ_U64(sizeof(QS_C(1.0)), sizeof(qs_real));
}

static void test_math_macros(void)
{
    QT_ASSERT_NEAR(QS_SQRT(QS_C(2.0)), 1.41421356237309504880, 1e-7);
    QT_ASSERT_NEAR(QS_SIN(QS_PI / QS_C(2.0)), 1.0, 1e-7);
    QT_ASSERT_NEAR(QS_COS(QS_PI), -1.0, 1e-7);
    QT_ASSERT_NEAR(QS_TAN(QS_PI / QS_C(4.0)), 1.0, 1e-7);
    QT_ASSERT_NEAR(QS_EXP(QS_C(0.0)), 1.0, 1e-7);
    QT_ASSERT_NEAR(QS_LOG(QS_EXP(QS_C(1.0))), 1.0, 1e-7);
    QT_ASSERT_NEAR(QS_FABS(QS_C(-2.5)), 2.5, 1e-7);
    QT_ASSERT_NEAR(QS_ATAN2(QS_C(1.0), QS_C(1.0)), 0.78539816339744830961, 1e-7);

    /* Results must have the active width: a macro resolving to the wrong
     * variant would show up here rather than as a silent precision loss. */
    QT_ASSERT_EQ_U64(sizeof(QS_SQRT(QS_C(2.0))), sizeof(qs_real));
    QT_ASSERT_EQ_U64(sizeof(QS_SIN(QS_C(1.0))), sizeof(qs_real));
}

int main(void)
{
    QT_RUN(test_width_matches_configuration);
    QT_RUN(test_epsilon_is_the_right_one);
    QT_RUN(test_constants);
    QT_RUN(test_math_macros);
    return qt_summary("test_real");
}
