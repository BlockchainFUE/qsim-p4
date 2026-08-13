/*
 * test_sanity.c - the harness tests itself.
 *
 * Cheap insurance: if qtest.h ever stops reporting failures, every other suite
 * would go green for the wrong reason. Here the failure paths are exercised
 * through qt_near directly, where a wrong answer is an assertion about a return
 * value rather than an actual test failure.
 */

#include "qtest.h"

static void test_integer_assertions(void)
{
    QT_ASSERT_TRUE(1 + 1 == 2);
    QT_ASSERT_FALSE(0);
    QT_ASSERT_EQ_U64(1u << 20, 1048576u);
    QT_EXPECT_EQ_U64((uint64_t)1 << 40, 1099511627776u);
}

static void test_near_accepts_within_tolerance(void)
{
    QT_ASSERT_TRUE(qt_near(1.0, 1.0, 0.0));
    QT_ASSERT_TRUE(qt_near(1.0, 1.0000001, 1e-6));
    QT_ASSERT_TRUE(qt_near(-1.0, -1.0000001, 1e-6));
    /* Boundary is inclusive. */
    QT_ASSERT_TRUE(qt_near(1.0, 1.5, 0.5));
}

static void test_near_rejects_outside_tolerance(void)
{
    QT_ASSERT_FALSE(qt_near(1.0, 1.1, 1e-6));
    QT_ASSERT_FALSE(qt_near(0.0, -0.001, 1e-6));
    QT_ASSERT_FALSE(qt_near(1.0, 1.500001, 0.5));
}

static void test_amplitude_comparison(void)
{
    const qs_real re[4] = {QS_C(1.0), QS_C(0.0), QS_C(0.0), QS_C(0.0)};
    const qs_real im[4] = {QS_C(0.0), QS_C(0.0), QS_C(0.0), QS_C(0.0)};
    const qs_real want_re[4] = {QS_C(1.0), QS_C(0.0), QS_C(0.0), QS_C(0.0)};
    const qs_real want_im[4] = {QS_C(0.0), QS_C(0.0), QS_C(0.0), QS_C(0.0)};

    QT_EXPECT_AMPLITUDES(re, im, want_re, want_im, 4, 1e-7);
}

int main(void)
{
    QT_RUN(test_integer_assertions);
    QT_RUN(test_near_accepts_within_tolerance);
    QT_RUN(test_near_rejects_outside_tolerance);
    QT_RUN(test_amplitude_comparison);
    return qt_summary("test_sanity");
}
