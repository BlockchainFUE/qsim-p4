/*
 * test_state.c - register lifecycle.
 */

#include "qsim.h"
#include "qsim_platform.h"
#include "qtest.h"

static void test_alloc_reports_its_shape(void)
{
    for (unsigned n = 0; n <= 12u; ++n) {
        qsim_state *s = qsim_alloc(n, QSIM_MEM_AUTO);
        QT_ASSERT_TRUE(s != NULL);
        QT_EXPECT_EQ_U64(qsim_n_qubits(s), n);
        QT_EXPECT_EQ_U64(qsim_dim(s), (uint64_t)1 << n);
        qsim_free(s);
    }
}

static void test_both_halves_are_aligned(void)
{
    /* Includes n < 2, where the unpadded half of a real array would be 4 or 8
     * bytes and the imaginary half would land misaligned. */
    for (unsigned n = 0; n <= 6u; ++n) {
        qsim_state *s = qsim_alloc(n, QSIM_MEM_AUTO);
        QT_ASSERT_TRUE(s != NULL);
        QT_EXPECT_EQ_U64((uintptr_t)qsim_re(s) % QSIM_ALIGN, 0u);
        QT_EXPECT_EQ_U64((uintptr_t)qsim_im(s) % QSIM_ALIGN, 0u);
        /* The halves must not overlap. */
        QT_EXPECT_TRUE(qsim_im(s) >= qsim_re(s) + qsim_dim(s));
        qsim_free(s);
    }
}

static void test_fresh_register_is_zero_state(void)
{
    qsim_state *s = qsim_alloc(5u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(s != NULL);

    QT_EXPECT_NEAR(qsim_norm(s), 1.0, 0.0); /* exact: 1.0 and zeros */
    QT_EXPECT_NEAR(qsim_probability(s, 0), 1.0, 0.0);
    for (uint64_t i = 1; i < qsim_dim(s); ++i) {
        QT_EXPECT_NEAR(qsim_probability(s, i), 0.0, 0.0);
    }
    for (unsigned q = 0; q < 5u; ++q) {
        QT_EXPECT_NEAR(qsim_qubit_probability(s, q), 0.0, 0.0);
    }

    qsim_free(s);
}

static void test_reset_restores_zero_state(void)
{
    qsim_state *s = qsim_alloc(4u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(s != NULL);

    for (unsigned q = 0; q < 4u; ++q) {
        qsim_h(s, q);
    }
    QT_EXPECT_NEAR(qsim_probability(s, 0), 1.0 / 16.0, 1e-6);

    qsim_reset(s);
    QT_EXPECT_NEAR(qsim_probability(s, 0), 1.0, 0.0);
    QT_EXPECT_NEAR(qsim_norm(s), 1.0, 0.0);
    for (uint64_t i = 1; i < qsim_dim(s); ++i) {
        QT_EXPECT_NEAR(qsim_probability(s, i), 0.0, 0.0);
    }

    qsim_free(s);
}

static void test_alloc_refuses_out_of_range(void)
{
    QT_EXPECT_TRUE(qsim_alloc(QSIM_MAX_QUBITS + 1u, QSIM_MEM_AUTO) == NULL);
    QT_EXPECT_TRUE(qsim_alloc(64u, QSIM_MEM_AUTO) == NULL);
    QT_EXPECT_TRUE(qsim_alloc(1000u, QSIM_MEM_AUTO) == NULL);

    /* The size_t overflow guard inside qsim_alloc is only reachable on a 32-bit
     * target, where 2^28 amplitudes already need 2 GB for the pair. Not testable
     * here; noted so the gap is on the record. */
}

static void test_free_accepts_null(void)
{
    qsim_free(NULL);
    QT_EXPECT_TRUE(1);
}

static void test_hints_all_work(void)
{
    const qsim_mem_hint hints[] = {QSIM_MEM_AUTO, QSIM_MEM_FAST, QSIM_MEM_LARGE};

    for (unsigned i = 0; i < sizeof hints / sizeof hints[0]; ++i) {
        qsim_state *s = qsim_alloc(8u, hints[i]);
        QT_EXPECT_TRUE(s != NULL);
        if (s != NULL) {
            QT_EXPECT_NEAR(qsim_norm(s), 1.0, 0.0);
            qsim_free(s);
        }
    }
}

int main(void)
{
    QT_RUN(test_alloc_reports_its_shape);
    QT_RUN(test_both_halves_are_aligned);
    QT_RUN(test_fresh_register_is_zero_state);
    QT_RUN(test_reset_restores_zero_state);
    QT_RUN(test_alloc_refuses_out_of_range);
    QT_RUN(test_free_accepts_null);
    QT_RUN(test_hints_all_work);
    return qt_summary("test_state");
}
