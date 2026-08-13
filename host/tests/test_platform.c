/*
 * test_platform.c - the platform layer's contract.
 *
 * Small surface, but it is the seam the ESP32-P4 port replaces in phase 3, so
 * the contract is pinned here while there is still only one implementation to
 * compare against.
 */

#include "qsim_platform.h"
#include "qtest.h"

static void test_alloc_is_aligned_and_usable(void)
{
    /* 2^17 amplitudes, the size a 17-qubit register's real half would need. */
    const size_t bytes = (size_t)1 << 19;

    unsigned char *p = qsim_plat_alloc(bytes, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(p != NULL);
    QT_ASSERT_EQ_U64((uintptr_t)p % QSIM_ALIGN, 0u);

    /* Touch both ends: a short allocation reported as long would show up here
     * under ASan rather than as corruption inside a gate loop. */
    p[0] = 0xa5u;
    p[bytes - 1u] = 0x5au;
    QT_EXPECT_EQ_U64(p[0], 0xa5u);
    QT_EXPECT_EQ_U64(p[bytes - 1u], 0x5au);

    qsim_plat_free(p);
}

static void test_alloc_honours_every_hint(void)
{
    const qsim_mem_hint hints[] = {QSIM_MEM_AUTO, QSIM_MEM_FAST, QSIM_MEM_LARGE};

    for (unsigned i = 0; i < sizeof(hints) / sizeof(hints[0]); ++i) {
        void *p = qsim_plat_alloc(4096u, hints[i]);
        /* A hint is advisory: it may change where memory comes from, never
         * whether the request succeeds when memory is available. */
        QT_EXPECT_TRUE(p != NULL);
        QT_EXPECT_EQ_U64((uintptr_t)p % QSIM_ALIGN, 0u);
        qsim_plat_free(p);
    }
}

static void test_alloc_edge_cases(void)
{
    QT_EXPECT_TRUE(qsim_plat_alloc(0u, QSIM_MEM_AUTO) == NULL);

    /* Freeing NULL must be safe: the state teardown path relies on it. */
    qsim_plat_free(NULL);

    /* A size that would overflow the alignment round-up must fail cleanly
     * instead of wrapping to a small allocation. */
    QT_EXPECT_TRUE(qsim_plat_alloc(SIZE_MAX, QSIM_MEM_AUTO) == NULL);

    /* Unaligned sizes still come back aligned. */
    void *p = qsim_plat_alloc(1u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(p != NULL);
    QT_EXPECT_EQ_U64((uintptr_t)p % QSIM_ALIGN, 0u);
    qsim_plat_free(p);
}

static void test_clock_advances_monotonically(void)
{
    uint64_t t0 = qsim_plat_now_us();
    QT_ASSERT_TRUE(t0 != 0u);

    uint64_t t1 = t0;
    for (unsigned spins = 0; spins < 100000000u && t1 == t0; ++spins) {
        t1 = qsim_plat_now_us();
    }

    QT_ASSERT_TRUE(t1 > t0);
    /* Busy-spinning to the next microsecond must not report a large jump. */
    QT_EXPECT_TRUE(t1 - t0 < 1000000u);
}

static void test_topology_reporting(void)
{
    QT_EXPECT_TRUE(qsim_plat_n_cores() >= 1u);
    QT_EXPECT_TRUE(qsim_plat_name() != NULL);
    QT_EXPECT_TRUE(qsim_plat_name()[0] != '\0');

    /* The host cannot answer this; 0 is the documented "do not know". Phase 3
     * makes it meaningful on the target. */
    QT_EXPECT_EQ_U64(qsim_plat_largest_free_block(QSIM_MEM_LARGE), 0u);
}

int main(void)
{
    QT_RUN(test_alloc_is_aligned_and_usable);
    QT_RUN(test_alloc_honours_every_hint);
    QT_RUN(test_alloc_edge_cases);
    QT_RUN(test_clock_advances_monotonically);
    QT_RUN(test_topology_reporting);
    return qt_summary("test_platform");
}
