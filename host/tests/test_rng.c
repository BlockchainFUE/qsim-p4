/*
 * test_rng.c - PCG32.
 *
 * These are self-consistency and distribution tests, not comparisons against
 * hardcoded reference vectors: the reference output of PCG32 is not something to
 * reproduce from memory, and a wrong constant asserted as correct would be worse
 * than no test. Phase 5 will pin the sequence against an independent
 * implementation if determinism across machines ever becomes load-bearing.
 */

#include "qsim_rng.h"
#include "qtest.h"

#define DRAWS 200000u

static void test_same_seed_same_sequence(void)
{
    qsim_rng a, b;
    qsim_rng_seed(&a, 12345u, QSIM_RNG_DEFAULT_STREAM);
    qsim_rng_seed(&b, 12345u, QSIM_RNG_DEFAULT_STREAM);

    for (unsigned i = 0; i < 1000u; ++i) {
        QT_ASSERT_EQ_U64(qsim_rng_next_u32(&a), qsim_rng_next_u32(&b));
    }
}

static void test_different_seed_diverges(void)
{
    qsim_rng a, b;
    qsim_rng_seed(&a, 1u, QSIM_RNG_DEFAULT_STREAM);
    qsim_rng_seed(&b, 2u, QSIM_RNG_DEFAULT_STREAM);

    unsigned equal = 0;
    for (unsigned i = 0; i < 64u; ++i) {
        if (qsim_rng_next_u32(&a) == qsim_rng_next_u32(&b)) {
            equal++;
        }
    }
    /* 64 collisions of 32-bit values would mean the seed is being ignored. */
    QT_ASSERT_TRUE(equal <= 1u);
}

static void test_different_stream_diverges(void)
{
    qsim_rng a, b;
    qsim_rng_seed(&a, 7u, 1u);
    qsim_rng_seed(&b, 7u, 2u);

    unsigned equal = 0;
    for (unsigned i = 0; i < 64u; ++i) {
        if (qsim_rng_next_u32(&a) == qsim_rng_next_u32(&b)) {
            equal++;
        }
    }
    QT_ASSERT_TRUE(equal <= 1u);
}

static void test_unit_range(void)
{
    qsim_rng r;
    qsim_rng_seed(&r, 999u, QSIM_RNG_DEFAULT_STREAM);

    for (unsigned i = 0; i < DRAWS; ++i) {
        qs_real u = qsim_rng_next_unit(&r);
        /* Half-open [0, 1): exactly 1.0 would let a measurement fall through
         * every cumulative-probability bucket. */
        if (!(u >= QS_C(0.0) && u < QS_C(1.0))) {
            QT_ASSERT_NEAR(u, 0.5, 0.5); /* fails, printing the offending value */
            return;
        }
    }
}

static void test_unit_mean(void)
{
    qsim_rng r;
    qsim_rng_seed(&r, 4242u, QSIM_RNG_DEFAULT_STREAM);

    /* Accumulated in double regardless of qs_real: this is test scaffolding, and
     * a single-precision sum of 200k terms would be measuring its own rounding
     * rather than the generator's mean. */
    double sum = 0.0;   /* qsim-lint: allow-double */
    double sumsq = 0.0; /* qsim-lint: allow-double */
    for (unsigned i = 0; i < DRAWS; ++i) {
        double u = (double)qsim_rng_next_unit(&r); /* qsim-lint: allow-double */
        sum += u;
        sumsq += u * u;
    }

    double mean = sum / (double)DRAWS;         /* qsim-lint: allow-double */
    double var = sumsq / (double)DRAWS - mean * mean; /* qsim-lint: allow-double */

    /* Uniform [0,1): mean 1/2, variance 1/12. Tolerances are ~10 sigma wide, so
     * this catches a broken generator without ever flaking. */
    QT_EXPECT_NEAR(mean, 0.5, 0.01);
    QT_EXPECT_NEAR(var, 1.0 / 12.0, 0.01);
}

static void test_unit_buckets(void)
{
    qsim_rng r;
    qsim_rng_seed(&r, 31337u, QSIM_RNG_DEFAULT_STREAM);

    enum { BUCKETS = 16 };
    uint32_t hist[BUCKETS] = {0};

    for (unsigned i = 0; i < DRAWS; ++i) {
        qs_real u = qsim_rng_next_unit(&r);
        unsigned b = (unsigned)(u * QS_C(BUCKETS));
        if (b >= (unsigned)BUCKETS) {
            b = (unsigned)BUCKETS - 1u; /* unreachable if the range holds */
        }
        hist[b]++;
    }

    const double expected = (double)DRAWS / (double)BUCKETS; /* qsim-lint: allow-double */
    for (unsigned b = 0; b < (unsigned)BUCKETS; ++b) {
        /* Within 5% of uniform. Binomial sigma here is ~108 counts on 12500, so
         * 5% is roughly 6 sigma. */
        QT_EXPECT_NEAR((double)hist[b], expected, expected * 0.05);
    }
}

static void test_high_bits_move(void)
{
    /* A generator whose output permutation is broken often still looks uniform
     * in the low bits while the top byte barely changes. */
    qsim_rng r;
    qsim_rng_seed(&r, 5u, QSIM_RNG_DEFAULT_STREAM);

    uint32_t seen_or = 0u;
    uint32_t seen_and = 0xffffffffu;
    for (unsigned i = 0; i < 256u; ++i) {
        uint32_t v = qsim_rng_next_u32(&r);
        seen_or |= v;
        seen_and &= v;
    }
    /* Every bit position must have taken both values across 256 draws. */
    QT_ASSERT_EQ_U64(seen_or, 0xffffffffu);
    QT_ASSERT_EQ_U64(seen_and, 0u);
}

int main(void)
{
    QT_RUN(test_same_seed_same_sequence);
    QT_RUN(test_different_seed_diverges);
    QT_RUN(test_different_stream_diverges);
    QT_RUN(test_unit_range);
    QT_RUN(test_unit_mean);
    QT_RUN(test_unit_buckets);
    QT_RUN(test_high_bits_move);
    return qt_summary("test_rng");
}
