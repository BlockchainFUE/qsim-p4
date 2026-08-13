/*
 * test_measure.c - measurement, collapse and sampling.
 *
 * Statistical assertions here are all sized at 5 sigma or wider against the
 * binomial standard deviation, and the RNG is seeded explicitly, so nothing in
 * this file can flake: it either passes every run or it is a real defect.
 */

#include <stdio.h>

#include "qsim.h"
#include "qtest.h"

#define TOL 1e-6

static void test_measuring_a_basis_state_is_deterministic(void)
{
    const unsigned n = 4u;

    for (unsigned q = 0; q < n; ++q) {
        qsim_state *s = qsim_alloc(n, QSIM_MEM_AUTO);
        QT_ASSERT_TRUE(s != NULL);

        QT_EXPECT_EQ_U64((uint64_t)qsim_measure(s, q), 0u);

        qsim_reset(s);
        qsim_x(s, q);
        QT_EXPECT_EQ_U64((uint64_t)qsim_measure(s, q), 1u);
        /* The register must still be normalised and still be that basis state. */
        QT_EXPECT_NEAR(qsim_norm(s), 1.0, TOL);
        QT_EXPECT_NEAR(qsim_probability(s, UINT64_C(1) << q), 1.0, TOL);

        qsim_free(s);
    }
}

static void test_collapse_is_idempotent(void)
{
    qsim_state *s = qsim_alloc(6u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(s != NULL);
    qsim_seed(s, 20260814u);

    for (unsigned q = 0; q < 6u; ++q) {
        qsim_h(s, q);
    }
    qsim_cx(s, 0u, 3u);
    qsim_t(s, 2u);

    for (unsigned q = 0; q < 6u; ++q) {
        const int first = qsim_measure(s, q);

        /* Measuring again must give the same answer, every time, and must not
         * disturb the norm. */
        for (unsigned again = 0; again < 5u; ++again) {
            QT_EXPECT_EQ_U64((uint64_t)qsim_measure(s, q), (uint64_t)first);
        }
        QT_EXPECT_NEAR(qsim_norm(s), 1.0, 1e-5);

        /* And the marginal is now exactly 0 or 1. */
        const double want = first != 0 ? 1.0 : 0.0;
        QT_EXPECT_NEAR(qsim_qubit_probability(s, q), want, 1e-5);
    }

    /* After measuring every qubit the state is a single basis state. */
    unsigned support = 0;
    for (uint64_t i = 0; i < qsim_dim(s); ++i) {
        if ((double)qsim_probability(s, i) > 1e-6) {
            support++;
        }
    }
    QT_EXPECT_EQ_U64(support, 1u);

    qsim_free(s);
}

static void test_bell_measurements_are_correlated(void)
{
    /* Measuring one half of a Bell pair must force the other half to agree. */
    for (unsigned trial = 0; trial < 200u; ++trial) {
        qsim_state *s = qsim_alloc(2u, QSIM_MEM_AUTO);
        QT_ASSERT_TRUE(s != NULL);
        qsim_seed(s, 1000u + trial);

        qsim_h(s, 0u);
        qsim_cx(s, 0u, 1u);

        const int a = qsim_measure(s, 0u);
        const int b = qsim_measure(s, 1u);
        qsim_free(s);

        if (a != b) {
            qt_fail(__FILE__, __LINE__, "trial %u: Bell pair gave %d and %d", trial,
                    a, b);
            return;
        }
    }
}

static void test_same_seed_gives_same_outcomes(void)
{
    int first[32];

    for (unsigned run = 0; run < 2u; ++run) {
        qsim_state *s = qsim_alloc(5u, QSIM_MEM_AUTO);
        QT_ASSERT_TRUE(s != NULL);
        qsim_seed(s, 424242u);

        for (unsigned shot = 0; shot < 32u; ++shot) {
            qsim_reset(s);
            for (unsigned q = 0; q < 5u; ++q) {
                qsim_h(s, q);
            }
            const int outcome = qsim_measure(s, shot % 5u);
            if (run == 0u) {
                first[shot] = outcome;
            } else {
                QT_EXPECT_EQ_U64((uint64_t)outcome, (uint64_t)first[shot]);
            }
        }
        qsim_free(s);
    }
}

/* qsim_reset must not replay the RNG, or every shot of a batch would be
 * identical - which would look like a working simulator with zero variance. */
static void test_reset_does_not_replay_the_rng(void)
{
    qsim_state *s = qsim_alloc(1u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(s != NULL);
    qsim_seed(s, 7u);

    unsigned ones = 0;
    for (unsigned shot = 0; shot < 400u; ++shot) {
        qsim_reset(s);
        qsim_h(s, 0u);
        ones += (unsigned)qsim_measure(s, 0u);
    }

    /* sigma = sqrt(400 * 0.25) = 10, so 5 sigma is 50. */
    QT_EXPECT_TRUE(ones > 150u && ones < 250u);

    qsim_free(s);
}

static void test_measurement_statistics_match_the_marginal(void)
{
    /* Ry(theta) puts P(1) = sin^2(theta/2); pick theta so the target is 0.25. */
    const unsigned shots = 20000u;
    const double want = 0.25;

    qsim_state *s = qsim_alloc(1u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(s != NULL);
    qsim_seed(s, 987654321u);

    /* theta = 2*asin(sqrt(0.25)) = pi/3 */
    const qs_real theta = QS_C(1.0471975511965976);

    unsigned ones = 0;
    for (unsigned shot = 0; shot < shots; ++shot) {
        qsim_reset(s);
        qsim_ry(s, 0u, theta);
        if (shot == 0u) {
            QT_EXPECT_NEAR(qsim_qubit_probability(s, 0u), want, 1e-6);
        }
        ones += (unsigned)qsim_measure(s, 0u);
    }

    const double observed = (double)ones / (double)shots;
    /* sigma = sqrt(p(1-p)/shots) = 0.00306; 5 sigma = 0.0153. */
    QT_EXPECT_NEAR(observed, want, 0.016);

    qsim_free(s);
}

static void test_sample_shots_only_hits_the_support(void)
{
    /* A GHZ state has exactly two possible outcomes out of 32. Anything else
     * appearing means the cumulative sweep is misaligned. */
    const unsigned shots = 4000u;
    static uint64_t out[4000];

    qsim_state *s = qsim_alloc(5u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(s != NULL);
    qsim_seed(s, 555u);

    qsim_h(s, 0u);
    for (unsigned q = 0; q + 1u < 5u; ++q) {
        qsim_cx(s, q, q + 1u);
    }

    qsim_sample_shots(s, shots, out);

    unsigned zeros = 0, all_ones = 0;
    for (unsigned i = 0; i < shots; ++i) {
        if (out[i] == 0u) {
            zeros++;
        } else if (out[i] == 31u) {
            all_ones++;
        } else {
            qt_fail(__FILE__, __LINE__, "shot %u landed on impossible outcome %llu",
                    i, (unsigned long long)out[i]);
            break;
        }
    }
    QT_EXPECT_EQ_U64(zeros + all_ones, shots);

    /* sigma = sqrt(4000*0.25) = 31.6; 5 sigma = 158. */
    QT_EXPECT_TRUE(zeros > 1842u && zeros < 2158u);

    /* Sampling must not have collapsed anything. */
    QT_EXPECT_NEAR(qsim_probability(s, 0), 0.5, TOL);
    QT_EXPECT_NEAR(qsim_probability(s, 31), 0.5, TOL);
    QT_EXPECT_NEAR(qsim_norm(s), 1.0, TOL);

    qsim_free(s);
}

static void test_sample_shots_matches_the_distribution(void)
{
    /* Three qubits in unequal superposition, so a uniform bug is obvious. */
    const unsigned shots = 40000u;
    static uint64_t out[40000];

    qsim_state *s = qsim_alloc(3u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(s != NULL);
    qsim_seed(s, 24680u);

    qsim_ry(s, 0u, QS_C(0.7));
    qsim_ry(s, 1u, QS_C(1.9));
    qsim_ry(s, 2u, QS_C(2.6));
    qsim_cx(s, 0u, 2u);

    double want[8];
    for (uint64_t i = 0; i < 8u; ++i) {
        want[i] = (double)qsim_probability(s, i);
    }

    qsim_sample_shots(s, shots, out);

    unsigned hist[8] = {0};
    for (unsigned i = 0; i < shots; ++i) {
        QT_ASSERT_TRUE(out[i] < 8u);
        hist[out[i]]++;
    }

    for (uint64_t i = 0; i < 8u; ++i) {
        const double observed = (double)hist[i] / (double)shots;
        /* Widest binomial sigma here is 0.0025; 5 sigma is 0.0125. */
        QT_EXPECT_NEAR(observed, want[i], 0.013);
    }

    qsim_free(s);
}

/* The dense histogram form must agree with the per-shot form, including the
 * batching in qsim_sample that the per-shot path does not use. */
static void test_sample_counts_agree_with_shots(void)
{
    const unsigned shots = 30000u;
    static uint32_t counts[16];

    qsim_state *s = qsim_alloc(4u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(s != NULL);
    qsim_seed(s, 13579u);

    for (unsigned q = 0; q < 4u; ++q) {
        qsim_h(s, q);
    }
    qsim_cz(s, 0u, 1u);
    qsim_ry(s, 2u, QS_C(0.5));

    double want[16];
    for (uint64_t i = 0; i < 16u; ++i) {
        want[i] = (double)qsim_probability(s, i);
    }

    qsim_sample(s, shots, counts);

    uint64_t total = 0;
    for (uint64_t i = 0; i < 16u; ++i) {
        total += counts[i];
    }
    QT_EXPECT_EQ_U64(total, shots);

    for (uint64_t i = 0; i < 16u; ++i) {
        const double observed = (double)counts[i] / (double)shots;
        /* p is at most ~0.1 here, so sigma <= 0.0018; 5 sigma = 0.009. */
        QT_EXPECT_NEAR(observed, want[i], 0.01);
    }

    /* qsim_sample overwrites rather than accumulates: a second call with zero
     * shots must clear the histogram. */
    qsim_sample(s, 0u, counts);
    for (uint64_t i = 0; i < 16u; ++i) {
        QT_EXPECT_EQ_U64(counts[i], 0u);
    }

    qsim_free(s);
}

static void test_sample_shots_of_zero_is_a_noop(void)
{
    qsim_state *s = qsim_alloc(3u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(s != NULL);
    qsim_h(s, 0u);

    qsim_sample_shots(s, 0u, NULL);
    QT_EXPECT_NEAR(qsim_norm(s), 1.0, TOL);

    qsim_free(s);
}

/* Sampling a basis state is degenerate: the cumulative sweep must resolve every
 * draw onto the single supported index and never fall off the end. */
static void test_sampling_a_basis_state(void)
{
    static uint64_t out[256];

    qsim_state *s = qsim_alloc(6u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(s != NULL);
    qsim_seed(s, 31415u);

    qsim_x(s, 5u); /* |100000>, index 32 - the last amplitude is zero */

    qsim_sample_shots(s, 256u, out);
    for (unsigned i = 0; i < 256u; ++i) {
        QT_EXPECT_EQ_U64(out[i], 32u);
    }

    qsim_free(s);
}

int main(void)
{
    QT_RUN(test_measuring_a_basis_state_is_deterministic);
    QT_RUN(test_collapse_is_idempotent);
    QT_RUN(test_bell_measurements_are_correlated);
    QT_RUN(test_same_seed_gives_same_outcomes);
    QT_RUN(test_reset_does_not_replay_the_rng);
    QT_RUN(test_measurement_statistics_match_the_marginal);
    QT_RUN(test_sample_shots_only_hits_the_support);
    QT_RUN(test_sample_shots_matches_the_distribution);
    QT_RUN(test_sample_counts_agree_with_shots);
    QT_RUN(test_sample_shots_of_zero_is_a_noop);
    QT_RUN(test_sampling_a_basis_state);
    return qt_summary("test_measure");
}
