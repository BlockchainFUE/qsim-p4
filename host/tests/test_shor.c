/*
 * test_shor.c - Shor's algorithm end to end: circuits/shor15.qasm plus the
 * classical half, factoring 15 with base 7.
 *
 * This is the first case in the project that is an algorithm rather than a
 * property of a gate, and it is here because it exercises everything at once: a
 * user-defined gate expanded fifteen times, Fredkin and CNOT permutations, an
 * inverse QFT built from controlled phases, and repeated measurement with the
 * register reset between shots. If any of the qubit orderings were mirrored, or
 * a controlled phase carried the wrong sign, the peaks below would land
 * somewhere else and the period would come out wrong.
 *
 * What is asserted, in order of strength:
 *
 *   1. Every single shot measures 0, 4, 8 or 12. With four counting qubits and
 *      a period of 4, phase estimation is exact - 4 divides 16 - so amplitude
 *      on any other value is not small, it is zero. That makes this an exact
 *      assertion over every shot rather than a statistical one.
 *   2. All four appear, each about a quarter of the time.
 *   3. The continued-fraction step turns y = 4 and y = 12 into the period 4,
 *      and 15 = 3 x 5 follows. y = 0 and y = 8 are the algorithm's own failure
 *      modes and must be discarded, not repaired: getting 3 and 5 out of them
 *      would mean the classical half was cheating.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "qasm.h"
#include "qsim.h"
#include "qtest.h"

#ifndef QASM_CIRCUITS_DIR
#error "QASM_CIRCUITS_DIR must be defined by the build"
#endif

#define N_FACTOR 15u
#define BASE 7u
#define COUNT_BITS 4u
#define N_OUTCOMES (1u << COUNT_BITS)
#define SHOTS 400u

/* Fixed seed: the report below is a measurement, and a measurement that changes
 * between runs cannot be quoted. */
#define SEED UINT64_C(20260814)

/* -- the classical half --------------------------------------------------- */

static unsigned gcd_u(unsigned a, unsigned b)
{
    while (b != 0u) {
        const unsigned t = a % b;
        a = b;
        b = t;
    }
    return a;
}

static unsigned modpow_u(unsigned base, unsigned exponent, unsigned modulus)
{
    unsigned result = 1u % modulus;
    unsigned b = base % modulus;

    while (exponent != 0u) {
        if ((exponent & 1u) != 0u) {
            result = (result * b) % modulus;
        }
        b = (b * b) % modulus;
        exponent >>= 1;
    }
    return result;
}

/*
 * Denominator of the last continued-fraction convergent of num/den whose
 * denominator still fits under max_den. This is the step that turns a measured
 * 12/16 into the period 4: the measurement gives s/r scaled to a power of two,
 * and the convergents of that fraction recover r without knowing s.
 */
static unsigned convergent_denominator(uint64_t num, uint64_t den, unsigned max_den)
{
    uint64_t p_prev = 0u, p = 1u; /* numerators   */
    uint64_t q_prev = 1u, q = 0u; /* denominators */
    uint64_t n = num, d = den;
    unsigned best = 1u;

    while (d != 0u) {
        const uint64_t a = n / d;
        const uint64_t q_new = a * q + q_prev;
        if (q_new > (uint64_t)max_den) {
            break;
        }
        const uint64_t p_new = a * p + p_prev;

        p_prev = p;
        p = p_new;
        q_prev = q;
        q = q_new;
        best = (unsigned)q;

        const uint64_t rem = n - a * d;
        n = d;
        d = rem;
    }
    return best;
}

typedef struct {
    unsigned r;      /* candidate period */
    unsigned f1, f2; /* the factors, both 0 if this outcome yields nothing */
    const char *why; /* why it yielded nothing */
} attempt;

static attempt post_process(unsigned y)
{
    attempt a;
    a.r = convergent_denominator(y, N_OUTCOMES, N_FACTOR);
    a.f1 = 0u;
    a.f2 = 0u;
    a.why = "";

    if (modpow_u(BASE, a.r, N_FACTOR) != 1u) {
        a.why = "not a period";
        return a;
    }
    if ((a.r & 1u) != 0u) {
        a.why = "odd period";
        return a;
    }

    const unsigned x = modpow_u(BASE, a.r / 2u, N_FACTOR);
    if (x == N_FACTOR - 1u) {
        a.why = "square root of 1 is -1";
        return a;
    }

    const unsigned lo = gcd_u(x - 1u, N_FACTOR);
    const unsigned hi = gcd_u(x + 1u, N_FACTOR);
    if (lo <= 1u || lo >= N_FACTOR || hi <= 1u || hi >= N_FACTOR) {
        a.why = "trivial factors";
        return a;
    }

    a.f1 = lo < hi ? lo : hi;
    a.f2 = lo < hi ? hi : lo;
    return a;
}

/* The classical half on its own, so a failure there is not blamed on the
 * simulator. These are the four outcomes the circuit can produce. */
static void test_post_processing(void)
{
    QT_EXPECT_EQ_U64(post_process(0u).f1, 0u);  /* r = 1, not a period */
    QT_EXPECT_EQ_U64(post_process(8u).r, 2u);   /* 1/2, but 7^2 = 4 mod 15 */
    QT_EXPECT_EQ_U64(post_process(8u).f1, 0u);
    QT_EXPECT_EQ_U64(post_process(4u).r, 4u);   /* 1/4 */
    QT_EXPECT_EQ_U64(post_process(12u).r, 4u);  /* 3/4 */
    QT_EXPECT_EQ_U64(post_process(4u).f1, 3u);
    QT_EXPECT_EQ_U64(post_process(4u).f2, 5u);
    QT_EXPECT_EQ_U64(post_process(12u).f1, 3u);
    QT_EXPECT_EQ_U64(post_process(12u).f2, 5u);

    /* gcd and modpow, checked against values that are easy to verify by hand. */
    QT_EXPECT_EQ_U64(gcd_u(48u, 15u), 3u);
    QT_EXPECT_EQ_U64(gcd_u(50u, 15u), 5u);
    QT_EXPECT_EQ_U64(modpow_u(7u, 4u, 15u), 1u);
    QT_EXPECT_EQ_U64(modpow_u(7u, 2u, 15u), 4u);
}

/* -- the quantum half ----------------------------------------------------- */

static qasm_program *load_circuit(void)
{
    static const char path[] = QASM_CIRCUITS_DIR "/shor15.qasm";

    FILE *f = fopen(path, "rb");
    if (f == NULL) {
        qt_fail(__FILE__, __LINE__, "cannot open %s", path);
        return NULL;
    }
    if (fseek(f, 0, SEEK_END) != 0) {
        (void)fclose(f);
        qt_fail(__FILE__, __LINE__, "cannot seek %s", path);
        return NULL;
    }
    const long size = ftell(f);
    rewind(f);
    if (size < 0) {
        (void)fclose(f);
        qt_fail(__FILE__, __LINE__, "cannot size %s", path);
        return NULL;
    }

    char *text = malloc((size_t)size + 1u);
    if (text == NULL) {
        (void)fclose(f);
        qt_fail(__FILE__, __LINE__, "out of memory");
        return NULL;
    }
    const size_t len = fread(text, 1u, (size_t)size, f);
    (void)fclose(f);

    qasm_error err;
    memset(&err, 0, sizeof err);

    qasm_program *p = qasm_parse(text, len, &err);
    if (p == NULL) {
        qt_fail(__FILE__, __LINE__, "shor15.qasm: parse failed at %d:%d: %s",
                err.line, err.column, err.message);
    }
    free(text);
    return p;
}

static void test_shor_15(void)
{
    qasm_program *p = load_circuit();
    QT_ASSERT_TRUE(p != NULL);

    QT_EXPECT_EQ_U64(qasm_n_qubits(p), 8u);
    QT_EXPECT_EQ_U64(qasm_n_clbits(p), COUNT_BITS);

    qsim_state *s = qsim_alloc(qasm_n_qubits(p), QSIM_MEM_AUTO);
    if (s == NULL) {
        qt_fail(__FILE__, __LINE__, "allocation failed");
        qasm_free(p);
        return;
    }
    qsim_seed(s, SEED);

    unsigned counts[N_OUTCOMES];
    memset(counts, 0, sizeof counts);

    for (unsigned shot = 0; shot < SHOTS; ++shot) {
        uint8_t clbits[COUNT_BITS];

        qsim_reset(s); /* back to |0...0>; the RNG stream is deliberately not */
        if (qasm_run(p, s, clbits, sizeof clbits) != QASM_OK) {
            qt_fail(__FILE__, __LINE__, "shot %u: qasm_run failed", shot);
            break;
        }

        unsigned y = 0u;
        for (unsigned b = 0; b < COUNT_BITS; ++b) {
            y |= (unsigned)(clbits[b] != 0u) << b;
        }
        counts[y]++;
    }

    /* 1. Exactness: with a period of 4 and 16 phase slots, nothing else can
     *    carry amplitude at all. */
    for (unsigned y = 0; y < N_OUTCOMES; ++y) {
        const int expected = (y % 4u) == 0u;
        if (!expected && counts[y] != 0u) {
            qt_fail(__FILE__, __LINE__,
                    "y = %u was measured %u times; phase estimation is exact "
                    "here, so it should be impossible",
                    y, counts[y]);
        }
    }

    /* 2. Each of the four peaks carries about a quarter of the shots. The bound
     *    is loose on purpose: 12.5% to 37.5% is roughly six standard deviations
     *    either side of 25% at this shot count, so it fails on a broken
     *    distribution and never on an unlucky seed. */
    for (unsigned y = 0; y < N_OUTCOMES; y += 4u) {
        if (counts[y] < SHOTS / 8u || counts[y] > 3u * SHOTS / 8u) {
            qt_fail(__FILE__, __LINE__, "y = %u came up %u times in %u shots", y,
                    counts[y], SHOTS);
        }
    }

    /* 3. The classical half, applied to what was actually measured. */
    unsigned successes = 0u;

    fprintf(stderr, "  factoring %u with base %u, %u shots, seed %" PRIu64 ":\n",
            N_FACTOR, BASE, SHOTS, SEED);

    for (unsigned y = 0; y < N_OUTCOMES; ++y) {
        if (counts[y] == 0u) {
            continue;
        }
        const attempt a = post_process(y);

        fprintf(stderr, "    y = %2u  %3u shots  phase %u/%u  period %2u  ", y,
                counts[y], y, N_OUTCOMES, a.r);
        if (a.f1 != 0u) {
            fprintf(stderr, "%u = %u x %u\n", N_FACTOR, a.f1, a.f2);
            successes += counts[y];

            QT_EXPECT_EQ_U64(a.r, 4u);
            QT_EXPECT_EQ_U64(a.f1, 3u);
            QT_EXPECT_EQ_U64(a.f2, 5u);
            QT_EXPECT_EQ_U64(a.f1 * a.f2, N_FACTOR);
        } else {
            fprintf(stderr, "discarded (%s)\n", a.why);
        }
    }

    const double rate = (double)successes / (double)SHOTS;
    fprintf(stderr, "    %u of %u shots factor 15 (%.1f%%, expected 50%%)\n",
            successes, SHOTS, 100.0 * rate);

    /* Half the outcomes are the algorithm's own failure modes, which is the
     * textbook figure for this instance. */
    QT_EXPECT_TRUE(rate > 0.35);
    QT_EXPECT_TRUE(rate < 0.65);

    qsim_free(s);
    qasm_free(p);
}

int main(void)
{
    QT_RUN(test_post_processing);
    QT_RUN(test_shor_15);
    return qt_summary("test_shor");
}
