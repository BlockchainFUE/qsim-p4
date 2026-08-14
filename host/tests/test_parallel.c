/*
 * test_parallel.c - splitting a gate across workers must not change it.
 *
 * The claim this file defends is stronger than "the parallel kernel is correct":
 * it is that a gate produces *the same floating-point numbers* however many
 * workers it was divided between. That holds by construction - workers write
 * disjoint runs of amplitudes and never accumulate into anything shared - and it
 * is worth asserting precisely because the usual way to lose it is subtle: a
 * slice computed with a rounding division leaves a gap or an overlap, and an
 * overlap only shows up as a wrong answer when two workers happen to interleave.
 *
 * So every case runs the same gate twice on identical registers, once serially
 * and once split, and compares with ==. A tolerance would hide exactly the bug
 * being hunted, since a double-applied gate is usually a small error and a
 * skipped one often a large one.
 *
 * Uneven splits are the interesting ones. Three workers over five blocks, or
 * eight workers over a run of six, are where an off-by-one lives, so the worker
 * counts below are deliberately not all powers of two.
 *
 * qsim_plat_parallel_jobs() is checked at the end: without it, a bug that made
 * every gate fall back to serial would make this whole file vacuous and green.
 */

#include <stdio.h>
#include <string.h>

#include "qsim.h"
#include "qsim_platform.h"
#include "qtest.h"

/*
 * At QSIM_PARALLEL_MIN_DIM exactly, which is the smallest register that gets
 * split at all - and therefore the one where a slicing bug is most likely, since
 * the pieces are smallest.
 */
#define N_QUBITS 19u
#define DIM (1u << N_QUBITS)

static const unsigned WORKER_COUNTS[] = {2u, 3u, 4u, 5u, 8u};
#define N_WORKER_COUNTS (sizeof WORKER_COUNTS / sizeof WORKER_COUNTS[0])

/* Enough structure that a missing slice cannot go unnoticed: every amplitude is
 * non-zero, complex, and different from its neighbours. */
static void scramble(qsim_state *s)
{
    const unsigned n = qsim_n_qubits(s);

    for (unsigned q = 0; q < n; ++q) {
        qsim_h(s, q);
        qsim_ry(s, q, QS_C(0.13) + QS_C(0.07) * (qs_real)q);
    }
    for (unsigned q = 0; q + 1u < n; q += 2u) {
        qsim_cx(s, q, q + 1u);
    }
}

static qsim_state *scrambled(unsigned workers)
{
    qsim_state *s = qsim_alloc(N_QUBITS, QSIM_MEM_AUTO);

    if (s != NULL) {
        /* The preparation runs serially in both registers, so the comparison is
         * about the gate under test and not about how the state was built. */
        qsim_set_workers(s, 1u);
        scramble(s);
        qsim_set_workers(s, workers);
    }
    return s;
}

static void expect_same(const qsim_state *got, const qsim_state *want,
                        const char *what, unsigned workers, int line)
{
    const qs_real *g_re = qsim_re(got), *g_im = qsim_im(got);
    const qs_real *w_re = qsim_re(want), *w_im = qsim_im(want);

    for (uint64_t i = 0; i < DIM; ++i) {
        if (g_re[i] != w_re[i] || g_im[i] != w_im[i]) {
            qt_fail(__FILE__, line,
                    "%s with %u workers: amplitude %" PRIu64 " is (%.9g, %.9g), "
                    "serially it is (%.9g, %.9g)",
                    what, workers, i, (double)g_re[i], (double)g_im[i],
                    (double)w_re[i], (double)w_im[i]);
            return;
        }
    }
}

/* -- one gate at a time --------------------------------------------------- */

typedef void (*gate_fn)(qsim_state *s, unsigned a, unsigned b);

static void g_h(qsim_state *s, unsigned a, unsigned b) { (void)b; qsim_h(s, a); }
static void g_x(qsim_state *s, unsigned a, unsigned b) { (void)b; qsim_x(s, a); }
static void g_y(qsim_state *s, unsigned a, unsigned b) { (void)b; qsim_y(s, a); }
static void g_t(qsim_state *s, unsigned a, unsigned b) { (void)b; qsim_t(s, a); }
static void g_rz(qsim_state *s, unsigned a, unsigned b)
{
    (void)b;
    qsim_rz(s, a, QS_C(0.83));
}
static void g_u(qsim_state *s, unsigned a, unsigned b)
{
    (void)b;
    qsim_u(s, a, QS_C(0.83), QS_C(1.17), QS_C(-0.41));
}
static void g_cx(qsim_state *s, unsigned a, unsigned b) { qsim_cx(s, a, b); }
static void g_cz(qsim_state *s, unsigned a, unsigned b) { qsim_cz(s, a, b); }
static void g_cp(qsim_state *s, unsigned a, unsigned b)
{
    qsim_cp(s, a, b, QS_C(0.55));
}
static void g_crz(qsim_state *s, unsigned a, unsigned b)
{
    qsim_crz(s, a, b, QS_C(0.55));
}
static void g_swap(qsim_state *s, unsigned a, unsigned b) { qsim_swap(s, a, b); }
static void g_ccx(qsim_state *s, unsigned a, unsigned b)
{
    qsim_ccx(s, a, b, (a + b) % 2u == 0u ? 5u : 4u);
}

static const struct {
    const char *name;
    gate_fn fn;
    unsigned arity;
} GATES[] = {
    {"h", g_h, 1u},     {"x", g_x, 1u},     {"y", g_y, 1u},
    {"t", g_t, 1u},     {"rz", g_rz, 1u},   {"u", g_u, 1u},
    {"cx", g_cx, 2u},   {"cz", g_cz, 2u},   {"cp", g_cp, 2u},
    {"crz", g_crz, 2u}, {"swap", g_swap, 2u}, {"ccx", g_ccx, 2u}
};

#define N_GATES (sizeof GATES / sizeof GATES[0])

/*
 * Operand pairs chosen for their strides rather than at random: adjacent low
 * qubits give a run of one element and many blocks, the top two give one block
 * and a run of half the register, and the mixed ones sit between. Those are the
 * three regimes the slicer has to choose between.
 */
static const unsigned PAIRS[][2] = {
    {0u, 1u},   {1u, 0u},   {0u, 18u},  {18u, 0u},  {7u, 8u},
    {17u, 18u}, {18u, 17u}, {2u, 9u},   {9u, 2u},   {0u, 8u}
};

#define N_PAIRS (sizeof PAIRS / sizeof PAIRS[0])

/*
 * Every gate on every operand pair, compared after each one. The two registers
 * are allocated once per worker count and walked through the whole list rather
 * than rebuilt per case: a scrambled 19-qubit register costs more to prepare
 * than the gates cost to run, and comparing after each gate localises a failure
 * just as precisely.
 */
static void test_single_gates(void)
{
    char label[96];

    for (size_t w = 0; w < N_WORKER_COUNTS; ++w) {
        qsim_state *want = scrambled(1u);
        qsim_state *got = scrambled(WORKER_COUNTS[w]);

        if (want == NULL || got == NULL) {
            qt_fail(__FILE__, __LINE__, "allocation failed");
            qsim_free(want);
            qsim_free(got);
            return;
        }

        for (size_t g = 0; g < N_GATES; ++g) {
            for (size_t pi = 0; pi < N_PAIRS; ++pi) {
                const unsigned a = PAIRS[pi][0];
                const unsigned b = PAIRS[pi][1];

                if (GATES[g].arity == 1u && pi >= 4u) {
                    continue; /* a single-qubit gate only cares about `a` */
                }

                GATES[g].fn(want, a, b);
                GATES[g].fn(got, a, b);

                (void)snprintf(label, sizeof label, "%s q[%u],q[%u]",
                               GATES[g].name, a, b);
                expect_same(got, want, label, WORKER_COUNTS[w], __LINE__);
            }
        }

        qsim_free(want);
        qsim_free(got);
    }
}

/* -- a whole circuit ------------------------------------------------------ */

/*
 * One gate at a time proves each kernel slices correctly. A long mixed circuit
 * proves the slices compose: an overlap that only corrupts one amplitude would
 * be amplified by everything after it rather than staying local.
 */
static void run_circuit(qsim_state *s)
{
    const unsigned n = qsim_n_qubits(s);

    for (unsigned round = 0; round < 2u; ++round) {
        for (unsigned q = 0; q < n; ++q) {
            qsim_h(s, q);
            qsim_rz(s, q, QS_C(0.21) * (qs_real)(q + round));
            qsim_t(s, q);
        }
        for (unsigned q = 0; q + 1u < n; ++q) {
            qsim_cx(s, q, q + 1u);
            qsim_cp(s, q + 1u, q, QS_C(0.37));
        }
        qsim_swap(s, round % n, (round + 7u) % n);
        qsim_x(s, (round + 3u) % n);
        qsim_ccx(s, 0u, 1u, 2u + round);
    }
}

static void test_circuit(void)
{
    qsim_state *want = scrambled(1u);
    QT_ASSERT_TRUE(want != NULL);
    run_circuit(want);

    for (size_t w = 0; w < N_WORKER_COUNTS; ++w) {
        qsim_state *got = scrambled(WORKER_COUNTS[w]);
        QT_ASSERT_TRUE(got != NULL);
        run_circuit(got);

        expect_same(got, want, "mixed circuit", WORKER_COUNTS[w], __LINE__);
        QT_EXPECT_NEAR(qsim_norm(got), (double)qsim_norm(want), 0.0);

        qsim_free(got);
    }
    qsim_free(want);
}

/* -- the contract of qsim_set_workers ------------------------------------- */

static void test_worker_setting(void)
{
    qsim_state *s = qsim_alloc(4u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(s != NULL);

    /* The default follows the platform, and zero means serial rather than
     * "divide by zero somewhere in the slicer". */
    QT_EXPECT_TRUE(qsim_workers(s) >= 1u);
    qsim_set_workers(s, 0u);
    QT_EXPECT_EQ_U64(qsim_workers(s), 1u);
    qsim_set_workers(s, 7u);
    QT_EXPECT_EQ_U64(qsim_workers(s), 7u);

    /* A register below the threshold ignores the setting, and must still be
     * correct: 16 amplitudes across 7 workers is the degenerate case. */
    qsim_h(s, 0u);
    qsim_cx(s, 0u, 3u);
    QT_EXPECT_NEAR(qsim_norm(s), 1.0, 1e-6);
    QT_EXPECT_NEAR(qsim_probability(s, 0u), 0.5, 1e-6);
    QT_EXPECT_NEAR(qsim_probability(s, 9u), 0.5, 1e-6);

    qsim_free(s);
}

/*
 * Without this, every assertion above could pass with the split never happening.
 * The count is cumulative over the process, so by the time this runs the earlier
 * cases should have divided thousands of gates.
 */
static void test_gates_were_actually_split(void)
{
    const uint64_t jobs = qsim_plat_parallel_jobs();

    if (jobs == 0u) {
        qt_fail(__FILE__, __LINE__,
                "no gate was ever split: every case above ran serially and "
                "proved nothing about the parallel kernel");
        return;
    }
    fprintf(stderr, "  %" PRIu64 " gates were split across workers\n", jobs);
}

int main(void)
{
    QT_RUN(test_single_gates);
    QT_RUN(test_circuit);
    QT_RUN(test_worker_setting);
    QT_RUN(test_gates_were_actually_split);
    return qt_summary("test_parallel");
}
