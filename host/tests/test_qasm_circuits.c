/*
 * test_qasm_circuits.c - the example circuits in circuits/, parsed and run.
 *
 * The examples are read from the repository rather than embedded here, so they
 * are tested as the files a user would actually feed to the simulator: a typo in
 * circuits/teleport.qasm fails a suite instead of being discovered on hardware.
 *
 * Each file is checked against a property of the circuit rather than a dump of
 * amplitudes, so the checks stay honest under the phase 4 rewrite of the kernel.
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

#define TOL 1e-5

static char *read_circuit(const char *name, size_t *len, int line)
{
    char path[512];
    (void)snprintf(path, sizeof path, "%s/%s", QASM_CIRCUITS_DIR, name);

    FILE *f = fopen(path, "rb");
    if (f == NULL) {
        qt_fail(__FILE__, line, "cannot open %s", path);
        return NULL;
    }
    if (fseek(f, 0, SEEK_END) != 0) {
        qt_fail(__FILE__, line, "cannot seek %s", path);
        (void)fclose(f);
        return NULL;
    }

    const long size = ftell(f);
    rewind(f);
    if (size < 0) {
        qt_fail(__FILE__, line, "cannot size %s", path);
        (void)fclose(f);
        return NULL;
    }

    char *buf = malloc((size_t)size + 1u);
    if (buf == NULL) {
        qt_fail(__FILE__, line, "out of memory reading %s", path);
        (void)fclose(f);
        return NULL;
    }
    const size_t got = fread(buf, 1u, (size_t)size, f);
    (void)fclose(f);

    buf[got] = '\0';
    *len = got;
    return buf;
}

static qasm_program *load(const char *name, int line)
{
    size_t len = 0u;
    char *text = read_circuit(name, &len, line);
    if (text == NULL) {
        return NULL;
    }

    qasm_error err;
    memset(&err, 0, sizeof err);

    qasm_program *p = qasm_parse(text, len, &err);
    if (p == NULL) {
        qt_fail(__FILE__, line, "%s: parse failed at %d:%d: %s", name, err.line,
                err.column, err.message);
    }
    free(text);
    return p;
}

#define LOAD(name) load((name), __LINE__)

/* -- bell.qasm ------------------------------------------------------------ */

/*
 * The measured bits of a Bell state are always equal and, over enough seeds,
 * both outcomes occur. The second half is what distinguishes a correct
 * entangled state from a register stuck in |00>.
 */
static void test_bell(void)
{
    qasm_program *p = LOAD("bell.qasm");
    QT_ASSERT_TRUE(p != NULL);
    QT_ASSERT_EQ_U64(qasm_n_qubits(p), 2u);
    QT_ASSERT_EQ_U64(qasm_n_clbits(p), 2u);

    unsigned zeros = 0, ones = 0;

    for (uint64_t seed = 0; seed < 32u; ++seed) {
        qsim_state *s = qsim_alloc(qasm_n_qubits(p), QSIM_MEM_AUTO);
        QT_ASSERT_TRUE(s != NULL);
        qsim_seed(s, seed);

        uint8_t clbits[2] = {0u, 0u};
        QT_ASSERT_EQ_U64((uint64_t)(int64_t)qasm_run(p, s, clbits, sizeof clbits),
                         (uint64_t)(int64_t)QASM_OK);

        if (clbits[0] != clbits[1]) {
            qt_fail(__FILE__, __LINE__, "seed %" PRIu64 ": measured %u and %u",
                    seed, clbits[0], clbits[1]);
        }
        if (clbits[0] == 0u) {
            zeros++;
        } else {
            ones++;
        }
        qsim_free(s);
    }

    QT_EXPECT_TRUE(zeros > 0u);
    QT_EXPECT_TRUE(ones > 0u);

    qasm_free(p);
}

/* -- ghz3.qasm ------------------------------------------------------------ */

static void test_ghz3(void)
{
    qasm_program *p = LOAD("ghz3.qasm");
    QT_ASSERT_TRUE(p != NULL);
    QT_ASSERT_EQ_U64(qasm_n_qubits(p), 3u);

    qsim_state *s = qsim_alloc(3u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(s != NULL);
    QT_ASSERT_EQ_U64((uint64_t)(int64_t)qasm_run(p, s, NULL, 0u),
                     (uint64_t)(int64_t)QASM_OK);

    QT_EXPECT_NEAR(qsim_probability(s, 0u), 0.5, TOL);
    QT_EXPECT_NEAR(qsim_probability(s, 7u), 0.5, TOL);
    for (uint64_t i = 1; i < 7u; ++i) {
        QT_EXPECT_NEAR(qsim_probability(s, i), 0.0, TOL);
    }
    QT_EXPECT_NEAR(qsim_norm(s), 1.0, TOL);

    qsim_free(s);
    qasm_free(p);
}

/* -- qft3.qasm ------------------------------------------------------------ */

/* The Fourier transform of a basis state is flat, whatever the sign convention:
 * every one of the eight amplitudes must carry probability 1/8. */
static void test_qft3(void)
{
    qasm_program *p = LOAD("qft3.qasm");
    QT_ASSERT_TRUE(p != NULL);
    QT_ASSERT_EQ_U64(qasm_n_qubits(p), 3u);

    qsim_state *s = qsim_alloc(3u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(s != NULL);
    QT_ASSERT_EQ_U64((uint64_t)(int64_t)qasm_run(p, s, NULL, 0u),
                     (uint64_t)(int64_t)QASM_OK);

    for (uint64_t i = 0; i < 8u; ++i) {
        QT_EXPECT_NEAR(qsim_probability(s, i), 0.125, TOL);
    }
    QT_EXPECT_NEAR(qsim_norm(s), 1.0, TOL);

    qsim_free(s);
    qasm_free(p);
}

/* -- teleport.qasm -------------------------------------------------------- */

/*
 * u3(0.3, 0.2, 0.1) puts |1> at sin(0.15)^2. After the protocol that has to be
 * the probability of qubit 2, for every one of the four measurement outcomes -
 * which is the whole point of the corrections. The two measured qubits must be
 * left collapsed, so their marginals are 0 or 1 exactly.
 */
static void test_teleport(void)
{
    qasm_program *p = LOAD("teleport.qasm");
    QT_ASSERT_TRUE(p != NULL);
    QT_ASSERT_EQ_U64(qasm_n_qubits(p), 3u);
    QT_ASSERT_EQ_U64(qasm_n_clbits(p), 2u);

    const double want = 0.022331795; /* sin(0.15)^2 */
    unsigned outcomes = 0u;          /* bitmask of the (c0, c1) pairs seen */

    for (uint64_t seed = 0; seed < 24u; ++seed) {
        qsim_state *s = qsim_alloc(3u, QSIM_MEM_AUTO);
        QT_ASSERT_TRUE(s != NULL);
        qsim_seed(s, seed);

        uint8_t clbits[2] = {0u, 0u};
        QT_ASSERT_EQ_U64((uint64_t)(int64_t)qasm_run(p, s, clbits, sizeof clbits),
                         (uint64_t)(int64_t)QASM_OK);

        const double p2 = (double)qsim_qubit_probability(s, 2u);
        if (!qt_near(p2, want, TOL)) {
            qt_fail(__FILE__, __LINE__,
                    "seed %" PRIu64 " (c0=%u c1=%u): qubit 2 reads 1 with "
                    "probability %.9g, want %.9g",
                    seed, clbits[0], clbits[1], p2, want);
        }

        const double p0 = (double)qsim_qubit_probability(s, 0u);
        const double p1 = (double)qsim_qubit_probability(s, 1u);
        QT_EXPECT_NEAR(p0, (double)clbits[0], TOL);
        QT_EXPECT_NEAR(p1, (double)clbits[1], TOL);
        QT_EXPECT_NEAR(qsim_norm(s), 1.0, TOL);

        outcomes |= 1u << (clbits[0] * 2u + clbits[1]);
        qsim_free(s);
    }

    /* All four corrections should get exercised across 24 seeds; if one never
     * comes up the protocol is only half tested. */
    QT_EXPECT_EQ_U64(outcomes, 15u);

    qasm_free(p);
}

int main(void)
{
    QT_RUN(test_bell);
    QT_RUN(test_ghz3);
    QT_RUN(test_qft3);
    QT_RUN(test_teleport);
    return qt_summary("test_qasm_circuits");
}
