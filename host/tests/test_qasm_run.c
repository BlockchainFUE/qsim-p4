/*
 * test_qasm_run.c - the interpreter: opcodes, measurement, conditions, errors.
 *
 * Three kinds of case, deliberately different in nature:
 *
 *   - closed-form states (Bell, GHZ), which check the physics end to end;
 *   - a circuit using every opcode, run through the parser and again through
 *     direct qsim_* calls written out here, which checks the dispatch table and
 *     in particular that operands reach the kernel in the order the source
 *     wrote them - a transposed control and target is invisible in a symmetric
 *     circuit and fatal in a real one;
 *   - exact permutation truth tables for cswap, the one gate the runner
 *     expresses as a sequence rather than as a matrix.
 *
 * Measurement is used only where the outcome is forced, so nothing here depends
 * on the RNG stream.
 */

#include <stdio.h>
#include <string.h>

#include "qasm.h"
#include "qsim.h"
#include "qtest.h"

#define HDR "OPENQASM 2.0;\ninclude \"qelib1.inc\";\n"

/* Both paths run the same kernels on the same parameters, so they agree to the
 * last bit in practice; 1e-6 is the usual single-precision margin. */
#define TOL 1e-6

static qasm_program *parse_ok(const char *src, int line)
{
    qasm_error err;
    memset(&err, 0, sizeof err);

    qasm_program *p = qasm_parse(src, strlen(src), &err);
    if (p == NULL) {
        qt_fail(__FILE__, line, "parse failed at %d:%d: %s", err.line, err.column,
                err.message);
    }
    return p;
}

#define PARSE(src) parse_ok((src), __LINE__)

/* Parses, allocates a register of the program's width, runs. */
static qsim_state *run_new(const char *src, uint8_t *clbits, size_t n_clbits,
                           int line)
{
    qasm_program *p = parse_ok(src, line);
    if (p == NULL) {
        return NULL;
    }

    qsim_state *s = qsim_alloc(qasm_n_qubits(p), QSIM_MEM_AUTO);
    if (s == NULL) {
        qt_fail(__FILE__, line, "allocation failed");
        qasm_free(p);
        return NULL;
    }

    const qasm_status st = qasm_run(p, s, clbits, n_clbits);
    if (st != QASM_OK) {
        qt_fail(__FILE__, line, "qasm_run returned %d", (int)st);
    }
    qasm_free(p);
    return s;
}

#define RUN(src) run_new((src), NULL, 0u, __LINE__)
#define RUN_C(src, clbits) run_new((src), (clbits), sizeof(clbits), __LINE__)

/* -- closed-form states --------------------------------------------------- */

static void test_bell(void)
{
    qsim_state *s = RUN(HDR "qreg q[2];\nh q[0];\ncx q[0],q[1];\n");
    QT_ASSERT_TRUE(s != NULL);

    QT_EXPECT_NEAR(qsim_probability(s, 0u), 0.5, TOL);
    QT_EXPECT_NEAR(qsim_probability(s, 1u), 0.0, TOL);
    QT_EXPECT_NEAR(qsim_probability(s, 2u), 0.0, TOL);
    QT_EXPECT_NEAR(qsim_probability(s, 3u), 0.5, TOL);
    QT_EXPECT_NEAR(qsim_norm(s), 1.0, TOL);

    qsim_free(s);
}

static void test_ghz(void)
{
    qsim_state *s = RUN(HDR "qreg q[3];\nh q[0];\ncx q[0],q[1];\ncx q[1],q[2];\n");
    QT_ASSERT_TRUE(s != NULL);

    QT_EXPECT_NEAR(qsim_probability(s, 0u), 0.5, TOL);
    QT_EXPECT_NEAR(qsim_probability(s, 7u), 0.5, TOL);
    for (uint64_t i = 1; i < 7u; ++i) {
        QT_EXPECT_NEAR(qsim_probability(s, i), 0.0, TOL);
    }

    qsim_free(s);
}

/* Broadcast really does reach every qubit: h over the whole register puts equal
 * amplitude on all 2^n basis states. */
static void test_broadcast_state(void)
{
    qsim_state *s = RUN(HDR "qreg q[4];\nh q;\n");
    QT_ASSERT_TRUE(s != NULL);

    for (uint64_t i = 0; i < 16u; ++i) {
        QT_EXPECT_NEAR(qsim_probability(s, i), 1.0 / 16.0, TOL);
    }

    qsim_free(s);
}

/* -- the full dispatch table ---------------------------------------------- */

/* 2x2 matrices restated here from the gate definitions, so the controlled gates
 * the runner builds itself are compared against an independent statement of the
 * same matrix rather than against the runner's own copy. */
static void set_mat(qs_real m[8], qs_real a_re, qs_real a_im, qs_real b_re,
                    qs_real b_im, qs_real c_re, qs_real c_im, qs_real d_re,
                    qs_real d_im)
{
    m[0] = a_re; m[1] = a_im;
    m[2] = b_re; m[3] = b_im;
    m[4] = c_re; m[5] = c_im;
    m[6] = d_re; m[7] = d_im;
}

static const char DISPATCH_SRC[] =
    HDR "qreg q[4];\n"
    "h q[0]; h q[1]; h q[2]; h q[3];\n"
    "x q[1]; y q[2]; z q[3];\n"
    "s q[0]; sdg q[1]; t q[2]; tdg q[3];\n"
    "rx(0.83) q[0]; ry(1.17) q[1]; rz(-0.41) q[2]; p(0.55) q[3];\n"
    "u(0.83,1.17,-0.41) q[0];\n"
    "cx q[0],q[1]; cy q[1],q[2]; cz q[2],q[3]; ch q[3],q[0];\n"
    "crx(0.83) q[0],q[2]; cry(1.17) q[1],q[3]; crz(-0.41) q[2],q[0];\n"
    "cp(0.55) q[3],q[1]; cu3(0.83,1.17,-0.41) q[0],q[3];\n"
    "swap q[1],q[2]; ccx q[0],q[1],q[2]; cswap q[3],q[0],q[1];\n"
    "id q[0]; u0(1) q[1];\n";

static void apply_dispatch_directly(qsim_state *s)
{
    const qs_real z = QS_C(0.0);
    const qs_real one = QS_C(1.0);
    const qs_real h = one / QS_SQRT(QS_C(2.0));
    qs_real m[8];

    for (unsigned q = 0; q < 4u; ++q) {
        qsim_h(s, q);
    }
    qsim_x(s, 1u);
    qsim_y(s, 2u);
    qsim_z(s, 3u);
    qsim_s(s, 0u);
    qsim_sdg(s, 1u);
    qsim_t(s, 2u);
    qsim_tdg(s, 3u);

    qsim_rx(s, 0u, QS_C(0.83));
    qsim_ry(s, 1u, QS_C(1.17));
    qsim_p(s, 2u, QS_C(-0.41)); /* qelib1's rz is u1, which is qsim_p */
    qsim_p(s, 3u, QS_C(0.55));
    qsim_u(s, 0u, QS_C(0.83), QS_C(1.17), QS_C(-0.41));

    qsim_cx(s, 0u, 1u);

    set_mat(m, z, z, z, -one, z, one, z, z); /* Y */
    qsim_apply_ctrl_1q(s, 1u, 2u, m);

    qsim_cz(s, 2u, 3u);

    set_mat(m, h, z, h, z, h, z, -h, z); /* H */
    qsim_apply_ctrl_1q(s, 3u, 0u, m);

    {
        const qs_real c = QS_COS(QS_C(0.83) * QS_C(0.5));
        const qs_real sn = QS_SIN(QS_C(0.83) * QS_C(0.5));
        set_mat(m, c, z, z, -sn, z, -sn, c, z); /* Rx */
        qsim_apply_ctrl_1q(s, 0u, 2u, m);
    }
    {
        const qs_real c = QS_COS(QS_C(1.17) * QS_C(0.5));
        const qs_real sn = QS_SIN(QS_C(1.17) * QS_C(0.5));
        set_mat(m, c, z, -sn, z, sn, z, c, z); /* Ry */
        qsim_apply_ctrl_1q(s, 1u, 3u, m);
    }

    qsim_crz(s, 2u, 0u, QS_C(-0.41));
    qsim_cp(s, 3u, 1u, QS_C(0.55));

    {
        const qs_real th = QS_C(0.83), ph = QS_C(1.17), la = QS_C(-0.41);
        const qs_real c = QS_COS(th * QS_C(0.5));
        const qs_real sn = QS_SIN(th * QS_C(0.5));
        set_mat(m, c, z, -sn * QS_COS(la), -sn * QS_SIN(la), sn * QS_COS(ph),
                sn * QS_SIN(ph), c * QS_COS(ph + la), c * QS_SIN(ph + la));
        qsim_apply_ctrl_1q(s, 0u, 3u, m); /* cu3 */
    }

    qsim_swap(s, 1u, 2u);
    qsim_ccx(s, 0u, 1u, 2u);

    /* cswap q[3],q[0],q[1] */
    qsim_cx(s, 1u, 0u);
    qsim_ccx(s, 3u, 0u, 1u);
    qsim_cx(s, 1u, 0u);

    /* id and u0 are no-ops. */
}

static void test_dispatch(void)
{
    qsim_state *got = RUN(DISPATCH_SRC);
    QT_ASSERT_TRUE(got != NULL);

    qsim_state *want = qsim_alloc(4u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(want != NULL);
    apply_dispatch_directly(want);

    QT_EXPECT_AMPLITUDES(qsim_re(got), qsim_im(got), qsim_re(want), qsim_im(want),
                         16u, TOL);
    QT_EXPECT_NEAR(qsim_norm(got), 1.0, TOL);

    qsim_free(got);
    qsim_free(want);
}

/* -- cswap, exactly ------------------------------------------------------- */

/*
 * The runner expands cswap into cx, ccx, cx, exactly as qelib1 does, so the
 * qelib1 cross-check cannot say anything about it - both sides would be the
 * same sequence. Here it is checked against the definition instead: with the
 * control set, the two target bits exchange; otherwise nothing moves. All three
 * are permutations, so this is exact, tolerance zero.
 */
static void test_cswap_truth_table(void)
{
    static const unsigned ORDERS[][3] = {{0u, 1u, 2u}, {2u, 1u, 0u}, {1u, 0u, 2u},
                                         {0u, 2u, 1u}, {2u, 0u, 1u}};

    for (size_t k = 0; k < sizeof ORDERS / sizeof ORDERS[0]; ++k) {
        const unsigned c = ORDERS[k][0], a = ORDERS[k][1], b = ORDERS[k][2];

        for (unsigned in = 0; in < 8u; ++in) {
            char src[256];
            size_t off = (size_t)snprintf(src, sizeof src, HDR "qreg q[3];\n");

            for (unsigned q = 0; q < 3u; ++q) {
                if (((in >> q) & 1u) != 0u) {
                    off += (size_t)snprintf(src + off, sizeof src - off,
                                            "x q[%u];\n", q);
                }
            }
            (void)snprintf(src + off, sizeof src - off, "cswap q[%u],q[%u],q[%u];\n",
                           c, a, b);

            unsigned want = in;
            if (((in >> c) & 1u) != 0u) {
                const unsigned bit_a = (in >> a) & 1u;
                const unsigned bit_b = (in >> b) & 1u;
                want &= ~((1u << a) | (1u << b));
                want |= (bit_b << a) | (bit_a << b);
            }

            qsim_state *s = RUN(src);
            if (s == NULL) {
                return;
            }
            for (uint64_t i = 0; i < 8u; ++i) {
                const double p = (double)qsim_probability(s, i);
                const double expected = (i == (uint64_t)want) ? 1.0 : 0.0;
                if (p != expected) {
                    qt_fail(__FILE__, __LINE__,
                            "cswap q[%u],q[%u],q[%u] on |%u>: amplitude %" PRIu64
                            " has probability %.9g, want %.9g",
                            c, a, b, in, i, p, expected);
                    break;
                }
            }
            qsim_free(s);
        }
    }
}

/* -- measurement, conditions, reset --------------------------------------- */

static void test_measure_writes_clbits(void)
{
    uint8_t clbits[3] = {9u, 9u, 9u};
    qsim_state *s = RUN_C(HDR "qreg q[3];\ncreg c[3];\n"
                              "x q[0];\nx q[2];\nmeasure q -> c;\n",
                          clbits);
    QT_ASSERT_TRUE(s != NULL);

    QT_EXPECT_EQ_U64(clbits[0], 1u);
    QT_EXPECT_EQ_U64(clbits[1], 0u);
    QT_EXPECT_EQ_U64(clbits[2], 1u);

    /* The measurement collapsed nothing that was not already definite. */
    QT_EXPECT_NEAR(qsim_probability(s, 5u), 1.0, TOL);

    qsim_free(s);
}

/* A measured 1 makes the conditional gate fire; a measured 0 does not. */
static void test_conditional_execution(void)
{
    uint8_t taken[1] = {0u};
    qsim_state *s = RUN_C(HDR "qreg q[2];\ncreg c[1];\n"
                              "x q[0];\nmeasure q[0] -> c[0];\n"
                              "if (c == 1) x q[1];\n",
                          taken);
    QT_ASSERT_TRUE(s != NULL);
    QT_EXPECT_NEAR(qsim_probability(s, 3u), 1.0, TOL); /* |11> */
    qsim_free(s);

    uint8_t skipped[1] = {0u};
    qsim_state *t = RUN_C(HDR "qreg q[2];\ncreg c[1];\n"
                              "measure q[0] -> c[0];\n"
                              "if (c == 1) x q[1];\n",
                          skipped);
    QT_ASSERT_TRUE(t != NULL);
    QT_EXPECT_NEAR(qsim_probability(t, 0u), 1.0, TOL); /* |00>, untouched */
    qsim_free(t);
}

/* The condition compares the whole register, bit 0 first. */
static void test_conditional_multibit(void)
{
    uint8_t clbits[2] = {0u, 0u};
    qsim_state *s = RUN_C(HDR "qreg q[3];\ncreg c[2];\n"
                              "x q[0];\nx q[1];\nmeasure q[0] -> c[0];\n"
                              "measure q[1] -> c[1];\n"
                              "if (c == 3) x q[2];\n"
                              "if (c == 1) y q[2];\n",
                          clbits);
    QT_ASSERT_TRUE(s != NULL);

    QT_EXPECT_EQ_U64(clbits[0], 1u);
    QT_EXPECT_EQ_U64(clbits[1], 1u);
    QT_EXPECT_NEAR(qsim_probability(s, 7u), 1.0, TOL); /* only the c == 3 branch */

    qsim_free(s);
}

/*
 * Bit 0 of a classical register is its least significant bit. Checked with an
 * asymmetric value on purpose: with c[0] = 1 and c[1] = 0 the register reads 1,
 * and a condition that assembled the bits the other way round would read 2 and
 * fire the wrong branch. Every symmetric case (c == 0, c == 3) is blind to that.
 *
 * The two branches act on different qubits rather than on the same one, so the
 * mistake shows up in a probability. Taking the wrong branch on the same qubit
 * would only change a phase, which is exactly how this went undetected until
 * tools/mutation_test.sh said so.
 */
static void test_condition_bit_order(void)
{
    uint8_t clbits[2] = {0u, 0u};
    qsim_state *s = RUN_C(HDR "qreg q[3];\ncreg c[2];\n"
                              "x q[0];\n"
                              "measure q[0] -> c[0];\n"
                              "measure q[1] -> c[1];\n"
                              "if (c == 1) x q[2];\n"
                              "if (c == 2) x q[1];\n",
                          clbits);
    QT_ASSERT_TRUE(s != NULL);

    QT_EXPECT_EQ_U64(clbits[0], 1u);
    QT_EXPECT_EQ_U64(clbits[1], 0u);
    QT_EXPECT_NEAR(qsim_probability(s, 5u), 1.0, TOL); /* q0 and q2 set */

    qsim_free(s);
}

/* Reset forces |0> whatever the qubit held, and leaves the others alone. */
static void test_reset(void)
{
    qsim_state *s = RUN(HDR "qreg q[2];\nx q[0];\nx q[1];\nreset q[0];\n");
    QT_ASSERT_TRUE(s != NULL);
    QT_EXPECT_NEAR(qsim_probability(s, 2u), 1.0, TOL); /* |10>: q1 set, q0 clear */
    qsim_free(s);

    qsim_state *t = RUN(HDR "qreg q[1];\nh q[0];\nreset q[0];\n");
    QT_ASSERT_TRUE(t != NULL);
    QT_EXPECT_NEAR(qsim_probability(t, 0u), 1.0, TOL);
    QT_EXPECT_NEAR(qsim_norm(t), 1.0, TOL);
    qsim_free(t);
}

/* -- contract of qasm_run ------------------------------------------------- */

static void test_run_errors(void)
{
    qasm_program *p = PARSE(HDR "qreg q[3];\ncreg c[2];\nh q[0];\n"
                                "measure q[0] -> c[0];\n");
    QT_ASSERT_TRUE(p != NULL);

    qsim_state *small = qsim_alloc(2u, QSIM_MEM_AUTO);
    uint8_t clbits[2] = {0u, 0u};
    QT_ASSERT_TRUE(small != NULL);
    QT_EXPECT_EQ_U64((uint64_t)(int64_t)qasm_run(p, small, clbits, sizeof clbits),
                     (uint64_t)(int64_t)QASM_ERR_QUBITS);
    qsim_free(small);

    qsim_state *s = qsim_alloc(3u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(s != NULL);
    QT_EXPECT_EQ_U64((uint64_t)(int64_t)qasm_run(p, s, NULL, 0u),
                     (uint64_t)(int64_t)QASM_ERR_CLBITS);
    QT_EXPECT_EQ_U64((uint64_t)(int64_t)qasm_run(p, s, clbits, 1u),
                     (uint64_t)(int64_t)QASM_ERR_CLBITS);
    QT_EXPECT_EQ_U64((uint64_t)(int64_t)qasm_run(p, s, clbits, sizeof clbits),
                     (uint64_t)(int64_t)QASM_OK);

    qsim_free(s);
    qasm_free(p);
}

/* A register wider than the program is allowed: the extra qubits stay in |0>. */
static void test_wider_register(void)
{
    qasm_program *p = PARSE(HDR "qreg q[2];\nh q[0];\ncx q[0],q[1];\n");
    QT_ASSERT_TRUE(p != NULL);

    qsim_state *s = qsim_alloc(4u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(s != NULL);
    QT_EXPECT_EQ_U64((uint64_t)(int64_t)qasm_run(p, s, NULL, 0u),
                     (uint64_t)(int64_t)QASM_OK);

    QT_EXPECT_NEAR(qsim_probability(s, 0u), 0.5, TOL);
    QT_EXPECT_NEAR(qsim_probability(s, 3u), 0.5, TOL);
    QT_EXPECT_NEAR(qsim_norm(s), 1.0, TOL);

    qsim_free(s);
    qasm_free(p);
}

/* The same program run twice against a reset register gives the same state:
 * nothing in the parse or the run depends on hidden mutable state. */
static void test_repeatable(void)
{
    qasm_program *p = PARSE(HDR "qreg q[3];\nh q[0];\ncx q[0],q[1];\n"
                                "rx(0.83) q[2];\ncu3(0.1,0.2,0.3) q[2],q[0];\n");
    QT_ASSERT_TRUE(p != NULL);

    qsim_state *a = qsim_alloc(3u, QSIM_MEM_AUTO);
    qsim_state *b = qsim_alloc(3u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(a != NULL && b != NULL);

    (void)qasm_run(p, a, NULL, 0u);
    (void)qasm_run(p, b, NULL, 0u);
    (void)qasm_run(p, b, NULL, 0u); /* twice on the same register: different */
    qsim_reset(b);
    (void)qasm_run(p, b, NULL, 0u);

    QT_EXPECT_AMPLITUDES(qsim_re(a), qsim_im(a), qsim_re(b), qsim_im(b), 8u, 0.0);

    qsim_free(a);
    qsim_free(b);
    qasm_free(p);
}

int main(void)
{
    QT_RUN(test_bell);
    QT_RUN(test_ghz);
    QT_RUN(test_broadcast_state);
    QT_RUN(test_dispatch);
    QT_RUN(test_cswap_truth_table);
    QT_RUN(test_measure_writes_clbits);
    QT_RUN(test_conditional_execution);
    QT_RUN(test_conditional_multibit);
    QT_RUN(test_condition_bit_order);
    QT_RUN(test_reset);
    QT_RUN(test_run_errors);
    QT_RUN(test_wider_register);
    QT_RUN(test_repeatable);
    return qt_summary("test_qasm_run");
}
