/*
 * test_qcl.c - the interpreter: classical semantics, quantum registers, errors.
 *
 * Split the way the language is: what a program computes without touching a
 * qubit, what it does to the register, and what it refuses to do. The first is
 * the largest part and the cheapest to check, because a wrong loop or a wrong
 * scope is visible in printed output without a state vector anywhere near it.
 *
 * Output is captured through the callback rather than printed, so a case asserts
 * on exactly the lines a program produced, in order.
 */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "qcl.h"
#include "qsim.h"
#include "qtest.h"

#define MAX_LINES 64
#define MAX_LINE 512

typedef struct {
    char lines[MAX_LINES][MAX_LINE];
    unsigned n;
} capture;

static void collect(void *ctx, const char *line)
{
    capture *c = ctx;

    if (c->n < MAX_LINES) {
        (void)snprintf(c->lines[c->n], MAX_LINE, "%s", line);
        c->n++;
    }
}

/* Parses and runs, returning 0 on success. `qubits` of 0 runs without a
 * register, which a purely classical program should not need. */
static int run(const char *src, unsigned qubits, capture *out, qcl_error *err)
{
    memset(out, 0, sizeof *out);
    memset(err, 0, sizeof *err);

    qcl_program *p = qcl_parse(src, strlen(src), err);
    if (p == NULL) {
        return -1;
    }

    qsim_state *s = NULL;
    if (qubits > 0u) {
        s = qsim_alloc(qubits, QSIM_MEM_AUTO);
        if (s == NULL) {
            qcl_free(p);
            return -2;
        }
        qsim_seed(s, 12345u);
    }

    const qcl_status status = qcl_run(p, s, collect, out, err);

    qcl_free(p);
    if (s != NULL) {
        qsim_free(s);
    }
    return status == QCL_OK ? 0 : 1;
}

/* Runs and keeps the register, for cases that assert on amplitudes. */
static qsim_state *run_state(const char *src, unsigned qubits, capture *out,
                             qcl_error *err, int line)
{
    memset(out, 0, sizeof *out);
    memset(err, 0, sizeof *err);

    qcl_program *p = qcl_parse(src, strlen(src), err);
    if (p == NULL) {
        qt_fail(__FILE__, line, "parse failed at %d:%d: %s", err->line,
                err->column, err->message);
        return NULL;
    }

    qsim_state *s = qsim_alloc(qubits, QSIM_MEM_AUTO);
    if (s == NULL) {
        qcl_free(p);
        return NULL;
    }
    qsim_seed(s, 12345u);

    const qcl_status status = qcl_run(p, s, collect, out, err);
    qcl_free(p);

    if (status != QCL_OK) {
        qt_fail(__FILE__, line, "run failed at %d:%d: %s", err->line, err->column,
                err->message);
        qsim_free(s);
        return NULL;
    }
    return s;
}

static void expect_output(const capture *c, unsigned index, const char *want,
                          int line)
{
    if (index >= c->n) {
        qt_fail(__FILE__, line, "expected a line %u (\"%s\"), only %u printed",
                index, want, c->n);
        return;
    }
    if (strcmp(c->lines[index], want) != 0) {
        qt_fail(__FILE__, line, "line %u is \"%s\", want \"%s\"", index,
                c->lines[index], want);
    }
}

#define EXPECT_LINE(c, i, want) expect_output(&(c), (i), (want), __LINE__)

/* -- classical ------------------------------------------------------------- */

static void test_arithmetic(void)
{
    capture out;
    qcl_error err;

    QT_ASSERT_EQ_U64((uint64_t)(int64_t)run(
        "print 1 + 2 * 3;\n"
        "print (1 + 2) * 3;\n"
        "print 7 / 2;\n"        /* integer division */
        "print 7.0 / 2;\n"
        "print 7 % 3;\n"
        "print 2 ^ 10;\n"
        "print -2 ^ 2;\n"       /* ^ binds tighter than unary minus */
        "print 1 - 2 - 3;\n"    /* left associative */
        "print 2 ^ 3 ^ 2;\n",   /* right associative */
        0u, &out, &err), 0u);

    EXPECT_LINE(out, 0, "7");
    EXPECT_LINE(out, 1, "9");
    EXPECT_LINE(out, 2, "3");
    EXPECT_LINE(out, 3, "3.5");
    EXPECT_LINE(out, 4, "1");
    EXPECT_LINE(out, 5, "1024");
    EXPECT_LINE(out, 6, "-4");
    EXPECT_LINE(out, 7, "-4");
    EXPECT_LINE(out, 8, "512");
}

static void test_types_and_strings(void)
{
    capture out;
    qcl_error err;

    QT_ASSERT_EQ_U64((uint64_t)(int64_t)run(
        "int i = 42;\n"
        "real r = 1.5;\n"
        "boolean b = true;\n"
        "string s = \"hello\";\n"
        "print i, r, b, s;\n"
        "print i > 40 and b;\n"
        "print i > 40 and not b;\n"
        "print s == \"hello\";\n"
        "real converted = 3;\n"   /* int literal into a real */
        "print converted;\n",
        0u, &out, &err), 0u);

    EXPECT_LINE(out, 0, "42 1.5 true hello");
    EXPECT_LINE(out, 1, "true");
    EXPECT_LINE(out, 2, "false");
    EXPECT_LINE(out, 3, "true");
    EXPECT_LINE(out, 4, "3");
}

static void test_control_flow(void)
{
    capture out;
    qcl_error err;

    QT_ASSERT_EQ_U64((uint64_t)(int64_t)run(
        "int total = 0;\n"
        "for i = 1 to 5 { total = total + i; }\n"
        "print total;\n"
        "int evens = 0;\n"
        "for i = 0 to 10 step 2 { evens = evens + 1; }\n"
        "print evens;\n"
        "int down = 0;\n"
        "for i = 3 to 1 step -1 { down = down * 10 + i; }\n"
        "print down;\n"
        "int n = 0;\n"
        "while (n < 4) { n = n + 1; }\n"
        "print n;\n"
        "int u = 10;\n"
        "until (u <= 7) { u = u - 1; }\n"
        "print u;\n"
        "if (n == 4) { print \"four\"; } else { print \"not four\"; }\n",
        0u, &out, &err), 0u);

    EXPECT_LINE(out, 0, "15");
    EXPECT_LINE(out, 1, "6");
    EXPECT_LINE(out, 2, "321");
    EXPECT_LINE(out, 3, "4");
    EXPECT_LINE(out, 4, "7");
    EXPECT_LINE(out, 5, "four");
}

/* `until` tests after the body, so it runs at least once even when the
 * condition is already true. */
static void test_until_runs_once(void)
{
    capture out;
    qcl_error err;

    QT_ASSERT_EQ_U64((uint64_t)(int64_t)run(
        "int n = 0;\n"
        "until (true) { n = n + 1; }\n"
        "print n;\n",
        0u, &out, &err), 0u);
    EXPECT_LINE(out, 0, "1");
}

static void test_functions(void)
{
    capture out;
    qcl_error err;

    QT_ASSERT_EQ_U64((uint64_t)(int64_t)run(
        "int function fact(int n) {\n"
        "  if (n <= 1) { return 1; }\n"
        "  return n * fact(n - 1);\n"
        "}\n"
        "int function fib(int n) {\n"
        "  if (n < 2) { return n; }\n"
        "  return fib(n - 1) + fib(n - 2);\n"
        "}\n"
        "print fact(6);\n"
        "print fib(12);\n"
        "real function half(real x) { return x / 2; }\n"
        "print half(7);\n",
        0u, &out, &err), 0u);

    EXPECT_LINE(out, 0, "720");
    EXPECT_LINE(out, 1, "144");
    EXPECT_LINE(out, 2, "3.5");
}

/* A routine sees its arguments and nothing else, and an inner declaration
 * shadows an outer one without disturbing it. */
static void test_scoping(void)
{
    capture out;
    qcl_error err;

    QT_ASSERT_EQ_U64((uint64_t)(int64_t)run(
        "int x = 1;\n"
        "{ int x = 2; print x; }\n"
        "print x;\n"
        "procedure touch(int x) { x = 99; }\n"
        "touch(x);\n"
        "print x;\n",
        0u, &out, &err), 0u);

    EXPECT_LINE(out, 0, "2");
    EXPECT_LINE(out, 1, "1");
    EXPECT_LINE(out, 2, "1");
}

/* -- quantum --------------------------------------------------------------- */

static void test_superposition(void)
{
    capture out;
    qcl_error err;

    /* H over a whole register is one statement, which is the point of QCL's
     * rule that a single-qubit gate applies to every qubit of its argument. */
    qsim_state *s = run_state("qureg q[3];\nH(q);\n", 3u, &out, &err, __LINE__);
    QT_ASSERT_TRUE(s != NULL);

    for (uint64_t i = 0; i < 8u; ++i) {
        QT_EXPECT_NEAR(qsim_probability(s, i), 0.125, 1e-6);
    }
    qsim_free(s);
}

static void test_bell_pair(void)
{
    capture out;
    qcl_error err;

    /* CNot takes the target first and the control second, as QCL does. */
    qsim_state *s = run_state("qureg q[2];\nH(q[0]);\nCNot(q[1], q[0]);\n", 2u,
                              &out, &err, __LINE__);
    QT_ASSERT_TRUE(s != NULL);

    QT_EXPECT_NEAR(qsim_probability(s, 0u), 0.5, 1e-6);
    QT_EXPECT_NEAR(qsim_probability(s, 3u), 0.5, 1e-6);
    QT_EXPECT_NEAR(qsim_probability(s, 1u), 0.0, 1e-6);
    QT_EXPECT_NEAR(qsim_probability(s, 2u), 0.0, 1e-6);
    qsim_free(s);
}

static void test_slicing_and_concatenation(void)
{
    capture out;
    qcl_error err;

    /* q[1..2] and a & b are values, so a gate takes them without knowing how
     * they were built. */
    qsim_state *s = run_state(
        "qureg q[4];\n"
        "qureg top = q[2..3];\n"
        "X(top);\n"
        "qureg mixed = q[0] & q[3];\n"
        "print mixed;\n",
        4u, &out, &err, __LINE__);
    QT_ASSERT_TRUE(s != NULL);

    QT_EXPECT_NEAR(qsim_probability(s, 12u), 1.0, 1e-6); /* qubits 2 and 3 set */
    EXPECT_LINE(out, 0, "qureg[2]: 0 3");
    qsim_free(s);
}

static void test_measure_and_reset(void)
{
    capture out;
    qcl_error err;

    /* Bit i of the measured value is qubit i, little-endian like the rest of
     * the project. */
    qsim_state *s = run_state(
        "qureg q[3];\n"
        "int m = 0;\n"
        "X(q[0]);\n"
        "X(q[2]);\n"
        "measure q, m;\n"
        "print m;\n"
        "reset q;\n"
        "measure q, m;\n"
        "print m;\n",
        3u, &out, &err, __LINE__);
    QT_ASSERT_TRUE(s != NULL);

    EXPECT_LINE(out, 0, "5");
    EXPECT_LINE(out, 1, "0");
    qsim_free(s);
}

static void test_toffoli_and_swap(void)
{
    capture out;
    qcl_error err;

    qsim_state *s = run_state(
        "qureg q[3];\n"
        "X(q[0]);\n"
        "X(q[1]);\n"
        "Toffoli(q[2], q[0], q[1]);\n"
        "Swap(q[0], q[2]);\n",
        3u, &out, &err, __LINE__);
    QT_ASSERT_TRUE(s != NULL);

    /* All three were set, and the swap exchanged two of them, so nothing moves. */
    QT_EXPECT_NEAR(qsim_probability(s, 7u), 1.0, 1e-6);
    qsim_free(s);
}

/* A loop over a register, which is where the classical and quantum halves of
 * the language actually meet. */
static void test_loop_over_register(void)
{
    capture out;
    qcl_error err;

    qsim_state *s = run_state(
        "qureg q[4];\n"
        "H(q[0]);\n"
        "for i = 0 to 2 { CNot(q[i + 1], q[i]); }\n",
        4u, &out, &err, __LINE__);
    QT_ASSERT_TRUE(s != NULL);

    QT_EXPECT_NEAR(qsim_probability(s, 0u), 0.5, 1e-6);
    QT_EXPECT_NEAR(qsim_probability(s, 15u), 0.5, 1e-6);
    qsim_free(s);
}

/* A user routine taking a register, which is how a program factors. */
static void test_routine_with_register(void)
{
    capture out;
    qcl_error err;

    qsim_state *s = run_state(
        "procedure ghz(qureg r) {\n"
        "  H(r[0]);\n"
        "  for i = 0 to 2 { CNot(r[i + 1], r[i]); }\n"
        "}\n"
        "qureg q[4];\n"
        "ghz(q);\n",
        4u, &out, &err, __LINE__);
    QT_ASSERT_TRUE(s != NULL);

    QT_EXPECT_NEAR(qsim_probability(s, 0u), 0.5, 1e-6);
    QT_EXPECT_NEAR(qsim_probability(s, 15u), 0.5, 1e-6);
    qsim_free(s);
}

/* Registers declared inside a scope give their qubits back when it ends, so a
 * loop that allocates does not run out. */
static void test_qubits_are_recycled(void)
{
    capture out;
    qcl_error err;

    QT_ASSERT_EQ_U64((uint64_t)(int64_t)run(
        "for i = 1 to 20 {\n"
        "  qureg scratch[3];\n"
        "  H(scratch);\n"
        "}\n"
        "print \"done\";\n",
        4u, &out, &err), 0u);
    EXPECT_LINE(out, 0, "done");
}

/* -- what it refuses ------------------------------------------------------- */

static void expect_rejected(const char *src, unsigned qubits, const char *fragment,
                            int line)
{
    capture out;
    qcl_error err;

    const int rc = run(src, qubits, &out, &err);
    if (rc == 0) {
        qt_fail(__FILE__, line, "expected a rejection (\"%s\")", fragment);
        return;
    }
    if (err.message[0] == '\0') {
        qt_fail(__FILE__, line, "rejected without a message (\"%s\")", fragment);
        return;
    }
    if (strstr(err.message, fragment) == NULL) {
        qt_fail(__FILE__, line, "message \"%s\" does not mention \"%s\"",
                err.message, fragment);
    }
    if (err.line < 1) {
        qt_fail(__FILE__, line, "\"%s\" has no line number", err.message);
    }
}

#define REJECT(src, qubits, fragment) \
    expect_rejected((src), (qubits), (fragment), __LINE__)

static void test_rejections(void)
{
    REJECT("print nope;\n", 0u, "'nope' is not defined");
    REJECT("int i = 1\n", 0u, "expected ';'");
    REJECT("qureg q[2];\nX(q[5]);\n", 2u, "outside a register");
    REJECT("qureg q[40];\n", 4u, "no room");
    REJECT("H(q);\n", 2u, "'q' is not defined");
    REJECT("const int i = 1;\ni = 2;\n", 0u, "constant");
    REJECT("int i = 1;\nint i = 2;\n", 0u, "already declared");
    REJECT("qureg q[2];\nCNot(q[0], q[0]);\n", 2u, "twice at once");
    REJECT("print 1 / 0;\n", 0u, "division by zero");
    REJECT("print sqrt(0 - 1);\n", 0u, "sqrt of a negative");
    REJECT("int function f(int n) { return f(n); }\nprint f(1);\n", 0u,
           "recursion deeper");
    REJECT("qureg q[2];\nH(q, q);\n", 2u, "takes 1 argument");
    REJECT("print 1 +;\n", 0u, "expected a value");
    REJECT("{ int i = 1;\n", 0u, "never closed");
    REJECT("qureg q[2];\n!H(q);\n", 2u, "operation trace");
    REJECT("qureg q[2];\n", 0u, "without a register");
}

/* -- the examples --------------------------------------------------------- */

/*
 * The programs in examples/ are run from where they live, so a broken example
 * fails a suite rather than being discovered by whoever tries it.
 */
static void run_example(const char *name, unsigned qubits, capture *out, int line)
{
    char path[512];
    (void)snprintf(path, sizeof path, "%s/%s", QCL_EXAMPLES_DIR, name);

    FILE *f = fopen(path, "rb");
    if (f == NULL) {
        qt_fail(__FILE__, line, "cannot open %s", path);
        return;
    }
    if (fseek(f, 0, SEEK_END) != 0) {
        (void)fclose(f);
        return;
    }
    const long size = ftell(f);
    rewind(f);
    if (size < 0) {
        (void)fclose(f);
        return;
    }

    char *text = malloc((size_t)size + 1u);
    if (text == NULL) {
        (void)fclose(f);
        return;
    }
    const size_t len = fread(text, 1u, (size_t)size, f);
    (void)fclose(f);
    text[len] = '\0';

    qcl_error err;
    memset(&err, 0, sizeof err);
    memset(out, 0, sizeof *out);

    qcl_program *p = qcl_parse(text, len, &err);
    free(text);
    if (p == NULL) {
        qt_fail(__FILE__, line, "%s: parse failed at %d:%d: %s", name, err.line,
                err.column, err.message);
        return;
    }

    qsim_state *s = qsim_alloc(qubits, QSIM_MEM_AUTO);
    if (s == NULL) {
        qcl_free(p);
        qt_fail(__FILE__, line, "%s: allocation failed", name);
        return;
    }
    qsim_seed(s, 4242u);

    if (qcl_run(p, s, collect, out, &err) != QCL_OK) {
        qt_fail(__FILE__, line, "%s: run failed at %d:%d: %s", name, err.line,
                err.column, err.message);
    }
    qcl_free(p);
    qsim_free(s);
}

static void test_example_ghz(void)
{
    capture out;
    run_example("ghz.qcl", 6u, &out, __LINE__);

    /* Whatever the measurement gave, the qubits must have agreed. */
    QT_ASSERT_TRUE(out.n >= 3u);
    EXPECT_LINE(out, out.n - 1u, "every qubit agreed: true");
}

static void test_example_deutsch(void)
{
    capture out;
    run_example("deutsch.qcl", 4u, &out, __LINE__);

    /* Constant reads 0 and balanced reads 1, in one query each. */
    QT_ASSERT_EQ_U64(out.n, 2u);
    EXPECT_LINE(out, 0, "balanced = false -> measured 0");
    EXPECT_LINE(out, 1, "balanced = true -> measured 1");
}

int main(void)
{
    QT_RUN(test_arithmetic);
    QT_RUN(test_types_and_strings);
    QT_RUN(test_control_flow);
    QT_RUN(test_until_runs_once);
    QT_RUN(test_functions);
    QT_RUN(test_scoping);
    QT_RUN(test_superposition);
    QT_RUN(test_bell_pair);
    QT_RUN(test_slicing_and_concatenation);
    QT_RUN(test_measure_and_reset);
    QT_RUN(test_toffoli_and_swap);
    QT_RUN(test_loop_over_register);
    QT_RUN(test_routine_with_register);
    QT_RUN(test_qubits_are_recycled);
    QT_RUN(test_rejections);
    QT_RUN(test_example_ghz);
    QT_RUN(test_example_deutsch);
    return qt_summary("test_qcl");
}
