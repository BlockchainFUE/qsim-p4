/*
 * test_qasm_errors.c - every way a program can be rejected.
 *
 * The parser is the only part of this project that consumes something a person
 * wrote, so its failure behaviour is a feature, not an edge case: it must return
 * NULL rather than abort, it must point at the right line, and the message must
 * name what is actually wrong. Each case below pins all three.
 *
 * Under -DQSIM_SANITIZE=ON this doubles as the leak test for the error paths:
 * every one of these parses allocates a token array and a program before
 * failing somewhere in the middle.
 */

#include <stdio.h>
#include <string.h>

#include "qasm.h"
#include "qtest.h"

#define HDR "OPENQASM 2.0;\ninclude \"qelib1.inc\";\n"

/* Lines 1 and 2 are the header, 3 and 4 the registers, so every case below puts
 * its mistake on line 5. */
#define PRE HDR "qreg q[2];\ncreg c[2];\n"
#define PRE_LINE 5

static void expect_rejected(const char *src, int line, const char *fragment,
                            int at_line)
{
    qasm_error err;
    memset(&err, 0, sizeof err);

    qasm_program *p = qasm_parse(src, strlen(src), &err);
    if (p != NULL) {
        qt_fail(__FILE__, line, "expected a rejection, got a program (\"%s\")",
                fragment);
        qasm_free(p);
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
    if (at_line != 0 && err.line != at_line) {
        qt_fail(__FILE__, line, "\"%s\" reported at line %d, want %d", err.message,
                err.line, at_line);
    }
    if (err.line != 0 && err.column < 1) {
        qt_fail(__FILE__, line, "\"%s\" has no column", err.message);
    }
}

#define REJECT(src, fragment, at_line) \
    expect_rejected((src), __LINE__, (fragment), (at_line))

/* -- the header ----------------------------------------------------------- */

static void test_header(void)
{
    REJECT("qreg q[1];\n", "OPENQASM", 1);
    REJECT("OPENQASM 3.0;\nqreg q[1];\n", "OpenQASM 2.0", 1);
    REJECT("OPENQASM 2.0\nqreg q[1];\n", "expected ';'", 2);
    REJECT(HDR "OPENQASM 2.0;\n", "only appear once", 3);
    REJECT("", "OPENQASM", 1);
}

static void test_include(void)
{
    REJECT("OPENQASM 2.0;\ninclude \"other.inc\";\nqreg q[1];\n", "qelib1.inc", 2);
    /* An unquoted file name fails in the lexer, at the '.', before the parser
     * ever sees an include: the position is right and the message is honest,
     * which is as much as a tokeniser can offer. */
    REJECT("OPENQASM 2.0;\ninclude qelib1.inc;\nqreg q[1];\n", "unexpected character",
           2);
    REJECT("OPENQASM 2.0;\ninclude 7;\nqreg q[1];\n", "file name", 2);
}

/* -- registers ------------------------------------------------------------ */

static void test_registers(void)
{
    REJECT(PRE "h r[0];\n", "unknown quantum register", PRE_LINE);
    REJECT(PRE "h q[2];\n", "out of range", PRE_LINE);
    REJECT(PRE "h c[0];\n", "classical register", PRE_LINE);
    REJECT(PRE "measure q[0] -> d[0];\n", "unknown classical register", PRE_LINE);
    REJECT(PRE "measure q[0] -> c[7];\n", "out of range", PRE_LINE);
    REJECT(HDR "qreg q[2];\nqreg q[2];\n", "already declared", 4);
    REJECT(HDR "qreg q[2];\ncreg q[2];\n", "already declared", 4);
    REJECT(HDR "qreg q[0];\n", "at least one bit", 3);
    REJECT(HDR "qreg q[31];\n", "more than the 30", 3);
    REJECT(HDR "creg c[65];\n", "at most 64", 3);
    REJECT(HDR "qreg q;\n", "expected '['", 3);
}

static void test_too_many_registers(void)
{
    char src[512];
    size_t off = (size_t)snprintf(src, sizeof src, "%s", HDR);

    for (unsigned i = 0; i < QASM_MAX_REGS + 1u; ++i) {
        off += (size_t)snprintf(src + off, sizeof src - off, "qreg q%u[1];\n", i);
    }
    REJECT(src, "more than 8 quantum registers", 0);
}

/* -- gate calls ----------------------------------------------------------- */

static void test_gate_calls(void)
{
    REJECT(PRE "foo q[0];\n", "unknown gate 'foo'", PRE_LINE);
    REJECT(PRE "rx q[0];\n", "1 parameter(s) and 1 qubit(s), 0 and 1 given",
           PRE_LINE);
    REJECT(PRE "h(0.5) q[0];\n", "0 parameter(s) and 1 qubit(s), 1 and 1 given",
           PRE_LINE);
    REJECT(PRE "cx q[0];\n", "0 parameter(s) and 2 qubit(s), 0 and 1 given",
           PRE_LINE);
    REJECT(PRE "cx q[0],q[0];\n", "appears twice", PRE_LINE);
    REJECT(PRE "h q[0]\n", "expected ';'", 6);
    REJECT(PRE "h;\n", "expected a qubit", PRE_LINE);
    REJECT(HDR "qreg a[2];\nqreg b[3];\ncx a,b;\n", "same size", 5);
    REJECT(PRE "swap q,q;\n", "appears twice", PRE_LINE);
}

static void test_measure_and_reset(void)
{
    REJECT(PRE "measure q -> c[0];\n", "measure needs", PRE_LINE);
    REJECT(HDR "qreg q[2];\ncreg c[1];\nmeasure q -> c;\n", "same size", 5);
    REJECT(PRE "measure q[0] c[0];\n", "expected '->'", PRE_LINE);
    REJECT(PRE "reset r[0];\n", "unknown quantum register", PRE_LINE);
    REJECT(PRE "barrier r;\n", "unknown quantum register", PRE_LINE);
}

/* -- expressions ---------------------------------------------------------- */

static void test_expression_errors(void)
{
    REJECT(PRE "rx(1/0) q[0];\n", "division by zero", PRE_LINE);
    REJECT(PRE "rx(ln(0)) q[0];\n", "ln of a non-positive", PRE_LINE);
    REJECT(PRE "rx(sqrt(0-1)) q[0];\n", "sqrt of a negative", PRE_LINE);
    REJECT(PRE "rx(theta) q[0];\n", "unknown name 'theta'", PRE_LINE);
    REJECT(PRE "rx(1+) q[0];\n", "expected a number", PRE_LINE);
    REJECT(PRE "rx((1) q[0];\n", "expected ')'", PRE_LINE);
    REJECT(PRE "rx(sin 1) q[0];\n", "expected '('", PRE_LINE);
}

/* -- gate declarations ---------------------------------------------------- */

static void test_gate_declarations(void)
{
    REJECT(PRE "gate g a { measure a -> c[0]; }\n", "not allowed inside a gate body",
           PRE_LINE);
    REJECT(PRE "gate g a { reset a; }\n", "not allowed inside a gate body", PRE_LINE);
    REJECT(PRE "gate g a { if (c == 1) x a; }\n", "not allowed inside a gate body",
           PRE_LINE);
    REJECT(PRE "gate g a { x a[0]; }\n", "cannot be indexed", PRE_LINE);
    REJECT(PRE "gate g a { x b; }\n", "unknown qubit 'b'", PRE_LINE);
    REJECT(PRE "gate g a { rx(t) a; }\n", "unknown name 't'", PRE_LINE);
    REJECT(PRE "gate g a,a { x a; }\n", "declared twice in gate", PRE_LINE);
    REJECT(PRE "gate g(t) t { x t; }\n", "declared twice in gate", PRE_LINE);
    REJECT(PRE "gate g a { x a; }\ngate g b { x b; }\n", "declared twice", 6);
    REJECT(PRE "gate g a { x a;\n", "never closed", PRE_LINE);
    REJECT(PRE "gate g a { nope a; }\n", "unknown gate 'nope'", PRE_LINE);
    REJECT(PRE "gate g a { g a; }\n", "unknown gate 'g'", PRE_LINE);
    REJECT(PRE "gate g a { cx a,a; }\n", "appears twice", PRE_LINE);
    REJECT(PRE "gate g(t) a { rx(t) a; }\ng q[0];\n", "1 parameter(s) and 1 qubit",
           6);
    REJECT(PRE "opaque mystery a;\nmystery q[0];\n", "opaque", 6);
}

/* The nesting limit is reachable only through a chain of declarations, since a
 * gate cannot call itself or anything declared after it. */
static void test_gate_depth(void)
{
    char src[2048];
    size_t off = (size_t)snprintf(src, sizeof src,
                                  "%sqreg q[1];\ngate g0 a { x a; }\n", HDR);

    for (unsigned i = 1; i <= QASM_MAX_GATE_DEPTH + 1u; ++i) {
        off += (size_t)snprintf(src + off, sizeof src - off,
                                "gate g%u a { g%u a; }\n", i, i - 1u);
    }
    off += (size_t)snprintf(src + off, sizeof src - off, "g%u q[0];\n",
                            QASM_MAX_GATE_DEPTH + 1u);

    REJECT(src, "nested deeper", 0);
}

/* -- conditions ----------------------------------------------------------- */

static void test_conditions(void)
{
    REJECT(PRE "if (d == 1) x q[0];\n", "unknown classical register", PRE_LINE);
    REJECT(PRE "if (c == 1) if (c == 2) x q[0];\n", "cannot be nested", PRE_LINE);
    REJECT(PRE "if (c == 1) qreg r[1];\n", "only a gate call", PRE_LINE);
    REJECT(PRE "if (c == 1) barrier q;\n", "only a gate call", PRE_LINE);
    REJECT(PRE "if (c) x q[0];\n", "expected '=='", PRE_LINE);
    REJECT(PRE "if (c == q) x q[0];\n", "expected an integer", PRE_LINE);
}

/* -- structural ----------------------------------------------------------- */

static void test_structure(void)
{
    REJECT(PRE "}\n", "expected a statement", PRE_LINE);
    REJECT(PRE "x q[0];\n}\n", "expected a statement", 6);
    REJECT(PRE "h q[0][1];\n", "expected ';'", PRE_LINE);
}

/* A rejected parse must not need an error struct to stay safe. */
static void test_null_error(void)
{
    QT_EXPECT_TRUE(qasm_parse(PRE "foo q[0];\n", strlen(PRE "foo q[0];\n"), NULL)
                   == NULL);
}

int main(void)
{
    QT_RUN(test_header);
    QT_RUN(test_include);
    QT_RUN(test_registers);
    QT_RUN(test_too_many_registers);
    QT_RUN(test_gate_calls);
    QT_RUN(test_measure_and_reset);
    QT_RUN(test_expression_errors);
    QT_RUN(test_gate_declarations);
    QT_RUN(test_gate_depth);
    QT_RUN(test_conditions);
    QT_RUN(test_structure);
    QT_RUN(test_null_error);
    return qt_summary("test_qasm_errors");
}
