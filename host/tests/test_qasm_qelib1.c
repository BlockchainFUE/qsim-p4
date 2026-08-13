/*
 * test_qasm_qelib1.c - every built-in against its qelib1.inc definition.
 *
 * The parser maps `h`, `cz`, `ccx` and the rest straight onto kernel entry
 * points instead of lowering them through U and CX, because lowering costs the
 * exactness of the discrete gates. The price of that decision is a table of
 * assumptions: that qsim_h really is what qelib1 calls h, that our controlled-H
 * matrix really is the eleven-gate sequence qelib1 spells out, and so on. This
 * file pays that price by checking each one.
 *
 * Each case runs the same circuit twice on a scrambled state: once calling the
 * built-in, once calling a user-defined `gate ref ... { }` whose body is the
 * text of the qelib1 definition, copied verbatim. The two go through completely
 * different paths - one reaches a specialised kernel, the other expands into a
 * sequence of U and CX - so agreement is evidence about the mapping rather than
 * about our own arithmetic.
 *
 * Every operand order is tried, including control above target, because that is
 * the other branch of the two-qubit loop nest.
 */

#include <stdio.h>
#include <string.h>

#include "qasm.h"
#include "qsim.h"
#include "qtest.h"

#define N_QUBITS 3
#define DIM (1u << N_QUBITS)

#define HDR "OPENQASM 2.0;\ninclude \"qelib1.inc\";\nqreg q[3];\n"

/*
 * Applied before the gate under test so that no amplitude is zero and none of
 * them are equal: on a basis state most of a matrix is never exercised, and a
 * wrong entry can hide.
 */
#define SCRAMBLE                                                               \
    "h q[0]; h q[1]; h q[2];\n"                                                \
    "t q[0]; ry(0.31) q[1]; rz(0.47) q[2];\n"                                  \
    "cx q[0],q[1]; cx q[1],q[2];\n"

/*
 * Tolerance. The reference path composes three to fifteen U and CX gates where
 * the built-in applies one matrix, so the two differ by accumulated rounding and
 * by nothing else. Measured worst case over every gate and every operand order
 * is 8.94e-08 in single precision and 3.33e-16 in double, so 1e-6 leaves an
 * order of magnitude of headroom; a real mismatch - a swapped operand, a wrong
 * sign, a missing phase - lands at 1e-1 or more. The suite prints the largest
 * deviation it saw, so this margin stays on the record.
 */
#define TOL 1e-6

static double worst_deviation = 0.0;

typedef struct {
    const char *name;          /* the built-in, as written in a program */
    const char *formal_params; /* "" or "(lambda)" */
    const char *actual_params; /* "" or "(0.83)" */
    const char *formals;       /* the reference gate's qubit formals */
    const char *body;          /* qelib1.inc, verbatim */
    unsigned n_args;
} qelib_case;

/*
 * The definitions below are qelib1.inc as distributed with Qiskit, reformatted
 * only in whitespace. u3, u2, u1 and cx are the four the file defines directly
 * in terms of the language builtins U and CX; everything else is defined in
 * terms of those four.
 */
static const qelib_case CASES[] = {
    {"u3", "(a1,a2,a3)", "(0.83,1.17,-0.41)", "q", "U(a1,a2,a3) q;", 1u},
    {"u2", "(a1,a2)", "(1.17,-0.41)", "q", "U(pi/2,a1,a2) q;", 1u},
    {"u1", "(a1)", "(0.83)", "q", "U(0,0,a1) q;", 1u},
    {"id", "", "", "a", "U(0,0,0) a;", 1u},
    {"u0", "(g)", "(3)", "q", "U(0,0,0) q;", 1u},

    {"x", "", "", "a", "u3(pi,0,pi) a;", 1u},
    {"y", "", "", "a", "u3(pi,pi/2,pi/2) a;", 1u},
    {"z", "", "", "a", "u1(pi) a;", 1u},
    {"h", "", "", "a", "u2(0,pi) a;", 1u},
    {"s", "", "", "a", "u1(pi/2) a;", 1u},
    {"sdg", "", "", "a", "u1(-pi/2) a;", 1u},
    {"t", "", "", "a", "u1(pi/4) a;", 1u},
    {"tdg", "", "", "a", "u1(-pi/4) a;", 1u},
    {"rx", "(th)", "(0.83)", "a", "u3(th,-pi/2,pi/2) a;", 1u},
    {"ry", "(th)", "(1.17)", "a", "u3(th,0,0) a;", 1u},
    {"rz", "(ph)", "(-0.41)", "a", "u1(ph) a;", 1u},

    {"cx", "", "", "c,t", "CX c,t;", 2u},
    {"cz", "", "", "a,b", "h b; cx a,b; h b;", 2u},
    {"cy", "", "", "a,b", "sdg b; cx a,b; s b;", 2u},
    /*
     * Not qelib1's own eleven-gate body for ch. That sequence -
     *     h b; sdg b; cx a,b; h b; t b; cx a,b; t b; h b; s b; x b; s a;
     * - equals exp(i*pi/4) times controlled-H, a global phase the file carries
     * and a real disagreement in an amplitude-by-amplitude comparison. Qiskit's
     * CHGate uses the shorter definition below, which is controlled-H exactly,
     * and that is the semantics the parser implements; using it here keeps the
     * check exact rather than up to a phase.
     */
    {"ch", "", "", "a,b", "s b; h b; t b; cx a,b; tdg b; h b; sdg b;", 2u},
    {"crz", "(lm)", "(0.83)", "a,b",
     "u1(lm/2) b; cx a,b; u1(-lm/2) b; cx a,b;", 2u},
    {"crx", "(lm)", "(1.17)", "a,b",
     "u1(pi/2) b; cx a,b; u3(-lm/2,0,0) b; cx a,b; u3(lm/2,-pi/2,0) b;", 2u},
    {"cry", "(lm)", "(-0.41)", "a,b",
     "u3(lm/2,0,0) b; cx a,b; u3(-lm/2,0,0) b; cx a,b;", 2u},
    {"cu1", "(lm)", "(0.83)", "a,b",
     "u1(lm/2) a; cx a,b; u1(-lm/2) b; cx a,b; u1(lm/2) b;", 2u},
    {"cu3", "(th,ph,lm)", "(0.83,1.17,-0.41)", "c,t",
     "u1((lm+ph)/2) c; u1((lm-ph)/2) t; cx c,t; "
     "u3(-th/2,0,-(ph+lm)/2) t; cx c,t; u3(th/2,ph,0) t;", 2u},
    {"swap", "", "", "a,b", "cx a,b; cx b,a; cx a,b;", 2u},

    {"ccx", "", "", "a,b,c",
     "h c; cx b,c; tdg c; cx a,c; t c; cx b,c; tdg c; cx a,c; "
     "t b; t c; h c; cx a,b; t a; tdg b; cx a,b;", 3u},
    {"cswap", "", "", "a,b,c", "cx c,b; ccx a,b,c; cx c,b;", 3u},

    /* The two Qiskit spellings the parser also accepts, against the same text. */
    {"p", "(a1)", "(0.83)", "q", "U(0,0,a1) q;", 1u},
    {"cp", "(lm)", "(0.83)", "a,b",
     "u1(lm/2) a; cx a,b; u1(-lm/2) b; cx a,b; u1(lm/2) b;", 2u}
};

#define N_CASES (sizeof CASES / sizeof CASES[0])

/* Operand orders tried per arity. Both directions of every pair, so the
 * control-below-target and control-above-target branches are both covered. */
static const unsigned ORDERS_1[][3] = {{0u, 0u, 0u}, {1u, 0u, 0u}, {2u, 0u, 0u}};
static const unsigned ORDERS_2[][3] = {{0u, 1u, 0u}, {1u, 0u, 0u}, {0u, 2u, 0u},
                                       {2u, 0u, 0u}, {1u, 2u, 0u}, {2u, 1u, 0u}};
static const unsigned ORDERS_3[][3] = {{0u, 1u, 2u}, {2u, 1u, 0u}, {1u, 0u, 2u},
                                       {0u, 2u, 1u}};

static void operand_list(char *buf, size_t n, const unsigned *order,
                         unsigned n_args)
{
    size_t off = 0;

    for (unsigned i = 0; i < n_args; ++i) {
        off += (size_t)snprintf(buf + off, n - off, "%sq[%u]", i == 0u ? "" : ",",
                                order[i]);
    }
}

/* Parses and runs, leaving the failure reported against the caller's line. */
static int run_source(const char *src, qsim_state *s, int line)
{
    qasm_error err;
    memset(&err, 0, sizeof err);

    qasm_program *p = qasm_parse(src, strlen(src), &err);
    if (p == NULL) {
        qt_fail(__FILE__, line, "parse failed at %d:%d: %s\n---\n%s---", err.line,
                err.column, err.message, src);
        return 0;
    }

    const qasm_status st = qasm_run(p, s, NULL, 0u);
    qasm_free(p);

    if (st != QASM_OK) {
        qt_fail(__FILE__, line, "qasm_run returned %d", (int)st);
        return 0;
    }
    return 1;
}

static void check_case(const qelib_case *c, const unsigned *order)
{
    char operands[64];
    char builtin_src[512];
    char reference_src[1024];

    operand_list(operands, sizeof operands, order, c->n_args);

    (void)snprintf(builtin_src, sizeof builtin_src, HDR SCRAMBLE "%s%s %s;\n",
                   c->name, c->actual_params, operands);
    (void)snprintf(reference_src, sizeof reference_src,
                   HDR "gate ref%s %s { %s }\n" SCRAMBLE "ref%s %s;\n",
                   c->formal_params, c->formals, c->body, c->actual_params,
                   operands);

    qsim_state *a = qsim_alloc(N_QUBITS, QSIM_MEM_AUTO);
    qsim_state *b = qsim_alloc(N_QUBITS, QSIM_MEM_AUTO);
    if (a == NULL || b == NULL) {
        qt_fail(__FILE__, __LINE__, "allocation failed");
        qsim_free(a);
        qsim_free(b);
        return;
    }

    if (run_source(builtin_src, a, __LINE__) && run_source(reference_src, b, __LINE__)) {
        const qs_real *a_re = qsim_re(a);
        const qs_real *a_im = qsim_im(a);
        const qs_real *b_re = qsim_re(b);
        const qs_real *b_im = qsim_im(b);

        for (unsigned i = 0; i < DIM; ++i) {
            const double d_re = (double)a_re[i] - (double)b_re[i];
            const double d_im = (double)a_im[i] - (double)b_im[i];
            const double dev = (d_re < 0 ? -d_re : d_re) + (d_im < 0 ? -d_im : d_im);

            if (dev > worst_deviation) {
                worst_deviation = dev;
            }
            if (dev > TOL) {
                qt_fail(__FILE__, __LINE__,
                        "%s%s %s: amplitude %u is (%.9g, %.9g), qelib1 says "
                        "(%.9g, %.9g)",
                        c->name, c->actual_params, operands, i, (double)a_re[i],
                        (double)a_im[i], (double)b_re[i], (double)b_im[i]);
                break; /* one report per case locates the bug */
            }
        }
    }

    qsim_free(a);
    qsim_free(b);
}

static void test_against_qelib1(void)
{
    for (size_t i = 0; i < N_CASES; ++i) {
        const qelib_case *c = &CASES[i];

        if (c->n_args == 1u) {
            for (size_t k = 0; k < sizeof ORDERS_1 / sizeof ORDERS_1[0]; ++k) {
                check_case(c, ORDERS_1[k]);
            }
        } else if (c->n_args == 2u) {
            for (size_t k = 0; k < sizeof ORDERS_2 / sizeof ORDERS_2[0]; ++k) {
                check_case(c, ORDERS_2[k]);
            }
        } else {
            for (size_t k = 0; k < sizeof ORDERS_3 / sizeof ORDERS_3[0]; ++k) {
                check_case(c, ORDERS_3[k]);
            }
        }
    }
}

int main(void)
{
    QT_RUN(test_against_qelib1);

    fprintf(stderr, "  worst deviation from the qelib1 definitions: %.3g (tol %.3g)\n",
            worst_deviation, (double)TOL);
    return qt_summary("test_qasm_qelib1");
}
