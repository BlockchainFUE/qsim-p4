/*
 * test_qasm_parse.c - what the parser produces, inspected as data.
 *
 * These cases never run a circuit. They read the instruction list directly,
 * because that is where the parser's real work shows: register offsets resolved
 * into absolute qubit indices, broadcasts expanded into one instruction per
 * qubit, parameter expressions folded into qs_real, user-defined gates
 * flattened, conditions attached. A test that only checked the resulting state
 * vector would pass just as happily with the operands swapped in a symmetric
 * circuit.
 */

#include <stdio.h>
#include <string.h>

#include "qasm.h"
#include "qtest.h"

#define HDR "OPENQASM 2.0;\ninclude \"qelib1.inc\";\n"

/* Parameters are folded with the kernel's own trig, so they carry its rounding;
 * 1e-6 is the same tolerance the phase 1 suites use for single precision. */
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

/* Opcode and qubit operands of one instruction. */
static void expect_inst(const qasm_program *p, size_t i, qasm_op op, unsigned nq,
                        unsigned q0, unsigned q1, unsigned q2, int line)
{
    if (i >= qasm_n_inst(p)) {
        qt_fail(__FILE__, line, "instruction %zu is past the end (%zu total)", i,
                qasm_n_inst(p));
        return;
    }

    const qasm_inst *in = &qasm_inst_list(p)[i];
    const unsigned want[3] = {q0, q1, q2};

    if (in->op != (uint8_t)op) {
        qt_fail(__FILE__, line, "instruction %zu: got %s, want %s", i,
                qasm_op_name((qasm_op)in->op), qasm_op_name(op));
        return;
    }
    if (in->n_qubits != nq) {
        qt_fail(__FILE__, line, "instruction %zu (%s): %u qubits, want %u", i,
                qasm_op_name(op), in->n_qubits, nq);
        return;
    }
    for (unsigned k = 0; k < nq; ++k) {
        if (in->qubits[k] != want[k]) {
            qt_fail(__FILE__, line, "instruction %zu (%s): qubit %u is %u, want %u",
                    i, qasm_op_name(op), k, in->qubits[k], want[k]);
        }
    }
}

#define EXPECT_1Q(p, i, op, q0) expect_inst((p), (i), (op), 1u, (q0), 0u, 0u, __LINE__)
#define EXPECT_2Q(p, i, op, q0, q1) \
    expect_inst((p), (i), (op), 2u, (q0), (q1), 0u, __LINE__)
#define EXPECT_3Q(p, i, op, q0, q1, q2) \
    expect_inst((p), (i), (op), 3u, (q0), (q1), (q2), __LINE__)

/* -- structure ------------------------------------------------------------ */

static void test_minimal(void)
{
    qasm_program *p = PARSE(HDR "qreg q[2];\nh q[0];\ncx q[0],q[1];\n");
    QT_ASSERT_TRUE(p != NULL);

    QT_EXPECT_EQ_U64(qasm_n_qubits(p), 2u);
    QT_EXPECT_EQ_U64(qasm_n_clbits(p), 0u);
    QT_EXPECT_EQ_U64(qasm_n_inst(p), 2u);
    EXPECT_1Q(p, 0, QASM_OP_H, 0u);
    EXPECT_2Q(p, 1, QASM_OP_CX, 0u, 1u);

    qasm_free(p);
}

/* Several registers concatenate in declaration order, and every operand in the
 * instruction list is an absolute index into that concatenation. */
static void test_register_offsets(void)
{
    qasm_program *p = PARSE(HDR "qreg a[2];\nqreg b[3];\ncreg c[2];\ncreg d[1];\n"
                                "x b[0];\ncx a[1],b[2];\nmeasure b[1] -> d[0];\n");
    QT_ASSERT_TRUE(p != NULL);

    QT_EXPECT_EQ_U64(qasm_n_qubits(p), 5u);
    QT_EXPECT_EQ_U64(qasm_n_clbits(p), 3u);

    unsigned n = 0;
    const qasm_reg *qregs = qasm_qregs(p, &n);
    QT_ASSERT_EQ_U64(n, 2u);
    QT_EXPECT_TRUE(strcmp(qregs[0].name, "a") == 0);
    QT_EXPECT_EQ_U64(qregs[0].offset, 0u);
    QT_EXPECT_EQ_U64(qregs[1].offset, 2u);
    QT_EXPECT_EQ_U64(qregs[1].size, 3u);

    const qasm_reg *cregs = qasm_cregs(p, &n);
    QT_ASSERT_EQ_U64(n, 2u);
    QT_EXPECT_EQ_U64(cregs[1].offset, 2u);

    EXPECT_1Q(p, 0, QASM_OP_X, 2u);       /* b[0] */
    EXPECT_2Q(p, 1, QASM_OP_CX, 1u, 4u);  /* a[1], b[2] */
    EXPECT_1Q(p, 2, QASM_OP_MEASURE, 3u); /* b[1] */
    QT_EXPECT_EQ_U64(qasm_inst_list(p)[2].clbit, 2u); /* d[0] */

    qasm_free(p);
}

/* -- broadcast ------------------------------------------------------------ */

static void test_broadcast_single_register(void)
{
    qasm_program *p = PARSE(HDR "qreg q[3];\nh q;\n");
    QT_ASSERT_TRUE(p != NULL);

    QT_ASSERT_EQ_U64(qasm_n_inst(p), 3u);
    EXPECT_1Q(p, 0, QASM_OP_H, 0u);
    EXPECT_1Q(p, 1, QASM_OP_H, 1u);
    EXPECT_1Q(p, 2, QASM_OP_H, 2u);

    qasm_free(p);
}

/* Two registers of the same size pair up element by element; a single qubit
 * beside a register repeats. */
static void test_broadcast_pairs(void)
{
    qasm_program *p = PARSE(HDR "qreg a[2];\nqreg b[2];\ncx a,b;\ncx a[0],b;\n");
    QT_ASSERT_TRUE(p != NULL);

    QT_ASSERT_EQ_U64(qasm_n_inst(p), 4u);
    EXPECT_2Q(p, 0, QASM_OP_CX, 0u, 2u);
    EXPECT_2Q(p, 1, QASM_OP_CX, 1u, 3u);
    EXPECT_2Q(p, 2, QASM_OP_CX, 0u, 2u);
    EXPECT_2Q(p, 3, QASM_OP_CX, 0u, 3u);

    qasm_free(p);
}

static void test_broadcast_measure(void)
{
    qasm_program *p = PARSE(HDR "qreg q[3];\ncreg c[3];\nmeasure q -> c;\n");
    QT_ASSERT_TRUE(p != NULL);

    QT_ASSERT_EQ_U64(qasm_n_inst(p), 3u);
    for (unsigned i = 0; i < 3u; ++i) {
        EXPECT_1Q(p, i, QASM_OP_MEASURE, i);
        QT_EXPECT_EQ_U64(qasm_inst_list(p)[i].clbit, i);
    }

    qasm_free(p);
}

static void test_reset_and_barrier(void)
{
    /* barrier is validated and dropped, so it must not appear in the list. */
    qasm_program *p = PARSE(HDR "qreg q[2];\nbarrier q;\nreset q;\nbarrier q[0],q[1];\n");
    QT_ASSERT_TRUE(p != NULL);

    QT_ASSERT_EQ_U64(qasm_n_inst(p), 2u);
    EXPECT_1Q(p, 0, QASM_OP_RESET, 0u);
    EXPECT_1Q(p, 1, QASM_OP_RESET, 1u);

    qasm_free(p);
}

/* -- parameters ----------------------------------------------------------- */

static void expect_param(const qasm_program *p, size_t i, unsigned k, double want,
                         int line)
{
    if (i >= qasm_n_inst(p)) {
        qt_fail(__FILE__, line, "instruction %zu is past the end", i);
        return;
    }
    const double got = (double)qasm_inst_list(p)[i].params[k];
    if (!qt_near(got, want, TOL)) {
        qt_fail(__FILE__, line, "instruction %zu parameter %u: got %.9g, want %.9g",
                i, k, got, want);
    }
}

#define EXPECT_PARAM(p, i, k, want) expect_param((p), (i), (k), (want), __LINE__)

static void test_expressions(void)
{
    static const struct {
        const char *expr;
        double want;
    } cases[] = {
        {"0", 0.0},
        {"1.5", 1.5},
        {"pi", 3.14159265358979323846},
        {"pi/2", 1.57079632679489661923},
        {"2*pi/4", 1.57079632679489661923},
        {"-pi", -3.14159265358979323846},
        {"+3", 3.0},
        {"1-2-3", -4.0},          /* left associative */
        {"2^3^2", 512.0},         /* right associative */
        {"-2^2", -4.0},           /* ^ binds tighter than unary minus */
        {"(1+2)*3", 9.0},
        {"8/2/2", 2.0},
        {"sin(0)", 0.0},
        {"cos(0)+1", 2.0},
        {"tan(0)", 0.0},
        {"exp(0)*5", 5.0},
        {"ln(1)", 0.0},
        {"sqrt(4)", 2.0},
        {"2e-1", 0.2},
        {".25", 0.25}
    };

    for (size_t i = 0; i < sizeof cases / sizeof cases[0]; ++i) {
        char src[160];
        (void)snprintf(src, sizeof src, HDR "qreg q[1];\nrx(%s) q[0];\n",
                       cases[i].expr);

        qasm_program *p = PARSE(src);
        if (p == NULL) {
            continue;
        }
        if (qasm_n_inst(p) == 1u) {
            const double got = (double)qasm_inst_list(p)[0].params[0];
            if (!qt_near(got, cases[i].want, TOL)) {
                qt_fail(__FILE__, __LINE__, "%s: got %.9g, want %.9g",
                        cases[i].expr, got, cases[i].want);
            }
        } else {
            qt_fail(__FILE__, __LINE__, "%s: %zu instructions", cases[i].expr,
                    qasm_n_inst(p));
        }
        qasm_free(p);
    }
}

/*
 * The qelib1 gates that are not kernel entry points in their own right. u2 gains
 * a theta of pi/2, u1 and rz become the phase gate, u0 and id become no-ops that
 * keep their place in the list.
 */
static void test_gate_lowering(void)
{
    qasm_program *p = PARSE(HDR "qreg q[1];\n"
                                "u3(0.1,0.2,0.3) q[0];\n"
                                "u2(0.4,0.5) q[0];\n"
                                "u1(0.6) q[0];\n"
                                "rz(0.7) q[0];\n"
                                "p(0.8) q[0];\n"
                                "u0(3) q[0];\n"
                                "id q[0];\n"
                                "U(0.1,0.2,0.3) q[0];\n");
    QT_ASSERT_TRUE(p != NULL);
    QT_ASSERT_EQ_U64(qasm_n_inst(p), 8u);

    EXPECT_1Q(p, 0, QASM_OP_U, 0u);
    EXPECT_PARAM(p, 0, 0, 0.1);
    EXPECT_PARAM(p, 0, 1, 0.2);
    EXPECT_PARAM(p, 0, 2, 0.3);

    EXPECT_1Q(p, 1, QASM_OP_U, 0u);
    EXPECT_PARAM(p, 1, 0, 1.57079632679489661923);
    EXPECT_PARAM(p, 1, 1, 0.4);
    EXPECT_PARAM(p, 1, 2, 0.5);

    EXPECT_1Q(p, 2, QASM_OP_P, 0u);
    EXPECT_PARAM(p, 2, 0, 0.6);

    /* qelib1 defines rz(phi) as u1(phi); see the note in qasm.h. */
    EXPECT_1Q(p, 3, QASM_OP_P, 0u);
    EXPECT_PARAM(p, 3, 0, 0.7);

    EXPECT_1Q(p, 4, QASM_OP_P, 0u);
    EXPECT_1Q(p, 5, QASM_OP_ID, 0u);
    QT_EXPECT_EQ_U64(qasm_inst_list(p)[5].n_params, 0u);
    EXPECT_1Q(p, 6, QASM_OP_ID, 0u);
    EXPECT_1Q(p, 7, QASM_OP_U, 0u);

    qasm_free(p);
}

static void test_three_qubit_gates(void)
{
    qasm_program *p = PARSE(HDR "qreg q[3];\nccx q[0],q[1],q[2];\n"
                                "cswap q[2],q[0],q[1];\n");
    QT_ASSERT_TRUE(p != NULL);

    QT_ASSERT_EQ_U64(qasm_n_inst(p), 2u);
    EXPECT_3Q(p, 0, QASM_OP_CCX, 0u, 1u, 2u);
    EXPECT_3Q(p, 1, QASM_OP_CSWAP, 2u, 0u, 1u);

    qasm_free(p);
}

/* -- user-defined gates --------------------------------------------------- */

static void test_gate_declaration(void)
{
    qasm_program *p = PARSE(HDR "qreg q[2];\n"
                                "gate mycx a,b { cx a,b; }\n"
                                "mycx q[0],q[1];\n"
                                "mycx q[1],q[0];\n");
    QT_ASSERT_TRUE(p != NULL);

    QT_ASSERT_EQ_U64(qasm_n_inst(p), 2u);
    EXPECT_2Q(p, 0, QASM_OP_CX, 0u, 1u);
    EXPECT_2Q(p, 1, QASM_OP_CX, 1u, 0u);

    qasm_free(p);
}

/* A body may compute with its formal parameters, and gates may call gates. */
static void test_gate_nesting(void)
{
    qasm_program *p = PARSE(HDR "qreg q[2];\n"
                                "gate half(t) a { rx(t/2) a; }\n"
                                "gate pair(t) a,b { half(t) a; half(2*t) b; }\n"
                                "pair(pi) q[0],q[1];\n");
    QT_ASSERT_TRUE(p != NULL);

    QT_ASSERT_EQ_U64(qasm_n_inst(p), 2u);
    EXPECT_1Q(p, 0, QASM_OP_RX, 0u);
    EXPECT_PARAM(p, 0, 0, 3.14159265358979323846 / 2.0);
    EXPECT_1Q(p, 1, QASM_OP_RX, 1u);
    EXPECT_PARAM(p, 1, 0, 3.14159265358979323846);

    qasm_free(p);
}

/* Calling a user gate on whole registers broadcasts the expansion. */
static void test_gate_broadcast(void)
{
    qasm_program *p = PARSE(HDR "qreg q[3];\n"
                                "gate hz a { h a; z a; }\n"
                                "hz q;\n");
    QT_ASSERT_TRUE(p != NULL);

    QT_ASSERT_EQ_U64(qasm_n_inst(p), 6u);
    for (unsigned i = 0; i < 3u; ++i) {
        EXPECT_1Q(p, 2u * i, QASM_OP_H, i);
        EXPECT_1Q(p, 2u * i + 1u, QASM_OP_Z, i);
    }

    qasm_free(p);
}

/* A declaration with the name of a built-in wins for the calls that follow it:
 * the file said what it meant. */
static void test_gate_shadows_builtin(void)
{
    qasm_program *p = PARSE(HDR "qreg q[1];\n"
                                "gate h a { x a; }\n"
                                "h q[0];\n");
    QT_ASSERT_TRUE(p != NULL);

    QT_ASSERT_EQ_U64(qasm_n_inst(p), 1u);
    EXPECT_1Q(p, 0, QASM_OP_X, 0u);

    qasm_free(p);
}

/* An empty body, and a body containing only a barrier, are both legal and emit
 * nothing. A declaration that is never called emits nothing either. */
static void test_gate_empty(void)
{
    qasm_program *p = PARSE(HDR "qreg q[1];\n"
                                "gate nothing a { }\n"
                                "gate justbarrier a { barrier a; }\n"
                                "gate unused(t) a { rx(t) a; }\n"
                                "nothing q[0];\n"
                                "justbarrier q[0];\n");
    QT_ASSERT_TRUE(p != NULL);
    QT_EXPECT_EQ_U64(qasm_n_inst(p), 0u);

    qasm_free(p);
}

/* opaque is a declaration, not an implementation: legal to declare, an error to
 * call. The second half of that is in test_qasm_errors.c. */
static void test_opaque_declaration(void)
{
    qasm_program *p = PARSE(HDR "qreg q[1];\nopaque mystery(t) a;\nx q[0];\n");
    QT_ASSERT_TRUE(p != NULL);
    QT_EXPECT_EQ_U64(qasm_n_inst(p), 1u);

    qasm_free(p);
}

/* -- conditions ----------------------------------------------------------- */

static void test_conditions(void)
{
    qasm_program *p = PARSE(HDR "qreg q[2];\ncreg a[2];\ncreg b[1];\n"
                                "measure q[0] -> a[0];\n"
                                "if (a == 3) x q[1];\n"
                                "if (b == 1) measure q[1] -> b[0];\n"
                                "z q[0];\n");
    QT_ASSERT_TRUE(p != NULL);
    QT_ASSERT_EQ_U64(qasm_n_inst(p), 4u);

    const qasm_inst *in = qasm_inst_list(p);
    QT_EXPECT_EQ_U64(in[0].cond_creg, QASM_NO_CREG);

    QT_EXPECT_EQ_U64(in[1].op, QASM_OP_X);
    QT_EXPECT_EQ_U64(in[1].cond_creg, 0u); /* creg a */
    QT_EXPECT_EQ_U64(in[1].cond_value, 3u);

    QT_EXPECT_EQ_U64(in[2].op, QASM_OP_MEASURE);
    QT_EXPECT_EQ_U64(in[2].cond_creg, 1u); /* creg b */
    QT_EXPECT_EQ_U64(in[2].cond_value, 1u);

    /* The condition applies to one statement only. */
    QT_EXPECT_EQ_U64(in[3].cond_creg, QASM_NO_CREG);

    qasm_free(p);
}

/* A conditional call to a user gate conditions every instruction it expands to. */
static void test_condition_over_expansion(void)
{
    qasm_program *p = PARSE(HDR "qreg q[2];\ncreg c[1];\n"
                                "gate hz a { h a; z a; }\n"
                                "if (c == 1) hz q;\n");
    QT_ASSERT_TRUE(p != NULL);
    QT_ASSERT_EQ_U64(qasm_n_inst(p), 4u);

    for (size_t i = 0; i < 4u; ++i) {
        QT_EXPECT_EQ_U64(qasm_inst_list(p)[i].cond_creg, 0u);
        QT_EXPECT_EQ_U64(qasm_inst_list(p)[i].cond_value, 1u);
    }

    qasm_free(p);
}

/* -- shape of the source -------------------------------------------------- */

static void test_layout_is_irrelevant(void)
{
    /* Everything on one line, no include, comments in odd places. */
    qasm_program *a = PARSE("OPENQASM 2.0; qreg q[2]; h q[0]; cx q[0],q[1];");
    qasm_program *b = PARSE(HDR "qreg q[2];\n\n// a comment\n h q[0]; /* and */\n"
                                "cx q[0] , q[1] ;\n");
    QT_ASSERT_TRUE(a != NULL && b != NULL);

    QT_ASSERT_EQ_U64(qasm_n_inst(a), qasm_n_inst(b));
    for (size_t i = 0; i < qasm_n_inst(a); ++i) {
        QT_EXPECT_EQ_U64(qasm_inst_list(a)[i].op, qasm_inst_list(b)[i].op);
        QT_EXPECT_EQ_U64(qasm_inst_list(a)[i].qubits[0],
                         qasm_inst_list(b)[i].qubits[0]);
    }

    qasm_free(a);
    qasm_free(b);
}

/* A program with declarations and nothing else is legal and empty. */
static void test_no_instructions(void)
{
    qasm_program *p = PARSE(HDR "qreg q[4];\ncreg c[4];\n");
    QT_ASSERT_TRUE(p != NULL);

    QT_EXPECT_EQ_U64(qasm_n_qubits(p), 4u);
    QT_EXPECT_EQ_U64(qasm_n_inst(p), 0u);

    qasm_free(p);
}

/* qasm_parse must tolerate a NULL error pointer on both paths. */
static void test_null_error(void)
{
    qasm_program *p = qasm_parse(HDR "qreg q[1];\nx q[0];\n",
                                 strlen(HDR "qreg q[1];\nx q[0];\n"), NULL);
    QT_EXPECT_TRUE(p != NULL);
    qasm_free(p);

    QT_EXPECT_TRUE(qasm_parse("nonsense", 8u, NULL) == NULL);
}

int main(void)
{
    QT_RUN(test_minimal);
    QT_RUN(test_register_offsets);
    QT_RUN(test_broadcast_single_register);
    QT_RUN(test_broadcast_pairs);
    QT_RUN(test_broadcast_measure);
    QT_RUN(test_reset_and_barrier);
    QT_RUN(test_expressions);
    QT_RUN(test_gate_lowering);
    QT_RUN(test_three_qubit_gates);
    QT_RUN(test_gate_declaration);
    QT_RUN(test_gate_nesting);
    QT_RUN(test_gate_broadcast);
    QT_RUN(test_gate_shadows_builtin);
    QT_RUN(test_gate_empty);
    QT_RUN(test_opaque_declaration);
    QT_RUN(test_conditions);
    QT_RUN(test_condition_over_expansion);
    QT_RUN(test_layout_is_irrelevant);
    QT_RUN(test_no_instructions);
    QT_RUN(test_null_error);
    return qt_summary("test_qasm_parse");
}
