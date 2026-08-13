/*
 * qasm_run.c - executes a parsed program against a qsim_core register.
 *
 * A switch over opcodes and nothing else: names, expressions, broadcasts and
 * gate bodies were all resolved by the parser, so this file contains no lookups
 * and no allocation, and its cost is exactly the cost of the gates.
 *
 * Five controlled gates have no dedicated entry point in qsim_core - cy, ch,
 * crx, cry and cu3 - so their 2x2 matrices are written out here and applied with
 * qsim_apply_ctrl_1q. That restates four matrices the kernel also knows, which
 * is a duplication worth naming: it is contained (this file, ~30 lines), and
 * host/tests/test_qasm_qelib1.c pins each of them against the corresponding
 * qelib1.inc textual definition parsed as an ordinary user gate, so a drift
 * between the two copies fails a test rather than silently changing results.
 *
 * cswap is the one gate expressed as a sequence, cx / ccx / cx, exactly as
 * qelib1 defines it. All three are permutations, so the composition is exact.
 */

#include "qasm_internal.h"

/* Layout is { Re(m00), Im(m00), Re(m01), Im(m01),
 *             Re(m10), Im(m10), Re(m11), Im(m11) }, as in qsim.h. */

static const qs_real MAT_Y[8] = {
    QS_C(0.0), QS_C(0.0), QS_C(0.0), QS_C(-1.0),
    QS_C(0.0), QS_C(1.0), QS_C(0.0), QS_C(0.0)
};

static const qs_real MAT_H[8] = {
    QS_SQRT1_2, QS_C(0.0), QS_SQRT1_2,  QS_C(0.0),
    QS_SQRT1_2, QS_C(0.0), -QS_SQRT1_2, QS_C(0.0)
};

static void mat_rx(qs_real m[8], qs_real theta)
{
    const qs_real c = QS_COS(theta * QS_C(0.5));
    const qs_real sn = QS_SIN(theta * QS_C(0.5));

    m[QSIM_M00_RE] = c;         m[QSIM_M00_IM] = QS_C(0.0);
    m[QSIM_M01_RE] = QS_C(0.0); m[QSIM_M01_IM] = -sn;
    m[QSIM_M10_RE] = QS_C(0.0); m[QSIM_M10_IM] = -sn;
    m[QSIM_M11_RE] = c;         m[QSIM_M11_IM] = QS_C(0.0);
}

static void mat_ry(qs_real m[8], qs_real theta)
{
    const qs_real c = QS_COS(theta * QS_C(0.5));
    const qs_real sn = QS_SIN(theta * QS_C(0.5));

    m[QSIM_M00_RE] = c;   m[QSIM_M00_IM] = QS_C(0.0);
    m[QSIM_M01_RE] = -sn; m[QSIM_M01_IM] = QS_C(0.0);
    m[QSIM_M10_RE] = sn;  m[QSIM_M10_IM] = QS_C(0.0);
    m[QSIM_M11_RE] = c;   m[QSIM_M11_IM] = QS_C(0.0);
}

/* U(theta, phi, lambda) as the OpenQASM 2.0 specification defines it. */
static void mat_u(qs_real m[8], qs_real theta, qs_real phi, qs_real lambda)
{
    const qs_real c = QS_COS(theta * QS_C(0.5));
    const qs_real sn = QS_SIN(theta * QS_C(0.5));

    m[QSIM_M00_RE] = c;
    m[QSIM_M00_IM] = QS_C(0.0);
    m[QSIM_M01_RE] = -sn * QS_COS(lambda);
    m[QSIM_M01_IM] = -sn * QS_SIN(lambda);
    m[QSIM_M10_RE] = sn * QS_COS(phi);
    m[QSIM_M10_IM] = sn * QS_SIN(phi);
    m[QSIM_M11_RE] = c * QS_COS(phi + lambda);
    m[QSIM_M11_IM] = c * QS_SIN(phi + lambda);
}

/* Value a classical register currently holds, bit 0 first. */
static uint64_t creg_value(const qasm_program *p, const uint8_t *clbits,
                           unsigned index)
{
    const qasm_reg *reg = &p->cregs[index];
    uint64_t v = 0u;

    for (unsigned b = 0; b < reg->size; ++b) {
        if (clbits[reg->offset + b] != 0u) {
            v |= UINT64_C(1) << b;
        }
    }
    return v;
}

static void run_inst(qsim_state *s, const qasm_inst *in, uint8_t *clbits)
{
    const unsigned q0 = in->qubits[0];
    const unsigned q1 = in->qubits[1];
    const unsigned q2 = in->qubits[2];
    qs_real m[8];

    switch ((qasm_op)in->op) {
    case QASM_OP_ID:                                   return;
    case QASM_OP_H:     qsim_h(s, q0);                 return;
    case QASM_OP_X:     qsim_x(s, q0);                 return;
    case QASM_OP_Y:     qsim_y(s, q0);                 return;
    case QASM_OP_Z:     qsim_z(s, q0);                 return;
    case QASM_OP_S:     qsim_s(s, q0);                 return;
    case QASM_OP_SDG:   qsim_sdg(s, q0);               return;
    case QASM_OP_T:     qsim_t(s, q0);                 return;
    case QASM_OP_TDG:   qsim_tdg(s, q0);               return;
    case QASM_OP_RX:    qsim_rx(s, q0, in->params[0]); return;
    case QASM_OP_RY:    qsim_ry(s, q0, in->params[0]); return;
    case QASM_OP_RZ:    qsim_rz(s, q0, in->params[0]); return;
    case QASM_OP_P:     qsim_p(s, q0, in->params[0]);  return;
    case QASM_OP_U:
        qsim_u(s, q0, in->params[0], in->params[1], in->params[2]);
        return;

    case QASM_OP_CX:    qsim_cx(s, q0, q1);                 return;
    case QASM_OP_CZ:    qsim_cz(s, q0, q1);                 return;
    case QASM_OP_CRZ:   qsim_crz(s, q0, q1, in->params[0]); return;
    case QASM_OP_CP:    qsim_cp(s, q0, q1, in->params[0]);  return;
    case QASM_OP_SWAP:  qsim_swap(s, q0, q1);               return;
    case QASM_OP_CCX:   qsim_ccx(s, q0, q1, q2);            return;

    case QASM_OP_CY:    qsim_apply_ctrl_1q(s, q0, q1, MAT_Y); return;
    case QASM_OP_CH:    qsim_apply_ctrl_1q(s, q0, q1, MAT_H); return;
    case QASM_OP_CRX:
        mat_rx(m, in->params[0]);
        qsim_apply_ctrl_1q(s, q0, q1, m);
        return;
    case QASM_OP_CRY:
        mat_ry(m, in->params[0]);
        qsim_apply_ctrl_1q(s, q0, q1, m);
        return;
    case QASM_OP_CU:
        mat_u(m, in->params[0], in->params[1], in->params[2]);
        qsim_apply_ctrl_1q(s, q0, q1, m);
        return;

    /* cswap a,b,c = cx c,b; ccx a,b,c; cx c,b - qelib1's own definition. */
    case QASM_OP_CSWAP:
        qsim_cx(s, q2, q1);
        qsim_ccx(s, q0, q1, q2);
        qsim_cx(s, q2, q1);
        return;

    case QASM_OP_MEASURE:
        clbits[in->clbit] = (uint8_t)qsim_measure(s, q0);
        return;

    /* Reset is a measurement whose outcome is discarded, followed by an X if it
     * came back 1: the register must end in |0> whatever the qubit was. */
    case QASM_OP_RESET:
        if (qsim_measure(s, q0) != 0) {
            qsim_x(s, q0);
        }
        return;

    case QASM_OP_COUNT:
        break;
    }
}

qasm_status qasm_run(const qasm_program *p, qsim_state *s, uint8_t *clbits,
                     size_t n_clbits)
{
    assert(p != NULL);
    assert(s != NULL);

    if (qsim_n_qubits(s) < p->n_qubits) {
        return QASM_ERR_QUBITS;
    }
    if (p->n_clbits > 0u && (clbits == NULL || n_clbits < (size_t)p->n_clbits)) {
        return QASM_ERR_CLBITS;
    }

    /* Classical registers start at zero, as the specification requires. */
    for (unsigned i = 0; i < p->n_clbits; ++i) {
        clbits[i] = 0u;
    }

    for (size_t i = 0; i < p->n_inst; ++i) {
        const qasm_inst *in = &p->inst[i];

        if (in->cond_creg != QASM_NO_CREG) {
            if (creg_value(p, clbits, in->cond_creg) != in->cond_value) {
                continue;
            }
        }
        if ((unsigned)in->op >= (unsigned)QASM_OP_COUNT) {
            return QASM_ERR_OPCODE;
        }
        run_inst(s, in, clbits);
    }
    return QASM_OK;
}
