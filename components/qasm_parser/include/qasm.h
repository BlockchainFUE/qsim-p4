/*
 * qasm.h - OpenQASM 2.0 subset: text in, flat instruction list out.
 *
 * Two steps, deliberately separated:
 *
 *   qasm_parse()  turns source text into a qasm_program: a register map and an
 *                 array of qasm_inst, with every parameter expression already
 *                 evaluated and every user-defined gate already expanded.
 *   qasm_run()    walks that array and calls the qsim_core kernels.
 *
 * Separating them means a circuit is parsed once and can be run many times
 * (shot loops, benchmarks, the phase 5 error study running the same circuit in
 * both precisions), and it means the parser can be tested by inspecting the
 * instruction list rather than by inspecting a state vector.
 *
 * The parser never aborts on bad input. Unlike the kernel, this is a
 * public-facing surface - the input is a file the user wrote - so every
 * malformed program produces NULL and a qasm_error carrying a line, a column
 * and a message. assert() is reserved for calling the API wrongly.
 *
 * Supported subset
 * ----------------
 *   OPENQASM 2.0;                    required, must be the first statement
 *   include "qelib1.inc";            accepted and ignored: the qelib1 gates are
 *                                    built in. Any other file is an error.
 *   qreg name[size];  creg name[size];
 *   gate name(params) qargs { ... }  user-defined gates, expanded at the call
 *                                    site, up to QASM_MAX_GATE_DEPTH deep
 *   opaque name(params) qargs;       accepted as a declaration; calling one is
 *                                    an error, since there is no body to run
 *   <gate> qargs;                    with broadcast over whole registers
 *   measure a -> c;   reset a;   barrier ...;
 *   if (creg == integer) <statement>
 *
 * Parameter expressions are the full OpenQASM 2.0 grammar: + - * / ^, unary
 * minus, parentheses, `pi`, and sin, cos, tan, exp, ln, sqrt. They are constant
 * folded at parse time into qs_real, so no expression survives into the
 * instruction list.
 *
 * Not supported, and rejected with a message rather than silently ignored:
 * `include` of anything but qelib1.inc, calls to gates that were never declared
 * (there is no implicit qelib1 beyond the built-in table below), and registers
 * beyond the fixed limits in this header.
 *
 * Gate mapping
 * ------------
 * Every built-in maps to the qsim_core kernel that matches its *qelib1.inc
 * textual definition*, not to a lowering through U and CX. Lowering everything
 * to U would be shorter and is what the OpenQASM spec does, but it would make
 * `x q;` compute cos(pi/2) = -4.4e-08 instead of exactly 0, and the exactness of
 * the permutation gates is a property phase 1 verifies and phase 4 depends on.
 * host/tests/test_qasm_qelib1.c checks each built-in against the qelib1 text.
 *
 * One consequence worth stating: qelib1 defines `rz(phi)` as `u1(phi)`, so `rz`
 * here maps to QASM_OP_P, which differs from the symmetric Rz by a global phase
 * exp(-i*phi/2). That is what the file says, and it is invisible in every
 * probability. Qiskit's own qasm2 loader instead maps `rz` to its RZGate, so an
 * amplitude-by-amplitude comparison against Qiskit in phase 5 must either
 * account for that global phase or flip this one table entry to QASM_OP_RZ.
 */
#ifndef QASM_H
#define QASM_H

#include <stddef.h>
#include <stdint.h>

#include "qsim.h"
#include "qsim_real.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Fixed limits. All of them produce a normal parse error when exceeded, never
 * a truncated program: the target has no room for growable tables and a
 * simulator that silently drops half a circuit is worse than one that refuses.
 */
#define QASM_MAX_NAME 32         /* identifier length including the NUL */
#define QASM_MAX_REGS 8          /* quantum registers, and separately classical */
#define QASM_MAX_PARAMS 3        /* the widest built-in is u3(theta, phi, lambda) */
#define QASM_MAX_OP_QUBITS 3     /* the widest built-in is ccx / cswap */
#define QASM_MAX_GATE_DECLS 32   /* user-defined gates per program */
#define QASM_MAX_GATE_FORMALS 8  /* formal parameters or qubits of one gate */
#define QASM_MAX_GATE_DEPTH 16   /* nesting of gate expansion */
#define QASM_MAX_CREG_BITS 64    /* so `if (c == n)` fits in a uint64_t */
#define QASM_ERROR_LEN 192

/*
 * Opcodes. One per kernel entry point rather than one per qelib1 name: u1, p
 * and rz all arrive here as QASM_OP_P, and u2 and u3 as QASM_OP_U.
 */
typedef enum qasm_op {
    QASM_OP_ID = 0, /* id, u0: an explicit no-op, kept so the transcript is faithful */
    QASM_OP_H,
    QASM_OP_X,
    QASM_OP_Y,
    QASM_OP_Z,
    QASM_OP_S,
    QASM_OP_SDG,
    QASM_OP_T,
    QASM_OP_TDG,
    QASM_OP_RX,
    QASM_OP_RY,
    QASM_OP_RZ,
    QASM_OP_P,
    QASM_OP_U,
    QASM_OP_CX,
    QASM_OP_CY,
    QASM_OP_CZ,
    QASM_OP_CH,
    QASM_OP_CRX,
    QASM_OP_CRY,
    QASM_OP_CRZ,
    QASM_OP_CP,
    QASM_OP_CU,
    QASM_OP_SWAP,
    QASM_OP_CCX,
    QASM_OP_CSWAP,
    QASM_OP_MEASURE,
    QASM_OP_RESET,
    QASM_OP_COUNT
} qasm_op;

/* Value of qasm_inst.cond_creg when the instruction is unconditional. */
#define QASM_NO_CREG 0xFFu

/*
 * One instruction. Qubit and clbit indices are absolute: register offsets are
 * resolved at parse time, so the runner never looks a name up.
 *
 * `barrier` is validated and then discarded rather than stored - it constrains a
 * compiler, and there is nothing here for it to constrain.
 */
typedef struct qasm_inst {
    uint64_t cond_value;                 /* value the creg is compared against */
    qs_real params[QASM_MAX_PARAMS];     /* already evaluated */
    uint32_t qubits[QASM_MAX_OP_QUBITS]; /* absolute qubit indices */
    uint32_t clbit;                      /* MEASURE destination, absolute */
    uint8_t op;                          /* qasm_op */
    uint8_t n_qubits;
    uint8_t n_params;
    uint8_t cond_creg;                   /* creg index, or QASM_NO_CREG */
} qasm_inst;

/* A declared register. Qubits of qreg i are [offset, offset + size). */
typedef struct qasm_reg {
    char name[QASM_MAX_NAME];
    unsigned size;
    unsigned offset;
} qasm_reg;

/*
 * Where a parse stopped and why. `line` and `column` are 1-based and point at
 * the offending token; both are 0 when the failure has no position (an
 * allocation failure, say). `message` is always NUL-terminated.
 */
typedef struct qasm_error {
    int line;
    int column;
    char message[QASM_ERROR_LEN];
} qasm_error;

typedef struct qasm_program qasm_program;

/* -- parsing ------------------------------------------------------------- */

/*
 * Parses `len` bytes of source. Returns a program the caller must release with
 * qasm_free(), or NULL on failure, in which case *err describes it. `text` need
 * not be NUL-terminated and is not retained: the program owns copies of
 * everything it needs.
 *
 * `err` may be NULL if the caller does not want the detail.
 */
qasm_program *qasm_parse(const char *text, size_t len, qasm_error *err);

void qasm_free(qasm_program *p);

/* -- inspection ---------------------------------------------------------- */

unsigned qasm_n_qubits(const qasm_program *p);
unsigned qasm_n_clbits(const qasm_program *p);
size_t qasm_n_inst(const qasm_program *p);

/* The instruction array, in execution order. Valid until qasm_free(). */
const qasm_inst *qasm_inst_list(const qasm_program *p);

/* Register tables, in declaration order. *n receives the count. */
const qasm_reg *qasm_qregs(const qasm_program *p, unsigned *n);
const qasm_reg *qasm_cregs(const qasm_program *p, unsigned *n);

/* Stable lowercase name of an opcode, for diagnostics. Never NULL. */
const char *qasm_op_name(qasm_op op);

/* -- execution ----------------------------------------------------------- */

typedef enum qasm_status {
    QASM_OK = 0,
    QASM_ERR_QUBITS = -1, /* the register is smaller than the program needs */
    QASM_ERR_CLBITS = -2, /* clbits[] missing or too small for the program */
    QASM_ERR_OPCODE = -3  /* unreachable unless the program was corrupted */
} qasm_status;

/*
 * Runs the program against `s`, which must have at least qasm_n_qubits(p)
 * qubits; extra qubits are left untouched. The state is *not* reset first, so a
 * caller can run a program against a prepared register - use qsim_reset() for
 * the usual case.
 *
 * `clbits` receives one byte per classical bit, zeroed on entry, and must have
 * room for at least qasm_n_clbits(p) of them. It may be NULL only for a program
 * that declares no classical bits. Conditionals read it back, so it is both the
 * output of `measure` and the input of `if`.
 *
 * Measurement consumes the register's RNG stream, so two runs of the same
 * program differ unless the register is reseeded with qsim_seed().
 */
qasm_status qasm_run(const qasm_program *p, qsim_state *s, uint8_t *clbits,
                     size_t n_clbits);

#ifdef __cplusplus
}
#endif

#endif /* QASM_H */
