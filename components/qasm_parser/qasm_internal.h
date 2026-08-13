/*
 * qasm_internal.h - representation shared by the parser translation units.
 *
 * Private to components/qasm_parser. Callers see only the opaque qasm_program
 * of qasm.h, so the layout below is free to change.
 */
#ifndef QASM_INTERNAL_H
#define QASM_INTERNAL_H

#include <assert.h>

#include "qasm.h"
#include "qasm_lexer.h"

/*
 * The parsed circuit. The instruction array is a separate allocation sized
 * exactly to the instruction count, which is why parsing runs twice: once to
 * count and once to fill. The alternative, a doubling buffer, would mean a
 * realloc-and-copy of the largest object the parser owns, on a target where a
 * large contiguous block is the scarce resource.
 */
struct qasm_program {
    unsigned n_qubits;
    unsigned n_clbits;
    unsigned n_qregs;
    unsigned n_cregs;
    qasm_reg qregs[QASM_MAX_REGS];
    qasm_reg cregs[QASM_MAX_REGS];

    size_t n_inst;
    qasm_inst *inst;
};

/*
 * Fills *err, if it is not NULL, with a printf-style message and a position.
 * Line and column are 1-based; pass 0 for both when the failure has no position.
 * Always safe to call with a NULL err, which is what makes the error paths in
 * the parser single-line.
 */
void qasm_set_error(qasm_error *err, uint32_t line, uint32_t column,
                    const char *fmt, ...);

#endif /* QASM_INTERNAL_H */
