/*
 * qcl.h - a QCL-style interpreter over qsim_core.
 *
 * QCL is Bernhard Oemer's quantum programming language: an imperative language
 * with classical types and control flow beside quantum registers, four kinds of
 * routine, application of an inverse with `!`, invocation of a routine under
 * arbitrary controls, and automatic uncomputation of scratch registers.
 *
 * The shape of the implementation
 * -------------------------------
 * Everything quantum the interpreter does is one operation: a 2x2 matrix, a
 * target qubit, and a control mask - qsim_apply_masked_1q's signature. That is
 * not a simplification of the language, it is what makes the language cheap:
 *
 *   !op                 walk the operations backwards, conjugate-transpose each
 *   op under controls   OR the extra controls into every mask
 *   scratch uncompute   keep the operations, apply their inverse later
 *
 * so the three features that would otherwise need a compiler pass each are a
 * loop over an array. The interpreter therefore does not apply gates directly;
 * it *emits* operations, and an emitter either applies them to the register or
 * records them for one of the transformations above.
 *
 * Divergences from Oemer's QCL are listed in CLAUDE.md rather than here, since
 * they are decisions about the project and not about the API.
 *
 * Errors
 * ------
 * As with the OpenQASM parser, this is a public-facing surface: the input is a
 * program a person wrote, so nothing here aborts on bad input. Parsing and
 * running both report a line, a column and a message. assert() is reserved for
 * calling the API wrongly.
 */
#ifndef QCL_H
#define QCL_H

#include <stddef.h>
#include <stdint.h>

#include "qsim.h"

#ifdef __cplusplus
extern "C" {
#endif

#define QCL_ERROR_LEN 192
#define QCL_MAX_NAME 48

/* Deep enough for a recursive function to be useful, shallow enough that a
 * runaway recursion is reported rather than crashing the stack. */
#define QCL_MAX_DEPTH 64

typedef struct qcl_error {
    int line;
    int column;
    char message[QCL_ERROR_LEN];
} qcl_error;

typedef struct qcl_program qcl_program;

/*
 * Where `print` and `dump` go. A callback rather than stdout so that the target
 * console, a test and a REPL can each take the output where they need it; the
 * text is one line without its newline, and the callback is called once per
 * line.
 */
typedef void (*qcl_output_fn)(void *ctx, const char *line);

/* -- parsing -------------------------------------------------------------- */

/*
 * Parses `len` bytes of source into a program the caller must release with
 * qcl_free(), or NULL on failure with *err describing it. `text` is not
 * retained. `err` may be NULL.
 */
qcl_program *qcl_parse(const char *text, size_t len, qcl_error *err);

/*
 * The same, reading from a file, and resolving `include "name";` against the
 * directory of the file that asked for it - trying both the name as written and
 * the name with .qcl appended, since Oemer's library writes it both ways.
 *
 * A file is included once however many times it is named, which is what stops
 * the reference library's diamond - test includes shor and grover, shor
 * includes modarith, modarith includes primes - from declaring anything twice.
 */
qcl_program *qcl_parse_file(const char *path, qcl_error *err);

void qcl_free(qcl_program *p);

/* -- running -------------------------------------------------------------- */

typedef enum qcl_status {
    QCL_OK = 0,
    QCL_ERR_RUNTIME = -1, /* the program did something it should not have */
    QCL_ERR_QUBITS = -2,  /* it asked for more qubits than the register has */
    QCL_ERR_MEMORY = -3
} qcl_status;

/*
 * Runs the program. `s` provides the qubits: a program that declares no quantum
 * register may be run with NULL, and one that does needs a register at least as
 * wide as the most it holds live at once.
 *
 * `out` receives everything the program prints, and may be NULL to discard it.
 *
 * Running does not reset `s`, so a caller may run several programs against one
 * register; use qsim_reset() for the usual case.
 */
qcl_status qcl_run(qcl_program *p, qsim_state *s, qcl_output_fn out, void *ctx,
                   qcl_error *err);

/* -- inspection ----------------------------------------------------------- */

/* The most qubits the program holds live at once, which is what it needs to be
 * given. Computed while running, so it is only meaningful afterwards. */
unsigned qcl_peak_qubits(const qcl_program *p);

#ifdef __cplusplus
}
#endif

#endif /* QCL_H */
