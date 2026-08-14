/*
 * qsim_internal.h - representation shared by the core translation units.
 *
 * Private to components/qsim_core. Not installed, not part of the public API:
 * tests reach amplitudes through qsim_re()/qsim_im() so that phase 4 is free to
 * change the layout.
 */
#ifndef QSIM_INTERNAL_H
#define QSIM_INTERNAL_H

#include <assert.h>
#include <stdlib.h>

#include "qsim.h"
#include "qsim_rng.h"

struct qsim_state {
    unsigned n_qubits;
    uint64_t dim; /* 2^n_qubits, cached to keep it out of the gate loops */

    /*
     * Real and imaginary halves of one single allocation: `re` is at the start
     * of `block` and `im` follows it. One allocation rather than two so the
     * target only has to find one large contiguous run in PSRAM, and so the
     * relative offset between the halves is fixed and known at every call site.
     */
    qs_real *re;
    qs_real *im;
    void *block;

    qsim_mem_hint hint;
    qsim_rng rng;

    /* Workers a gate may split across; 1 is serial. See qsim_set_workers. */
    unsigned workers;
};

/*
 * What a 2x2 matrix lets the kernel skip. Computed from the matrix by exact
 * comparison against 0 and 1, not by approximate tests: the question is whether
 * the arithmetic being skipped is exactly the identity.
 *
 * Declared here rather than kept static so host/tests/test_fastpath.c can pin
 * the classification itself. Without that, a bug that classified everything as
 * general would leave the fast paths dead and every other test would still pass.
 */
typedef enum {
    QSIM_GATE_IDENTITY,     /* diag(1, 1): nothing to do */
    QSIM_GATE_DIAGONAL,     /* m01 = m10 = 0: the halves are independent */
    QSIM_GATE_ANTIDIAGONAL, /* m00 = m11 = 0: the halves are exchanged */
    QSIM_GATE_GENERAL
} qsim_gate_class;

qsim_gate_class qsim_classify_1q(const qs_real m[8]);

/*
 * Marks API that is declared but not yet implemented in the current phase.
 * Fails loudly rather than returning a plausible wrong answer; the assert is
 * intentionally not compiled out, since reaching one is a programming error
 * regardless of build type.
 */
#define QSIM_TODO_PHASE(phase)                                                 \
    do {                                                                       \
        assert(0 && "qsim: not implemented until phase " #phase);              \
        abort();                                                               \
    } while (0)

#endif /* QSIM_INTERNAL_H */
