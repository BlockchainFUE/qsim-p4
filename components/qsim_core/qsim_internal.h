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
};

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
