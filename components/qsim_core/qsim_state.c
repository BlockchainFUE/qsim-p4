/*
 * qsim_state.c - register lifecycle.
 *
 * Phase 0: declarations only. Phase 1 implements allocation of the two
 * amplitude halves out of a single aligned block, reset to |00...0>, and the
 * accessors.
 */

#include "qsim_internal.h"
#include "qsim_platform.h"

qsim_state *qsim_alloc(unsigned n_qubits, qsim_mem_hint hint)
{
    (void)n_qubits;
    (void)hint;
    QSIM_TODO_PHASE(1);
}

void qsim_free(qsim_state *s)
{
    (void)s;
    QSIM_TODO_PHASE(1);
}

void qsim_reset(qsim_state *s)
{
    (void)s;
    QSIM_TODO_PHASE(1);
}

void qsim_seed(qsim_state *s, uint64_t seed)
{
    (void)s;
    (void)seed;
    QSIM_TODO_PHASE(1);
}

unsigned qsim_n_qubits(const qsim_state *s)
{
    (void)s;
    QSIM_TODO_PHASE(1);
}

uint64_t qsim_dim(const qsim_state *s)
{
    (void)s;
    QSIM_TODO_PHASE(1);
}

const qs_real *qsim_re(const qsim_state *s)
{
    (void)s;
    QSIM_TODO_PHASE(1);
}

const qs_real *qsim_im(const qsim_state *s)
{
    (void)s;
    QSIM_TODO_PHASE(1);
}
