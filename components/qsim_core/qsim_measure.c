/*
 * qsim_measure.c - measurement, collapse, sampling, norms.
 *
 * Phase 0: declarations only.
 *
 * Every function here is a reduction over the whole vector, and all of them use
 * pairwise summation rather than a running accumulator: a serial single-precision
 * sum over 2^22 terms loses on the order of log2(N) low-order bits, which would
 * put the error of the measurement on the same scale as the single-precision
 * error that phase 5 is meant to quantify. Pairwise summation costs a small
 * index stack, no extra passes, and vectorises at least as well.
 */

#include "qsim_internal.h"

int qsim_measure(qsim_state *s, unsigned qubit)
{
    (void)s;
    (void)qubit;
    QSIM_TODO_PHASE(1);
}

void qsim_sample(qsim_state *s, unsigned shots, uint32_t *counts)
{
    (void)s;
    (void)shots;
    (void)counts;
    QSIM_TODO_PHASE(1);
}

void qsim_sample_shots(qsim_state *s, unsigned shots, uint64_t *out)
{
    (void)s;
    (void)shots;
    (void)out;
    QSIM_TODO_PHASE(1);
}

qs_real qsim_probability(const qsim_state *s, uint64_t basis_index)
{
    (void)s;
    (void)basis_index;
    QSIM_TODO_PHASE(1);
}

qs_real qsim_qubit_probability(const qsim_state *s, unsigned qubit)
{
    (void)s;
    (void)qubit;
    QSIM_TODO_PHASE(1);
}

qs_real qsim_norm(const qsim_state *s)
{
    (void)s;
    QSIM_TODO_PHASE(1);
}
