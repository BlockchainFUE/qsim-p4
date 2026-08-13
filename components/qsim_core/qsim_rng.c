/*
 * qsim_rng.c - PCG32, minimal variant (O'Neill, pcg-random.org).
 *
 * 64-bit LCG state, output permuted by an xorshift followed by a
 * data-dependent rotation. Two 64-bit words of state, one multiply and one add
 * per draw, and it passes TestU01 BigCrush, which is far more than measurement
 * sampling needs.
 */

#include "qsim_rng.h"

/* Multiplier from the reference implementation. */
#define PCG_MULT 6364136223846793005ULL

static uint32_t pcg32_step(qsim_rng *r)
{
    uint64_t old = r->state;
    r->state = old * PCG_MULT + r->inc;

    uint32_t xorshifted = (uint32_t)(((old >> 18) ^ old) >> 27);
    uint32_t rot = (uint32_t)(old >> 59);

    /* Rotate right by `rot`. The mask keeps the left shift below the width when
     * rot is 0, where an unmasked 32-bit shift would be undefined. */
    return (xorshifted >> rot) | (xorshifted << ((32u - rot) & 31u));
}

void qsim_rng_seed(qsim_rng *r, uint64_t seed, uint64_t stream)
{
    r->state = 0u;
    r->inc = (stream << 1u) | 1u; /* increment must be odd for full period */
    (void)pcg32_step(r);
    r->state += seed;
    (void)pcg32_step(r);
}

uint32_t qsim_rng_next_u32(qsim_rng *r)
{
    return pcg32_step(r);
}

qs_real qsim_rng_next_unit(qsim_rng *r)
{
    /* Top 24 bits scaled by 2^-24: exactly representable in single precision,
     * and identical in the double build so both configurations follow the same
     * random path for a given seed. */
    uint32_t bits = pcg32_step(r) >> 8;
    return (qs_real)bits * QS_C(0x1.0p-24);
}
