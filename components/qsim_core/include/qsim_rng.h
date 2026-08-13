/*
 * qsim_rng.h - PCG32 pseudo-random generator.
 *
 * Chosen over rand()/random() for three reasons: it is self-contained (no libc
 * behaviour to depend on across host and target), it is reproducible from an
 * explicit 64-bit seed, and its state is two words, so every qsim_state can own
 * one without a meaningful memory cost.
 *
 * The generator draws exactly 24 mantissa bits per unit sample in both the
 * float and the double configuration. That is coarse for a double, and
 * deliberately so: the single-precision build and the double-precision
 * reference must take the same random decisions for the same seed, or the
 * phase 5 error study would be comparing two different circuits.
 */
#ifndef QSIM_RNG_H
#define QSIM_RNG_H

#include <stdint.h>

#include "qsim_real.h"

#ifdef __cplusplus
extern "C" {
#endif

typedef struct {
    uint64_t state;
    uint64_t inc; /* stream selector, always odd */
} qsim_rng;

/* Default stream, used when a caller has no reason to pick one. */
#define QSIM_RNG_DEFAULT_STREAM 0xda3e39cb94b95bdbULL

/* Initialises the generator. Same (seed, stream) always yields same sequence. */
void qsim_rng_seed(qsim_rng *r, uint64_t seed, uint64_t stream);

/* Uniform over the full 32-bit range. */
uint32_t qsim_rng_next_u32(qsim_rng *r);

/* Uniform over [0, 1), with 24 bits of resolution. */
qs_real qsim_rng_next_unit(qsim_rng *r);

#ifdef __cplusplus
}
#endif

#endif /* QSIM_RNG_H */
