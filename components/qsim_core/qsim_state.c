/*
 * qsim_state.c - register lifecycle.
 *
 * Two allocations per register, on purpose:
 *
 *   - the struct itself, always requested as QSIM_MEM_FAST. It is read on every
 *     gate call, so on the target it belongs in internal L2MEM even when the
 *     amplitudes live in PSRAM.
 *   - one contiguous block holding both amplitude halves, honouring the caller's
 *     hint. One block rather than two so the target only has to find a single
 *     large contiguous run.
 *
 * This is the only file in the core that touches the heap.
 */

#include <string.h>

#include "qsim_internal.h"
#include "qsim_platform.h"

/*
 * Fixed default seed: a fresh register produces the same measurement sequence
 * every run unless the caller asks for something else with qsim_seed(). A
 * simulator that is irreproducible by default is very hard to debug.
 */
#define QSIM_DEFAULT_SEED 0x853c49e6748fea9bULL

/*
 * Bytes occupied by one amplitude half, padded so that the second half starts
 * aligned as well. Returns 0 if the total does not fit in size_t, which is
 * reachable on the 32-bit target long before QSIM_MAX_QUBITS: 2^28 amplitudes
 * already need 2 GB for the pair.
 */
static size_t half_stride(uint64_t dim)
{
    const uint64_t raw = dim * (uint64_t)sizeof(qs_real);
    const uint64_t padded = (raw + (QSIM_ALIGN - 1u)) & ~(uint64_t)(QSIM_ALIGN - 1u);

    if (padded < raw) {
        return 0u; /* overflowed the padding */
    }
    if (padded > (uint64_t)SIZE_MAX / 2u) {
        return 0u; /* the pair would not fit in size_t */
    }
    return (size_t)padded;
}

qsim_state *qsim_alloc(unsigned n_qubits, qsim_mem_hint hint)
{
    if (n_qubits > QSIM_MAX_QUBITS) {
        return NULL;
    }

    const uint64_t dim = UINT64_C(1) << n_qubits;
    const size_t stride = half_stride(dim);
    if (stride == 0u) {
        return NULL;
    }

    qsim_state *s = qsim_plat_alloc(sizeof *s, QSIM_MEM_FAST);
    if (s == NULL) {
        return NULL;
    }

    s->block = qsim_plat_alloc(stride * 2u, hint);
    if (s->block == NULL) {
        qsim_plat_free(s);
        return NULL;
    }

    s->n_qubits = n_qubits;
    s->workers = qsim_plat_n_cores();
    s->dim = dim;
    s->hint = hint;
    s->re = (qs_real *)s->block;
    s->im = (qs_real *)(void *)((unsigned char *)s->block + stride);

    qsim_rng_seed(&s->rng, QSIM_DEFAULT_SEED, QSIM_RNG_DEFAULT_STREAM);
    qsim_reset(s);

    return s;
}

void qsim_free(qsim_state *s)
{
    if (s == NULL) {
        return;
    }
    qsim_plat_free(s->block);
    qsim_plat_free(s);
}

void qsim_reset(qsim_state *s)
{
    assert(s != NULL);

    /* All-zero bits is +0.0 in IEEE 754, so memset is a legitimate way to clear
     * an amplitude array and is far faster than a store loop on the target. */
    const size_t bytes = (size_t)s->dim * sizeof(qs_real);
    memset(s->re, 0, bytes);
    memset(s->im, 0, bytes);

    s->re[0] = QS_C(1.0); /* |00...0> */

    /* The RNG is deliberately left alone: resetting the register between shots
     * must not replay the same measurement outcomes. */
}

void qsim_set_workers(qsim_state *s, unsigned workers)
{
    assert(s != NULL);
    s->workers = workers == 0u ? 1u : workers;
}

unsigned qsim_workers(const qsim_state *s)
{
    assert(s != NULL);
    return s->workers;
}

void qsim_seed(qsim_state *s, uint64_t seed)
{
    assert(s != NULL);
    qsim_rng_seed(&s->rng, seed, QSIM_RNG_DEFAULT_STREAM);
}

unsigned qsim_n_qubits(const qsim_state *s)
{
    assert(s != NULL);
    return s->n_qubits;
}

uint64_t qsim_dim(const qsim_state *s)
{
    assert(s != NULL);
    return s->dim;
}

const qs_real *qsim_re(const qsim_state *s)
{
    assert(s != NULL);
    return s->re;
}

const qs_real *qsim_im(const qsim_state *s)
{
    assert(s != NULL);
    return s->im;
}
