/*
 * qsim_measure.c - measurement, collapse, sampling, norms.
 *
 * Everything here is a reduction or a sweep over the whole vector, and none of it
 * allocates.
 *
 * Summation. Reductions use pairwise summation rather than a running accumulator:
 * a serial single-precision sum over 2^22 terms loses on the order of log2(N)
 * low-order bits, which would put the error of the measurement on the same scale
 * as the single-precision error phase 5 exists to quantify. Pairwise costs
 * recursion depth log2(N/256), no extra passes, and vectorises at least as well
 * as a serial chain.
 *
 * Sampling. A cumulative distribution over 2^n entries cannot be materialised -
 * that is a second state vector. Instead the uniform draws are sorted first and
 * resolved in a single sweep, which is O(dim + shots*log shots) time and O(1)
 * extra memory. Sorting is exact and needs no floating-point comparisons: for
 * non-negative IEEE 754 values the unsigned bit pattern is monotonic in the
 * value, so the draws are sorted as integers.
 */

#include <limits.h>
#include <string.h>

#include "qsim_internal.h"

/* Serial base case of the pairwise recursion. 256 keeps the depth at 14 for a
 * 22-qubit register while amortising the call overhead over enough work. */
#define PAIRWISE_BASE 256u

/*
 * Below this, a branch probability is treated as empty rather than renormalised
 * by 1/sqrt(p). Deliberately the same constant in both the single- and the
 * double-precision configuration, even though it is coarse for the latter: the
 * two builds must take the same branch for the same seed, or the phase 5 error
 * study would be comparing two different experiments.
 */
#define QSIM_PROB_EPS QS_C(1.0e-12)

/* Uniform draws buffered on the stack by qsim_sample, which has no scratch array
 * of its own to borrow. 256 slots is 2 KB, acceptable on a FreeRTOS task. */
#define SAMPLE_BATCH 256u

/* -- exact ordering of non-negative reals as integers --------------------- */

#if defined(QSIM_REAL_DOUBLE)
typedef uint64_t qs_bits;
#else
typedef uint32_t qs_bits;
#endif

_Static_assert(sizeof(qs_bits) == sizeof(qs_real),
               "qs_bits must be the integer twin of qs_real");

static uint64_t real_to_bits(qs_real v)
{
    union {
        qs_real r;
        qs_bits b;
    } u;
    u.r = v;
    return (uint64_t)u.b;
}

static qs_real bits_to_real(uint64_t v)
{
    union {
        qs_real r;
        qs_bits b;
    } u;
    u.b = (qs_bits)v;
    return u.r;
}

/* -- pairwise reductions -------------------------------------------------- */

static qs_real sq_sum(const qs_real *re, const qs_real *im, uint64_t n)
{
    if (n <= PAIRWISE_BASE) {
        qs_real acc = QS_C(0.0);
        for (uint64_t i = 0; i < n; ++i) {
            acc += re[i] * re[i] + im[i] * im[i];
        }
        return acc;
    }

    const uint64_t half = n >> 1;
    return sq_sum(re, im, half) + sq_sum(re + half, im + half, n - half);
}

/*
 * Pairwise sum over `n_runs` contiguous runs of `run` amplitudes each, the first
 * starting at `first` and the rest every `span` indices. This is the shape a
 * single-qubit marginal has: the amplitudes where bit q is 1 are runs of 2^q
 * every 2^(q+1).
 */
static qs_real sq_sum_runs(const qs_real *re, const qs_real *im, uint64_t first,
                           uint64_t span, uint64_t run, uint64_t n_runs)
{
    if (n_runs == 1u) {
        return sq_sum(re + first, im + first, run);
    }

    const uint64_t half = n_runs >> 1;
    return sq_sum_runs(re, im, first, span, run, half)
           + sq_sum_runs(re, im, first + half * span, span, run, n_runs - half);
}

static qs_real prob_one(const qsim_state *s, unsigned qubit)
{
    const uint64_t stride = UINT64_C(1) << qubit;
    const uint64_t span = stride << 1;

    return sq_sum_runs(s->re, s->im, stride, span, stride, s->dim / span);
}

qs_real qsim_norm(const qsim_state *s)
{
    assert(s != NULL);
    return QS_SQRT(sq_sum(s->re, s->im, s->dim));
}

qs_real qsim_probability(const qsim_state *s, uint64_t basis_index)
{
    assert(s != NULL);
    assert(basis_index < s->dim);

    const qs_real re = s->re[basis_index];
    const qs_real im = s->im[basis_index];
    return re * re + im * im;
}

qs_real qsim_qubit_probability(const qsim_state *s, unsigned qubit)
{
    assert(s != NULL);
    assert(qubit < s->n_qubits);
    return prob_one(s, qubit);
}

/* -- projective measurement ---------------------------------------------- */

int qsim_measure(qsim_state *s, unsigned qubit)
{
    assert(s != NULL);
    assert(qubit < s->n_qubits);

    const qs_real p1 = prob_one(s, qubit);
    const qs_real p0 = QS_C(1.0) - p1;

    int outcome = qsim_rng_next_unit(&s->rng) < p1 ? 1 : 0;
    qs_real p = outcome != 0 ? p1 : p0;

    if (p < QSIM_PROB_EPS) {
        /*
         * The sampled branch carries no amplitude worth keeping. This is
         * reachable: a draw of exactly 0.0 selects branch 1 even when p1 has
         * rounded down to something negligible after a deep single-precision
         * circuit. Take the other branch instead of scaling by 1/sqrt(~0).
         */
        outcome ^= 1;
        p = outcome != 0 ? p1 : p0;

        if (p < QSIM_PROB_EPS) {
            /* Both branches empty means the register is not normalised, which is
             * a bug elsewhere. Leave the state alone rather than filling it with
             * infinities and hiding the cause. */
            assert(0 && "qsim_measure on an unnormalised register");
            return outcome;
        }
    }

    const uint64_t dim = s->dim;
    const uint64_t stride = UINT64_C(1) << qubit;
    const uint64_t span = stride << 1;

    /* Offsets rather than a branch inside the loop. */
    const uint64_t keep_off = outcome != 0 ? stride : 0u;
    const uint64_t drop_off = outcome != 0 ? 0u : stride;

    const qs_real scale = QS_C(1.0) / QS_SQRT(p);

    qs_real *restrict re = s->re;
    qs_real *restrict im = s->im;

    for (uint64_t block = 0; block < dim; block += span) {
        for (uint64_t off = 0; off < stride; ++off) {
            const uint64_t base = block + off;
            const uint64_t keep = base + keep_off;
            const uint64_t drop = base + drop_off;

            re[keep] *= scale;
            im[keep] *= scale;
            re[drop] = QS_C(0.0);
            im[drop] = QS_C(0.0);
        }
    }

    return outcome;
}

/* -- sampling ------------------------------------------------------------ */

static void sift_down(uint64_t *a, unsigned root, unsigned n)
{
    for (;;) {
        unsigned child = 2u * root + 1u;
        if (child >= n) {
            return;
        }
        if (child + 1u < n && a[child + 1u] > a[child]) {
            child++;
        }
        if (a[root] >= a[child]) {
            return;
        }

        const uint64_t tmp = a[root];
        a[root] = a[child];
        a[child] = tmp;
        root = child;
    }
}

/* In place, no allocation, O(n log n) worst case - which is why heapsort and not
 * quicksort: a pathological input must not turn into O(n^2) on the target. */
static void heapsort_u64(uint64_t *a, unsigned n)
{
    assert(n <= UINT_MAX / 2u); /* 2*root+1 must not overflow */

    if (n < 2u) {
        return;
    }

    for (unsigned i = n / 2u; i-- > 0u;) {
        sift_down(a, i, n);
    }
    for (unsigned end = n; end-- > 1u;) {
        const uint64_t tmp = a[0];
        a[0] = a[end];
        a[end] = tmp;
        sift_down(a, 0u, end);
    }
}

/*
 * Draws k samples into slots[0..k-1], which is used as its own scratch space:
 * first the uniform bit patterns, then the basis indices. Safe in place because
 * slot `next` is read immediately before it is overwritten and never read again,
 * and legitimate because shots are exchangeable - the caller receives a multiset,
 * not a per-shot ordered sequence.
 */
static void sample_into(qsim_state *s, uint64_t *slots, unsigned k)
{
    for (unsigned i = 0; i < k; ++i) {
        slots[i] = real_to_bits(qsim_rng_next_unit(&s->rng));
    }
    heapsort_u64(slots, k);

    const qs_real *restrict re = s->re;
    const qs_real *restrict im = s->im;
    const uint64_t dim = s->dim;

    /*
     * Compensated (Kahan) accumulation of the cumulative distribution. A plain
     * running sum over millions of single-precision terms drifts enough to skew
     * the bucket boundaries towards the end of the sweep, which would bias the
     * high-index outcomes.
     *
     * Not covered by any host test: at the register sizes the host suite runs,
     * the drift is around 1e-5, and distinguishing that statistically would need
     * on the order of 1e10 samples. Removing the compensation here leaves every
     * test green (tools/mutation_test.sh reports it as a known survivor). It is
     * validated in phase 5 instead, by running one seed through the float and the
     * double build and comparing the outcome multisets directly.
     */
    qs_real cum = QS_C(0.0);
    qs_real comp = QS_C(0.0);

    unsigned next = 0;
    uint64_t support = 0; /* last index seen carrying probability */

    for (uint64_t i = 0; i < dim && next < k; ++i) {
        const qs_real p = re[i] * re[i] + im[i] * im[i];
        if (p > QS_C(0.0)) {
            support = i;
        }

        const qs_real y = p - comp;
        const qs_real t = cum + y;
        comp = (t - cum) - y;
        cum = t;

        /* Strictly less: outcome i is the first index whose cumulative
         * probability exceeds the draw. Using <= would assign a draw that lands
         * exactly on a boundary to i instead of i+1, which is wrong but only on a
         * set of measure 2^-24, so no test can tell the two apart. */
        while (next < k && bits_to_real(slots[next]) < cum) {
            slots[next++] = i;
        }
    }

    /*
     * Rounding can leave the total a hair below 1, stranding the last draws. They
     * belong to the last outcome that actually has amplitude, not to dim-1, which
     * may well be an impossible outcome.
     *
     * Defensive, and unreachable from any host test: with a normalised register
     * and draws capped at 1 - 2^-24, the compensated sum always overtakes the
     * largest draw. Replacing `support` with dim-1 leaves every test green
     * (tools/mutation_test.sh reports it as a known survivor). Kept anyway,
     * because the alternative on an almost-normalised register is a sample landing
     * on an impossible outcome, which is far harder to diagnose than this is to
     * justify.
     */
    while (next < k) {
        slots[next++] = support;
    }
}

void qsim_sample_shots(qsim_state *s, unsigned shots, uint64_t *out)
{
    assert(s != NULL);
    assert(shots == 0u || out != NULL);

    if (shots == 0u) {
        return;
    }
    sample_into(s, out, shots);
}

void qsim_sample(qsim_state *s, unsigned shots, uint32_t *counts)
{
    assert(s != NULL);
    assert(counts != NULL);

    if (s->n_qubits > QSIM_SAMPLE_DENSE_MAX_QUBITS) {
        assert(0 && "qsim_sample: register too large, use qsim_sample_shots");
        return;
    }

    memset(counts, 0, (size_t)s->dim * sizeof *counts);

    /* Batched so the uniform draws fit on the stack: one sweep of the vector per
     * batch, which at 16 qubits and 8192 shots is 32 sweeps of 65536. */
    uint64_t batch[SAMPLE_BATCH];
    unsigned left = shots;

    while (left > 0u) {
        const unsigned k = left < SAMPLE_BATCH ? left : SAMPLE_BATCH;
        sample_into(s, batch, k);
        for (unsigned i = 0; i < k; ++i) {
            counts[batch[i]]++;
        }
        left -= k;
    }
}
