/*
 * error_study.c - where single precision stops being good enough.
 *
 * The kernel is written once and compiled twice, so the double build is not a
 * model of the float one: it is the same code, the same gate order, the same
 * random decisions, with one thing changed. Whatever the two disagree about is
 * what single precision costs, and nothing else.
 *
 * How it runs
 * -----------
 * One binary per precision, because both libraries export the same symbols and
 * cannot be linked into one program. The double build writes a reference state
 * to a file and the float build reads it back and reports the metrics:
 *
 *     error_study_f64 --circuit random --qubits 16 --depth 1000 --write ref.bin
 *     error_study     --circuit random --qubits 16 --depth 1000 --compare ref.bin
 *
 * tools/error_study.sh drives the sweep. The dump is always written as doubles
 * whatever the build, so the same file format can hold a reference produced by
 * something else entirely - which is what the Qiskit half of this phase will
 * need.
 *
 * Same circuit, twice
 * -------------------
 * The generator draws from qsim_rng, which yields exactly 24 mantissa bits in
 * both configurations for precisely this reason, so both builds make the same
 * choices in the same order. Angles are computed in double and handed over as
 * qs_real, so the float build receives the nearest float to the same real angle.
 * That rounding is deliberately *included* in what is measured: a simulator that
 * cannot represent the circuit it was given has already lost the digits, and
 * pretending otherwise would flatter the result.
 *
 * What is measured
 * ----------------
 *   max amplitude error   the largest deviation in any real or imaginary part
 *   L2 distance           || psi_float - psi_double ||, the whole-state error
 *   infidelity            1 - |<psi_double|psi_float>|^2, which is what an
 *                         experiment would notice, and which grows as the
 *                         square of the L2 distance while it is small
 *   norm defect           | ||psi_float|| - 1 |, the only one of these a user
 *                         can compute without a reference
 *   phase-aligned L2      the same distance after dividing out the best-fit
 *                         global phase. A global phase is unobservable, and two
 *                         simulators can legitimately disagree about it - ours
 *                         and Qiskit do, over rz - so a comparison that does not
 *                         separate it reports a difference that is not one
 *   direction error       the infidelity again, but with both states normalised
 *                         first. This is the one that separates a state that has
 *                         drifted from one that has merely shrunk: the second is
 *                         a single division away from being correct and the first
 *                         is not, and the raw infidelity cannot tell them apart
 *   max probability error over basis states: the number that decides whether a
 *                         histogram is trustworthy
 *   total variation       half the sum of those, i.e. how far the two
 *                         distributions are apart as distributions
 *
 * Everything is accumulated in double with pairwise summation, for the same
 * reason the kernel's reductions are: a serial sum over 2^20 terms would lose
 * more than the quantity being measured.
 */

#include <inttypes.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "qasm.h"
#include "qsim.h"
#include "qsim_platform.h"
#include "qsim_rng.h"

/* -- the reference dump ---------------------------------------------------- */

/*
 * A header and then 2^n doubles of real part followed by 2^n of imaginary.
 * Always double, always host byte order - this file never leaves the machine
 * that made it, and a portable encoding would be a lie about what it is for.
 */
#define DUMP_MAGIC "QSIMSTATE001"
#define DUMP_MAGIC_LEN 12

typedef struct {
    char magic[DUMP_MAGIC_LEN];
    uint32_t n_qubits;
    uint32_t reserved;
} dump_header;

static int dump_write(const char *path, const qsim_state *s)
{
    FILE *f = fopen(path, "wb");
    if (f == NULL) {
        fprintf(stderr, "error_study: cannot write %s\n", path);
        return 0;
    }

    dump_header h;
    memcpy(h.magic, DUMP_MAGIC, DUMP_MAGIC_LEN);
    h.n_qubits = qsim_n_qubits(s);
    h.reserved = 0u;

    int ok = fwrite(&h, sizeof h, 1u, f) == 1u;

    const uint64_t dim = qsim_dim(s);
    const qs_real *parts[2] = {qsim_re(s), qsim_im(s)};

    for (unsigned half = 0; half < 2u && ok; ++half) {
        for (uint64_t i = 0; i < dim && ok; ++i) {
            const double v = (double)parts[half][i];
            ok = fwrite(&v, sizeof v, 1u, f) == 1u;
        }
    }

    if (!ok) {
        fprintf(stderr, "error_study: short write to %s\n", path);
    }
    (void)fclose(f);
    return ok;
}

/* Reads a dump into two freshly allocated arrays of 2^n doubles. */
static int dump_read(const char *path, unsigned n_qubits, double **re, double **im)
{
    FILE *f = fopen(path, "rb");
    if (f == NULL) {
        fprintf(stderr, "error_study: cannot read %s\n", path);
        return 0;
    }

    dump_header h;
    if (fread(&h, sizeof h, 1u, f) != 1u
        || memcmp(h.magic, DUMP_MAGIC, DUMP_MAGIC_LEN) != 0) {
        fprintf(stderr, "error_study: %s is not a state dump\n", path);
        (void)fclose(f);
        return 0;
    }
    if (h.n_qubits != n_qubits) {
        fprintf(stderr, "error_study: %s holds %u qubits, expected %u\n", path,
                h.n_qubits, n_qubits);
        (void)fclose(f);
        return 0;
    }

    const uint64_t dim = UINT64_C(1) << n_qubits;
    *re = malloc((size_t)dim * sizeof **re);
    *im = malloc((size_t)dim * sizeof **im);
    if (*re == NULL || *im == NULL) {
        fprintf(stderr, "error_study: out of memory reading %s\n", path);
        free(*re);
        free(*im);
        (void)fclose(f);
        return 0;
    }

    const int ok = fread(*re, sizeof **re, (size_t)dim, f) == (size_t)dim
                   && fread(*im, sizeof **im, (size_t)dim, f) == (size_t)dim;
    if (!ok) {
        fprintf(stderr, "error_study: %s is truncated\n", path);
        free(*re);
        free(*im);
    }
    (void)fclose(f);
    return ok;
}

/* -- circuits -------------------------------------------------------------- */

/*
 * Four circuits, chosen because they fail differently.
 *
 *   ghz     only H and CX: every coefficient is exactly 0, 1 or 1/sqrt(2), and
 *           the permutations are exact. It is the control - if this one shows
 *           an error, the error is not in the arithmetic.
 *   random  the standard error-accumulation workload, and the one whose error
 *           should grow with depth like a random walk.
 *   qft     structured and phase-heavy: every gate is a small rotation, and the
 *           cancellations are what make a transform hard to get right.
 *   shor    a whole algorithm, so the question it answers is the one that
 *           matters: does the answer survive.
 */
typedef enum { CIRCUIT_GHZ, CIRCUIT_RANDOM, CIRCUIT_QFT, CIRCUIT_SHOR } circuit_kind;

static const char *circuit_name(circuit_kind k)
{
    switch (k) {
    case CIRCUIT_GHZ:    return "ghz";
    case CIRCUIT_RANDOM: return "random";
    case CIRCUIT_QFT:    return "qft";
    case CIRCUIT_SHOR:   return "shor";
    }
    return "?";
}

static int circuit_from_name(const char *name, circuit_kind *out)
{
    if (strcmp(name, "ghz") == 0)    { *out = CIRCUIT_GHZ;    return 1; }
    if (strcmp(name, "random") == 0) { *out = CIRCUIT_RANDOM; return 1; }
    if (strcmp(name, "qft") == 0)    { *out = CIRCUIT_QFT;    return 1; }
    if (strcmp(name, "shor") == 0)   { *out = CIRCUIT_SHOR;   return 1; }
    return 0;
}

/* An angle in [0, 2*pi), computed in double and narrowed once on the way in, so
 * both builds are given the same real number to the extent they can hold it. */
static qs_real random_angle(qsim_rng *rng)
{
    const double unit = (double)qsim_rng_next_unit(rng);
    return (qs_real)(unit * 6.283185307179586);
}

static void build_ghz(qsim_state *s)
{
    const unsigned n = qsim_n_qubits(s);

    qsim_h(s, 0u);
    for (unsigned q = 0; q + 1u < n; ++q) {
        qsim_cx(s, q, q + 1u);
    }
}

static void build_random(qsim_state *s, unsigned depth, uint64_t seed)
{
    const unsigned n = qsim_n_qubits(s);
    qsim_rng rng;
    qsim_rng_seed(&rng, seed, QSIM_RNG_DEFAULT_STREAM);

    for (unsigned q = 0; q < n; ++q) {
        qsim_h(s, q); /* start away from a basis state */
    }

    for (unsigned g = 0; g < depth; ++g) {
        const unsigned pick = qsim_rng_next_u32(&rng) % 7u;
        const unsigned a = qsim_rng_next_u32(&rng) % n;

        switch (pick) {
        case 0: qsim_rx(s, a, random_angle(&rng)); break;
        case 1: qsim_ry(s, a, random_angle(&rng)); break;
        case 2: qsim_rz(s, a, random_angle(&rng)); break;
        case 3: qsim_t(s, a); break;
        case 4: qsim_h(s, a); break;
        default: {
            if (n < 2u) {
                qsim_h(s, a);
                break;
            }
            unsigned b = qsim_rng_next_u32(&rng) % n;
            if (b == a) {
                b = (a + 1u) % n;
            }
            if (pick == 5u) {
                qsim_cx(s, a, b);
            } else {
                qsim_cp(s, a, b, random_angle(&rng));
            }
            break;
        }
        }
    }
}

/* The textbook QFT, applied to a state that is not a basis state so that every
 * phase matters. `depth` is how many times it is applied and undone. */
static void build_qft(qsim_state *s, unsigned depth)
{
    const unsigned n = qsim_n_qubits(s);
    const double pi = 3.141592653589793;

    for (unsigned q = 0; q < n; ++q) {
        qsim_h(s, q);
        qsim_t(s, q);
    }

    const unsigned rounds = depth == 0u ? 1u : depth;
    for (unsigned r = 0; r < rounds; ++r) {
        for (unsigned j = 0; j < n; ++j) {
            qsim_h(s, j);
            for (unsigned k = j + 1u; k < n; ++k) {
                qsim_cp(s, k, j, (qs_real)(pi / (double)(UINT64_C(1) << (k - j))));
            }
        }
        for (unsigned q = 0; q < n / 2u; ++q) {
            qsim_swap(s, q, n - 1u - q);
        }
    }
}

/*
 * Shor factoring 15 with base 7, as circuits/shor15.qasm does it, but built
 * directly so the study does not depend on the parser. The counting register is
 * whatever is left above the four work qubits.
 */
static void build_shor(qsim_state *s)
{
    const unsigned n = qsim_n_qubits(s);
    if (n < 6u) {
        build_ghz(s);
        return;
    }

    const unsigned w = n - 4u; /* first work qubit */
    const double pi = 3.141592653589793;

    qsim_x(s, w);
    for (unsigned j = 0; j < w; ++j) {
        qsim_h(s, j);
    }

    for (unsigned j = 0; j < w; ++j) {
        /* U^(2^j), capped at 64 applications. The order of 7 mod 15 is 4, so
         * every block from j = 2 up is the identity however many times it is
         * written out; the cap changes the running time and not the state. */
        const uint64_t reps = UINT64_C(1) << (j < 6u ? j : 6u);
        for (uint64_t k = 0; k < reps; ++k) {
            /* controlled multiplication by 7 mod 15: three Fredkins and four
             * CNOTs, with each Fredkin as cx, ccx, cx since the core has no
             * cswap of its own */
            qsim_cx(s, w + 1u, w);
            qsim_ccx(s, j, w, w + 1u);
            qsim_cx(s, w + 1u, w);

            qsim_cx(s, w + 2u, w + 1u);
            qsim_ccx(s, j, w + 1u, w + 2u);
            qsim_cx(s, w + 2u, w + 1u);

            qsim_cx(s, w + 3u, w + 2u);
            qsim_ccx(s, j, w + 2u, w + 3u);
            qsim_cx(s, w + 3u, w + 2u);

            for (unsigned b = 0; b < 4u; ++b) {
                qsim_cx(s, j, w + b);
            }
        }
    }

    /* inverse QFT over the counting register */
    for (unsigned q = 0; q < w / 2u; ++q) {
        qsim_swap(s, q, w - 1u - q);
    }
    for (unsigned j = 0; j < w; ++j) {
        for (unsigned m = 0; m < j; ++m) {
            qsim_cp(s, m, j, (qs_real)(-pi / (double)(UINT64_C(1) << (j - m))));
        }
        qsim_h(s, j);
    }
}

/*
 * A circuit from a file, run through the real parser rather than rebuilt here.
 * That is the point of it for the Qiskit comparison: both simulators are handed
 * the same text, so a disagreement is about the gates and not about two people
 * transcribing the same circuit into two languages.
 */
static qsim_state *run_qasm_file(const char *path, unsigned *n_qubits)
{
    FILE *f = fopen(path, "rb");
    if (f == NULL) {
        fprintf(stderr, "error_study: cannot open %s\n", path);
        return NULL;
    }
    if (fseek(f, 0, SEEK_END) != 0) {
        (void)fclose(f);
        return NULL;
    }
    const long size = ftell(f);
    rewind(f);
    if (size < 0) {
        (void)fclose(f);
        return NULL;
    }

    char *text = malloc((size_t)size + 1u);
    if (text == NULL) {
        (void)fclose(f);
        return NULL;
    }
    const size_t len = fread(text, 1u, (size_t)size, f);
    (void)fclose(f);

    qasm_error err;
    memset(&err, 0, sizeof err);
    qasm_program *p = qasm_parse(text, len, &err);
    free(text);

    if (p == NULL) {
        fprintf(stderr, "error_study: %s:%d:%d: %s\n", path, err.line, err.column,
                err.message);
        return NULL;
    }

    /* A state-vector comparison is only defined for a unitary circuit. */
    for (size_t i = 0; i < qasm_n_inst(p); ++i) {
        const uint8_t op = qasm_inst_list(p)[i].op;
        if (op == (uint8_t)QASM_OP_MEASURE || op == (uint8_t)QASM_OP_RESET) {
            fprintf(stderr,
                    "error_study: %s contains %s, and a state vector is only "
                    "defined for a circuit without one\n",
                    path, qasm_op_name((qasm_op)op));
            qasm_free(p);
            return NULL;
        }
    }

    qsim_state *s = qsim_alloc(qasm_n_qubits(p), QSIM_MEM_AUTO);
    if (s == NULL) {
        qasm_free(p);
        return NULL;
    }
    qsim_set_workers(s, 1u);

    if (qasm_run(p, s, NULL, 0u) != QASM_OK) {
        fprintf(stderr, "error_study: %s did not run\n", path);
        qsim_free(s);
        qasm_free(p);
        return NULL;
    }

    *n_qubits = qasm_n_qubits(p);
    qasm_free(p);
    return s;
}

static void build_circuit(qsim_state *s, circuit_kind kind, unsigned depth,
                          uint64_t seed)
{
    switch (kind) {
    case CIRCUIT_GHZ:    build_ghz(s); return;
    case CIRCUIT_RANDOM: build_random(s, depth, seed); return;
    case CIRCUIT_QFT:    build_qft(s, depth); return;
    case CIRCUIT_SHOR:   build_shor(s); return;
    }
}

/* -- metrics --------------------------------------------------------------- */

/* Pairwise summation, for the same reason qsim_measure.c uses it: a serial sum
 * over a million terms loses more than the quantity being measured. */
static double pairwise(const double *v, uint64_t n)
{
    if (n == 0u) {
        return 0.0;
    }
    if (n <= 128u) {
        double acc = 0.0;
        for (uint64_t i = 0; i < n; ++i) {
            acc += v[i];
        }
        return acc;
    }
    const uint64_t half = n / 2u;
    return pairwise(v, half) + pairwise(v + half, n - half);
}

typedef struct {
    double max_amplitude;
    double l2;
    double phase_l2;
    double global_phase;
    double infidelity;
    double direction;
    double norm_defect;
    double max_probability;
    double total_variation;
} metrics;

static metrics compare_states(const qsim_state *got, const double *ref_re,
                              const double *ref_im, double *scratch)
{
    const uint64_t dim = qsim_dim(got);
    const qs_real *g_re = qsim_re(got);
    const qs_real *g_im = qsim_im(got);

    metrics m;
    m.max_amplitude = 0.0;
    m.max_probability = 0.0;

    /* squared amplitude difference, for the L2 distance */
    for (uint64_t i = 0; i < dim; ++i) {
        const double d_re = (double)g_re[i] - ref_re[i];
        const double d_im = (double)g_im[i] - ref_im[i];

        if (fabs(d_re) > m.max_amplitude) {
            m.max_amplitude = fabs(d_re);
        }
        if (fabs(d_im) > m.max_amplitude) {
            m.max_amplitude = fabs(d_im);
        }
        scratch[i] = d_re * d_re + d_im * d_im;
    }
    m.l2 = sqrt(pairwise(scratch, dim));

    /* norm of the float state */
    for (uint64_t i = 0; i < dim; ++i) {
        const double re = (double)g_re[i], im = (double)g_im[i];
        scratch[i] = re * re + im * im;
    }
    m.norm_defect = fabs(sqrt(pairwise(scratch, dim)) - 1.0);

    /* overlap <ref|got>, real and imaginary parts summed separately */
    for (uint64_t i = 0; i < dim; ++i) {
        scratch[i] = ref_re[i] * (double)g_re[i] + ref_im[i] * (double)g_im[i];
    }
    const double ov_re = pairwise(scratch, dim);

    for (uint64_t i = 0; i < dim; ++i) {
        scratch[i] = ref_re[i] * (double)g_im[i] - ref_im[i] * (double)g_re[i];
    }
    const double ov_im = pairwise(scratch, dim);

    /* The best-fit global phase between the two states, and the distance that
     * remains once it is removed. */
    m.global_phase = atan2(ov_im, ov_re);
    {
        const double c = cos(-m.global_phase), sn = sin(-m.global_phase);
        for (uint64_t i = 0; i < dim; ++i) {
            const double gr = (double)g_re[i], gi = (double)g_im[i];
            const double rr = gr * c - gi * sn;
            const double ri = gr * sn + gi * c;
            const double d_re = rr - ref_re[i];
            const double d_im = ri - ref_im[i];
            scratch[i] = d_re * d_re + d_im * d_im;
        }
        m.phase_l2 = sqrt(pairwise(scratch, dim));
    }

    const double fidelity = ov_re * ov_re + ov_im * ov_im;
    m.infidelity = fidelity >= 1.0 ? 0.0 : 1.0 - fidelity;

    /* The same overlap with both states normalised. The reference is not exactly
     * normalised either - it is a simulation too, just a better one - so both
     * norms are divided out rather than assuming either is 1. */
    for (uint64_t i = 0; i < dim; ++i) {
        scratch[i] = ref_re[i] * ref_re[i] + ref_im[i] * ref_im[i];
    }
    const double ref_sq = pairwise(scratch, dim);
    const double got_sq = (1.0 - m.norm_defect) * (1.0 - m.norm_defect);
    const double denom = ref_sq * got_sq;
    const double direction_fidelity = denom > 0.0 ? fidelity / denom : 1.0;
    m.direction = direction_fidelity >= 1.0 ? 0.0 : 1.0 - direction_fidelity;

    /* probabilities */
    for (uint64_t i = 0; i < dim; ++i) {
        const double p_got = (double)g_re[i] * (double)g_re[i]
                             + (double)g_im[i] * (double)g_im[i];
        const double p_ref = ref_re[i] * ref_re[i] + ref_im[i] * ref_im[i];
        const double d = fabs(p_got - p_ref);

        if (d > m.max_probability) {
            m.max_probability = d;
        }
        scratch[i] = d;
    }
    m.total_variation = 0.5 * pairwise(scratch, dim);

    return m;
}

/* -- driver ---------------------------------------------------------------- */

/*
 * Does the loss of precision change what you actually measure?
 *
 * Both builds draw from the same generator, which yields the same 24 mantissa
 * bits for the same seed by design, so the random numbers are identical and any
 * disagreement comes from the cumulative probabilities they are compared
 * against. This is the experiment phase 1 wrote down and could not run: the
 * sampling sweep's Kahan compensation is invisible to every test in the suite,
 * and this is what it is invisible to.
 */
static int sample_write(const char *path, qsim_state *s, unsigned shots)
{
    uint64_t *out = malloc((size_t)shots * sizeof *out);
    if (out == NULL) {
        return 0;
    }
    qsim_sample_shots(s, shots, out);

    FILE *f = fopen(path, "wb");
    if (f == NULL) {
        free(out);
        return 0;
    }
    const int ok = fwrite(out, sizeof *out, shots, f) == shots;
    (void)fclose(f);
    free(out);
    return ok;
}

/*
 * How many draws differ, and by how much. The second question is the one that
 * matters: sampling walks a cumulative sum over 2^n probabilities, so an error
 * of e in that sum moves the boundary between two adjacent basis states by
 * about e * 2^n places. If the disagreements are all by one neighbouring index,
 * the two builds are drawing from the same distribution and merely disagree
 * about which side of a boundary a draw fell on. If they were scattered, the
 * distributions themselves would differ.
 */
static int sample_compare(const char *path, qsim_state *s, unsigned shots,
                          unsigned *differing, uint64_t *max_gap,
                          double *mean_gap)
{
    uint64_t *mine = malloc((size_t)shots * sizeof *mine);
    uint64_t *theirs = malloc((size_t)shots * sizeof *theirs);
    if (mine == NULL || theirs == NULL) {
        free(mine);
        free(theirs);
        return 0;
    }
    qsim_sample_shots(s, shots, mine);

    FILE *f = fopen(path, "rb");
    if (f == NULL || fread(theirs, sizeof *theirs, shots, f) != shots) {
        if (f != NULL) {
            (void)fclose(f);
        }
        free(mine);
        free(theirs);
        return 0;
    }
    (void)fclose(f);

    unsigned n = 0u;
    uint64_t worst = 0u;
    double total = 0.0;

    for (unsigned i = 0; i < shots; ++i) {
        if (mine[i] == theirs[i]) {
            continue;
        }
        n++;
        const uint64_t gap = mine[i] > theirs[i] ? mine[i] - theirs[i]
                                                 : theirs[i] - mine[i];
        if (gap > worst) {
            worst = gap;
        }
        total += (double)gap;
    }
    *differing = n;
    *max_gap = worst;
    *mean_gap = n == 0u ? 0.0 : total / (double)n;

    free(mine);
    free(theirs);
    return 1;
}

static void usage(void)
{
    printf("usage: error_study (--circuit ghz|random|qft|shor --qubits N "
           "[--depth D] [--seed S] | --qasm FILE)\n"
           "                   [--shots N] (--write FILE | --compare FILE)\n"
           "\n"
           "The double build writes a reference, the float build compares "
           "against it.\n"
           "tools/error_study.sh drives the sweep.\n");
}

static int parse_uint(const char *s, unsigned *out)
{
    char *end = NULL;
    const unsigned long v = strtoul(s, &end, 10);

    if (end == s || *end != '\0' || v > 1000000000ul) {
        return 0;
    }
    *out = (unsigned)v;
    return 1;
}

int main(int argc, char **argv)
{
    circuit_kind kind = CIRCUIT_RANDOM;
    unsigned n_qubits = 12u;
    unsigned depth = 100u;
    unsigned seed = 1u;
    const char *write_path = NULL;
    const char *compare_path = NULL;
    const char *qasm_path = NULL;
    unsigned shots = 0u;

    for (int i = 1; i < argc; ++i) {
        const char *a = argv[i];
        const int has_next = i + 1 < argc;

        if (has_next && strcmp(a, "--circuit") == 0) {
            if (!circuit_from_name(argv[++i], &kind)) {
                usage();
                return 2;
            }
        } else if (has_next && strcmp(a, "--qubits") == 0) {
            if (!parse_uint(argv[++i], &n_qubits) || n_qubits < 1u
                || n_qubits > 26u) {
                usage();
                return 2;
            }
        } else if (has_next && strcmp(a, "--depth") == 0) {
            if (!parse_uint(argv[++i], &depth)) {
                usage();
                return 2;
            }
        } else if (has_next && strcmp(a, "--seed") == 0) {
            if (!parse_uint(argv[++i], &seed)) {
                usage();
                return 2;
            }
        } else if (has_next && strcmp(a, "--qasm") == 0) {
            qasm_path = argv[++i];
        } else if (has_next && strcmp(a, "--shots") == 0) {
            if (!parse_uint(argv[++i], &shots)) {
                usage();
                return 2;
            }
        } else if (has_next && strcmp(a, "--write") == 0) {
            write_path = argv[++i];
        } else if (has_next && strcmp(a, "--compare") == 0) {
            compare_path = argv[++i];
        } else {
            usage();
            return 2;
        }
    }

    if ((write_path == NULL) == (compare_path == NULL)) {
        usage();
        return 2;
    }

    qsim_state *s = NULL;
    double seconds = 0.0;

    if (qasm_path != NULL) {
        const uint64_t t0 = qsim_plat_now_us();
        s = run_qasm_file(qasm_path, &n_qubits);
        seconds = (double)(qsim_plat_now_us() - t0) / 1e6;
        if (s == NULL) {
            return 1;
        }
    } else {
        s = qsim_alloc(n_qubits, QSIM_MEM_AUTO);
        if (s == NULL) {
            fprintf(stderr, "error_study: cannot allocate %u qubits\n", n_qubits);
            return 1;
        }

        /* Serial on purpose: the split is bit-exact, but a study of rounding
         * should not have to rely on that being true to be believed. */
        qsim_set_workers(s, 1u);

        const uint64_t t0 = qsim_plat_now_us();
        build_circuit(s, kind, depth, seed);
        seconds = (double)(qsim_plat_now_us() - t0) / 1e6;
    }

    if (write_path != NULL) {
        const int ok = shots != 0u ? sample_write(write_path, s, shots)
                                   : dump_write(write_path, s);
        qsim_free(s);
        if (!ok) {
            fprintf(stderr, "error_study: could not write %s\n", write_path);
        }
        return ok ? 0 : 1;
    }

    if (shots != 0u) {
        unsigned differing = 0u;
        uint64_t max_gap = 0u;
        double mean_gap = 0.0;
        if (!sample_compare(compare_path, s, shots, &differing, &max_gap,
                            &mean_gap)) {
            fprintf(stderr, "error_study: could not compare %s\n", compare_path);
            qsim_free(s);
            return 1;
        }
        printf("circuit=%s qubits=%u depth=%u seed=%u real=%s shots=%u "
               "differing=%u fraction=%.3e max_gap=%" PRIu64 " mean_gap=%.2f\n",
               circuit_name(kind), n_qubits, depth, seed, QS_REAL_NAME, shots,
               differing, (double)differing / (double)shots, max_gap, mean_gap);
        qsim_free(s);
        return 0;
    }

    double *ref_re = NULL, *ref_im = NULL;
    if (!dump_read(compare_path, n_qubits, &ref_re, &ref_im)) {
        qsim_free(s);
        return 1;
    }

    const uint64_t dim = qsim_dim(s);
    double *scratch = malloc((size_t)dim * sizeof *scratch);
    if (scratch == NULL) {
        fprintf(stderr, "error_study: out of memory\n");
        free(ref_re);
        free(ref_im);
        qsim_free(s);
        return 1;
    }

    const metrics m = compare_states(s, ref_re, ref_im, scratch);

    /* One line, fixed fields, so a shell script can assemble the table without
     * parsing prose. */
    /* In --qasm mode the circuit is the file, so say so rather than printing a
     * label that describes a circuit nobody asked for. */
    const char *label = circuit_name(kind);
    if (qasm_path != NULL) {
        const char *slash = strrchr(qasm_path, '/');
        label = slash != NULL ? slash + 1 : qasm_path;
    }

    printf("circuit=%s qubits=%u depth=%u seed=%u real=%s "
           "max_amp=%.3e l2=%.3e phase_l2=%.3e phase=%.6f infidelity=%.3e "
           "direction=%.3e "
           "norm_defect=%.3e max_prob=%.3e tvd=%.3e seconds=%.3f\n",
           label, n_qubits, depth, seed, QS_REAL_NAME,
           m.max_amplitude, m.l2, m.phase_l2, m.global_phase, m.infidelity,
           m.direction, m.norm_defect, m.max_probability, m.total_variation,
           seconds);

    free(scratch);
    free(ref_re);
    free(ref_im);
    qsim_free(s);
    return 0;
}
