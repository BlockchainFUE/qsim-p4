/*
 * qsim_bench.c - how fast is it, and does it still get the right answer.
 *
 * Phase 5 owns benchmarking; this arrives early because the question came up
 * early, and because a harness that exists now is one that phase 3 can point at
 * the ESP32-P4 rather than one that gets invented under time pressure. It is
 * plain C11 over the same public API the tests use, so nothing here has to
 * change when it is cross-compiled - only the numbers.
 *
 * Three measurements, each answering a different question:
 *
 *   1. Kernel sweep. One gate over a register of 2^n amplitudes, for a range of
 *      n. Every gate is a full sweep of the state vector, so the figure that
 *      transfers between sizes is not milliseconds but nanoseconds per
 *      amplitude, and the bandwidth it implies. It is measured for a low target
 *      qubit and a high one because those are different loops: with target 0 the
 *      inner loop runs a single iteration and the cost is loop overhead, while
 *      with target n-1 it walks two long contiguous runs. The gap between the
 *      two columns is what phase 4 has to close.
 *
 *   2. Shor sweep. circuits/shor15.qasm generalised to a counting register of
 *      any width, generated here rather than read from disk so the size can be
 *      swept. Both the state and the gate count double per counting qubit, so
 *      the total grows as 4^n: that is Shor's shape, not the simulator's. Each
 *      size is checked as well as timed - the measured values must all be
 *      multiples of 2^n/4, since the period is 4 - so a size that becomes too
 *      deep for single precision would show up as a wrong answer rather than as
 *      a fast one.
 *
 *   3. Whole-circuit rate. Parse once, then run the 8-qubit circuit end to end
 *      many times, which is what a shot loop actually costs.
 *
 * Each timing is the best of three rounds, each round averaged over enough
 * repetitions to be well clear of the clock's resolution, after a warm-up pass.
 * Best rather than mean on purpose: the quantity being measured is what the
 * machine can do, and the mean mostly measures what else the machine was doing.
 *
 * The bandwidth column is only a memory figure once the state vector is larger
 * than the cache. The small rows measure cache and say so by being several times
 * faster; they are kept because the ns/amplitude column is still the honest
 * per-gate cost at that size.
 *
 * Usage: qsim_bench [--quick] [--kernel-max n] [--shor-max n] [--shots n]
 */

#include <inttypes.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "qasm.h"
#include "qsim.h"
#include "qsim_platform.h"

/* Fixed, so two runs of the benchmark are comparable. */
#define SEED UINT64_C(20260814)

typedef struct {
    unsigned kernel_max; /* largest register in the kernel sweep */
    unsigned shor_max;   /* widest counting register in the Shor sweep */
    unsigned shots;      /* shots in the whole-circuit measurement */
    unsigned workers;    /* 0 means "whatever the platform reports" */
} options;

/* Every register the benchmark creates honours --workers, so the tables below
 * describe one configuration rather than a mixture. */
static qsim_state *bench_alloc(unsigned n_qubits, const options *opt)
{
    qsim_state *s = qsim_alloc(n_qubits, QSIM_MEM_AUTO);

    if (s != NULL && opt->workers != 0u) {
        qsim_set_workers(s, opt->workers);
    }
    return s;
}

/* -- timing helpers -------------------------------------------------------- */

static double best_us(uint64_t total_us, unsigned reps)
{
    return (double)total_us / (double)reps;
}

/* Repetitions that keep one measurement around 2^24 amplitude updates, so a
 * small register is not timed by the clock's resolution. */
static unsigned reps_for(uint64_t dim)
{
    uint64_t r = (UINT64_C(1) << 24) / (dim == 0u ? 1u : dim);

    if (r < 4u) {
        r = 4u;
    }
    if (r > 512u) {
        r = 512u;
    }
    return (unsigned)r;
}

/* -- 1. kernel sweep ------------------------------------------------------- */

typedef void (*gate_fn)(qsim_state *s, unsigned a, unsigned b);

static void gate_h(qsim_state *s, unsigned a, unsigned b)
{
    (void)b;
    qsim_h(s, a);
}

static void gate_cx(qsim_state *s, unsigned a, unsigned b)
{
    qsim_cx(s, a, b);
}

static double time_gate(qsim_state *s, gate_fn fn, unsigned a, unsigned b,
                        unsigned reps)
{
    double best = 0.0;

    fn(s, a, b); /* warm the pages and the caches */

    for (unsigned round = 0; round < 3u; ++round) {
        const uint64_t t0 = qsim_plat_now_us();
        for (unsigned i = 0; i < reps; ++i) {
            fn(s, a, b);
        }
        const double us = best_us(qsim_plat_now_us() - t0, reps);
        if (round == 0u || us < best) {
            best = us;
        }
    }
    return best;
}

static void bench_kernel(const options *opt)
{
    printf("\n-- one gate over the whole register --------------------------\n\n");
    printf("     n    amplitudes     MiB    h q[0]   h q[n-1]  cx q[0],q[1]"
           "    ns/amp   GB/s\n");

    for (unsigned n = 12; n <= opt->kernel_max; n += 2u) {
        qsim_state *s = qsim_alloc(n, QSIM_MEM_AUTO);
        if (s == NULL) {
            printf("  %4u    allocation failed\n", n);
            continue;
        }

        const uint64_t dim = qsim_dim(s);
        const unsigned reps = reps_for(dim);
        const double mib = (double)dim * 2.0 * (double)sizeof(qs_real) / 1048576.0;

        const double lo = time_gate(s, gate_h, 0u, 0u, reps);
        const double hi = time_gate(s, gate_h, n - 1u, 0u, reps);
        const double cx = time_gate(s, gate_cx, 0u, 1u, reps);

        /* One single-qubit gate reads and writes every amplitude, real and
         * imaginary part: 4 * dim * sizeof(qs_real) bytes moved. */
        const double bytes = 4.0 * (double)dim * (double)sizeof(qs_real);
        const double best = lo < hi ? lo : hi;

        printf("  %4u  %12llu  %6.1f  %8.3f ms %8.3f ms %8.3f ms  %8.2f  %5.1f\n",
               n, (unsigned long long)dim, mib, lo / 1000.0, hi / 1000.0,
               cx / 1000.0, best * 1000.0 / (double)dim,
               bytes / (best * 1e-6) / 1e9);

        qsim_free(s);
    }

    printf("\n  ns/amp and GB/s are taken from the faster of the two h columns.\n"
           "  The gap between those columns is the low-target-qubit penalty that\n"
           "  phase 4 exists to remove; the top rows fit in cache, so their GB/s\n"
           "  is not a memory figure.\n");
}

/* -- 1b. cost per gate, by what the gate actually does ---------------------- */

/*
 * The same register, one size, every gate the kernel offers. Phase 1 runs all of
 * them through the same 2x2 butterfly, so a Z costs exactly what a U does even
 * though it only flips a sign, and a CX pays sixteen multiplications to exchange
 * two numbers. This table is where phase 4's specialisations have to show up:
 * the arithmetic they save, and - for the gates whose matrix has a 1 in the
 * top-left corner - the half or three quarters of the vector they need not touch
 * at all.
 *
 * Each gate is timed on low qubits and on high ones, because the stride, not the
 * gate, is what decides how the loop behaves.
 */

typedef void (*gate_case_fn)(qsim_state *s, unsigned a, unsigned b);

static void g_h(qsim_state *s, unsigned a, unsigned b) { (void)b; qsim_h(s, a); }
static void g_u(qsim_state *s, unsigned a, unsigned b)
{
    (void)b;
    qsim_u(s, a, QS_C(0.83), QS_C(1.17), QS_C(-0.41));
}
static void g_z(qsim_state *s, unsigned a, unsigned b) { (void)b; qsim_z(s, a); }
static void g_t(qsim_state *s, unsigned a, unsigned b) { (void)b; qsim_t(s, a); }
static void g_rz(qsim_state *s, unsigned a, unsigned b)
{
    (void)b;
    qsim_rz(s, a, QS_C(0.83));
}
static void g_x(qsim_state *s, unsigned a, unsigned b) { (void)b; qsim_x(s, a); }
static void g_y(qsim_state *s, unsigned a, unsigned b) { (void)b; qsim_y(s, a); }
static void g_cx(qsim_state *s, unsigned a, unsigned b) { qsim_cx(s, a, b); }
static void g_cz(qsim_state *s, unsigned a, unsigned b) { qsim_cz(s, a, b); }
static void g_cp(qsim_state *s, unsigned a, unsigned b)
{
    qsim_cp(s, a, b, QS_C(0.83));
}
static void g_swap(qsim_state *s, unsigned a, unsigned b) { qsim_swap(s, a, b); }

/* The frozen phase 1 kernel, run from the same binary on the same register: the
 * only fair way to say what the specialisations bought, since everything else
 * about the build is identical. */
static const qs_real MAT_H[8] = {
    QS_SQRT1_2, QS_C(0.0), QS_SQRT1_2,  QS_C(0.0),
    QS_SQRT1_2, QS_C(0.0), -QS_SQRT1_2, QS_C(0.0)
};
static const qs_real MAT_X[8] = {
    QS_C(0.0), QS_C(0.0), QS_C(1.0), QS_C(0.0),
    QS_C(1.0), QS_C(0.0), QS_C(0.0), QS_C(0.0)
};

static void g_h_ref(qsim_state *s, unsigned a, unsigned b)
{
    (void)b;
    qsim_apply_1q_ref(s, a, MAT_H);
}

static void g_x_ref(qsim_state *s, unsigned a, unsigned b)
{
    (void)b;
    qsim_apply_1q_ref(s, a, MAT_X);
}

static void g_cx_ref(qsim_state *s, unsigned a, unsigned b)
{
    qsim_apply_ctrl_1q_ref(s, a, b, MAT_X);
}

static const struct {
    const char *name;
    const char *what;
    gate_case_fn fn;
    unsigned arity;
} GATE_CASES[] = {
    {"h",    "general",              g_h,    1u},
    {"h_ref", "general, phase 1",    g_h_ref, 1u},
    {"u",    "general",              g_u,    1u},
    {"z",    "diagonal, m00 = 1",    g_z,    1u},
    {"t",    "diagonal, m00 = 1",    g_t,    1u},
    {"rz",   "diagonal",             g_rz,   1u},
    {"x",    "exchange",             g_x,    1u},
    {"x_ref", "exchange, phase 1",   g_x_ref, 1u},
    {"y",    "antidiagonal",         g_y,    1u},
    {"cx",   "exchange, controlled", g_cx,   2u},
    {"cx_ref", "controlled, phase 1", g_cx_ref, 2u},
    {"cz",   "diagonal, controlled", g_cz,   2u},
    {"cp",   "diagonal, controlled", g_cp,   2u},
    {"swap", "permutation",          g_swap, 2u}
};

#define N_GATE_CASES (sizeof GATE_CASES / sizeof GATE_CASES[0])

static double time_case(qsim_state *s, gate_case_fn fn, unsigned a, unsigned b,
                        unsigned reps)
{
    double best = 0.0;

    fn(s, a, b);

    for (unsigned round = 0; round < 3u; ++round) {
        const uint64_t t0 = qsim_plat_now_us();
        for (unsigned i = 0; i < reps; ++i) {
            fn(s, a, b);
        }
        const double us = best_us(qsim_plat_now_us() - t0, reps);
        if (round == 0u || us < best) {
            best = us;
        }
    }
    return best;
}

static void bench_gate_classes(const options *opt)
{
    const unsigned n = opt->kernel_max;

    qsim_state *s = bench_alloc(n, opt);
    if (s == NULL) {
        printf("\n  %u-qubit register would not allocate\n", n);
        return;
    }

    const uint64_t dim = qsim_dim(s);
    const unsigned reps = reps_for(dim);

    printf("\n-- cost per gate at %u qubits, in ns per amplitude -----------\n\n",
           n);
    printf("  gate  what                    low qubits  high qubits\n");

    for (size_t i = 0; i < N_GATE_CASES; ++i) {
        const unsigned hi_a = GATE_CASES[i].arity == 1u ? n - 1u : n - 2u;
        const unsigned hi_b = n - 1u;

        const double lo = time_case(s, GATE_CASES[i].fn, 0u, 1u, reps);
        const double hi = time_case(s, GATE_CASES[i].fn, hi_a, hi_b, reps);

        printf("  %-5s %-22s %9.3f %12.3f\n", GATE_CASES[i].name,
               GATE_CASES[i].what, lo * 1000.0 / (double)dim,
               hi * 1000.0 / (double)dim);
    }

    qsim_free(s);
}

/* -- 1c. how the split scales --------------------------------------------- */

/*
 * The same gate at the same size, divided more and more ways. Every gate is a
 * full sweep of the state vector, so this is a bandwidth question rather than an
 * arithmetic one and the curve should flatten well before it runs out of cores:
 * what is being shared is the memory system, not the ALUs.
 *
 * h on qubit 0 and on the top qubit are both here because they stress different
 * things - one is a flat walk over adjacent pairs, the other two long streams a
 * register apart - and they do not have to scale alike.
 */
static void bench_scaling(const options *opt)
{
    const unsigned n = opt->kernel_max;
    const unsigned counts[] = {1u, 2u, 3u, 4u, 6u, 8u};
    const unsigned n_counts = (unsigned)(sizeof counts / sizeof counts[0]);

    qsim_state *s = qsim_alloc(n, QSIM_MEM_AUTO);
    if (s == NULL) {
        return;
    }

    const uint64_t dim = qsim_dim(s);
    const unsigned reps = reps_for(dim);

    printf("\n-- splitting one gate across workers, %u qubits ---------------\n\n",
           n);
    printf("  workers   h q[0]   speedup   h q[n-1]   speedup   cx low   speedup\n");

    double base_lo = 0.0, base_hi = 0.0, base_cx = 0.0;

    for (unsigned i = 0; i < n_counts; ++i) {
        if (counts[i] > qsim_plat_n_cores() && counts[i] != 1u) {
            continue; /* asking for more workers than cores measures the OS */
        }
        qsim_set_workers(s, counts[i]);

        const double lo = time_gate(s, gate_h, 0u, 0u, reps);
        const double hi = time_gate(s, gate_h, n - 1u, 0u, reps);
        const double cx = time_gate(s, gate_cx, 0u, 1u, reps);

        if (i == 0u) {
            base_lo = lo;
            base_hi = hi;
            base_cx = cx;
        }

        printf("  %7u %8.3f ms %7.2fx %9.3f ms %7.2fx %7.3f ms %7.2fx\n",
               counts[i], lo / 1000.0, base_lo / lo, hi / 1000.0, base_hi / hi,
               cx / 1000.0, base_cx / cx);
    }

    printf("\n  %" PRIu64 " gates were split in total during this run\n",
           qsim_plat_parallel_jobs());

    qsim_free(s);
}

/* -- 2. Shor sweep --------------------------------------------------------- */

/*
 * circuits/shor15.qasm with n_count counting qubits instead of 4. Kept in step
 * with that file by hand: it is the same gate, the same work register and the
 * same inverse QFT, only the width is a parameter.
 */
static char *build_shor(unsigned n_count, size_t *out_len)
{
    /* Upper bound: one cmul7 call per repetition at well under 64 bytes each,
     * plus the QFT's n^2/2 controlled phases and a fixed preamble. */
    const size_t cap = ((size_t)1u << n_count) * 64u
                       + (size_t)n_count * (size_t)n_count * 48u + 4096u;
    char *src = malloc(cap);
    size_t off = 0;

    if (src == NULL) {
        return NULL;
    }

    const unsigned w = n_count; /* first qubit of the work register */

    off += (size_t)snprintf(src + off, cap - off,
                            "OPENQASM 2.0;\n"
                            "include \"qelib1.inc\";\n"
                            "qreg q[%u];\n"
                            "creg c[%u];\n"
                            "gate cmul7 ctl,w0,w1,w2,w3 {\n"
                            "  cswap ctl,w0,w1; cswap ctl,w1,w2; cswap ctl,w2,w3;\n"
                            "  cx ctl,w0; cx ctl,w1; cx ctl,w2; cx ctl,w3;\n"
                            "}\n"
                            "x q[%u];\n",
                            n_count + 4u, n_count, w);

    for (unsigned j = 0; j < n_count; ++j) {
        off += (size_t)snprintf(src + off, cap - off, "h q[%u];\n", j);
    }

    /* Controlled U^(2^j), written out as 2^j applications. */
    for (unsigned j = 0; j < n_count; ++j) {
        const uint64_t reps = UINT64_C(1) << j;
        for (uint64_t k = 0; k < reps; ++k) {
            off += (size_t)snprintf(src + off, cap - off,
                                    "cmul7 q[%u],q[%u],q[%u],q[%u],q[%u];\n", j, w,
                                    w + 1u, w + 2u, w + 3u);
        }
    }

    /* Inverse QFT over the counting register. */
    for (unsigned i = 0; i < n_count / 2u; ++i) {
        off += (size_t)snprintf(src + off, cap - off, "swap q[%u],q[%u];\n", i,
                                n_count - 1u - i);
    }
    for (unsigned j = 0; j < n_count; ++j) {
        for (unsigned m = 0; m < j; ++m) {
            off += (size_t)snprintf(src + off, cap - off,
                                    "cu1(-pi/%llu) q[%u],q[%u];\n",
                                    (unsigned long long)(UINT64_C(1) << (j - m)), m,
                                    j);
        }
        off += (size_t)snprintf(src + off, cap - off, "h q[%u];\n", j);
    }
    for (unsigned j = 0; j < n_count; ++j) {
        off += (size_t)snprintf(src + off, cap - off, "measure q[%u] -> c[%u];\n", j,
                                j);
    }

    *out_len = off;
    return src;
}

/* Runs one shot and returns the measured counting value. */
static unsigned shor_shot(const qasm_program *p, qsim_state *s, unsigned n_count)
{
    uint8_t clbits[32];

    qsim_reset(s);
    if (qasm_run(p, s, clbits, sizeof clbits) != QASM_OK) {
        return 0xFFFFFFFFu;
    }

    unsigned y = 0u;
    for (unsigned b = 0; b < n_count; ++b) {
        y |= (unsigned)(clbits[b] != 0u) << b;
    }
    return y;
}

static int bench_shor(const options *opt)
{
    printf("\n-- Shor factoring 15 with base 7, counting register swept ----\n\n");
    printf("  count  qubits    amplitudes    gates    source     parse       "
           "one shot   check\n");

    int failures = 0;

    for (unsigned n_count = 4; n_count <= opt->shor_max; n_count += 2u) {
        size_t len = 0u;
        char *src = build_shor(n_count, &len);
        if (src == NULL) {
            printf("  out of memory generating the %u-qubit circuit\n", n_count);
            return 1;
        }

        qasm_error err;
        uint64_t t0 = qsim_plat_now_us();
        qasm_program *p = qasm_parse(src, len, &err);
        const double parse_ms = (double)(qsim_plat_now_us() - t0) / 1000.0;

        if (p == NULL) {
            printf("  parse failed at %d:%d: %s\n", err.line, err.column,
                   err.message);
            free(src);
            return 1;
        }

        qsim_state *s = bench_alloc(qasm_n_qubits(p), opt);
        if (s == NULL) {
            printf("  %4u    allocation failed\n", n_count);
            qasm_free(p);
            free(src);
            continue;
        }
        qsim_seed(s, SEED);

        t0 = qsim_plat_now_us();
        (void)shor_shot(p, s, n_count);
        const double run_ms = (double)(qsim_plat_now_us() - t0) / 1000.0;

        /* The period of 7 mod 15 is 4 and it divides 2^n_count, so phase
         * estimation is exact and every outcome must be a multiple of
         * 2^n_count / 4. A deep circuit that had lost the phase would land
         * elsewhere. */
        const unsigned step = (1u << n_count) / 4u;
        const unsigned shots = run_ms > 100.0 ? 3u : 16u;
        unsigned bad = 0u;

        for (unsigned i = 0; i < shots; ++i) {
            const unsigned y = shor_shot(p, s, n_count);
            if (y == 0xFFFFFFFFu || y % step != 0u) {
                bad++;
            }
        }

        printf("  %5u  %6u  %12llu  %7zu  %7.1f KB  %7.2f ms %10.1f ms   %s\n",
               n_count, qasm_n_qubits(p), (unsigned long long)qsim_dim(s),
               qasm_n_inst(p), (double)len / 1024.0, parse_ms, run_ms,
               bad == 0u ? "exact" : "WRONG");

        if (bad != 0u) {
            failures++;
        }

        qsim_free(s);
        qasm_free(p);
        free(src);
    }

    return failures;
}

/* -- 3. whole-circuit rate ------------------------------------------------- */

static int bench_shots(const options *opt)
{
    size_t len = 0u;
    char *src = build_shor(4u, &len);
    if (src == NULL) {
        return 1;
    }

    qasm_program *p = qasm_parse(src, len, NULL);
    free(src);
    if (p == NULL) {
        printf("  the generated circuit no longer parses\n");
        return 1;
    }

    qsim_state *s = bench_alloc(qasm_n_qubits(p), opt);
    if (s == NULL) {
        qasm_free(p);
        return 1;
    }
    qsim_seed(s, SEED);

    unsigned factored = 0u;
    const uint64_t t0 = qsim_plat_now_us();

    for (unsigned i = 0; i < opt->shots; ++i) {
        const unsigned y = shor_shot(p, s, 4u);
        if (y == 4u || y == 12u) { /* the outcomes the classical half can use */
            factored++;
        }
    }
    const double us = (double)(qsim_plat_now_us() - t0);
    const double rate = (double)factored / (double)opt->shots;

    printf("\n-- whole circuits, 8 qubits, %zu instructions ----------------\n\n",
           qasm_n_inst(p));
    printf("  %u shots in %.3f s: %.0f circuits/s, %.1f us each\n", opt->shots,
           us / 1e6, (double)opt->shots / (us / 1e6), us / (double)opt->shots);
    printf("  %.2f million gate applications per second\n",
           (double)opt->shots * (double)qasm_n_inst(p) / us);
    printf("  %u of %u shots yield a usable period (%.1f%%, expected 50%%)\n",
           factored, opt->shots, 100.0 * rate);

    qsim_free(s);
    qasm_free(p);

    /* Below 35% something is wrong with the circuit, not with the luck. */
    return (rate > 0.35 && rate < 0.65) ? 0 : 1;
}

/* -- driver ---------------------------------------------------------------- */

static int parse_uint_arg(const char *s, unsigned *out)
{
    char *end = NULL;
    const unsigned long v = strtoul(s, &end, 10);

    if (end == s || *end != '\0' || v == 0ul || v > 1000000ul) {
        return 0;
    }
    *out = (unsigned)v;
    return 1;
}

static void usage(void)
{
    printf("usage: qsim_bench [--quick] [--kernel-max n] [--shor-max n] "
           "[--shots n]\n"
           "  --quick        the smallest sizes only, about a second\n"
           "  --kernel-max   largest register in the kernel sweep (default 22)\n"
           "  --shor-max     widest counting register for Shor (default 12,\n"
           "                 and every extra two qubits costs 16 times as much)\n"
           "  --shots        shots in the whole-circuit measurement\n"
           "  --workers      workers per gate for every table but the scaling\n"
           "                 one, which sweeps them (default: the core count)\n");
}

int main(int argc, char **argv)
{
    options opt;
    opt.kernel_max = 22u;
    opt.shor_max = 12u;
    opt.shots = 20000u;
    opt.workers = 0u;

    for (int i = 1; i < argc; ++i) {
        const char *a = argv[i];

        if (strcmp(a, "--quick") == 0) {
            opt.kernel_max = 14u;
            opt.shor_max = 6u;
            opt.shots = 200u;
        } else if (strcmp(a, "--help") == 0 || strcmp(a, "-h") == 0) {
            usage();
            return 0;
        } else if (i + 1 < argc && strcmp(a, "--kernel-max") == 0) {
            if (!parse_uint_arg(argv[++i], &opt.kernel_max)) {
                usage();
                return 2;
            }
        } else if (i + 1 < argc && strcmp(a, "--shor-max") == 0) {
            if (!parse_uint_arg(argv[++i], &opt.shor_max)) {
                usage();
                return 2;
            }
        } else if (i + 1 < argc && strcmp(a, "--workers") == 0) {
            if (!parse_uint_arg(argv[++i], &opt.workers)) {
                usage();
                return 2;
            }
        } else if (i + 1 < argc && strcmp(a, "--shots") == 0) {
            if (!parse_uint_arg(argv[++i], &opt.shots)) {
                usage();
                return 2;
            }
        } else {
            usage();
            return 2;
        }
    }

    if (opt.kernel_max > QSIM_MAX_QUBITS) {
        opt.kernel_max = QSIM_MAX_QUBITS;
    }

    printf("qsim_bench: %s, %u core(s), qs_real = %s, workers = %u\n",
           qsim_plat_name(), qsim_plat_n_cores(), QS_REAL_NAME,
           opt.workers != 0u ? opt.workers : qsim_plat_n_cores());

    const size_t largest = qsim_plat_largest_free_block(QSIM_MEM_LARGE);
    if (largest != 0u) {
        printf("largest contiguous block: %.1f MiB\n",
               (double)largest / 1048576.0);
    }

    bench_kernel(&opt);
    bench_gate_classes(&opt);
    bench_scaling(&opt);

    /* The correctness checks make this a test as well as a measurement: a
     * benchmark that got the wrong answer quickly would be worse than useless. */
    int failures = bench_shor(&opt);
    failures += bench_shots(&opt);

    if (failures != 0) {
        printf("\n%d check(s) failed: the numbers above measure something that "
               "is not working\n", failures);
        return 1;
    }
    return 0;
}
