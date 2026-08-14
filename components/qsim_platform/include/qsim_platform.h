/*
 * qsim_platform.h - everything the portable core cannot do by itself.
 *
 * Deliberately thin: allocation, a monotonic clock, and a core count. Keeping
 * it this small is what lets qsim_core build and be tested on the host with no
 * ESP-IDF present (design constraint 4).
 *
 * Implementations:
 *   qsim_platform_host.c    - aligned_alloc + clock_gettime (phase 0)
 *   qsim_platform_esp32p4.c - heap_caps_malloc, L2MEM vs PSRAM (phase 3)
 */
#ifndef QSIM_PLATFORM_H
#define QSIM_PLATFORM_H

#include <stddef.h>
#include <stdint.h>

#include "qsim.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Alignment of every amplitude array. 16 bytes is the width of the P4 SIMD
 * registers; the scalar kernel does not need it, but aligning from the start
 * means phase 4 vectorisation does not change the allocation contract.
 */
#define QSIM_ALIGN 16u

/*
 * Allocates `bytes` aligned to QSIM_ALIGN, or NULL on failure. The hint selects
 * a memory region where the platform has more than one; the host ignores it.
 * Contents are not initialised.
 */
void *qsim_plat_alloc(size_t bytes, qsim_mem_hint hint);

/* Frees a pointer from qsim_plat_alloc. NULL is accepted and ignored. */
void qsim_plat_free(void *p);

/*
 * Largest single allocation the given region can currently satisfy, or 0 if the
 * platform cannot answer. Used by the target startup banner to report the real
 * maximum register size instead of a number computed from the datasheet.
 */
size_t qsim_plat_largest_free_block(qsim_mem_hint hint);

/* Monotonic microseconds since an unspecified origin. For benchmarks. */
uint64_t qsim_plat_now_us(void);

/* Hardware threads available for gate work. P4: 2, one per HP core. */
unsigned qsim_plat_n_cores(void);

/*
 * Upper bound on workers, so the pool and every slice table have a fixed size.
 * The P4 has two cores; the slack is for the host, where measuring how the
 * kernel scales is the whole point of being able to ask for more than two.
 */
#define QSIM_MAX_WORKERS 16

/*
 * One unit of parallel work. Called once per worker with its index and the
 * total, from which it computes its own slice; workers never communicate.
 */
typedef void (*qsim_parallel_fn)(void *ctx, unsigned worker, unsigned n_workers);

/*
 * Runs `fn` on `n_workers` workers and returns once all of them have finished -
 * one barrier per call, which is one barrier per gate.
 *
 * This is the fourth function in a header that was deliberately three wide, and
 * the reason it is here rather than in the core is that threads are exactly what
 * the core cannot know about: pthreads on the host, two pinned tasks on the P4.
 * What is *not* here is any policy - how many workers a gate deserves, and the
 * size below which threading costs more than it saves, are decisions the kernel
 * makes, because they depend on the shape of the work rather than on the
 * platform.
 *
 * n_workers <= 1 runs `fn` directly on the calling thread, with no pool and no
 * synchronisation, which is what the phase 3 target will do until its second
 * core is brought up. Values above QSIM_MAX_WORKERS are clamped.
 *
 * The caller is worker 0: it does its own share rather than waiting, so a
 * two-worker split costs one thread wakeup and not two.
 */
void qsim_plat_parallel(qsim_parallel_fn fn, void *ctx, unsigned n_workers);

/*
 * How many jobs have actually been split across more than one worker since the
 * process started. Diagnostic, and the only way a test can tell a gate that was
 * divided from one that quietly ran serially because the pool refused to grow -
 * without it, a parallel test that never parallelised anything would pass.
 */
uint64_t qsim_plat_parallel_jobs(void);

/* Short human-readable platform name, for logs and benchmark tables. */
const char *qsim_plat_name(void);

#ifdef __cplusplus
}
#endif

#endif /* QSIM_PLATFORM_H */
