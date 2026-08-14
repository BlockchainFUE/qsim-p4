/*
 * qsim_platform_host.c - platform layer for the native host build.
 *
 * Linux and macOS, x86-64 and arm64. Memory hints are ignored: there is one
 * heap and it is large.
 */

/* Requested before any header, so clock_gettime is visible under -std=c11,
 * which defines __STRICT_ANSI__ and would otherwise hide POSIX declarations.
 * _SC_NPROCESSORS_ONLN is not in POSIX 2008 itself - it is an extension every
 * system has and each one exposes differently - so macOS needs its own switch
 * as well. */
#define _POSIX_C_SOURCE 200809L
#if defined(__APPLE__)
#define _DARWIN_C_SOURCE 1
#endif

#include "qsim_platform.h"

#include <pthread.h>
#include <stdlib.h>
#include <time.h>
#include <unistd.h>

void *qsim_plat_alloc(size_t bytes, qsim_mem_hint hint)
{
    (void)hint;

    if (bytes == 0u) {
        return NULL;
    }

    /* C11 aligned_alloc requires a size that is a multiple of the alignment.
     * Amplitude arrays already are, but rounding up keeps the contract usable
     * for anything else that wants aligned memory. */
    size_t rounded = (bytes + (QSIM_ALIGN - 1u)) & ~(size_t)(QSIM_ALIGN - 1u);
    if (rounded < bytes) {
        return NULL; /* overflow */
    }

    return aligned_alloc(QSIM_ALIGN, rounded);
}

void qsim_plat_free(void *p)
{
    free(p);
}

size_t qsim_plat_largest_free_block(qsim_mem_hint hint)
{
    (void)hint;
    /* A hosted OS with virtual memory has no useful answer here, and guessing
     * one would make the target banner look portable when it is not. */
    return 0u;
}

uint64_t qsim_plat_now_us(void)
{
    struct timespec ts;
    if (clock_gettime(CLOCK_MONOTONIC, &ts) != 0) {
        return 0u;
    }
    return (uint64_t)ts.tv_sec * 1000000u + (uint64_t)ts.tv_nsec / 1000u;
}

unsigned qsim_plat_n_cores(void)
{
    const long n = sysconf(_SC_NPROCESSORS_ONLN);

    if (n < 1) {
        return 1u;
    }
    if (n > (long)QSIM_MAX_WORKERS) {
        return QSIM_MAX_WORKERS;
    }
    return (unsigned)n;
}

/* -- worker pool ---------------------------------------------------------- */

/*
 * A persistent pool, created on the first parallel gate and never torn down
 * until exit. Creating threads per gate would be the obvious implementation and
 * the wrong one: a gate on a 20-qubit register takes a few hundred
 * microseconds, and spawning even two threads costs a noticeable fraction of
 * that, so the measurement would be of pthread_create rather than of the kernel.
 *
 * The handshake is a generation counter rather than a semaphore per worker: the
 * caller publishes the job and bumps the generation, every sleeping worker wakes
 * and compares, and the last one to finish signals the caller back. One
 * broadcast and one signal per gate.
 */
static struct {
    pthread_mutex_t lock;
    pthread_cond_t work_ready;
    pthread_cond_t work_done;

    qsim_parallel_fn fn;
    void *ctx;
    unsigned n_workers;

    uint64_t generation; /* bumped once per job */
    unsigned running;    /* helpers still working on the current job */

    unsigned n_threads; /* helpers created so far */
    uint64_t jobs;      /* jobs actually split, for qsim_plat_parallel_jobs */
    int shutting_down;
    pthread_t threads[QSIM_MAX_WORKERS];
} pool = {PTHREAD_MUTEX_INITIALIZER, PTHREAD_COND_INITIALIZER,
          PTHREAD_COND_INITIALIZER, NULL, NULL, 0u, 0u, 0u, 0u, 0u, 0, {0}};

static void *worker_main(void *arg)
{
    const unsigned index = (unsigned)(uintptr_t)arg;
    uint64_t seen = 0u;

    for (;;) {
        qsim_parallel_fn fn;
        void *ctx;
        unsigned n;

        pthread_mutex_lock(&pool.lock);
        while (!pool.shutting_down && pool.generation == seen) {
            pthread_cond_wait(&pool.work_ready, &pool.lock);
        }
        if (pool.shutting_down) {
            pthread_mutex_unlock(&pool.lock);
            return NULL;
        }
        seen = pool.generation;
        fn = pool.fn;
        ctx = pool.ctx;
        n = pool.n_workers;
        pthread_mutex_unlock(&pool.lock);

        /* Worker `index` is helper number index-1; the caller is worker 0. A
         * job that wants fewer workers than the pool has leaves the rest idle,
         * but they still have to acknowledge the generation. */
        if (index < n) {
            fn(ctx, index, n);
        }

        pthread_mutex_lock(&pool.lock);
        if (--pool.running == 0u) {
            pthread_cond_signal(&pool.work_done);
        }
        pthread_mutex_unlock(&pool.lock);
    }
}

/* Joins the helpers at exit, so a leak checker sees no live threads and a
 * profiler sees a clean shutdown. */
static void pool_shutdown(void)
{
    pthread_mutex_lock(&pool.lock);
    pool.shutting_down = 1;
    pthread_cond_broadcast(&pool.work_ready);
    const unsigned n = pool.n_threads;
    pthread_mutex_unlock(&pool.lock);

    for (unsigned i = 0; i < n; ++i) {
        (void)pthread_join(pool.threads[i], NULL);
    }
}

/* Grows the pool to `wanted` helpers. Called with the lock held. */
static void pool_grow(unsigned wanted)
{
    if (pool.n_threads == 0u) {
        (void)atexit(pool_shutdown);
    }

    while (pool.n_threads < wanted) {
        const unsigned index = pool.n_threads + 1u; /* 0 is the caller */
        if (pthread_create(&pool.threads[pool.n_threads], NULL, worker_main,
                           (void *)(uintptr_t)index)
            != 0) {
            return; /* fewer workers than asked for, but still correct */
        }
        pool.n_threads++;
    }
}

void qsim_plat_parallel(qsim_parallel_fn fn, void *ctx, unsigned n_workers)
{
    if (fn == NULL) {
        return;
    }
    if (n_workers > QSIM_MAX_WORKERS) {
        n_workers = QSIM_MAX_WORKERS;
    }
    if (n_workers <= 1u) {
        fn(ctx, 0u, 1u);
        return;
    }

    pthread_mutex_lock(&pool.lock);

    pool_grow(n_workers - 1u);
    /* If threads could not be created, split the work the number of ways that
     * actually exist rather than leaving a slice unprocessed. */
    if (pool.n_threads + 1u < n_workers) {
        n_workers = pool.n_threads + 1u;
    }
    if (n_workers <= 1u) {
        pthread_mutex_unlock(&pool.lock);
        fn(ctx, 0u, 1u);
        return;
    }

    pool.fn = fn;
    pool.ctx = ctx;
    pool.n_workers = n_workers;
    pool.running = pool.n_threads; /* every helper acknowledges, idle or not */
    pool.jobs++;
    pool.generation++;
    pthread_cond_broadcast(&pool.work_ready);
    pthread_mutex_unlock(&pool.lock);

    fn(ctx, 0u, n_workers); /* the caller does its own share */

    pthread_mutex_lock(&pool.lock);
    while (pool.running != 0u) {
        pthread_cond_wait(&pool.work_done, &pool.lock);
    }
    pthread_mutex_unlock(&pool.lock);
}

uint64_t qsim_plat_parallel_jobs(void)
{
    pthread_mutex_lock(&pool.lock);
    const uint64_t n = pool.jobs;
    pthread_mutex_unlock(&pool.lock);
    return n;
}

const char *qsim_plat_name(void)
{
#if defined(__APPLE__)
    return "host-macos";
#elif defined(__linux__)
    return "host-linux";
#else
    return "host-unknown";
#endif
}
