/*
 * qsim_platform_host.c - platform layer for the native host build.
 *
 * Linux and macOS, x86-64 and arm64. Memory hints are ignored: there is one
 * heap and it is large.
 */

/* Requested before any header, so clock_gettime is visible under -std=c11,
 * which defines __STRICT_ANSI__ and would otherwise hide POSIX declarations. */
#define _POSIX_C_SOURCE 200809L

#include "qsim_platform.h"

#include <stdlib.h>
#include <time.h>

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
    /* One until phase 4 introduces the two-worker split; reporting more would
     * imply a parallel kernel that does not exist yet. */
    return 1u;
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
