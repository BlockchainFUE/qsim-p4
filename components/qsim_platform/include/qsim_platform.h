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

/* Hardware threads available for gate work. Host: 1 until phase 4. P4: 2. */
unsigned qsim_plat_n_cores(void);

/* Short human-readable platform name, for logs and benchmark tables. */
const char *qsim_plat_name(void);

#ifdef __cplusplus
}
#endif

#endif /* QSIM_PLATFORM_H */
