/*
 * qsim_real.h - scalar type switch for the state-vector kernel.
 *
 * The kernel is written once and compiled twice on the host:
 *
 *   - default:            qs_real == float. The production configuration, and
 *                         the only one ever built for the ESP32-P4 target.
 *   - -DQSIM_REAL_DOUBLE: qs_real == double. Host-only reference used by the
 *                         single-precision error study of phase 5.
 *
 * The double configuration must never reach the target: the P4 FPU is
 * single-precision only, so one double in a hot loop pulls in the soft-float
 * emulation routines (__adddf3, __muldf3, __divdf3, ...) and collapses
 * throughput. See tools/lint_no_double.sh and CLAUDE.md.
 *
 * Rules for kernel sources:
 *   - never spell `float` or `double`, only `qs_real`;
 *   - never call a libm function directly, use the QS_* macros, so each
 *     configuration picks the variant matching its width;
 *   - wrap every floating-point literal in QS_C(), otherwise the double build
 *     would compute with single-precision constants and the error study would
 *     measure rounding we introduced ourselves.
 */
#ifndef QSIM_REAL_H
#define QSIM_REAL_H

#include <float.h>
#include <math.h>
#include <stdlib.h> /* QS_STRTOR */

#if defined(QSIM_REAL_DOUBLE)

typedef double qs_real; /* qsim-lint: allow-double */

#define QS_SQRT(x)     sqrt(x)      /* qsim-lint: allow-double */
#define QS_SIN(x)      sin(x)       /* qsim-lint: allow-double */
#define QS_COS(x)      cos(x)       /* qsim-lint: allow-double */
#define QS_TAN(x)      tan(x)       /* qsim-lint: allow-double */
#define QS_EXP(x)      exp(x)       /* qsim-lint: allow-double */
#define QS_LOG(x)      log(x)       /* qsim-lint: allow-double */
#define QS_FABS(x)     fabs(x)      /* qsim-lint: allow-double */
#define QS_ATAN2(y, x) atan2(y, x)  /* qsim-lint: allow-double */
#define QS_POW(x, y)   pow(x, y)    /* qsim-lint: allow-double */

/* Reads a decimal literal of the active width. The QASM parser needs it; the
 * kernel itself never parses text. */
#define QS_STRTOR(s, end) strtod((s), (end)) /* qsim-lint: allow-double */

#define QS_EPS       DBL_EPSILON /* qsim-lint: allow-double */
#define QS_REAL_NAME "double"    /* qsim-lint: allow-double */

#else /* single precision, the default */

typedef float qs_real;

#define QS_SQRT(x)     sqrtf(x)
#define QS_SIN(x)      sinf(x)
#define QS_COS(x)      cosf(x)
#define QS_TAN(x)      tanf(x)
#define QS_EXP(x)      expf(x)
#define QS_LOG(x)      logf(x)
#define QS_FABS(x)     fabsf(x)
#define QS_ATAN2(y, x) atan2f(y, x)
#define QS_POW(x, y)   powf(x, y)

#define QS_STRTOR(s, end) strtof((s), (end))

#define QS_EPS       FLT_EPSILON
#define QS_REAL_NAME "float"

#endif

/*
 * Floating-point literal of the active width. The explicit cast also keeps
 * -Wfloat-conversion quiet in the single-precision build, where the literal
 * token itself is a double until it is narrowed here.
 */
#define QS_C(x) ((qs_real)(x))

#define QS_PI       QS_C(3.14159265358979323846)
#define QS_SQRT1_2  QS_C(0.70710678118654752440)

#endif /* QSIM_REAL_H */
