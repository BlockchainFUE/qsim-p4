/*
 * qtest.h - minimal test harness, single header, no dependencies.
 *
 * Deliberately not Unity: what the project needs from a framework is
 * assertions, float comparison with a stated tolerance, amplitude-vector
 * comparison and a readable failure line. That fits here, and avoids vendoring
 * third-party sources into a project whose rule is "no external dependencies".
 * ESP-IDF's own unity component stays available if we ever want on-target tests.
 *
 * One test executable per source file, so a failure isolates itself and ctest -R
 * can select precisely. Everything is static: each file is its own translation
 * unit and there is nothing to link.
 *
 * Usage:
 *
 *     #include "qtest.h"
 *
 *     static void test_something(void)
 *     {
 *         QT_ASSERT_TRUE(1 + 1 == 2);
 *         QT_ASSERT_NEAR(value, expected, 1e-6);
 *     }
 *
 *     int main(void)
 *     {
 *         QT_RUN(test_something);
 *         return qt_summary("test_file_name");
 *     }
 *
 * QT_ASSERT_* records the failure and returns from the current test function.
 * QT_EXPECT_* records it and carries on, for loops where every mismatch is
 * worth seeing.
 */
#ifndef QTEST_H
#define QTEST_H

#include <inttypes.h>
#include <stdarg.h>
#include <stdint.h>
#include <stdio.h>
#include <string.h>

#include "qsim_real.h"

static int qt_cases_run = 0;
static int qt_cases_failed = 0;
static int qt_current_failed = 0;

/* -- reporting ----------------------------------------------------------- */

/* static inline throughout: a test file that happens not to use one of these
 * helpers must not trip -Wunused-function under -Werror. */

static inline void qt_fail(const char *file, int line, const char *fmt, ...)
{
    va_list ap;
    const char *base = strrchr(file, '/');
    fprintf(stderr, "  FAIL %s:%d: ", base ? base + 1 : file, line);
    va_start(ap, fmt);
    vfprintf(stderr, fmt, ap);
    va_end(ap);
    fputc('\n', stderr);
    qt_current_failed++;
}

static inline void qt_run(const char *name, void (*fn)(void))
{
    qt_current_failed = 0;
    qt_cases_run++;
    fprintf(stderr, "- %s\n", name);
    fn();
    if (qt_current_failed != 0) {
        qt_cases_failed++;
    }
}

static inline int qt_summary(const char *suite)
{
    fprintf(stderr, "%s [%s]: %d case(s), %d failed\n", suite, QS_REAL_NAME,
            qt_cases_run, qt_cases_failed);
    return qt_cases_failed == 0 ? 0 : 1;
}

#define QT_RUN(fn) qt_run(#fn, fn)

/* -- assertions ---------------------------------------------------------- */

#define QT_EXPECT_TRUE(cond)                                                   \
    do {                                                                       \
        if (!(cond)) {                                                         \
            qt_fail(__FILE__, __LINE__, "expected true: %s", #cond);           \
        }                                                                      \
    } while (0)

#define QT_ASSERT_TRUE(cond)                                                   \
    do {                                                                       \
        if (!(cond)) {                                                         \
            qt_fail(__FILE__, __LINE__, "expected true: %s", #cond);           \
            return;                                                            \
        }                                                                      \
    } while (0)

#define QT_ASSERT_FALSE(cond) QT_ASSERT_TRUE(!(cond))

/* Integer equality, printed in both decimal forms on failure. */
#define QT_EXPECT_EQ_U64(got, want)                                            \
    do {                                                                       \
        uint64_t qt_g = (uint64_t)(got);                                        \
        uint64_t qt_w = (uint64_t)(want);                                       \
        if (qt_g != qt_w) {                                                    \
            qt_fail(__FILE__, __LINE__, "%s: got %" PRIu64 ", want %" PRIu64,   \
                    #got, qt_g, qt_w);                                          \
        }                                                                      \
    } while (0)

#define QT_ASSERT_EQ_U64(got, want)                                            \
    do {                                                                       \
        uint64_t qt_g = (uint64_t)(got);                                        \
        uint64_t qt_w = (uint64_t)(want);                                       \
        if (qt_g != qt_w) {                                                    \
            qt_fail(__FILE__, __LINE__, "%s: got %" PRIu64 ", want %" PRIu64,   \
                    #got, qt_g, qt_w);                                          \
            return;                                                            \
        }                                                                      \
    } while (0)

/*
 * Absolute tolerance. The casts to double are for printf's varargs and for the
 * comparison arithmetic in the test binary only; tolerances are always stated
 * explicitly by the caller, never derived from the type, so a test asserts the
 * same thing in the float and the double build.
 */
static inline int qt_near(double got, double want, double tol) /* qsim-lint: allow-double */
{
    double d = got - want; /* qsim-lint: allow-double */
    if (d < 0.0) {
        d = -d;
    }
    return d <= tol;
}

#define QT_EXPECT_NEAR(got, want, tol)                                         \
    do {                                                                       \
        double qt_g = (double)(got);                                            \
        double qt_w = (double)(want);                                           \
        double qt_t = (double)(tol);                                            \
        if (!qt_near(qt_g, qt_w, qt_t)) {                                      \
            qt_fail(__FILE__, __LINE__, "%s: got %.9g, want %.9g (tol %.3g)",  \
                    #got, qt_g, qt_w, qt_t);                                    \
        }                                                                      \
    } while (0)

#define QT_ASSERT_NEAR(got, want, tol)                                         \
    do {                                                                       \
        double qt_g = (double)(got);                                            \
        double qt_w = (double)(want);                                           \
        double qt_t = (double)(tol);                                            \
        if (!qt_near(qt_g, qt_w, qt_t)) {                                      \
            qt_fail(__FILE__, __LINE__, "%s: got %.9g, want %.9g (tol %.3g)",  \
                    #got, qt_g, qt_w, qt_t);                                    \
            return;                                                            \
        }                                                                      \
    } while (0)

/*
 * Compares a full amplitude vector against expected real and imaginary arrays.
 * Reports up to eight mismatching indices, then stops printing, so a wrong
 * 2^20-amplitude vector does not scroll away the summary.
 */
#define QT_EXPECT_AMPLITUDES(re, im, want_re, want_im, dim, tol)               \
    do {                                                                       \
        uint64_t qt_shown = 0;                                                 \
        for (uint64_t qt_i = 0; qt_i < (uint64_t)(dim); ++qt_i) {              \
            int qt_bad = !qt_near((double)(re)[qt_i], (double)(want_re)[qt_i],  \
                                  (double)(tol)) ||                            \
                         !qt_near((double)(im)[qt_i], (double)(want_im)[qt_i],  \
                                  (double)(tol));                              \
            if (qt_bad && qt_shown < 8) {                                      \
                qt_fail(__FILE__, __LINE__,                                    \
                        "amplitude %" PRIu64 ": got (%.9g, %.9g), "            \
                        "want (%.9g, %.9g)",                                   \
                        qt_i, (double)(re)[qt_i], (double)(im)[qt_i],           \
                        (double)(want_re)[qt_i], (double)(want_im)[qt_i]);      \
                qt_shown++;                                                    \
            } else if (qt_bad) {                                               \
                qt_current_failed++;                                           \
            }                                                                  \
        }                                                                      \
    } while (0)

#endif /* QTEST_H */
