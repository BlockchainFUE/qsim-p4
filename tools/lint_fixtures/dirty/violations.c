/*
 * Fixture for lint_no_double.sh. Never compiled, never linked: it exists so the
 * lint's positive path is tested. Every line below must be reported.
 *
 * A lint that is only ever run against clean code is indistinguishable from a
 * lint that does nothing, so ctest runs it against this file with WILL_FAIL.
 *
 * This comment mentions double precision repeatedly, and a double here, and
 * sqrt(x) written in prose, precisely to prove comment stripping works: none of
 * these words may be reported.
 */

#include <complex.h>

double bad_declaration = 1.0;
long double bad_long_declaration = 1.0;

float bad_libm_call(float x)
{
    return (float)sqrt((double)x);
}

float _Complex bad_complex_type(void)
{
    return 0;
}
