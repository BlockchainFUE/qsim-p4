/*
 * Fixture for lint_no_double.sh, negative path. Never compiled.
 *
 * Named qsim_gates.c so the allocator check that is scoped to gate and
 * measurement sources also runs over it. Everything here must pass, including
 * the prose: this comment says double, long double, sqrt(2.0) and malloc(n)
 * without any of it being code.
 */

#include "qsim_real.h"

/* Deliberately awkward-looking but legal: f-suffixed libm, QS_* macros, and
 * identifiers that merely contain a forbidden word as a substring. */
static qs_real quadrature(qs_real re, qs_real im)
{
    qs_real doubled = re * QS_C(2.0); /* `doubled` is not `double` */
    qs_real freed = im + QS_C(0.0);   /* nor is `freed` a call to free() */
    return QS_SQRT(doubled * doubled + freed * freed) * QS_SQRT1_2;
}

qs_real fixture_entry(qs_real x);

qs_real fixture_entry(qs_real x)
{
    return quadrature(QS_SIN(x), sqrtf(x)) + expf(x) - logf(x) + fabsf(x);
}
