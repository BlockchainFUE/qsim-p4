/*
 * test_fastpath.c - the phase 4 specialisations against the frozen phase 1
 * kernel.
 *
 * qsim_apply_1q now looks at the matrix and picks one of four kernels. That is
 * the kind of change whose failure mode is narrow and quiet: a diagonal path
 * that swaps which half gets which coefficient still produces a normalised
 * state, still commutes with itself, and still passes every test written around
 * Bell states and rotation identities, because those tests exercise the very
 * path that is broken. What it does not survive is being compared, amplitude by
 * amplitude, against a kernel that was verified four independent ways before any
 * of it existed - which is what qsim_gates_ref.c is for and what this file does.
 *
 * Equality is exact, not within a tolerance. The specialisations are allowed to
 * skip arithmetic that is provably the identity (multiplying by an exact 1,
 * adding an exact 0) but never to reassociate what remains, so both kernels must
 * produce the same floating-point numbers. The comparison uses == rather than a
 * bitwise one, which makes it exact everywhere except the sign of zero: the
 * general path computes 0*y - 0*y and lands on +0, the fast path may skip
 * straight to -0, and no amplitude's meaning depends on which.
 *
 * The classification itself is pinned too. Without that, a bug that classified
 * every matrix as general would leave the fast paths dead code and every other
 * assertion here would still hold.
 */

#include <stdio.h>
#include <string.h>

#include "qsim.h"
#include "qsim_internal.h"
#include "qtest.h"

#define MAX_N 6u

/* -- matrices, including some that are not gates -------------------------- */

/*
 * Deliberately not restricted to unitaries. Both kernels implement the same
 * linear map, and a non-unitary diagonal like diag(2, 3) tells the two halves
 * apart in a way that diag(1, -1) cannot: if the fast path applied the wrong
 * coefficient to the wrong half, a sign flip would be invisible in the norm and
 * a factor of 2 against 3 would not.
 */
typedef struct {
    const char *name;
    qsim_gate_class expect;
    qs_real m[8];
} matrix_case;

#define C QS_C

static const matrix_case CASES[] = {
    {"identity", QSIM_GATE_IDENTITY,
     {C(1.0), C(0.0), C(0.0), C(0.0), C(0.0), C(0.0), C(1.0), C(0.0)}},

    {"z", QSIM_GATE_DIAGONAL,
     {C(1.0), C(0.0), C(0.0), C(0.0), C(0.0), C(0.0), C(-1.0), C(0.0)}},

    {"s", QSIM_GATE_DIAGONAL,
     {C(1.0), C(0.0), C(0.0), C(0.0), C(0.0), C(0.0), C(0.0), C(1.0)}},

    /* diag(cos - i sin, cos + i sin): a diagonal with no unit entry, so neither
     * half can be skipped. */
    {"rz-like", QSIM_GATE_DIAGONAL,
     {C(0.9), C(-0.4), C(0.0), C(0.0), C(0.0), C(0.0), C(0.9), C(0.4)}},

    {"diag(2,3)", QSIM_GATE_DIAGONAL,
     {C(2.0), C(0.0), C(0.0), C(0.0), C(0.0), C(0.0), C(3.0), C(0.0)}},

    {"diag(1,0)", QSIM_GATE_DIAGONAL,
     {C(1.0), C(0.0), C(0.0), C(0.0), C(0.0), C(0.0), C(0.0), C(0.0)}},

    {"x", QSIM_GATE_ANTIDIAGONAL,
     {C(0.0), C(0.0), C(1.0), C(0.0), C(1.0), C(0.0), C(0.0), C(0.0)}},

    {"y", QSIM_GATE_ANTIDIAGONAL,
     {C(0.0), C(0.0), C(0.0), C(-1.0), C(0.0), C(1.0), C(0.0), C(0.0)}},

    /*
     * Exactly one unit coefficient. Without this row, a kernel that treated
     * "either coefficient is 1" as "both are, so just exchange" would pass
     * everything: X has both, Y has neither, and nothing in between was tested.
     * tools/mutation_test.sh found that hole rather than a person.
     */
    {"antidiag(1,2)", QSIM_GATE_ANTIDIAGONAL,
     {C(0.0), C(0.0), C(1.0), C(0.0), C(2.0), C(0.0), C(0.0), C(0.0)}},

    /* antidiag(2, -3i): the exchange with coefficients, and asymmetric ones. */
    {"antidiag(2,-3i)", QSIM_GATE_ANTIDIAGONAL,
     {C(0.0), C(0.0), C(2.0), C(0.0), C(0.0), C(-3.0), C(0.0), C(0.0)}},

    {"h", QSIM_GATE_GENERAL,
     {QS_SQRT1_2, C(0.0), QS_SQRT1_2, C(0.0), QS_SQRT1_2, C(0.0), -QS_SQRT1_2,
      C(0.0)}},

    {"general", QSIM_GATE_GENERAL,
     {C(0.31), C(0.17), C(-0.62), C(0.44), C(0.55), C(-0.28), C(0.19), C(0.73)}},

    /* Very nearly diagonal, and therefore not diagonal: the classification is a
     * question about exact arithmetic, not about magnitudes. */
    {"almost diagonal", QSIM_GATE_GENERAL,
     {C(1.0), C(0.0), C(1e-20), C(0.0), C(0.0), C(0.0), C(-1.0), C(0.0)}},

    {"zero", QSIM_GATE_DIAGONAL,
     {C(0.0), C(0.0), C(0.0), C(0.0), C(0.0), C(0.0), C(0.0), C(0.0)}}
};

#undef C

#define N_CASES (sizeof CASES / sizeof CASES[0])

/* -- helpers -------------------------------------------------------------- */

/* Hadamards spread amplitude everywhere, T and Ry make it complex and unequal,
 * the CX chain entangles: no amplitude is zero and no two are equal, so a
 * coefficient applied to the wrong half cannot cancel out. */
static void scramble(qsim_state *s)
{
    const unsigned n = qsim_n_qubits(s);

    for (unsigned q = 0; q < n; ++q) {
        qsim_h(s, q);
        qsim_t(s, q);
        qsim_ry(s, q, QS_C(0.31) + QS_C(0.17) * (qs_real)q);
    }
    for (unsigned q = 0; q + 1u < n; ++q) {
        qsim_cx(s, q, q + 1u);
    }
}

static qsim_state *scrambled(unsigned n)
{
    qsim_state *s = qsim_alloc(n, QSIM_MEM_AUTO);
    if (s != NULL) {
        scramble(s);
    }
    return s;
}

/* Exact equality, reporting the first amplitude that differs. */
static void expect_same(const qsim_state *got, const qsim_state *want,
                        const char *what, int line)
{
    const uint64_t dim = qsim_dim(got);
    const qs_real *g_re = qsim_re(got), *g_im = qsim_im(got);
    const qs_real *w_re = qsim_re(want), *w_im = qsim_im(want);

    for (uint64_t i = 0; i < dim; ++i) {
        if (g_re[i] != w_re[i] || g_im[i] != w_im[i]) {
            qt_fail(__FILE__, line,
                    "%s: amplitude %" PRIu64 " is (%.9g, %.9g), the reference "
                    "kernel says (%.9g, %.9g)",
                    what, i, (double)g_re[i], (double)g_im[i], (double)w_re[i],
                    (double)w_im[i]);
            return;
        }
    }
}

/* -- classification ------------------------------------------------------- */

static const char *class_name(qsim_gate_class k)
{
    switch (k) {
    case QSIM_GATE_IDENTITY:     return "identity";
    case QSIM_GATE_DIAGONAL:     return "diagonal";
    case QSIM_GATE_ANTIDIAGONAL: return "antidiagonal";
    case QSIM_GATE_GENERAL:      return "general";
    }
    return "?";
}

static void test_classification(void)
{
    for (size_t i = 0; i < N_CASES; ++i) {
        const qsim_gate_class got = qsim_classify_1q(CASES[i].m);
        if (got != CASES[i].expect) {
            qt_fail(__FILE__, __LINE__, "%s classified as %s, expected %s",
                    CASES[i].name, class_name(got), class_name(CASES[i].expect));
        }
    }
}

/*
 * The gates the library builds itself must reach the paths they were written
 * for; this is what stops a matrix losing its exact zeros to a refactor.
 *
 * At angle zero both gates *are* the identity, and are classified as such, so a
 * zero-angle rotation now costs nothing at all rather than a full sweep of the
 * vector. That is a real property of the dispatch and worth asserting rather
 * than working around.
 */
static void test_library_gates_are_classified(void)
{
    qs_real m[8];

    for (unsigned k = 0; k < 8u; ++k) {
        const qs_real theta = QS_C(0.37) * (qs_real)k;
        const qsim_gate_class want = k == 0u ? QSIM_GATE_IDENTITY
                                             : QSIM_GATE_DIAGONAL;

        /* What qsim_rz hands to the kernel: diag(exp(-i t/2), exp(+i t/2)). */
        const qs_real c = QS_COS(theta * QS_C(0.5));
        const qs_real sn = QS_SIN(theta * QS_C(0.5));
        m[QSIM_M00_RE] = c;         m[QSIM_M00_IM] = -sn;
        m[QSIM_M01_RE] = QS_C(0.0); m[QSIM_M01_IM] = QS_C(0.0);
        m[QSIM_M10_RE] = QS_C(0.0); m[QSIM_M10_IM] = QS_C(0.0);
        m[QSIM_M11_RE] = c;         m[QSIM_M11_IM] = sn;
        QT_EXPECT_EQ_U64(qsim_classify_1q(m), want);

        /* And what qsim_p hands it: diag(1, exp(i lambda)). */
        m[QSIM_M00_RE] = QS_C(1.0); m[QSIM_M00_IM] = QS_C(0.0);
        m[QSIM_M11_RE] = QS_COS(theta);
        m[QSIM_M11_IM] = QS_SIN(theta);
        QT_EXPECT_EQ_U64(qsim_classify_1q(m), want);
    }

    /* Rx and Ry are general for a generic angle, and must not be mistaken for
     * anything cheaper. */
    const qs_real c = QS_COS(QS_C(0.83) * QS_C(0.5));
    const qs_real sn = QS_SIN(QS_C(0.83) * QS_C(0.5));
    m[QSIM_M00_RE] = c;         m[QSIM_M00_IM] = QS_C(0.0);
    m[QSIM_M01_RE] = QS_C(0.0); m[QSIM_M01_IM] = -sn;
    m[QSIM_M10_RE] = QS_C(0.0); m[QSIM_M10_IM] = -sn;
    m[QSIM_M11_RE] = c;         m[QSIM_M11_IM] = QS_C(0.0);
    QT_EXPECT_EQ_U64(qsim_classify_1q(m), QSIM_GATE_GENERAL);
}

/* -- the specialisations against the reference ---------------------------- */

static void test_single_qubit(void)
{
    char label[128];

    for (unsigned n = 1; n <= MAX_N; ++n) {
        for (unsigned t = 0; t < n; ++t) {
            for (size_t i = 0; i < N_CASES; ++i) {
                qsim_state *fast = scrambled(n);
                qsim_state *ref = scrambled(n);
                if (fast == NULL || ref == NULL) {
                    qt_fail(__FILE__, __LINE__, "allocation failed");
                    qsim_free(fast);
                    qsim_free(ref);
                    return;
                }

                qsim_apply_1q(fast, t, CASES[i].m);
                qsim_apply_1q_ref(ref, t, CASES[i].m);

                (void)snprintf(label, sizeof label, "n=%u %s on q[%u]", n,
                               CASES[i].name, t);
                expect_same(fast, ref, label, __LINE__);

                qsim_free(fast);
                qsim_free(ref);
            }
        }
    }
}

static void test_controlled(void)
{
    char label[128];

    for (unsigned n = 2; n <= MAX_N; ++n) {
        for (unsigned c = 0; c < n; ++c) {
            for (unsigned t = 0; t < n; ++t) {
                if (c == t) {
                    continue;
                }
                for (size_t i = 0; i < N_CASES; ++i) {
                    qsim_state *fast = scrambled(n);
                    qsim_state *ref = scrambled(n);
                    if (fast == NULL || ref == NULL) {
                        qt_fail(__FILE__, __LINE__, "allocation failed");
                        qsim_free(fast);
                        qsim_free(ref);
                        return;
                    }

                    qsim_apply_ctrl_1q(fast, c, t, CASES[i].m);
                    qsim_apply_ctrl_1q_ref(ref, c, t, CASES[i].m);

                    (void)snprintf(label, sizeof label,
                                   "n=%u %s controlled q[%u] -> q[%u]", n,
                                   CASES[i].name, c, t);
                    expect_same(fast, ref, label, __LINE__);

                    qsim_free(fast);
                    qsim_free(ref);
                }
            }
        }
    }
}

/* An identity matrix must leave the register untouched, not merely unchanged to
 * within rounding: the fast path returns without reading anything. */
static void test_identity_is_a_no_op(void)
{
    static const qs_real id[8] = {QS_C(1.0), QS_C(0.0), QS_C(0.0), QS_C(0.0),
                                  QS_C(0.0), QS_C(0.0), QS_C(1.0), QS_C(0.0)};

    for (unsigned n = 1; n <= 4u; ++n) {
        qsim_state *got = scrambled(n);
        qsim_state *want = scrambled(n);
        QT_ASSERT_TRUE(got != NULL && want != NULL);

        for (unsigned t = 0; t < n; ++t) {
            qsim_apply_1q(got, t, id);
        }
        expect_same(got, want, "identity", __LINE__);

        qsim_free(got);
        qsim_free(want);
    }
}

/*
 * The derived gates through their public entry points, which is how the rest of
 * the library reaches the kernel. qsim_x now takes the exchange path and
 * qsim_z the diagonal one, so this is the check that the dispatch inside those
 * wrappers still lands on something equivalent to the old butterfly.
 */
static void test_derived_gates(void)
{
    static const qs_real MAT_X[8] = {QS_C(0.0), QS_C(0.0), QS_C(1.0), QS_C(0.0),
                                     QS_C(1.0), QS_C(0.0), QS_C(0.0), QS_C(0.0)};
    static const qs_real MAT_Z[8] = {QS_C(1.0), QS_C(0.0), QS_C(0.0), QS_C(0.0),
                                     QS_C(0.0), QS_C(0.0), QS_C(-1.0), QS_C(0.0)};

    for (unsigned n = 2; n <= MAX_N; ++n) {
        for (unsigned t = 0; t < n; ++t) {
            qsim_state *fast = scrambled(n);
            qsim_state *ref = scrambled(n);
            QT_ASSERT_TRUE(fast != NULL && ref != NULL);

            qsim_x(fast, t);
            qsim_z(fast, t);
            qsim_apply_1q_ref(ref, t, MAT_X);
            qsim_apply_1q_ref(ref, t, MAT_Z);
            expect_same(fast, ref, "x then z", __LINE__);

            qsim_free(fast);
            qsim_free(ref);
        }
    }

    for (unsigned n = 2; n <= MAX_N; ++n) {
        for (unsigned c = 0; c < n; ++c) {
            for (unsigned t = 0; t < n; ++t) {
                if (c == t) {
                    continue;
                }
                qsim_state *fast = scrambled(n);
                qsim_state *ref = scrambled(n);
                QT_ASSERT_TRUE(fast != NULL && ref != NULL);

                qsim_cx(fast, c, t);
                qsim_cz(fast, c, t);
                qsim_apply_ctrl_1q_ref(ref, c, t, MAT_X);
                qsim_apply_ctrl_1q_ref(ref, c, t, MAT_Z);
                expect_same(fast, ref, "cx then cz", __LINE__);

                qsim_free(fast);
                qsim_free(ref);
            }
        }
    }
}

int main(void)
{
    QT_RUN(test_classification);
    QT_RUN(test_library_gates_are_classified);
    QT_RUN(test_single_qubit);
    QT_RUN(test_controlled);
    QT_RUN(test_identity_is_a_no_op);
    QT_RUN(test_derived_gates);
    return qt_summary("test_fastpath");
}
