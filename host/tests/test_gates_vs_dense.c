/*
 * test_gates_vs_dense.c - every gate against an independent dense reference.
 *
 * The kernel applies gates as strided butterflies over 2^n amplitudes. This file
 * instead materialises the full 2^n x 2^n unitary from its *definition* - an
 * element-by-element rule over (row, col) - and multiplies it into the state with
 * a naive O(dim^2) matvec. Nothing in the index arithmetic is shared with the
 * kernel, and the 2x2 matrices are restated here from the gate definitions rather
 * than taken from qsim_gates.c, so a wrong constant or a mirrored bit order shows
 * up as a disagreement instead of cancelling out.
 *
 * Limited to n <= 4, where a dense unitary is 256 complex entries and the O(4^n)
 * cost is irrelevant. That is enough: every bug this is meant to catch (stride,
 * bit order, which half of a pair gets which matrix row, the control-below-target
 * versus control-above-target branch) is visible at 4 qubits.
 *
 * Each case runs a scrambling prefix through both implementations first, so the
 * gate under test acts on a state with every amplitude non-zero and complex,
 * rather than on a basis state where most of the matrix is never exercised.
 */

#include <stdio.h>

#include "qsim.h"
#include "qtest.h"

#define MAX_N 4u
#define MAX_DIM (1u << MAX_N)
#define MAX_GATES 32u

/* Dense unitary and reference state, static to keep the stack small. */
static qs_real u_re[MAX_DIM * MAX_DIM];
static qs_real u_im[MAX_DIM * MAX_DIM];
static qs_real ref_re[MAX_DIM];
static qs_real ref_im[MAX_DIM];
static qs_real tmp_re[MAX_DIM];
static qs_real tmp_im[MAX_DIM];

/* Largest deviation seen across every case, reported at the end so the real
 * margin against the tolerance is on the record rather than guessed at. */
static double worst_deviation = 0.0;

typedef enum {
    G_H, G_X, G_Y, G_Z, G_S, G_SDG, G_T, G_TDG,
    G_RX, G_RY, G_RZ, G_P, G_U,
    G_APPLY1Q, /* the primitive, called with a caller-supplied matrix */
    G_CX, G_CZ, G_CRZ, G_CP,
    G_CTRL1Q, /* the controlled primitive, likewise */
    G_SWAP, G_MCX
} gate_kind;

typedef struct {
    gate_kind kind;
    unsigned a; /* single-qubit target, or the control of a two-qubit gate */
    unsigned b; /* target of a two-qubit gate, or the second swap qubit */
    unsigned ctrl[3];
    unsigned n_ctrl;
    unsigned t; /* MCX target */
    qs_real p[3];
} gate;

/* -- gate constructors ---------------------------------------------------- */

static gate g1(gate_kind k, unsigned target)
{
    gate g = {0};
    g.kind = k;
    g.a = target;
    return g;
}

static gate g1p(gate_kind k, unsigned target, qs_real p0)
{
    gate g = g1(k, target);
    g.p[0] = p0;
    return g;
}

static gate g1p3(gate_kind k, unsigned target, qs_real p0, qs_real p1, qs_real p2)
{
    gate g = g1(k, target);
    g.p[0] = p0;
    g.p[1] = p1;
    g.p[2] = p2;
    return g;
}

static gate g2(gate_kind k, unsigned control, unsigned target)
{
    gate g = {0};
    g.kind = k;
    g.a = control;
    g.b = target;
    return g;
}

static gate g2p(gate_kind k, unsigned control, unsigned target, qs_real p0)
{
    gate g = g2(k, control, target);
    g.p[0] = p0;
    return g;
}

static gate gmcx(const unsigned *ctrl, unsigned n_ctrl, unsigned target)
{
    gate g = {0};
    g.kind = G_MCX;
    g.n_ctrl = n_ctrl;
    g.t = target;
    for (unsigned i = 0; i < n_ctrl; ++i) {
        g.ctrl[i] = ctrl[i];
    }
    return g;
}

/* -- 2x2 matrices, restated from the definitions -------------------------- */

static void set_mat(qs_real m[8], qs_real a_re, qs_real a_im, qs_real b_re,
                    qs_real b_im, qs_real c_re, qs_real c_im, qs_real d_re,
                    qs_real d_im)
{
    m[0] = a_re; m[1] = a_im;
    m[2] = b_re; m[3] = b_im;
    m[4] = c_re; m[5] = c_im;
    m[6] = d_re; m[7] = d_im;
}

static void mat_of(const gate *g, qs_real m[8])
{
    const qs_real z = QS_C(0.0);
    const qs_real one = QS_C(1.0);

    /* 1/sqrt(2) computed rather than written as a literal, and exp(i*pi/4) from
     * cos and sin rather than from 1/sqrt(2), so the kernel's own constants are
     * cross-checked instead of copied. */
    const qs_real h = one / QS_SQRT(QS_C(2.0));
    const qs_real q_re = QS_COS(QS_PI / QS_C(4.0));
    const qs_real q_im = QS_SIN(QS_PI / QS_C(4.0));

    switch (g->kind) {
    case G_H:
        set_mat(m, h, z, h, z, h, z, -h, z);
        return;
    case G_X:
    case G_CX:
    case G_MCX:
        set_mat(m, z, z, one, z, one, z, z, z);
        return;
    case G_Y:
        set_mat(m, z, z, z, -one, z, one, z, z);
        return;
    case G_Z:
    case G_CZ:
        set_mat(m, one, z, z, z, z, z, -one, z);
        return;
    case G_S:
        set_mat(m, one, z, z, z, z, z, z, one);
        return;
    case G_SDG:
        set_mat(m, one, z, z, z, z, z, z, -one);
        return;
    case G_T:
        set_mat(m, one, z, z, z, z, z, q_re, q_im);
        return;
    case G_TDG:
        set_mat(m, one, z, z, z, z, z, q_re, -q_im);
        return;
    case G_RX: {
        const qs_real c = QS_COS(g->p[0] * QS_C(0.5));
        const qs_real s = QS_SIN(g->p[0] * QS_C(0.5));
        set_mat(m, c, z, z, -s, z, -s, c, z);
        return;
    }
    case G_RY: {
        const qs_real c = QS_COS(g->p[0] * QS_C(0.5));
        const qs_real s = QS_SIN(g->p[0] * QS_C(0.5));
        set_mat(m, c, z, -s, z, s, z, c, z);
        return;
    }
    case G_RZ:
    case G_CRZ: {
        const qs_real c = QS_COS(g->p[0] * QS_C(0.5));
        const qs_real s = QS_SIN(g->p[0] * QS_C(0.5));
        set_mat(m, c, -s, z, z, z, z, c, s);
        return;
    }
    case G_P:
    case G_CP:
        set_mat(m, one, z, z, z, z, z, QS_COS(g->p[0]), QS_SIN(g->p[0]));
        return;
    case G_U:
    case G_APPLY1Q:
    case G_CTRL1Q: {
        const qs_real th = g->p[0], ph = g->p[1], la = g->p[2];
        const qs_real c = QS_COS(th * QS_C(0.5));
        const qs_real s = QS_SIN(th * QS_C(0.5));
        set_mat(m, c, z,
                -s * QS_COS(la), -s * QS_SIN(la),
                s * QS_COS(ph), s * QS_SIN(ph),
                c * QS_COS(ph + la), c * QS_SIN(ph + la));
        return;
    }
    case G_SWAP:
        break; /* not a 2x2 gate */
    }
    set_mat(m, z, z, z, z, z, z, z, z);
}

/* -- dense unitaries from their element-by-element definition ------------- */

static unsigned bit_of(unsigned idx, unsigned k)
{
    return (idx >> k) & 1u;
}

static void dense_zero(unsigned dim)
{
    for (unsigned i = 0; i < dim * dim; ++i) {
        u_re[i] = QS_C(0.0);
        u_im[i] = QS_C(0.0);
    }
}

/* U acts as m on bit `t` and as the identity on every other bit, so an element is
 * non-zero only where row and col agree away from bit t. */
static void dense_1q(unsigned n, unsigned t, const qs_real m[8])
{
    const unsigned dim = 1u << n;
    const unsigned tbit = 1u << t;

    dense_zero(dim);
    for (unsigned row = 0; row < dim; ++row) {
        for (unsigned col = 0; col < dim; ++col) {
            if ((row & ~tbit) != (col & ~tbit)) {
                continue;
            }
            const unsigned e = (bit_of(row, t) * 2u + bit_of(col, t)) * 2u;
            u_re[row * dim + col] = m[e];
            u_im[row * dim + col] = m[e + 1u];
        }
    }
}

/* Identity on the control-is-zero half, m on bit `t` in the other. */
static void dense_ctrl_1q(unsigned n, unsigned c, unsigned t, const qs_real m[8])
{
    const unsigned dim = 1u << n;
    const unsigned cbit = 1u << c;
    const unsigned tbit = 1u << t;

    dense_zero(dim);
    for (unsigned row = 0; row < dim; ++row) {
        for (unsigned col = 0; col < dim; ++col) {
            if ((row & cbit) == 0u) {
                if (row == col) {
                    u_re[row * dim + col] = QS_C(1.0);
                }
                continue;
            }
            if ((row & ~tbit) != (col & ~tbit)) {
                continue;
            }
            const unsigned e = (bit_of(row, t) * 2u + bit_of(col, t)) * 2u;
            u_re[row * dim + col] = m[e];
            u_im[row * dim + col] = m[e + 1u];
        }
    }
}

static void dense_swap(unsigned n, unsigned a, unsigned b)
{
    const unsigned dim = 1u << n;
    const unsigned mask = (1u << a) | (1u << b);

    dense_zero(dim);
    for (unsigned row = 0; row < dim; ++row) {
        const unsigned col = (row & ~mask) | (bit_of(row, b) << a)
                             | (bit_of(row, a) << b);
        u_re[row * dim + col] = QS_C(1.0);
    }
}

static void dense_mcx(unsigned n, const unsigned *ctrl, unsigned n_ctrl, unsigned t)
{
    const unsigned dim = 1u << n;

    dense_zero(dim);
    for (unsigned row = 0; row < dim; ++row) {
        unsigned all = 1u;
        for (unsigned i = 0; i < n_ctrl; ++i) {
            if (bit_of(row, ctrl[i]) == 0u) {
                all = 0u;
            }
        }
        const unsigned col = all != 0u ? (row ^ (1u << t)) : row;
        u_re[row * dim + col] = QS_C(1.0);
    }
}

static void dense_reset(unsigned n)
{
    const unsigned dim = 1u << n;
    for (unsigned i = 0; i < dim; ++i) {
        ref_re[i] = QS_C(0.0);
        ref_im[i] = QS_C(0.0);
    }
    ref_re[0] = QS_C(1.0);
}

static void dense_matvec(unsigned n)
{
    const unsigned dim = 1u << n;

    for (unsigned i = 0; i < dim; ++i) {
        qs_real acc_re = QS_C(0.0);
        qs_real acc_im = QS_C(0.0);
        for (unsigned j = 0; j < dim; ++j) {
            const qs_real m_re = u_re[i * dim + j];
            const qs_real m_im = u_im[i * dim + j];
            acc_re += m_re * ref_re[j] - m_im * ref_im[j];
            acc_im += m_re * ref_im[j] + m_im * ref_re[j];
        }
        tmp_re[i] = acc_re;
        tmp_im[i] = acc_im;
    }
    for (unsigned i = 0; i < dim; ++i) {
        ref_re[i] = tmp_re[i];
        ref_im[i] = tmp_im[i];
    }
}

/* -- dispatch ------------------------------------------------------------- */

static void apply_kernel(qsim_state *s, const gate *g)
{
    qs_real m[8];

    switch (g->kind) {
    case G_H:   qsim_h(s, g->a); return;
    case G_X:   qsim_x(s, g->a); return;
    case G_Y:   qsim_y(s, g->a); return;
    case G_Z:   qsim_z(s, g->a); return;
    case G_S:   qsim_s(s, g->a); return;
    case G_SDG: qsim_sdg(s, g->a); return;
    case G_T:   qsim_t(s, g->a); return;
    case G_TDG: qsim_tdg(s, g->a); return;
    case G_RX:  qsim_rx(s, g->a, g->p[0]); return;
    case G_RY:  qsim_ry(s, g->a, g->p[0]); return;
    case G_RZ:  qsim_rz(s, g->a, g->p[0]); return;
    case G_P:   qsim_p(s, g->a, g->p[0]); return;
    case G_U:   qsim_u(s, g->a, g->p[0], g->p[1], g->p[2]); return;
    case G_CX:  qsim_cx(s, g->a, g->b); return;
    case G_CZ:  qsim_cz(s, g->a, g->b); return;
    case G_CRZ: qsim_crz(s, g->a, g->b, g->p[0]); return;
    case G_CP:  qsim_cp(s, g->a, g->b, g->p[0]); return;
    case G_SWAP: qsim_swap(s, g->a, g->b); return;
    case G_MCX: qsim_apply_mcx(s, g->ctrl, g->n_ctrl, g->t); return;
    case G_APPLY1Q:
        mat_of(g, m);
        qsim_apply_1q(s, g->a, m);
        return;
    case G_CTRL1Q:
        mat_of(g, m);
        qsim_apply_ctrl_1q(s, g->a, g->b, m);
        return;
    }
}

static void apply_dense(unsigned n, const gate *g)
{
    qs_real m[8];
    mat_of(g, m);

    switch (g->kind) {
    case G_SWAP:
        dense_swap(n, g->a, g->b);
        break;
    case G_MCX:
        dense_mcx(n, g->ctrl, g->n_ctrl, g->t);
        break;
    case G_CX:
    case G_CZ:
    case G_CRZ:
    case G_CP:
    case G_CTRL1Q:
        dense_ctrl_1q(n, g->a, g->b, m);
        break;
    default:
        dense_1q(n, g->a, m);
        break;
    }
    dense_matvec(n);
}

/* -- driver --------------------------------------------------------------- */

/* Deliberately generic starting point: Hadamard everywhere puts amplitude on
 * every basis state, T and Ry make the amplitudes complex and unequal, and the
 * CX chain entangles, so no gate under test is applied to a state whose structure
 * could hide a mistake. */
static unsigned build_scramble(unsigned n, gate *out)
{
    unsigned k = 0;

    for (unsigned q = 0; q < n; ++q) {
        out[k++] = g1(G_H, q);
    }
    for (unsigned q = 0; q < n; ++q) {
        out[k++] = g1(G_T, q);
    }
    for (unsigned q = 0; q < n; ++q) {
        out[k++] = g1p(G_RY, q, QS_C(0.31) + QS_C(0.17) * (qs_real)q);
    }
    for (unsigned q = 0; q + 1u < n; ++q) {
        out[k++] = g2(G_CX, q, q + 1u);
    }
    return k;
}

static void run_case(unsigned n, const gate *gs, unsigned k, double tol,
                     const char *what)
{
    qsim_state *s = qsim_alloc(n, QSIM_MEM_AUTO);
    if (s == NULL) {
        qt_fail(__FILE__, __LINE__, "%s: allocation failed", what);
        return;
    }
    dense_reset(n);

    for (unsigned i = 0; i < k; ++i) {
        apply_kernel(s, &gs[i]);
        apply_dense(n, &gs[i]);
    }

    const qs_real *got_re = qsim_re(s);
    const qs_real *got_im = qsim_im(s);
    const unsigned dim = 1u << n;

    for (unsigned i = 0; i < dim; ++i) {
        const double d_re = (double)got_re[i] - (double)ref_re[i];
        const double d_im = (double)got_im[i] - (double)ref_im[i];
        const double dev = (d_re < 0 ? -d_re : d_re) + (d_im < 0 ? -d_im : d_im);

        if (dev > worst_deviation) {
            worst_deviation = dev;
        }
        if (dev > tol) {
            qt_fail(__FILE__, __LINE__,
                    "%s: amplitude %u got (%.9g, %.9g), want (%.9g, %.9g)", what,
                    i, (double)got_re[i], (double)got_im[i], (double)ref_re[i],
                    (double)ref_im[i]);
            break; /* one report per case is enough to locate the bug */
        }
    }

    qsim_free(s);
}

/*
 * Tolerance. Measured worst case over every gate, every position and both loop
 * nest branches is 1.19e-07 in single precision - one ulp of float at this
 * amplitude scale - and 5.27e-16 in double. 1e-6 keeps roughly 8x of headroom
 * over what the arithmetic actually costs, while any real defect here (a wrong
 * matrix entry, a mirrored bit, the wrong half of a pair) misses by order 1e-1.
 * The suite prints the largest deviation it saw, so this number stays honest as
 * the kernel changes in phase 4.
 */
#define TOL 1e-6

static const qs_real P1 = QS_C(0.83);
static const qs_real P2 = QS_C(1.17);
static const qs_real P3 = QS_C(-0.41);

static void test_single_qubit_gates(void)
{
    static const gate_kind kinds[] = {G_H, G_X, G_Y, G_Z, G_S, G_SDG, G_T, G_TDG};
    char label[96];

    for (unsigned n = 1; n <= MAX_N; ++n) {
        for (unsigned ki = 0; ki < sizeof kinds / sizeof kinds[0]; ++ki) {
            for (unsigned t = 0; t < n; ++t) {
                gate gs[MAX_GATES];
                unsigned k = build_scramble(n, gs);
                gs[k++] = g1(kinds[ki], t);

                snprintf(label, sizeof label, "n=%u kind=%u target=%u", n,
                         (unsigned)kinds[ki], t);
                run_case(n, gs, k, TOL, label);
            }
        }
    }
}

static void test_parametric_gates(void)
{
    char label[96];

    for (unsigned n = 1; n <= MAX_N; ++n) {
        for (unsigned t = 0; t < n; ++t) {
            gate gs[MAX_GATES];
            unsigned base = build_scramble(n, gs);

            const gate variants[] = {
                g1p(G_RX, t, P1),
                g1p(G_RY, t, P2),
                g1p(G_RZ, t, P3),
                g1p(G_P, t, P2),
                g1p3(G_U, t, P1, P2, P3),
                g1p3(G_APPLY1Q, t, P2, P3, P1),
            };

            for (unsigned v = 0; v < sizeof variants / sizeof variants[0]; ++v) {
                gs[base] = variants[v];
                snprintf(label, sizeof label, "n=%u param kind=%u target=%u", n,
                         (unsigned)variants[v].kind, t);
                run_case(n, gs, base + 1u, TOL, label);
            }
        }
    }
}

/* Both branches of the two-qubit nest: control below the target and above it. */
static void test_controlled_gates(void)
{
    char label[96];

    for (unsigned n = 2; n <= MAX_N; ++n) {
        for (unsigned c = 0; c < n; ++c) {
            for (unsigned t = 0; t < n; ++t) {
                if (c == t) {
                    continue;
                }
                gate gs[MAX_GATES];
                unsigned base = build_scramble(n, gs);

                const gate variants[] = {
                    g2(G_CX, c, t),
                    g2(G_CZ, c, t),
                    g2p(G_CRZ, c, t, P1),
                    g2p(G_CP, c, t, P3),
                    g2(G_SWAP, c, t),
                };

                for (unsigned v = 0; v < sizeof variants / sizeof variants[0]; ++v) {
                    gs[base] = variants[v];
                    snprintf(label, sizeof label, "n=%u kind=%u c=%u t=%u", n,
                             (unsigned)variants[v].kind, c, t);
                    run_case(n, gs, base + 1u, TOL, label);
                }

                gate generic = g2(G_CTRL1Q, c, t);
                generic.p[0] = P1;
                generic.p[1] = P2;
                generic.p[2] = P3;
                gs[base] = generic;
                snprintf(label, sizeof label, "n=%u ctrl1q c=%u t=%u", n, c, t);
                run_case(n, gs, base + 1u, TOL, label);
            }
        }
    }
}

static void test_multi_controlled_x(void)
{
    char label[96];

    /* Every control set of size 0 to 3 that fits, with every target outside it. */
    for (unsigned n = 1; n <= MAX_N; ++n) {
        const unsigned dim = 1u << n;

        for (unsigned mask = 0; mask < dim; ++mask) {
            unsigned ctrl[3];
            unsigned n_ctrl = 0;
            int too_many = 0;

            for (unsigned q = 0; q < n; ++q) {
                if (bit_of(mask, q) != 0u) {
                    if (n_ctrl == 3u) {
                        too_many = 1;
                        break;
                    }
                    ctrl[n_ctrl++] = q;
                }
            }
            if (too_many) {
                continue;
            }

            for (unsigned t = 0; t < n; ++t) {
                if (bit_of(mask, t) != 0u) {
                    continue; /* target may not be a control */
                }
                gate gs[MAX_GATES];
                unsigned k = build_scramble(n, gs);
                gs[k++] = gmcx(ctrl, n_ctrl, t);

                snprintf(label, sizeof label, "n=%u mcx mask=%u t=%u", n, mask, t);
                run_case(n, gs, k, TOL, label);
            }
        }
    }
}

int main(void)
{
    QT_RUN(test_single_qubit_gates);
    QT_RUN(test_parametric_gates);
    QT_RUN(test_controlled_gates);
    QT_RUN(test_multi_controlled_x);

    fprintf(stderr, "  worst deviation from the dense reference: %.3g (tol %.3g)\n",
            worst_deviation, (double)TOL);
    return qt_summary("test_gates_vs_dense");
}
