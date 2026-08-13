/*
 * test_random.c - unitarity and reversibility over long random circuits.
 *
 * Two properties that no single-gate test can reach:
 *
 *   - the norm survives a thousand gates. Every gate is unitary, so any drift is
 *     accumulated rounding, and its size is the first real datum of the phase 5
 *     error study. The observed drift is printed, not just compared.
 *   - a random circuit followed by its exact inverse returns |00...0>. This is
 *     the strongest cheap test available: it checks every gate against its own
 *     dagger, and any index-arithmetic asymmetry between a gate and its inverse
 *     shows up as amplitude scattered across the whole vector.
 *
 * The circuit is generated with the library's own PCG32 from a fixed seed, so a
 * failure is reproducible.
 */

#include <stdio.h>

#include "qsim.h"
#include "qsim_rng.h"
#include "qtest.h"

#define MAX_OPS 1024u

typedef enum {
    OP_H, OP_X, OP_Y, OP_Z, OP_S, OP_T,
    OP_RX, OP_RY, OP_RZ, OP_P, OP_U,
    OP_CX, OP_CZ, OP_CRZ, OP_CP, OP_SWAP, OP_CCX,
    OP_KIND_COUNT
} op_kind;

typedef struct {
    op_kind kind;
    unsigned q0, q1, q2;
    qs_real p0, p1, p2;
} op;

static double worst_norm_drift = 0.0;
static double worst_return_error = 0.0;

/* Distinct qubits, drawn without replacement from [0, n). */
static void pick_qubits(qsim_rng *rng, unsigned n, unsigned count, unsigned *out)
{
    unsigned chosen = 0;
    while (chosen < count) {
        const unsigned q = (unsigned)(qsim_rng_next_u32(rng) % n);
        int dup = 0;
        for (unsigned i = 0; i < chosen; ++i) {
            if (out[i] == q) {
                dup = 1;
            }
        }
        if (!dup) {
            out[chosen++] = q;
        }
    }
}

static qs_real pick_angle(qsim_rng *rng)
{
    /* Spread over (-2pi, 2pi), avoiding a bias towards small angles. */
    return (qsim_rng_next_unit(rng) - QS_C(0.5)) * QS_C(4.0) * QS_PI;
}

static void build_circuit(qsim_rng *rng, unsigned n, op *ops, unsigned count)
{
    /* Two-qubit gates need two distinct qubits and CCX needs three, so the kind
     * is redrawn until it fits the register. */
    for (unsigned i = 0; i < count; ++i) {
        op o = {0};
        for (;;) {
            o.kind = (op_kind)(qsim_rng_next_u32(rng) % (uint32_t)OP_KIND_COUNT);
            if (o.kind == OP_CCX && n < 3u) {
                continue;
            }
            if (o.kind >= OP_CX && n < 2u) {
                continue;
            }
            break;
        }

        unsigned qs[3];
        if (o.kind == OP_CCX) {
            pick_qubits(rng, n, 3u, qs);
            o.q0 = qs[0];
            o.q1 = qs[1];
            o.q2 = qs[2];
        } else if (o.kind >= OP_CX) {
            pick_qubits(rng, n, 2u, qs);
            o.q0 = qs[0];
            o.q1 = qs[1];
        } else {
            pick_qubits(rng, n, 1u, qs);
            o.q0 = qs[0];
        }

        o.p0 = pick_angle(rng);
        o.p1 = pick_angle(rng);
        o.p2 = pick_angle(rng);

        ops[i] = o;
    }
}

static void apply_op(qsim_state *s, const op *o)
{
    switch (o->kind) {
    case OP_H:   qsim_h(s, o->q0); return;
    case OP_X:   qsim_x(s, o->q0); return;
    case OP_Y:   qsim_y(s, o->q0); return;
    case OP_Z:   qsim_z(s, o->q0); return;
    case OP_S:   qsim_s(s, o->q0); return;
    case OP_T:   qsim_t(s, o->q0); return;
    case OP_RX:  qsim_rx(s, o->q0, o->p0); return;
    case OP_RY:  qsim_ry(s, o->q0, o->p0); return;
    case OP_RZ:  qsim_rz(s, o->q0, o->p0); return;
    case OP_P:   qsim_p(s, o->q0, o->p0); return;
    case OP_U:   qsim_u(s, o->q0, o->p0, o->p1, o->p2); return;
    case OP_CX:  qsim_cx(s, o->q0, o->q1); return;
    case OP_CZ:  qsim_cz(s, o->q0, o->q1); return;
    case OP_CRZ: qsim_crz(s, o->q0, o->q1, o->p0); return;
    case OP_CP:  qsim_cp(s, o->q0, o->q1, o->p0); return;
    case OP_SWAP: qsim_swap(s, o->q0, o->q1); return;
    case OP_CCX: qsim_ccx(s, o->q0, o->q1, o->q2); return;
    case OP_KIND_COUNT: return;
    }
}

/*
 * The inverse of each operation.
 *
 *   H, X, Y, Z, CX, CZ, SWAP, CCX are self-inverse.
 *   S and T invert to their daggers.
 *   Rotations and phases invert by negating the angle.
 *   U(theta, phi, lambda) inverts to U(-theta, -lambda, -phi) - note the swap of
 *   the two phase parameters, which is the one that is easy to get wrong and the
 *   reason U is in this test at all.
 */
static void apply_inverse(qsim_state *s, const op *o)
{
    switch (o->kind) {
    case OP_H:   qsim_h(s, o->q0); return;
    case OP_X:   qsim_x(s, o->q0); return;
    case OP_Y:   qsim_y(s, o->q0); return;
    case OP_Z:   qsim_z(s, o->q0); return;
    case OP_S:   qsim_sdg(s, o->q0); return;
    case OP_T:   qsim_tdg(s, o->q0); return;
    case OP_RX:  qsim_rx(s, o->q0, -o->p0); return;
    case OP_RY:  qsim_ry(s, o->q0, -o->p0); return;
    case OP_RZ:  qsim_rz(s, o->q0, -o->p0); return;
    case OP_P:   qsim_p(s, o->q0, -o->p0); return;
    case OP_U:   qsim_u(s, o->q0, -o->p0, -o->p2, -o->p1); return;
    case OP_CX:  qsim_cx(s, o->q0, o->q1); return;
    case OP_CZ:  qsim_cz(s, o->q0, o->q1); return;
    case OP_CRZ: qsim_crz(s, o->q0, o->q1, -o->p0); return;
    case OP_CP:  qsim_cp(s, o->q0, o->q1, -o->p0); return;
    case OP_SWAP: qsim_swap(s, o->q0, o->q1); return;
    case OP_CCX: qsim_ccx(s, o->q0, o->q1, o->q2); return;
    case OP_KIND_COUNT: return;
    }
}

/*
 * Norm after 1000 random gates.
 *
 * Tolerance. Each gate contributes on the order of one ulp of single precision
 * (1.2e-7) and the errors are uncorrelated, so the expected drift after d gates
 * grows like sqrt(d): about 4e-6 for d = 1000, times a small constant for the
 * several products per amplitude. 1e-4 is comfortably above that and far below
 * the 1e-2 scale a genuine unitarity bug would produce. The measured drift is
 * printed so the real margin is on the record.
 */
static void test_norm_survives_a_thousand_gates(void)
{
    static op ops[MAX_OPS];

    for (unsigned n = 2u; n <= 10u; n += 2u) {
        qsim_rng rng;
        qsim_rng_seed(&rng, 0xC0FFEEu + n, QSIM_RNG_DEFAULT_STREAM);
        build_circuit(&rng, n, ops, 1000u);

        qsim_state *s = qsim_alloc(n, QSIM_MEM_AUTO);
        QT_ASSERT_TRUE(s != NULL);

        for (unsigned i = 0; i < 1000u; ++i) {
            apply_op(s, &ops[i]);
        }

        const double norm = (double)qsim_norm(s);
        const double drift = norm > 1.0 ? norm - 1.0 : 1.0 - norm;
        if (drift > worst_norm_drift) {
            worst_norm_drift = drift;
        }
        QT_EXPECT_NEAR(norm, 1.0, 1e-4);

        qsim_free(s);
    }
}

/*
 * Reversibility. A random circuit and its inverse must return |00...0>.
 *
 * Tolerance is per amplitude rather than on the norm, which is what makes this
 * sharp: rounding leaves a small residue spread over 2^n amplitudes, while a
 * genuine asymmetry between a gate and its inverse leaves amplitude of order 1
 * somewhere specific.
 */
static void test_circuit_followed_by_its_inverse_returns_to_zero(void)
{
    static op ops[MAX_OPS];
    const unsigned depth = 400u;

    for (unsigned n = 1u; n <= 8u; ++n) {
        qsim_rng rng;
        qsim_rng_seed(&rng, 0xBEEF0000u + n, QSIM_RNG_DEFAULT_STREAM);
        build_circuit(&rng, n, ops, depth);

        qsim_state *s = qsim_alloc(n, QSIM_MEM_AUTO);
        QT_ASSERT_TRUE(s != NULL);

        for (unsigned i = 0; i < depth; ++i) {
            apply_op(s, &ops[i]);
        }
        for (unsigned i = depth; i-- > 0u;) {
            apply_inverse(s, &ops[i]);
        }

        /* Back to |00...0>: amplitude 1 at index 0 and nothing anywhere else. */
        const double got = (double)qsim_probability(s, 0);
        const double err = 1.0 - got;
        if ((err < 0 ? -err : err) > worst_return_error) {
            worst_return_error = err < 0 ? -err : err;
        }
        QT_EXPECT_NEAR(got, 1.0, 1e-4);

        double leaked = 0.0;
        for (uint64_t i = 1; i < qsim_dim(s); ++i) {
            leaked += (double)qsim_probability(s, i);
        }
        QT_EXPECT_NEAR(leaked, 0.0, 1e-4);

        qsim_free(s);
    }
}

/* A deeper run on a small register, where the per-gate cost of rounding is
 * highest relative to the number of amplitudes it spreads over. */
static void test_deep_circuit_on_a_small_register(void)
{
    static op ops[MAX_OPS];

    qsim_rng rng;
    qsim_rng_seed(&rng, 0xD00Du, QSIM_RNG_DEFAULT_STREAM);
    build_circuit(&rng, 3u, ops, MAX_OPS);

    qsim_state *s = qsim_alloc(3u, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(s != NULL);

    for (unsigned i = 0; i < MAX_OPS; ++i) {
        apply_op(s, &ops[i]);
    }
    const double norm = (double)qsim_norm(s);
    const double drift = norm > 1.0 ? norm - 1.0 : 1.0 - norm;
    if (drift > worst_norm_drift) {
        worst_norm_drift = drift;
    }
    QT_EXPECT_NEAR(norm, 1.0, 1e-4);

    for (unsigned i = MAX_OPS; i-- > 0u;) {
        apply_inverse(s, &ops[i]);
    }
    QT_EXPECT_NEAR(qsim_probability(s, 0), 1.0, 1e-4);

    qsim_free(s);
}

/* Measurement must renormalise exactly enough that repeated measurement of a
 * deep circuit does not let the norm walk away. */
static void test_norm_survives_interleaved_measurement(void)
{
    static op ops[MAX_OPS];
    const unsigned n = 6u;

    qsim_rng rng;
    qsim_rng_seed(&rng, 0x5EEDu, QSIM_RNG_DEFAULT_STREAM);
    build_circuit(&rng, n, ops, 600u);

    qsim_state *s = qsim_alloc(n, QSIM_MEM_AUTO);
    QT_ASSERT_TRUE(s != NULL);
    qsim_seed(s, 99u);

    for (unsigned i = 0; i < 600u; ++i) {
        apply_op(s, &ops[i]);
        if (i % 50u == 49u) {
            (void)qsim_measure(s, i % n);
            QT_EXPECT_NEAR(qsim_norm(s), 1.0, 1e-4);
        }
    }

    qsim_free(s);
}

int main(void)
{
    QT_RUN(test_norm_survives_a_thousand_gates);
    QT_RUN(test_circuit_followed_by_its_inverse_returns_to_zero);
    QT_RUN(test_deep_circuit_on_a_small_register);
    QT_RUN(test_norm_survives_interleaved_measurement);

    fprintf(stderr,
            "  worst norm drift: %.3g, worst return-to-zero error: %.3g "
            "(tol 1e-4)\n",
            worst_norm_drift, worst_return_error);
    return qt_summary("test_random");
}
