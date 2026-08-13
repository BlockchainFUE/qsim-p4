/*
 * qsim_gates.c - gate kernels.
 *
 * Phase 0: declarations only. The loop structure below is the contract phase 1
 * implements and phase 4 optimises, so it is written down before the code.
 *
 * The single-qubit butterfly
 * --------------------------
 * Applying a 2x2 matrix M to qubit k rewrites every amplitude pair whose indices
 * differ only in bit k:
 *
 *     a'[i]        = m00 * a[i] + m01 * a[i + 2^k]
 *     a'[i + 2^k]  = m10 * a[i] + m11 * a[i + 2^k]
 *
 * for every i whose bit k is 0. This is exactly the radix-2 butterfly of a
 * decimation-in-time FFT with stride 2^k: same access pattern, same pairing,
 * only the coefficients differ (constant here, twiddle factors there). The
 * canonical FFT loop nest therefore applies unchanged:
 *
 *     stride = 1 << k                 // distance between partners
 *     span   = stride << 1            // size of one block
 *     for (block = 0; block < dim; block += span)      // outer: blocks
 *         for (off = 0; off < stride; ++off) {         // inner: offset in block
 *             lo = block + off;
 *             hi = lo + stride;
 *             ... butterfly on (lo, hi) ...
 *         }
 *
 * Why this nest and not a single loop with bit twiddling: the inner loop is
 * `stride` consecutive iterations touching two contiguous runs, `re[lo..]` and
 * `re[hi..]`, which is what makes it unrollable and vectorisable, and what makes
 * the PSRAM case sequential rather than strided. Each gate is one full sweep of
 * the vector, so on the P4 the cost is bandwidth, not arithmetic.
 *
 * Two properties phase 4 depends on:
 *   - blocks are independent, so the outer range splits cleanly between the two
 *     HP cores with one barrier per gate;
 *   - for small k the inner loop is short (k = 0 means stride 1, a single
 *     iteration on an adjacent pair) and vectorising over `off` stops paying.
 *     Low target qubits need the loops swapped or a dedicated path; the
 *     reference kernel here stays in the simple form and is kept as the
 *     cross-check for whatever phase 4 produces.
 *
 * Controlled gates apply the same butterfly, skipping every block whose control
 * bit is 0, so the swept volume halves per control.
 */

#include "qsim_internal.h"

/* -- primitive kernels --------------------------------------------------- */

void qsim_apply_1q(qsim_state *s, unsigned target, const qs_real m[8])
{
    (void)s;
    (void)target;
    (void)m;
    QSIM_TODO_PHASE(1);
}

void qsim_apply_ctrl_1q(qsim_state *s, unsigned control, unsigned target,
                        const qs_real m[8])
{
    (void)s;
    (void)control;
    (void)target;
    (void)m;
    QSIM_TODO_PHASE(1);
}

void qsim_apply_mcx(qsim_state *s, const unsigned *controls, unsigned n_ctrl,
                    unsigned target)
{
    (void)s;
    (void)controls;
    (void)n_ctrl;
    (void)target;
    QSIM_TODO_PHASE(1);
}

/* -- derived gates ------------------------------------------------------- */

void qsim_h(qsim_state *s, unsigned q) { (void)s; (void)q; QSIM_TODO_PHASE(1); }
void qsim_x(qsim_state *s, unsigned q) { (void)s; (void)q; QSIM_TODO_PHASE(1); }
void qsim_y(qsim_state *s, unsigned q) { (void)s; (void)q; QSIM_TODO_PHASE(1); }
void qsim_z(qsim_state *s, unsigned q) { (void)s; (void)q; QSIM_TODO_PHASE(1); }
void qsim_s(qsim_state *s, unsigned q) { (void)s; (void)q; QSIM_TODO_PHASE(1); }
void qsim_sdg(qsim_state *s, unsigned q) { (void)s; (void)q; QSIM_TODO_PHASE(1); }
void qsim_t(qsim_state *s, unsigned q) { (void)s; (void)q; QSIM_TODO_PHASE(1); }
void qsim_tdg(qsim_state *s, unsigned q) { (void)s; (void)q; QSIM_TODO_PHASE(1); }

void qsim_rx(qsim_state *s, unsigned q, qs_real theta)
{
    (void)s;
    (void)q;
    (void)theta;
    QSIM_TODO_PHASE(1);
}

void qsim_ry(qsim_state *s, unsigned q, qs_real theta)
{
    (void)s;
    (void)q;
    (void)theta;
    QSIM_TODO_PHASE(1);
}

void qsim_rz(qsim_state *s, unsigned q, qs_real theta)
{
    (void)s;
    (void)q;
    (void)theta;
    QSIM_TODO_PHASE(1);
}

void qsim_u(qsim_state *s, unsigned q, qs_real theta, qs_real phi, qs_real lambda)
{
    (void)s;
    (void)q;
    (void)theta;
    (void)phi;
    (void)lambda;
    QSIM_TODO_PHASE(1);
}

void qsim_cx(qsim_state *s, unsigned control, unsigned target)
{
    (void)s;
    (void)control;
    (void)target;
    QSIM_TODO_PHASE(1);
}

void qsim_cz(qsim_state *s, unsigned control, unsigned target)
{
    (void)s;
    (void)control;
    (void)target;
    QSIM_TODO_PHASE(1);
}

void qsim_crz(qsim_state *s, unsigned control, unsigned target, qs_real theta)
{
    (void)s;
    (void)control;
    (void)target;
    (void)theta;
    QSIM_TODO_PHASE(1);
}

void qsim_swap(qsim_state *s, unsigned a, unsigned b)
{
    (void)s;
    (void)a;
    (void)b;
    QSIM_TODO_PHASE(1);
}

void qsim_ccx(qsim_state *s, unsigned c0, unsigned c1, unsigned target)
{
    (void)s;
    (void)c0;
    (void)c1;
    (void)target;
    QSIM_TODO_PHASE(1);
}
