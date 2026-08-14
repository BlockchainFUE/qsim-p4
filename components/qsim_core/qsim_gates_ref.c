/*
 * qsim_gates_ref.c - the phase 1 kernel, frozen.
 *
 * This is the butterfly exactly as phase 1 wrote it: one loop nest, one 2x2
 * matrix, no classification of the matrix, no specialisation by stride, no
 * unrolling. It is slower than what qsim_gates.c now does, and that is the
 * point.
 *
 * It exists because phase 4's risk is not a specialisation that is slow, it is a
 * specialisation that is *wrong in a way the general path is not*: a fast path
 * for diagonal matrices that mixes up which half gets which coefficient, an
 * exchange path that forgets the imaginary part, a stride case that is only
 * correct for even n. Those bugs hide from tests written against closed-form
 * states, because such tests mostly use gates whose fast path is the one being
 * exercised. They do not hide from a direct comparison against a kernel that was
 * verified on its own terms, four different ways, before any of this existed.
 *
 * host/tests/test_fastpath.c compares every specialisation against these
 * functions, amplitude by amplitude, and demands bit-for-bit equality rather
 * than agreement to a tolerance. That is a stronger claim than it sounds: the
 * specialisations are allowed to skip arithmetic (multiplying by an exact 1,
 * adding an exact 0) but not to reassociate it, so the two paths must produce
 * identical floating-point results, and any deviation is a real difference in
 * what is being computed rather than rounding.
 *
 * Do not optimise this file. If a future phase makes it faster, it stops being
 * an independent check and becomes a second copy of the same mistake.
 */

#include "qsim_internal.h"

void qsim_apply_1q_ref(qsim_state *s, unsigned target, const qs_real m[8])
{
    assert(s != NULL);
    assert(target < s->n_qubits);

    const uint64_t dim = s->dim;
    const uint64_t stride = UINT64_C(1) << target;
    const uint64_t span = stride << 1;

    qs_real *restrict re = s->re;
    qs_real *restrict im = s->im;

    const qs_real a_re = m[QSIM_M00_RE], a_im = m[QSIM_M00_IM];
    const qs_real b_re = m[QSIM_M01_RE], b_im = m[QSIM_M01_IM];
    const qs_real c_re = m[QSIM_M10_RE], c_im = m[QSIM_M10_IM];
    const qs_real d_re = m[QSIM_M11_RE], d_im = m[QSIM_M11_IM];

    for (uint64_t block = 0; block < dim; block += span) {
        for (uint64_t off = 0; off < stride; ++off) {
            const uint64_t lo = block + off;
            const uint64_t hi = lo + stride;

            const qs_real x_re = re[lo], x_im = im[lo];
            const qs_real y_re = re[hi], y_im = im[hi];

            re[lo] = a_re * x_re - a_im * x_im + b_re * y_re - b_im * y_im;
            im[lo] = a_re * x_im + a_im * x_re + b_re * y_im + b_im * y_re;
            re[hi] = c_re * x_re - c_im * x_im + d_re * y_re - d_im * y_im;
            im[hi] = c_re * x_im + c_im * x_re + d_re * y_im + d_im * y_re;
        }
    }
}

void qsim_apply_ctrl_1q_ref(qsim_state *s, unsigned control, unsigned target,
                            const qs_real m[8])
{
    assert(s != NULL);
    assert(control < s->n_qubits);
    assert(target < s->n_qubits);
    assert(control != target);

    const uint64_t dim = s->dim;
    const uint64_t cbit = UINT64_C(1) << control;
    const uint64_t tbit = UINT64_C(1) << target;

    const unsigned hi_q = control > target ? control : target;
    const unsigned lo_q = control > target ? target : control;
    const uint64_t hi_span = UINT64_C(1) << (hi_q + 1u);
    const uint64_t hi_limit = UINT64_C(1) << hi_q;
    const uint64_t mid_span = UINT64_C(1) << (lo_q + 1u);
    const uint64_t lo_limit = UINT64_C(1) << lo_q;

    qs_real *restrict re = s->re;
    qs_real *restrict im = s->im;

    const qs_real a_re = m[QSIM_M00_RE], a_im = m[QSIM_M00_IM];
    const qs_real b_re = m[QSIM_M01_RE], b_im = m[QSIM_M01_IM];
    const qs_real c_re = m[QSIM_M10_RE], c_im = m[QSIM_M10_IM];
    const qs_real d_re = m[QSIM_M11_RE], d_im = m[QSIM_M11_IM];

    for (uint64_t i = 0; i < dim; i += hi_span) {
        for (uint64_t j = 0; j < hi_limit; j += mid_span) {
            const uint64_t row = i + j;
            for (uint64_t k = 0; k < lo_limit; ++k) {
                const uint64_t p = row + k + cbit;
                const uint64_t q = p + tbit;

                const qs_real x_re = re[p], x_im = im[p];
                const qs_real y_re = re[q], y_im = im[q];

                re[p] = a_re * x_re - a_im * x_im + b_re * y_re - b_im * y_im;
                im[p] = a_re * x_im + a_im * x_re + b_re * y_im + b_im * y_re;
                re[q] = c_re * x_re - c_im * x_im + d_re * y_re - d_im * y_im;
                im[q] = c_re * x_im + c_im * x_re + d_re * y_im + d_im * y_re;
            }
        }
    }
}
