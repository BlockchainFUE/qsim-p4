/*
 * qsim.h - dense state-vector quantum simulator, portable C11 core.
 *
 * The full phase 1 API is declared here so its shape can be reviewed before the
 * hot code is written. Functions not yet implemented abort under assert(); see
 * CLAUDE.md for the phase status table.
 *
 * Representation
 * --------------
 * A register of n qubits is a dense vector of 2^n complex amplitudes stored as
 * two separate qs_real arrays, `re` and `im` (structure of arrays). Interleaved
 * complex storage would force a shuffle in every vector load once the kernel is
 * widened to the P4 128-bit SIMD unit; separate arrays keep the loads
 * contiguous and let the real and imaginary halves be processed by the same
 * instruction stream.
 *
 * Qubit ordering
 * --------------
 * Qubit k is bit k of the basis index (little-endian, Qiskit convention):
 *
 *     index = sum_k bit_k * 2^k       bit_k = value of qubit k
 *
 * So for 3 qubits, index 1 is |001> meaning qubit 0 set, and index 4 is |100>
 * meaning qubit 2 set. Qiskit *prints* bitstrings most-significant first, i.e.
 * q[n-1]...q[0], which reads as the mirror image of this. Getting this backwards
 * is the classic failure when comparing against reference state vectors, so all
 * cross-checks against Qiskit output must account for the print order.
 *
 * 2x2 complex matrices
 * --------------------
 * Passed as 8 qs_real, row major, real and imaginary part adjacent per entry:
 *
 *     m = { Re(m00), Im(m00), Re(m01), Im(m01),
 *           Re(m10), Im(m10), Re(m11), Im(m11) }
 *
 * Use the QSIM_M_* indices below rather than bare integers.
 */
#ifndef QSIM_H
#define QSIM_H

#include <stddef.h>
#include <stdint.h>

#include "qsim_real.h"

#ifdef __cplusplus
extern "C" {
#endif

/*
 * Hard cap on register size. 2^30 amplitudes would already be 8 GB in single
 * precision, so this bounds index arithmetic rather than expressing anything
 * achievable; the real limit is what qsim_platform can allocate.
 */
#define QSIM_MAX_QUBITS 30

/* Indices into the 8-element 2x2 complex matrix layout described above. */
#define QSIM_M00_RE 0
#define QSIM_M00_IM 1
#define QSIM_M01_RE 2
#define QSIM_M01_IM 3
#define QSIM_M10_RE 4
#define QSIM_M10_IM 5
#define QSIM_M11_RE 6
#define QSIM_M11_IM 7

/*
 * Where the caller would like the state vector to live. Advisory: the platform
 * layer falls back to whatever it can actually satisfy. On the host every hint
 * behaves identically.
 */
typedef enum {
    QSIM_MEM_AUTO = 0, /* platform decides from the size (default) */
    QSIM_MEM_FAST,     /* prefer low-latency internal memory (P4: L2MEM) */
    QSIM_MEM_LARGE     /* prefer large external memory (P4: PSRAM) */
} qsim_mem_hint;

typedef struct qsim_state qsim_state;

/* -- lifecycle ---------------------------------------------------------- */

/*
 * Allocates a register of n_qubits and resets it to |00...0>. Returns NULL if
 * n_qubits is out of range or the allocation fails. This is the only function
 * in the library that allocates; no gate or measurement ever touches the heap.
 */
qsim_state *qsim_alloc(unsigned n_qubits, qsim_mem_hint hint);

void qsim_free(qsim_state *s);

/* Back to |00...0>. Does not disturb the RNG stream. */
void qsim_reset(qsim_state *s);

/*
 * How many workers gate kernels may split across. 1 is serial; the default is
 * whatever the platform reports as its core count, which is 2 on the P4.
 *
 * Splitting is per gate and needs no coordination: workers write disjoint runs
 * of amplitudes, so a gate produces bit-identical results however it is divided,
 * and host/tests/test_parallel.c asserts exactly that. Small registers ignore
 * the setting - below QSIM_PARALLEL_MIN_DIM amplitudes a gate is over before a
 * thread can be woken.
 *
 * Measurement, sampling and the norm stay serial whatever this says: they are
 * reductions, and splitting a sum changes its rounding, which is precisely what
 * the phase 5 error study is trying to measure.
 */
void qsim_set_workers(qsim_state *s, unsigned workers);
unsigned qsim_workers(const qsim_state *s);

/*
 * Below this many amplitudes a gate is always run serially, whatever the caller
 * asked for. The number is measured, not guessed: waking a worker costs on the
 * order of ten microseconds, and on this host splitting a gate is a *loss* below
 * about 2^18 amplitudes - at 2^16 it doubles the cost of the gate - roughly
 * break-even at 2^18, and worth 3x at 2^20. 2^19 is the first size where it pays
 * on every gate rather than on the lucky ones.
 *
 * The figure is a property of the machine, not of the algorithm, so the target
 * will want its own; phase 3 should re-measure it rather than inherit this one.
 */
#define QSIM_PARALLEL_MIN_DIM 524288u

/* Reseeds the register's generator. Without this, every register starts from a
 * fixed default seed, so runs are reproducible unless asked otherwise. */
void qsim_seed(qsim_state *s, uint64_t seed);

/* -- inspection --------------------------------------------------------- */

unsigned qsim_n_qubits(const qsim_state *s);

/* 2^n, the number of amplitudes. */
uint64_t qsim_dim(const qsim_state *s);

/* Direct read access to the amplitude arrays, for tests and reference dumps. */
const qs_real *qsim_re(const qsim_state *s);
const qs_real *qsim_im(const qsim_state *s);

/* -- gates -------------------------------------------------------------- */

/*
 * Applies an arbitrary 2x2 complex matrix to `target`.
 *
 * This is the radix-2 butterfly of a decimation-in-time FFT: amplitudes are
 * visited in pairs (i, i + 2^target), each pair combined by the same 2x2
 * matrix, with the outer loop walking blocks of 2^(target+1) and the inner loop
 * walking the offset within a block. See qsim_gates.c for the correspondence
 * spelled out.
 */
void qsim_apply_1q(qsim_state *s, unsigned target, const qs_real m[8]);

/* Same butterfly, restricted to the half-space where `control` is 1. */
void qsim_apply_ctrl_1q(qsim_state *s, unsigned control, unsigned target,
                        const qs_real m[8]);

/* Multi-controlled X. n_ctrl == 0 degenerates to a plain X. */
void qsim_apply_mcx(qsim_state *s, const unsigned *controls, unsigned n_ctrl,
                    unsigned target);

/*
 * An arbitrary 2x2 matrix on `target`, applied only where every qubit in
 * `controls` is 1. The mask is a bitmask over qubit indices, so bit k set means
 * qubit k is a control; it must not contain `target`.
 *
 * This is the general form of the two functions above - an empty mask is
 * qsim_apply_1q, a single bit is qsim_apply_ctrl_1q, and X with any mask is
 * qsim_apply_mcx - and those two cases are delegated to them, so the fast paths
 * of phase 4 still apply where they can. Only two or more controls reach the
 * masked sweep here, which is slower per amplitude because it tests each one.
 *
 * It exists for phase 6. A QCL operator can be invoked under an arbitrary number
 * of controls, and the interpreter represents every quantum operation as exactly
 * this triple - matrix, target, control mask - because then applying a routine
 * under extra controls is an OR into the mask, and inverting it is the conjugate
 * transpose of the matrix. Both of the hard features of the language reduce to
 * arithmetic on this signature rather than to a table of special cases.
 */
void qsim_apply_masked_1q(qsim_state *s, uint64_t controls, unsigned target,
                          const qs_real m[8]);

/*
 * Permutes a contiguous run of qubits according to `perm`, in the subspace where
 * every qubit of `controls` is 1. `perm` maps a value of the sub-register to
 * where it goes, and must be a permutation of [0, 2^n_targets).
 *
 * This is an oracle applied as a table rather than a circuit built from gates,
 * and the difference is worth being clear about: a modular multiplication
 * synthesised into CNOTs and Toffolis would cost thousands of sweeps, while this
 * costs one, and no real machine could do it. It is what QCL's `Perm` does, and
 * what every "compiled" laboratory demonstration of Shor does implicitly. It
 * makes a demonstration possible that would otherwise not be; it does not make
 * the machine that could run it any closer.
 *
 * Being a permutation, it is exact: amplitudes are moved, never combined.
 *
 * `visited` is scratch of at least 2^n_targets bytes, supplied by the caller
 * because the kernel does not allocate. It is used once per call to find the
 * permutation's cycles, and its contents on return mean nothing.
 */
void qsim_apply_perm(qsim_state *s, uint64_t controls, unsigned first_target,
                     unsigned n_targets, const uint32_t *perm, uint8_t *visited);

/*
 * The phase 1 kernels, frozen: one loop nest, one 2x2 matrix, no inspection of
 * the matrix and no specialisation by stride. Same contract and same results as
 * the two functions above, only slower.
 *
 * They are part of the API because they are the cross-check. The functions above
 * choose between several kernels depending on the shape of the matrix, and the
 * failure mode of that is a fast path that is wrong in a way the general one is
 * not; comparing against a kernel that was verified before any of it existed is
 * what rules that out. host/tests/test_fastpath.c does exactly that, and demands
 * identical floating-point results rather than agreement to a tolerance, since
 * the specialisations may skip arithmetic but never reassociate it.
 *
 * Not for production use: they are here to be measured and compared against.
 */
void qsim_apply_1q_ref(qsim_state *s, unsigned target, const qs_real m[8]);
void qsim_apply_ctrl_1q_ref(qsim_state *s, unsigned control, unsigned target,
                            const qs_real m[8]);

/* Derived single-qubit gates. */
void qsim_h(qsim_state *s, unsigned q);
void qsim_x(qsim_state *s, unsigned q);
void qsim_y(qsim_state *s, unsigned q);
void qsim_z(qsim_state *s, unsigned q);
void qsim_s(qsim_state *s, unsigned q);
void qsim_sdg(qsim_state *s, unsigned q);
void qsim_t(qsim_state *s, unsigned q);
void qsim_tdg(qsim_state *s, unsigned q);
void qsim_rx(qsim_state *s, unsigned q, qs_real theta);
void qsim_ry(qsim_state *s, unsigned q, qs_real theta);

/*
 * Rz(theta) = diag(exp(-i*theta/2), exp(+i*theta/2)).
 *
 * The textbook convention, and the one Qiskit's RZGate uses. Note that
 * qelib1.inc defines `rz(phi) a { u1(phi) a; }`, and u1 is qsim_p below:
 * the two differ by a global phase exp(-i*theta/2). That is invisible in every
 * probability and every observable, and perfectly visible when phase 5 compares
 * amplitudes element by element against a Qiskit state-vector dump, so the two
 * are kept as separate functions rather than being conflated.
 */
void qsim_rz(qsim_state *s, unsigned q, qs_real theta);

/* Phase gate, diag(1, exp(i*lambda)). qelib1's u1, Qiskit's p. */
void qsim_p(qsim_state *s, unsigned q, qs_real lambda);

/*
 * U(theta, phi, lambda) as defined by the OpenQASM 2.0 specification:
 *
 *     [ cos(theta/2)                -exp(i*lambda)*sin(theta/2)      ]
 *     [ exp(i*phi)*sin(theta/2)      exp(i*(phi+lambda))*cos(theta/2) ]
 */
void qsim_u(qsim_state *s, unsigned q, qs_real theta, qs_real phi, qs_real lambda);

/* Derived two- and three-qubit gates. */
void qsim_cx(qsim_state *s, unsigned control, unsigned target);
void qsim_cz(qsim_state *s, unsigned control, unsigned target);
void qsim_crz(qsim_state *s, unsigned control, unsigned target, qs_real theta);
void qsim_cp(qsim_state *s, unsigned control, unsigned target, qs_real lambda);
void qsim_swap(qsim_state *s, unsigned a, unsigned b);
void qsim_ccx(qsim_state *s, unsigned c0, unsigned c1, unsigned target);

/* -- measurement -------------------------------------------------------- */

/*
 * Projective measurement of one qubit in the computational basis. Collapses the
 * register and renormalises. Returns 0 or 1.
 */
int qsim_measure(qsim_state *s, unsigned qubit);

/*
 * Samples `shots` outcomes without collapsing, overwriting counts[2^n] with the
 * histogram (previous contents are discarded, not accumulated).
 *
 * Only usable for small registers: counts[] is 4 * 2^n bytes, which at 20
 * qubits is 4 MB and at 22 qubits is 16 MB, i.e. as large as the state vector
 * itself. Rejected (no-op) above QSIM_SAMPLE_DENSE_MAX_QUBITS; use
 * qsim_sample_shots for anything bigger.
 */
#define QSIM_SAMPLE_DENSE_MAX_QUBITS 16
void qsim_sample(qsim_state *s, unsigned shots, uint32_t *counts);

/*
 * Samples `shots` outcomes without collapsing, writing one basis index per shot
 * to out[shots]. Memory is O(shots) and independent of the register size, so
 * this is the form that works at 20+ qubits.
 *
 * Not const: sampling consumes the register's RNG stream.
 */
void qsim_sample_shots(qsim_state *s, unsigned shots, uint64_t *out);

/* |amplitude|^2 of a single basis state. */
qs_real qsim_probability(const qsim_state *s, uint64_t basis_index);

/* Marginal probability that `qubit` reads 1. */
qs_real qsim_qubit_probability(const qsim_state *s, unsigned qubit);

/*
 * L2 norm, which a correct simulation keeps at 1.
 *
 * Reductions over the whole vector use pairwise summation, not a running
 * scalar accumulator: at 22 qubits a serial float sum over 4.2M terms loses
 * enough low-order bits that the measurement error would rival the
 * single-precision error the phase 5 study is trying to quantify.
 */
qs_real qsim_norm(const qsim_state *s);

#ifdef __cplusplus
}
#endif

#endif /* QSIM_H */
