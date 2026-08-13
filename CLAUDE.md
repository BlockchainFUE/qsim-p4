# qsim-p4 - working conventions

Dense state-vector quantum circuit simulator for the ESP32-P4, driven by OpenQASM 2.0
circuits generated on a host. The goal is a simulator that is correct, measurable and
structured so the gate kernel can be vectorised and split across both HP cores. Absolute
performance is not the goal; honest numbers are.

## Language

Everything written to the repository is in **English**: identifiers, comments, doc comments,
README, this file, commit messages, log strings. Conversation with the author is in Spanish.

## Build and test

### Host (primary development loop)

Requires only CMake >= 3.20 and a C11 compiler. No ESP-IDF, no network, no external
dependencies.

```sh
cmake -S host -B build -G Ninja
cmake --build build
ctest --test-dir build --output-on-failure
```

Options:

| Option | Effect |
|---|---|
| `-DQSIM_SANITIZE=ON` | AddressSanitizer + UndefinedBehaviorSanitizer |
| `-DCMAKE_BUILD_TYPE=Debug` | no optimisation, full assertions (default is `RelWithDebInfo`) |

Run one suite: `ctest --test-dir build -R test_rng --output-on-failure`.

Verified on macOS/arm64 (Apple clang 21). Linux/x86-64 is a supported target of the same
build but has not been exercised yet.

### Target

Not yet implemented; phase 3. Will be `idf.py -B build-p4 set-target esp32p4 build flash monitor`
against ESP-IDF 5.x. Nothing in `components/qsim_core` may acquire an ESP-IDF dependency.

## Hard constraints

1. **Single precision only in the kernel.** The P4 FPU is single-precision; one `double` in a
   hot loop pulls in soft-float emulation and collapses throughput. See "No double" below.
2. **C11 for the core.** No C++ in the gate kernel: no exceptions, no RTTI, no STL. C++ in
   upper layers only, with a stated reason.
3. **No dynamic allocation inside the gate loop.** The state vector is allocated once, in
   `qsim_alloc`. `qsim_gates.c` and `qsim_measure.c` never touch the heap, and the lint
   enforces it.
4. **The core builds and passes its tests on the host** (Linux and macOS, x86-64 and arm64)
   with no ESP-IDF. Platform-specific code lives behind `qsim_platform.h`, which is
   deliberately three functions wide.
5. **No external dependencies** beyond ESP-IDF and ESP-DSP. The test harness
   (`host/tests/qtest.h`) is in-tree for this reason.

## No double: three layers

`-Wdouble-promotion` alone does not do what it sounds like. It catches implicit `float ->
double` widening and says nothing about a hand-written `double x = 1.0;`.

| Layer | What it catches | Where it runs |
|---|---|---|
| `-Werror=double-promotion`, `-Werror=float-conversion` | implicit widening, unsuffixed literals, `sin()` on a float | host and target |
| `tools/lint_no_double.sh` (a ctest test) | the spelled tokens `double`, `long double`, `_Complex`, `<complex.h>`, unsuffixed libm calls, heap calls in the gate sources | host, every `ctest` |
| `nm` on the target objects for `__adddf3`, `__muldf3`, `__divdf3`, `__extendsfdf2`, `__truncdfsf2` | anything that survived, however it got there | target only, phase 3 |

Only the third is conclusive: on the host, `double` is hardware and leaves no symbol behind.

The lint strips comments before matching, so prose may discuss double precision freely. Real
code that must contain a forbidden token needs an explicit marker:

```c
typedef double qs_real; /* qsim-lint: allow-double */
```

Both lint paths are themselves tested, against fixtures in `tools/lint_fixtures/`.

## Kernel coding rules

- Never spell `float` or `double` in `components/qsim_core`. Use `qs_real`.
- Never call libm directly. Use `QS_SQRT`, `QS_SIN`, `QS_COS`, `QS_TAN`, `QS_EXP`, `QS_LOG`,
  `QS_FABS`, `QS_ATAN2` from `qsim_real.h`.
- Wrap every floating-point literal in `QS_C(...)`. Without it the double build would compute
  with single-precision constants and the phase 5 error study would measure our own rounding.
- Reductions over the whole vector use pairwise summation, never a running scalar
  accumulator. At 22 qubits a serial single-precision sum over 4.2M terms loses enough
  low-order bits to rival the error being studied.
- Preconditions are `assert()`, documented in the header. The library does not validate
  caller arguments in release builds; it is not a public-facing API.
- Formatting: 4 spaces, no tabs, 88-column soft limit, K&R braces with the opening brace of a
  function on its own line.

## Qubit ordering

Qubit `k` is **bit k** of the basis index (little-endian, Qiskit's convention):

```
index = sum_k bit_k * 2^k
```

For 3 qubits, index 1 is `|001>` (qubit 0 set) and index 4 is `|100>` (qubit 2 set). Qiskit
*prints* bitstrings most-significant first, `q[n-1]...q[0]`, which reads as the mirror image.
Every comparison against Qiskit output must account for the print order; getting this
backwards is the classic way a reference comparison fails.

## Representation

Two separate `qs_real` arrays, `re` and `im` (structure of arrays), carved out of one aligned
allocation, `re` first. Not interleaved: interleaved storage forces a shuffle in every vector
load once the kernel is widened to the P4's 128-bit SIMD unit, and one allocation rather than
two means the target has to find a single contiguous run in PSRAM.

The single-qubit kernel is written as an explicit radix-2 FFT butterfly (outer loop over
blocks of `2^(k+1)`, inner loop over the offset within a block). The correspondence and the
two properties phase 4 depends on are spelled out at the top of `qsim_gates.c`.

## Approved deviations from the original brief

- **`qs_real` instead of a literal `float`.** The phase 5 error study needs a double-precision
  reference. A second hand-written kernel would drift from the production one and the study
  would measure that drift rather than rounding, so the kernel is written once and compiled
  twice on the host: `qsim_core` (float, the only configuration ever cross-compiled) and
  `qsim_core_f64` (`-DQSIM_REAL_DOUBLE`, host only, exempt from the lint).
- **`qsim_sample` is not `const`** - sampling consumes the register's RNG stream, so the
  original `const qsim_state *` signature would have been a lie.
- **`qsim_sample_shots` added.** The dense `counts[2^n]` form needs 4 MB at 20 qubits and
  16 MB at 22, i.e. as much as the state vector itself, so it is capped at
  `QSIM_SAMPLE_DENSE_MAX_QUBITS` (16) and the per-shot form covers large registers.
- **Amplitudes are two `qs_real` arrays, not `complex float`.** `<complex.h>` arithmetic makes
  GCC emit calls to `__mulsc3`/`__divsc3` for complex multiplication, which is exactly the
  kind of hidden library call this project cannot afford.

## Phase status

| Phase | Content | State |
|---|---|---|
| 0 | host scaffolding, build, test harness, lint | **done**, tests green on macOS/arm64 |
| 1 | state vector core, gate kernels, measurement | not started |
| 2 | OpenQASM 2.0 subset parser | not started |
| 3 | ESP-IDF port, L2MEM/PSRAM placement, console | not started |
| 4 | unrolling, dual-core split, SIMD, diagonal fast path | not started |
| 5 | numerical verification against Qiskit, error study, benchmarks | not started |
| 6 | QCL-style interpreter | not requested |

Do not start a phase before the previous one's tests pass on the host. One git commit per
closed phase. Anything that cannot be tested on the host is marked unverified in its commit
message.

## Memory budget (target, not yet measured)

| Qubits | Amplitudes | Bytes | Expected location |
|---|---|---|---|
| 14 | 16,384 | 128 KB | internal L2MEM |
| 16 | 65,536 | 512 KB | L2MEM, very tight |
| 20 | 1,048,576 | 8 MB | PSRAM |
| 21 | 2,097,152 | 16 MB | PSRAM |
| 22 | 4,194,304 | 32 MB | PSRAM, at the limit |

These are arithmetic, not measurements. Two rows are expected to fail once measured: 16
qubits leaves nothing of the 768 KB L2MEM for the rest of the system, and 22 qubits needs a
single contiguous 32 MB allocation out of a 32 MB part. The realistic ceiling is expected to
be 21 qubits. Phase 3 replaces this table with what the startup banner actually reports.
