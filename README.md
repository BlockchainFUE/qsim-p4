# qsim-p4

Dense state-vector quantum circuit simulator for the **ESP32-P4**, fed with OpenQASM 2.0
circuits generated on a host by Qiskit or ScaffCC.

The point is not absolute speed. It is a simulator that is correct, measurable and structured
so its gate kernel can be vectorised with the P4's 128-bit SIMD unit and split across both
RISC-V HP cores, plus an honest account of where single precision stops being good enough.

## Status

**Phase 2 complete**: the state-vector core and the OpenQASM 2.0 parser both work and are
verified on the host.

- **Core.** Dense registers, the full gate set (H, X, Y, Z, S, S-dagger, T, T-dagger, Rx, Ry,
  Rz, P, U, CX, CZ, CRz, CP, SWAP, CCX, multi-controlled X), projective measurement with
  collapse, and sampling that needs no memory beyond the shot array.
- **Parser.** The qelib1 gate set, parameter expressions, whole-register broadcast,
  user-defined `gate` declarations, mid-circuit measurement, `reset`, and gates conditioned on
  a classical register. A circuit is parsed once into a flat instruction list and can then be
  run any number of times.

41 test executables pass in both the single- and double-precision configurations, clean under
AddressSanitizer and UndefinedBehaviorSanitizer. `tools/mutation_test.sh` kills 28 of 31
injected defects; the three survivors are documented in [CLAUDE.md](CLAUDE.md).

The largest thing it runs so far is Shor's algorithm factoring 15
([circuits/shor15.qasm](circuits/shor15.qasm), 8 qubits): phase estimation over
`|y> -> |7y mod 15>`, then continued fractions and gcd on the host. Every shot measures one
of the four exact phases, and half of them yield 15 = 3 x 5 - the other half are the
algorithm's own failure modes.

Measured accuracy: worst deviation from an independent dense reference is 1.19e-07 in single
precision, the norm drifts 1.97e-06 over 1000 random gates, and every built-in gate agrees
with its qelib1.inc definition to 8.94e-08.

Next: the gate kernel (phase 4), then the single-precision error study (phase 5). The ESP-IDF
port comes after both. Nothing has been built for or run on hardware yet.

## Running a circuit

```c
#include "qasm.h"

qasm_error err;
qasm_program *prog = qasm_parse(text, len, &err);
if (prog == NULL) {
    printf("%d:%d: %s\n", err.line, err.column, err.message);  /* never aborts */
    return;
}

qsim_state *s = qsim_alloc(qasm_n_qubits(prog), QSIM_MEM_AUTO);
uint8_t clbits[64];
qasm_run(prog, s, clbits, sizeof clbits);   /* clbits hold the measured values */
```

Example circuits live in [circuits/](circuits): `bell.qasm`, `ghz3.qasm`, `qft3.qasm`,
`teleport.qasm` for measurement and conditionals, and `shor15.qasm`.

## Speed

`./build/qsim_bench` sweeps the kernel by register size, sweeps Shor by counting-register
width, and times whole circuits. On one core of an Apple M-series host, in single precision:

| qubits | amplitudes | state | `h q[0]` | `h q[n-1]` |
|---|---|---|---|---|
| 16 | 65,536 | 0.5 MiB | 0.046 ms | 0.011 ms |
| 20 | 1,048,576 | 8 MiB | 0.734 ms | 0.199 ms |
| 22 | 4,194,304 | 32 MiB | 2.945 ms | 0.829 ms |

Both columns are the same gate; the difference is the target qubit. With target 0 the inner
loop runs a single iteration per pair and the cost is loop overhead, which is the first thing
phase 4 goes after.

Shor with the counting register widened, every controlled `U^(2^j)` written out literally:
18 qubits and 114,822 instructions take 47 ms to parse and 17 s to run, and the measured
phases are still exactly on the multiples of `2^n/4` that a period of 4 demands. Whole
8-qubit circuits run at about 52,000 per second.

These are host numbers on hardware that is not the point of the project; the ESP32-P4 figures
arrive with phase 3.

## Quick start

Needs CMake >= 3.20 and a C11 compiler. Nothing else.

```sh
cmake -S host -B build -G Ninja
cmake --build build
ctest --test-dir build --output-on-failure
```

The core is plain portable C11, so this works on Linux and macOS, x86-64 and arm64, with no
ESP-IDF installed. That is a design constraint rather than a convenience: every part of the
simulator except memory placement, threading and timing is verified on a host before it
reaches the target.

## Layout

```
components/qsim_core/      portable C11: state vector, gate kernels, measurement, RNG
components/qasm_parser/    OpenQASM 2.0 subset parser and interpreter
components/qsim_platform/  memory placement, timing, core count - the only porting seam
main/                      ESP-IDF console application (phase 3)
host/                      native CMake build, tests and benchmarks
circuits/                  example .qasm circuits
tools/                     reference generation, verification, lint
```

## Design notes

- **Single precision throughout.** The P4 FPU has no double, so one `double` in a hot loop
  invokes soft-float emulation. Three independent layers keep it out; see CLAUDE.md.
- **Structure of arrays.** Real and imaginary amplitude halves live in separate contiguous
  arrays so the vectorised kernel needs no shuffles.
- **Gates are FFT butterflies.** A single-qubit gate is a radix-2 butterfly with stride
  `2^k` - the same access pattern as a decimation-in-time FFT, with constant coefficients
  instead of twiddle factors. Blocks are independent, which is what makes the two-core split
  in phase 4 straightforward.
- **Every gate is a full sweep of the state vector**, so once the vector lives in PSRAM the
  cost is memory bandwidth, not arithmetic.

## Licence

Not yet chosen.
