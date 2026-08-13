# qsim-p4

Dense state-vector quantum circuit simulator for the **ESP32-P4**, fed with OpenQASM 2.0
circuits generated on a host by Qiskit or ScaffCC.

The point is not absolute speed. It is a simulator that is correct, measurable and structured
so its gate kernel can be vectorised with the P4's 128-bit SIMD unit and split across both
RISC-V HP cores, plus an honest account of where single precision stops being good enough.

## Status

**Phase 0 complete**: host build, test harness and the single-precision guard rails. The gate
kernel itself is declared but not implemented; see the phase table in [CLAUDE.md](CLAUDE.md).

Nothing has been built for or run on hardware yet.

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
components/qasm_parser/    OpenQASM 2.0 subset parser (phase 2)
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
