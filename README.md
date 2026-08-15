# qsim-p4

A dense state-vector quantum circuit simulator written in C11, driven by OpenQASM 2.0 and by
a QCL-style interpreter, with an error study that says what single precision costs and a
comparison against Qiskit that says whether any of it is right.

The point is not absolute speed. It is a simulator that is correct, measurable, and honest
about its own limits - including the ones that turned out to be fatal to its original purpose.

## What it does

- **The kernel.** Dense registers, the full gate set (H, X, Y, Z, S, S-dagger, T, T-dagger,
  Rx, Ry, Rz, P, U, CX, CZ, CRz, CP, SWAP, CCX, multi-controlled X), any 2x2 matrix under an
  arbitrary control mask, projective measurement with collapse, and sampling that needs no
  memory beyond the shot array. Gates split across cores with bit-identical results.
- **OpenQASM 2.0**, the qelib1 gate set, parameter expressions, whole-register broadcast,
  user-defined `gate` declarations, mid-circuit measurement, `reset`, and gates conditioned on
  a classical register. Parsed once into a flat instruction list, then run any number of times.
- **A QCL interpreter.** Bernhard Ömer's language: classical types and control flow beside
  quantum registers, four kinds of routine, `!` for applying an inverse, invocation under a
  quantum condition, and `quscratch` with automatic uncomputation. Pointed at his own library
  it runs 9 of 10 files, and **his `shor.qcl` factors 15 and his `grover.qcl` finds the number
  it was asked for**, both unmodified.
- **Three demonstrations** of Shor breaking a key, written to be run in front of an audience -
  see below.

52 test executables pass in both the single- and double-precision configurations, clean under
AddressSanitizer, UndefinedBehaviorSanitizer and ThreadSanitizer. `tools/mutation_test.sh`
kills 38 of 41 injected defects; the three survivors are documented in
[CLAUDE.md](CLAUDE.md), which is the design record for the whole project.

## Building

Requires only CMake >= 3.20 and a C11 compiler. No ESP-IDF, no network, no external
dependencies - the test harness is in-tree for that reason.

```sh
cmake -S host -B build -G Ninja
cmake --build build
ctest --test-dir build --output-on-failure
```

`-DQSIM_SANITIZE=ON` adds AddressSanitizer and UndefinedBehaviorSanitizer;
`-DQSIM_SANITIZE_THREAD=ON` adds ThreadSanitizer, which is what checks the parallel kernel.
Verified on macOS/arm64 with Apple clang; Linux/x86-64 is a supported target of the same build
but has not been exercised.

## The ESP32-P4 port, and why there isn't one

The name is the original target: a simulator small enough for a microcontroller, with the
kernel vectorised for the P4's 128-bit SIMD unit and split across its two RISC-V cores. The
kernel is still written for that - single precision throughout, no allocation in the gate
loop, three-function platform layer, no ESP-IDF dependency anywhere in `components/`.

The port was abandoned anyway, and the measurement that killed it is worth more than the port
would have been. Ömer's original `qcl` factors 15 about 65x faster than this does, and
factoring **1023** it wins outright: 44 minutes and 1.2 MB against a dense state vector that
would need 36 petabytes. His simulator is sparse. On the state his Shor actually builds, 256
of 4,194,304 amplitudes are non-zero - a density of 0.006% - and a dense simulator spends 2^n
on every gate whatever the state contains. The crossover is about one non-zero amplitude in
250, and the famous algorithms all sit far below it.

That does not make dense the wrong choice - it is the right one for a fixed allocation with a
predictable sweep, which is exactly what a microcontroller wants. It makes the *target* the
wrong one: 21 qubits in 32 MB of PSRAM is not enough to be interesting, and the second core
buys less than it looks like it should. The details, with numbers, are in
[CLAUDE.md](CLAUDE.md).

## Breaking a key, live

Three programs under [`host/demo/`](host/demo), written for a stage rather than a test suite.
They exist because "quantum computers will kill blockchain" is said often enough to deserve an
answer with numbers in it, and the answer lands better when the toy version really does fall
over in front of people.

| program | what it breaks | qubits | state |
|---|---|---|---|
| `break_rsa` | N = 15, via [`circuits/shor15.qasm`](circuits/shor15.qasm) | 8 | 2 KB |
| `break_key` | a real 8-bit RSA key in PKCS#1 PEM, message typed in | 12 | 32 KB |
| `break_ecc` | a 6-bit key on an Edwards curve, then forges a signature | 18 | 2 MB |

`break_ecc` is the one for a blockchain audience, because a chain does not rest on encryption -
it rests on signatures. It builds a key pair on `-x² + y² = 1 + 8x²y² mod 61`, which is the
Ed25519 equation over a 6-bit prime, signs a transaction, destroys the private key, recovers it
from the public one, and then signs a *different* transaction that the original public key
accepts.

```sh
./build/break_ecc --explain --dir /tmp/demo
```

`--explain` turns it into something a non-specialist can follow - no mathematics, and the
common wrong explanation ("a quantum computer tries every key at once") corrected explicitly.
A full run is checked in, in English and Spanish:
[docs/forging-a-signature.en.md](docs/forging-a-signature.en.md).

Every demonstration says out loud where it cheats. The oracle is a lookup table, which no real
machine has, and which is why 18 qubits suffice here where a circuit oracle would need 70 at
the same key size and ~2303 at Ed25519's. That gap is the point of the closing section.

## Accuracy

`tools/error_study.sh` runs the same kernel compiled as float and as double - same code, same
gate order, same random decisions - and reports the difference. At 16 qubits after 1000 random
gates:

| | |
|---|---|
| infidelity against the double state | 6.6e-06 |
| **infidelity after normalising both** | **2.0e-12** |
| norm defect | 3.3e-06 |
| worst probability error | 1.2e-09 |

The float state has shrunk rather than turned: almost the entire error is a coherent loss of
norm, which a single renormalisation would recover, and the direction of the state - which is
all the physics - survives to twelve decimal places. The error grows linearly with depth past
a thousand gates and not at all with register width. At 100,000 gates the norm is off by 4e-04
and no probability by more than 1e-07.

So single precision is not what limits this simulator; time is. That is worth knowing before
committing to a chip whose FPU has no alternative.

The results are also checked against Qiskit, with both simulators reading the same OpenQASM
file rather than two transcriptions of one circuit. `circuits/gate_zoo.qasm` - every supported
gate, in both operand orders - agrees to 2.3e-07 once the unobservable global phase is divided
out, and the phase itself comes out at exactly the value predicted by the one documented
disagreement: qelib1 defines `rz(phi)` as `u1(phi)` and Qiskit's loader does not, so they
differ by `exp(-i*phi/2)`.

The exception is sampling. Individual outcomes are not reproducible between the two builds -
86% of draws differ at 20 qubits - because a drift of 4e-06 in a cumulative sum over a million
probabilities moves the boundary between adjacent basis states by about four of them. The
draws land in neighbouring bins; the distribution is unchanged. Compare distributions across
precisions, never shot sequences.

Gates also split across cores, with bit-identical results however many workers they are
divided between. On this host that is worth 2.4x at best and nothing at all on registers too
small or too large - the kernel is bound by memory bandwidth, not arithmetic. That is a
result worth having before committing to a two-core chip, rather than after.

Nothing has been built for or run on hardware.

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

## Running Shor

Three ways, in order of how much of somebody else's work they use.

**Bernhard Oemer's QCL implementation, unmodified.** Needs his distribution unpacked; the
include takes an absolute path so the program can live anywhere:

```sh
cmake -S host -B build -G Ninja && cmake --build build

printf 'include "/path/to/qcl-0.6.7/lib/shor";\nshor(15);\n' > /tmp/shor.qcl
./build/qcl_check --show --qubits 22 /tmp/shor.qcl
```

```
chosen random x = 7
measured 132 , approximation for 0.515625 is 1 / 2
possible period is 2
7 ^ 1 + 1 mod 15 = 8 , 7 ^ 1 - 1 mod 15 = 6
15 = 3 * 5
```

`shor(21)` and `shor(33)` work too, at `--qubits 24` and up; his own `test.qcl` asks for
`shor(255)`, which needs about thirty qubits and eight gigabytes. Every part of that run is
his code except the simulator underneath it.

**The OpenQASM circuit in this repository**, which is the quantum half only - phase estimation
over `|y> -> |7y mod 15>` - with the continued fractions and gcd in C:

```sh
./build/test_shor          # 400 shots, the outcome histogram and the factors
```

**The benchmark**, which sweeps the counting register to see what it costs:

```sh
./build/qsim_bench --shor-max 14    # up to 18 qubits and 115k instructions
```

## Speed

`./build/qsim_bench` sweeps the kernel by register size, sweeps Shor by counting-register
width, and times whole circuits. On one core of an Apple M-series host, in single precision,
at 22 qubits (4.2M amplitudes), in nanoseconds per amplitude:

| gate | on qubits 0-1 | on the top qubits |
|---|---|---|
| h | 0.205 | 0.191 |
| z, t | 0.338 | 0.081 |
| x, y | 0.247 | 0.186 |
| cx | 0.225 | 0.074 |
| cz, cp | 0.298 | 0.039 |

Every gate is a full sweep of the state vector, so the useful unit is per amplitude rather
than per gate. The two columns are the same gate acting on different qubits: the target
decides the stride, and the stride decides how the loop behaves.

The kernel picks a different loop depending on what the matrix actually does - a diagonal
leaves the two halves independent, an antidiagonal exchanges them, and a matrix with a 1 in
the corner leaves half the vector untouched. Against the phase 1 kernel, which ran everything
through one general butterfly, that is 1.2x to 8x per gate and **2.0x to 2.7x on whole
workloads**: Shor at 16 qubits with 28,774 instructions went from 1074 ms to 400 ms, and
8-qubit circuits from 51,800 to 103,900 per second, with bit-identical results.

The phase 1 kernel is still in the binary, frozen, as `qsim_apply_1q_ref`. Every
specialisation is checked against it amplitude by amplitude, demanding identical
floating-point results rather than agreement to a tolerance.

Shor with the counting register widened, every controlled `U^(2^j)` written out literally:
18 qubits and 114,822 instructions take 47 ms to parse and 6.4 s to run, and the measured
phases are still exactly on the multiples of `2^n/4` that a period of 4 demands.

These are host numbers, on an Apple M2.

## Licence

Not yet chosen, which by default means all rights reserved. Ask before reusing any of it.

## Credits

The QCL language is Bernhard Ömer's, and `tools/qcl_coverage.sh` is pointed at his own
distribution rather than at tests written here - which is how most of what the interpreter got
wrong was found. Qiskit is used as the reference state vector in `tools/qiskit_compare.sh`.
Neither is vendored; both are referenced by path.
