# qsim-p4

Dense state-vector quantum circuit simulator for the **ESP32-P4**, fed with OpenQASM 2.0
circuits generated on a host by Qiskit or ScaffCC.

The point is not absolute speed. It is a simulator that is correct, measurable and structured
so its gate kernel can be vectorised with the P4's 128-bit SIMD unit and split across both
RISC-V HP cores, plus an honest account of where single precision stops being good enough.

## Status

**Phase 2 complete, phase 4 under way**: the state-vector core, the OpenQASM 2.0 parser and
the specialised gate kernels all work and are verified on the host.

- **Core.** Dense registers, the full gate set (H, X, Y, Z, S, S-dagger, T, T-dagger, Rx, Ry,
  Rz, P, U, CX, CZ, CRz, CP, SWAP, CCX, multi-controlled X), projective measurement with
  collapse, and sampling that needs no memory beyond the shot array.
- **Parser.** The qelib1 gate set, parameter expressions, whole-register broadcast,
  user-defined `gate` declarations, mid-circuit measurement, `reset`, and gates conditioned on
  a classical register. A circuit is parsed once into a flat instruction list and can then be
  run any number of times.

46 test executables pass in both the single- and double-precision configurations, clean under
AddressSanitizer, UndefinedBehaviorSanitizer and ThreadSanitizer. `tools/mutation_test.sh`
kills 38 of 41 injected defects; the three survivors are documented in
[CLAUDE.md](CLAUDE.md).

The largest thing it runs so far is Shor's algorithm factoring 15
([circuits/shor15.qasm](circuits/shor15.qasm), 8 qubits): phase estimation over
`|y> -> |7y mod 15>`, then continued fractions and gcd on the host. Every shot measures one
of the four exact phases, and half of them yield 15 = 3 x 5 - the other half are the
algorithm's own failure modes.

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
small or too large - the kernel is bound by memory bandwidth, not arithmetic, which is a
result worth having before the port rather than after it.

Next: the ESP-IDF port. The only thing left before it is SIMD, which needs the target's
instruction set in front of it to be worth writing. Nothing has been built for or run on
hardware yet.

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

These are host numbers on hardware that is not the point of the project; the ESP32-P4 figures
come with the port.

## Licence

Not yet chosen.
