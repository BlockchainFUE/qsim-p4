# qsim-p4 - working conventions

Dense state-vector quantum circuit simulator for the ESP32-P4, driven by OpenQASM 2.0
circuits generated on a host. The goal is a simulator that is correct, measurable and
structured so the gate kernel can be vectorised and split across both HP cores. Absolute
performance is not the goal; honest numbers are.

## Language

Everything written to the repository is in **English**: identifiers, comments, doc comments,
README, this file, commit messages, log strings. Conversation with the author is in Spanish.

One deliberate exception, and it is confined to `docs/`:
`docs/forging-a-signature.es.md` is a Spanish translation of the English document beside it,
because that pair exists to be handed to an audience rather than to be maintained as source.
The English one is the transcript and the Spanish one says so in its first line. Nothing in
`components/`, `host/` or `tools/` is exempt.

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
| `-DQSIM_SANITIZE_THREAD=ON` | ThreadSanitizer, for the parallel gate kernel. ASan does not detect races, and the two cannot be combined |
| `-DCMAKE_BUILD_TYPE=Debug` | no optimisation, full assertions (default is `RelWithDebInfo`) |

Run one suite: `ctest --test-dir build -R test_rng --output-on-failure`.

Verified on macOS/arm64 (Apple clang 21). Linux/x86-64 is a supported target of the same
build but has not been exercised yet.

### Benchmarks

```sh
./build/qsim_bench                  # kernel sweep, Shor sweep, whole-circuit rate
./build/qsim_bench --shor-max 14    # 18 qubits, 115k gates, about 20 s
./build/qsim_bench_f64              # the same in double, for the phase 5 comparison
```

Phase 5 owns benchmarking; the harness is in `host/bench/` from phase 2 so that phase 3 can
point it at the target rather than invent it under time pressure. It is built by default and
only its `--quick` mode runs under ctest, because the full sweep allocates 32 MB and takes
tens of seconds.

It checks as well as measures: every Shor outcome must be a multiple of `2^n/4`, so a size
that had lost the phase would report a wrong answer rather than a fast one. The two `h`
columns are the same gate on a low and a high target qubit; that ratio was 3.5x before the
phase 4 specialisations and is about 1.1x now. The `_ref` rows run the frozen phase 1 kernel
from the same binary, which is the only fair way to state what the specialisations bought.

### The error study

```sh
tools/error_study.sh              # the sweep, about a minute
tools/error_study.sh --check      # the fast subset, run as a ctest test
```

Drives `error_study` and `error_study_f64` in pairs: the double build writes a reference state
and the float build reports what it cost to be float. They cannot be one program, because both
cores export the same symbols. The dump is always written as doubles, so the format can also
hold a reference produced by something else - which is what the Qiskit comparison will need.

### Mutation testing

```sh
tools/mutation_test.sh          # about 20 s, works on a copy under $TMPDIR
```

Injects one deliberate defect at a time - into the gate kernel, the measurement code, the
parser or the interpreter - and reports which suites notice. A green suite is not evidence on
its own; this is. Run it after any change to the shape of the kernel, and in particular after
every phase 4 optimisation, where the risk is a fast path that is wrong in a way the
reference kernel is not. Three survivors are expected and documented below; more than three
means the test suite regressed.

### Target

Not implemented, and deliberately later than phase 4 and phase 5 - see the phase status table.
Will be `idf.py -B build-p4 set-target esp32p4 build flash monitor` against ESP-IDF 5.x.
Nothing in `components/qsim_core` may acquire an ESP-IDF dependency in the meantime; that
constraint is what keeps the port a port rather than a rewrite.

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

## OpenQASM subset

The supported grammar and the fixed limits are documented in
`components/qasm_parser/include/qasm.h`. The decisions worth keeping in front of you:

- **Text in, flat instruction list out.** `qasm_parse` resolves everything - register names
  become absolute qubit indices, parameter expressions become `qs_real`, whole-register
  broadcasts become one instruction per qubit, user-defined gates are expanded at each call
  site - so `qasm_run` is a switch over opcodes with no lookups and no allocation.
- **Parsed twice, allocated once.** Pass 1 counts the instructions, pass 2 fills an array
  sized exactly to that count. The alternative, a doubling buffer, repeatedly reallocates and
  copies the largest object the parser owns, on a target whose scarce resource is a
  contiguous block.
- **Built-ins map to kernel entry points, not to a lowering through U and CX.** The spec
  defines `x` as `u3(pi,0,pi)`; taking that literally makes X compute `cos(pi/2) = -4.4e-08`
  and loses the exactness of the permutation gates, which phase 1 verifies and phase 4
  depends on.
- **`rz` maps to the phase gate**, because qelib1 defines `rz(phi)` as `u1(phi)`. That
  differs from the symmetric Rz by a global phase, and Qiskit's own loader maps `rz` to its
  RZGate instead, so a phase 5 amplitude comparison against Qiskit has to account for it or
  flip that one row of the built-in table in `qasm_parser.c`.
- **`ch` is exactly controlled-H.** qelib1's own eleven-gate body for it is `exp(i*pi/4)`
  times controlled-H; Qiskit's CHGate is the exact one, and that is the semantics implemented
  here. `test_qasm_qelib1.c` says so at the line.
- **`barrier` is parsed, its operands validated, and then discarded.** It constrains a
  compiler, and there is nothing here for it to constrain.
- **A user `gate` declaration shadows a built-in of the same name.** The file spelled out
  what it means. Bodies are parsed once at their declaration with dummy arguments, so a gate
  that is declared and never called is still checked.
- **Errors never abort.** Unlike the kernel, this is a public-facing surface; `assert()` is
  reserved for calling the API wrongly, and every malformed program returns NULL with a line,
  a column and a message.

## Kernel specialisation

Phase 1 sent every gate through one general butterfly, and the benchmark showed exactly what
that cost: h, z, x and y all took 0.70 ns per amplitude, to the third digit, because a sign
flip and a full U ran the same sixteen multiplications. Three things are exploited now.

**The shape of the matrix.** `qsim_classify_1q` sorts a 2x2 into identity, diagonal,
antidiagonal or general by exact comparison against 0 and 1 - the question is whether the
arithmetic being skipped is exactly the identity, not whether the matrix is nearly something.
A diagonal leaves the two halves independent, so each is a contiguous run scaled by a
constant; an antidiagonal exchanges them; X exchanges them with no arithmetic at all.

**A unit entry.** When m00 is exactly 1 the lower half is not read and not written. Z, S, T
and P get half the vector for free; CZ and CP, which already only touch the control-is-one
half, end up touching a quarter. The arithmetic saving is unconditional, the bandwidth saving
only materialises once a run is at least a cache line long.

**The stride.** With both operands among the low qubits the innermost run is one element, and
a loop around one element costs more than the element. Those cases get the body written out.
This was worth 2.4x on swap and 1.9x on cz, and finding it took the benchmark: the first
attempt put the escape inside the shared run helper, which did nothing, because the cost was
the loop and not the call.

Two rules follow from measurement rather than taste, and both are load-bearing:

- **A gate with a constant matrix calls its specialised kernel directly**; only
  `qsim_apply_1q` classifies at run time. Routing `qsim_h` through the classifier costs about
  1.4x, because what makes H fast is the compiler folding its exact zeros into the loop, and
  a dispatch layer hides them.
- **The general path asks whether the matrix is real** rather than hoping the compiler
  notices. H and Ry then take eight multiplications instead of sixteen. Phase 1 got that
  saving by accident through constant folding; asking directly is worth 1.4x and does not
  depend on the inliner's mood.

`-ffp-contract=off` is set for the core and the parser. It stops the compiler fusing a
multiply and an add wherever it likes, which the specialisations cannot tolerate: the same
product rounded once in one path and twice in the other breaks the bit-for-bit agreement with
the reference kernel, and the phase 5 error study would be measuring the compiler as much as
single precision. Measured cost on this host: none - the same table to within run-to-run
noise, with and without.

### Splitting a gate across cores

Blocks of the butterfly are independent, so a gate divides with one barrier and no
coordination: workers write disjoint runs and never accumulate into anything shared. A gate
therefore produces **bit-identical results however many workers it was divided between**,
which `host/tests/test_parallel.c` asserts with `==` rather than a tolerance, and which
ThreadSanitizer (`-DQSIM_SANITIZE_THREAD=ON`) confirms has no races.

What divides is either the runs or the inside of a run, whichever is large enough: a gate on
qubit 0 has dim/2 runs of one element, a gate on the top qubit has one run of dim/2, and
slicing the wrong one of those would give a worker nothing to do or make two of them share a
cache line on every store.

`qsim_platform.h` gained one function for this, `qsim_plat_parallel`, and deliberately no
policy: how many workers a gate deserves and the size below which threading costs more than
it saves are kernel decisions, since they depend on the shape of the work.

**The measured result is that this matters much less than it looks like it should**, and the
number that matters for the P4 is the one at the bottom:

| register | state | best speedup, 8 cores |
|---|---|---|
| 2^16 | 0.5 MB | **0.5x** - splitting *doubles* the cost |
| 2^18 | 2 MB | 1.4x |
| 2^20 | 8 MB | 2.4x |
| 2^22 | 32 MB | 1.3x |
| 2^24 | 128 MB | 1.1x |

The curve has a peak because two different things bound it. Below 2^19 the gate is over before
a worker can be woken, which is why `QSIM_PARALLEL_MIN_DIM` is 2^19 and why asking for
workers on a small register is ignored. Above it, the state stops fitting in cache and every
worker queues for the same memory, so a second core buys bandwidth that a single core had
already nearly saturated.

That is worth stating plainly for phase 3: **the P4's two-core split is unlikely to be worth
anything like 2x**, because PSRAM is far slower relative to its cores than this host's memory
is to its own, and the register sizes that fit on the target are exactly the ones where the
split pays least. The measurement to make there is the same one as here, and the answer may
well be that the second core is better spent on something other than halving a gate.

### Measured, at 22 qubits, in nanoseconds per amplitude

Low means the gate acts on qubits 0 and 1, high means it acts on the top ones. Both columns
are the same gate over the same 4.2M amplitudes.

| gate | phase 1 low | now | phase 1 high | now |
|---|---|---|---|---|
| h | 0.706 | **0.205** | 0.201 | 0.191 |
| u | 0.743 | **0.349** | 0.209 | *0.278* |
| z, t | 0.702 | **0.338** | 0.194 | **0.081** |
| rz | 0.746 | **0.524** | 0.208 | 0.186 |
| x, y | 0.715 | **0.247** | 0.195 | 0.186 |
| cx | 0.435 | **0.225** | 0.324 | **0.074** |
| cz, cp | 0.434 | **0.298** | 0.325 | **0.039** |
| swap | 0.303 | **0.244** | 0.201 | **0.075** |

End to end: Shor at 16 qubits with 28,774 instructions drops from 1074 ms to 400 ms, and
whole 8-qubit circuits go from 51,800 to 103,900 per second - with bit-identical measurement
outcomes over 20,000 shots, which is its own cross-check.

One cell is a regression and stays documented rather than hidden: **u on a high qubit, 0.209
to 0.278**. Phase 1 was faster there by accident. `mat_u` writes an exact zero into m00's
imaginary part, and with the whole chain inlined into `qsim_u` the compiler folded it; behind
the classifier it cannot. The same gate is 2.1x faster on low qubits, which is the trade.

## What single precision costs

The kernel is written once and compiled twice, so the double build is not a model of the float
one: same code, same gate order, same random decisions - the generator yields 24 mantissa bits
in both configurations precisely so that both builds take the same turns - with one thing
changed. Whatever the two disagree about is what single precision costs, and nothing else.
The float build is also handed the nearest float to each angle, so the cost of *specifying*
the circuit is included rather than assumed away.

### It is almost all norm, and hardly any physics

The headline number, at 16 qubits after 1000 random gates:

| | |
|---|---|
| L2 distance from the double state | 3.6e-06 |
| infidelity | 6.6e-06 |
| **infidelity after normalising both states** | **2.0e-12** |
| norm defect | 3.3e-06 |
| worst probability error over all basis states | 1.2e-09 |

Those numbers say one thing: the float state has *shrunk*, not turned. L2, infidelity and norm
defect are the same quantity three times over (infidelity is twice the norm defect while both
are small), and once the length is divided out the two states agree to six more decimal places
than the raw figures suggest. A single renormalisation recovers essentially all of it.

That distinction is worth keeping in front of you, because the obvious metric is the
misleading one: quoting an infidelity of 7e-06 for a 1000-gate circuit would understate this
kernel by six orders of magnitude.

### How it grows

| depth, 16 qubits | norm defect | direction error | worst probability |
|---|---|---|---|
| 10 | 2.1e-07 | - | 9.2e-11 |
| 100 | 4.3e-07 | - | 1.2e-09 |
| 1,000 | 3.3e-06 | 2.0e-12 | 1.2e-09 |
| 10,000 | 3.7e-05 | - | 1.3e-08 |
| 100,000 | 3.6e-04 | - | 1.1e-07 |

Linear in depth past a thousand gates, which is a coherent drift rather than a random walk -
each gate's rounding pulls the same way. And **flat in register width**: at a fixed 1000 gates
the L2 distance is 3.6e-06 whether the register is 8 qubits or 20, because the error per
amplitude falls exactly as fast as the number of amplitudes rises. The worst *probability*
error therefore improves with width, from 1.9e-07 at 8 qubits to 8.5e-11 at 20.

Structured circuits sit below the random ones. GHZ, which is nothing but H and CX, bottoms out
at 1.7e-08 with a direction error of 2.2e-16 - that is the floor, one ulp of the float
1/sqrt(2), and it is where the arithmetic itself stops mattering. Shor factoring 15 lands at
1.5e-08 in probability regardless of how many counting qubits are added.

**The conclusion for this project is that single precision is not the limiting factor.** At
100,000 gates the norm is off by 4e-04 and no probability by more than 1e-07, and the P4 will
run out of time long before it runs out of precision - a 100,000-gate circuit at 20 qubits is
minutes of work on the host and considerably more on the target.

### Sampling is the exception

Individual sampled outcomes are *not* reproducible between the two builds, and dramatically so:

| circuit | qubits | draws that differ | mean displacement | worst |
|---|---|---|---|---|
| random, 1000 gates | 16 | 19% | 1.2 basis states | 5 |
| random, 1000 gates | 20 | 86% | 4.0 | 19 |
| qft | 16 | 0.6% | 5.8 | 129 |
| shor | 16 | 0% | - | - |

That looks alarming next to a probability error of 1e-09 until the mechanism is clear.
Sampling walks a cumulative sum over 2^n probabilities, so an error of e in that sum moves the
boundary between adjacent basis states by about e * 2^n places. At 20 qubits, a drift of 4e-06
is four states wide - so most draws land in a neighbouring bin, and the *distribution* they
come from is unchanged. The displacements above are all tiny fractions of the 2^n outcomes
available, which is what says this is a boundary effect and not a different distribution.

The practical rule: compare distributions across precisions, never shot sequences. Shor shows
the benign case - its four outcomes are far from any boundary, so nothing moves at all.

This is also, finally, the experiment phase 1 wrote down and could not run. The Kahan
compensation in the sampling sweep was recorded as untestable; it is now defended by
`tools/error_study.sh --check`, which measures the mean displacement at 19 qubits, where
removing the compensation moves it from 1.8 basis states to 10.1.

### Against Qiskit

```sh
python3 -m venv .venv && .venv/bin/pip install qiskit   # once
tools/qiskit_compare.sh
```

Both simulators are handed **the same OpenQASM file**, which is the point: a comparison
written by transcribing one circuit into two languages mostly tests the transcription, and
passes for the wrong reasons. `tools/qiskit_reference.py` writes Qiskit's state vector in the
same dump format the double build writes, and `error_study --qasm ... --compare` reports the
difference. It runs under ctest and reports 77 - a skip - where Qiskit is not installed.

| circuit | qubits | gates | L2 | after aligning the phase | direction |
|---|---|---|---|---|---|
| ghz3.qasm | 3 | 3 | 1.7e-08 | 1.7e-08 | 0 |
| qft3.qasm | 3 | 9 | 1.2e-07 | 1.1e-07 | 5.6e-16 |
| gate_zoo.qasm | 4 | 37 | **2.0e-01** | **2.3e-07** | 1.9e-14 |
| generated, 400 gates | 6 | 406 | 1.4e-06 | 1.3e-06 | 4.9e-13 |

`circuits/gate_zoo.qasm` uses every gate the parser supports, in both operand orders, and it
is the row that matters twice over. It agrees to single-precision rounding - so each qelib1
name is mapped onto the kernel Qiskit maps it onto - **and it confirms the one disagreement
this file predicted before Qiskit was ever installed**: a raw distance of 0.2 and a global
phase of exactly -0.205000. The circuit contains one `rz(-0.41)`, qelib1 defines `rz(phi)` as
`u1(phi)`, Qiskit's loader maps it to RZGate, and the two differ by `exp(-i*phi/2)`, which is
0.205 radians. Predicted, then measured to six decimals.

That is why the comparison reports the distance both raw and phase-aligned: a global phase is
unobservable, two simulators may legitimately disagree about it, and a check that could not
tell the two apart would either fail for no reason or hide a real mapping mistake behind a
tolerance wide enough to swallow it.

## How the kernel is verified

Four layers, deliberately different in kind, because they fail differently:

1. **An independent dense reference** (`test_gates_vs_dense.c`). For n <= 4 the full
   2^n x 2^n unitary is built from its element-by-element definition and applied with a naive
   matvec. It shares no index arithmetic with the kernel and restates the 2x2 matrices from
   the gate definitions, so a mirrored bit order or a wrong constant cannot cancel out.
   Measured agreement: **1.19e-07** worst case in single precision, 5.27e-16 in double.
2. **Exact permutation truth tables** (`test_gates_ctrl.c`). CX, CZ, SWAP, CCX and MCX are
   permutations and sign flips, and stay exact through the generic kernel because every
   product is by 0, 1 or -1. So they are asserted bit-for-bit, tolerance zero, over every
   basis state and every ordered qubit pair - including control > target, which takes the
   other branch of the two-qubit nest.
3. **Closed-form values** (`test_gates_basic.c`, `test_rotations.c`). Bell and GHZ states,
   analytic rotation phases, and the composition identities T^2 = S, S^2 = Z, T^4 = Z. These
   check the physics rather than self-consistency, including global phases that
   probabilities cannot see.
4. **The specialisations against the frozen kernel** (`test_fastpath.c`). Phase 4 gave
   `qsim_apply_1q` four kernels to choose between, and the failure mode of that is a fast
   path wrong in a way the general one is not - which hides from every test built on Bell
   states and rotation identities, because those exercise the very path that is broken. So
   `qsim_gates_ref.c` holds the phase 1 kernel verbatim and must never be optimised, and this
   suite compares every specialisation against it over every matrix class, every target and
   every operand order, demanding *identical floating-point results* rather than agreement to
   a tolerance. The classification is pinned too: without that, a bug that called everything
   general would leave the fast paths dead and every other assertion would still pass.
5. **Long random circuits** (`test_random.c`). Norm after 1000 random gates and
   reversibility of a random circuit against its own inverse. Measured drift:
   **1.97e-06** norm, **5.01e-06** return-to-zero, against a 1e-4 tolerance; 7.8e-15 and
   1.6e-14 in double. That norm figure is the first datum of the phase 5 error study.

Tolerances are stated with a reason and the observed value is printed by the suite, so the
real margin stays on the record instead of being re-guessed whenever a test is touched.

## How the parser is verified

The parser is the only component that consumes something a person wrote, so its contract is
different from the kernel's: no input may abort it, and every rejection must carry a line, a
column and a message that names the actual mistake. Four suites, again different in kind:

1. **The instruction list read as data** (`test_qasm_parse.c`). Register offsets, broadcast
   expansion, folded parameter expressions, gate expansion, conditions. No circuit is run:
   a state-vector check would pass just as happily with two operands transposed in a
   symmetric circuit.
2. **Every built-in against its qelib1.inc definition** (`test_qasm_qelib1.c`). Each gate is
   applied twice to a scrambled state, once through the kernel entry point the parser maps it
   to and once through a `gate ref ... { }` whose body is the qelib1 text, which expands into
   U and CX. The two paths share nothing. Measured agreement: **8.94e-08** worst case in
   single precision, 3.33e-16 in double, against a 1e-6 tolerance.
3. **Rejection cases** (`test_qasm_errors.c`). Around sixty malformed programs, each pinned
   to a message fragment and a line number. Under `-DQSIM_SANITIZE=ON` this is also the leak
   test for the error paths, which allocate before failing.
4. **End to end** (`test_qasm_run.c`, `test_qasm_circuits.c`). Bell and GHZ, a circuit using
   every opcode compared against the same gates called directly, an exact permutation truth
   table for cswap, and the example circuits in `circuits/` parsed and run from disk so a
   broken example fails a suite instead of rotting.
5. **A whole algorithm** (`test_shor.c`, `circuits/shor15.qasm`). Shor factoring 15 with
   base 7: a user-defined gate expanded fifteen times, Fredkin and CNOT permutations, an
   inverse QFT of controlled phases, 400 shots with the register reset between them, then
   continued fractions and gcd. Because 4 divides 16 the phase estimation is exact, so the
   assertion is that *every* shot measures 0, 4, 8 or 12 - not that most of them do - and
   that half of them recover 15 = 3 x 5 while the other half are the algorithm's own
   failure modes and get discarded rather than repaired.

### Known uncovered paths

`tools/mutation_test.sh` kills 38 of 41 mutants. The three survivors are known, and each is a
deliberate decision rather than an oversight:

| Survivor | Why it survives | Plan |
|---|---|---|
| `<` becomes `<=` in the sampling sweep | only differs when a draw lands exactly on a cumulative boundary, a set of measure 2^-24 | none: no test can distinguish them, and the correct convention is documented at the line |
| strays assigned to `dim-1` instead of the last supported index | the fallback after the sweep is unreachable with a normalised register | kept as defence in depth, documented as untested at the line |
| the work slicer divides runs where it should divide blocks | genuinely equivalent: both decompositions cover every amplitude exactly once, so only the speed changes. It is kept as a reminder that this suite checks results and not performance - `qsim_bench` is what guards that choice | none |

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
- **`QS_POW` and `QS_STRTOR` added to `qsim_real.h`.** The parser evaluates `^` and reads
  decimal literals, and both have to follow the active width: `strtof` in the float build,
  `strtod` in the double one. Putting them beside the other width switches keeps the rule
  "never call libm or stdlib's float functions directly" intact for the parser too.
- **`components/qasm_parser` is held to the kernel's warning set and to the no-double lint**,
  although it is not hot code. It computes in `qs_real` and is compiled twice for the same
  reason the kernel is, so the same guard rails apply; the cost is nil.
- **`qsim_rz` is the symmetric convention**, `diag(exp(-i*t/2), exp(+i*t/2))`, matching the
  textbook definition and Qiskit's `RZGate`. `qelib1.inc` instead defines `rz` as `u1`, which
  is `qsim_p` here; the two differ by a global phase. Both exist as separate functions so the
  phase 2 parser can map each qelib1 gate by its textual definition without ambiguity, and so
  the phase 5 comparison against Qiskit is exact including phase. `qsim_p` and `qsim_cp` were
  added to the API for this reason.

## Phase status

| Phase | Content | State |
|---|---|---|
| 0 | host scaffolding, build, test harness, lint | **done**, tests green on macOS/arm64 |
| 1 | state vector core, gate kernels, measurement | **done**, 25 tests green, 17/20 mutants killed |
| 2 | OpenQASM 2.0 subset parser | **done**, 51 tests green, 40/43 mutants killed |
| 3 | ESP-IDF port, L2MEM/PSRAM placement, console | **deferred**, see below |
| 4 | unrolling, dual-core split, SIMD, diagonal fast path | **fast paths and the multi-core split done**; SIMD waits for the target |
| 5 | numerical verification against Qiskit, error study, benchmarks | **done** |
| 6 | QCL-style interpreter | **in progress**: the language runs, including inverse, quantum control and uncomputation; a REPL is left |

**The work order is now 2, 4, 5, 3.** Development continues on the host and the ESP32-P4 port
comes after the kernel and the error study, not before them. The phase *numbers* are left
alone on purpose: a few dozen comments through the sources say "phase 4" or "phase 5" about
specific lines, and renumbering would turn every one of them into a small lie.

What that costs, stated up front so it is not discovered later: phase 4's dual-core split and
its 128-bit SIMD are target-shaped work, and on the host they can only be prototyped behind
`qsim_platform.h` and against a compiler that is not the target's. The parts that do carry
over unchanged are the loop restructuring, the diagonal and permutation fast paths, and the
verification harness that keeps them honest - which is most of the risk. Phase 5's error
study is entirely host work, since it is the float build compared against the double one.

Do not start a phase before the previous one in the work order has its tests passing on the
host. One git commit per closed phase. Anything that cannot be tested on the host is marked
unverified in its commit message.

## QCL

Phase 6, in increments. What runs today: the classical language in full - `int`, `real`,
`boolean`, `string`, expressions with QCL's precedence, `if`, `for`, `while`, `until`,
`procedure` and `function` with recursion and lexical scope - and quantum registers with
slicing (`q[2..5]`), concatenation (`a & b`), the standard gates, `measure`, `reset` and
`dump`. `examples/` holds programs the suite runs.

And the three features the language exists for: `!` for inverse application, invocation under
a quantum condition, and `quscratch` with automatic uncomputation. `quconst` is enforced - a
routine that writes a qubit it promised only to read is stopped - and an `operator` or
`qufunct` that measures is stopped too, since either would stop being invertible and `!` on it
would then be a lie rather than an error.

Still to come: a REPL, which the phase 3 console makes natural, and the `quvoid` promise
(that an argument arrives at |0>) being checked rather than documented.

### How a quantum condition reads

`if` on a classical value branches. `if` on a quantum register *controls*: the body runs, with
every operation in it carrying that register's qubits as extra controls. It is the same
keyword because it is the same idea one level down, and it means a routine serves as its own
controlled form without being written twice:

```qcl
operator spin(qureg r) { H(r[0]); Rz(0.7, r[0]); }

spin(t);              // unconditionally
if (c) { spin(t); }   // and controlled by c, with spin unchanged
```

There is no `else` on a quantum condition, and asking for one is an error rather than a
silently ignored branch: the body runs on the part of the state where the control is 1, and
there is nowhere to put the other half.

Divergences from Oemer's QCL, all of them deliberate:

- **No `complex` type.** The kernel has no complex arithmetic and a language type that could
  only be printed would be a decoration.
- **Single-qubit gates apply to every qubit of their argument**, and two-qubit gates broadcast
  the way the OpenQASM parser does - equal sizes pair elementwise, a single qubit repeats.
  Oemer's rules are close but not identical, and this way one broadcast rule covers the whole
  project.
- **`CNot(target, control)`** keeps QCL's argument order, which is the opposite of OpenQASM's.
  It is the sort of thing that produces a working-looking program with the operands swapped,
  so both are stated wherever either appears.
- **`until` tests after the body**, so it always runs once.
- **A routine sees its arguments and nothing else.** QCL is more permissive about globals; a
  routine whose behaviour can be read off its own text is worth more here than compatibility.

### Measured against Oemer's own library

```sh
tools/qcl_coverage.sh              # ../QCL/qcl-0.6.7/lib by default
build/qcl_check --run FILE...      # one file at a time, with the first error
build/qcl_check --show --qubits 22 FILE   # run it and print what it prints

# and to run his Shor from anywhere, since an absolute include is taken as written
printf 'include "/path/to/lib/shor";\nshor(15);\n' > /tmp/shor.qcl
build/qcl_check --show --qubits 22 /tmp/shor.qcl
```

A language implementation that has only ever seen its own tests knows nothing about the
language it claims to implement. Pointed at the reference distribution's library, this parser
went from **0 of 10 files to 9 of 10**, 7 of which also run. `linalg.qcl` is the one left, and
it needs complex vectors, matrices and rank-3 tensors - a type system, not a syntax gap.

Parsing is a weak claim, so the check goes further: **`shor.qcl` factors 15 into 3 and 5, and
`grover.qcl` finds the number it was asked for**, both unmodified, both through `include`, on
this simulator. That is Oemer's code computing Oemer's answers:

```
chosen random x = 7
measured 132 , approximation for 0.515625 is 1 / 2
possible period is 2
7 ^ 1 + 1 mod 15 = 8 , 7 ^ 1 - 1 mod 15 = 6
15 = 3 * 5
```

His own `test.qcl` asks for `shor(255)`, which needs about thirty qubits and eight gigabytes,
which is why the sizes here are 15 and 5.

Everything below was found that way, by running somebody else's code, and none of it would
have been found by writing more tests of our own:

| what the corpus said | what this parser had |
|---|---|
| `#q` is the length of a register | nothing - and it appears in the first line of code of seven files |
| a function is `int f(int n) { }` | an invented `int function f(...)`, with a keyword QCL does not have |
| `const n = #q;` has no type | a type was required |
| `q[a..b]` and `q[a:b]` give first and last; `q[a::n]` and `q[a\n]` give first and *how many* | only `..`, and no idea the other three existed |
| `if (a or b) and c {` has no delimiting parentheses | a leading `(` was eaten as one, so the condition ended in the wrong place |
| `set` is a keyword only when a space follows it | a keyword always, which rejects the library's own `qufunct set(int n, qureg q)` |
| `cond` is a *value* inside a conditional routine: the qubits it is conditioned on | a keyword with no meaning |
| `mod`, `xor`, `exit`, `break`, `int(x)`, `bit(n,i)`, `random()`, `gcd` | absent |
| do-until is `{ block } until c;`, with the block first | the condition came first, so a block followed by `until` parsed as a block and then a loop with an empty body - which spins forever, and did |
| `CNot(t, c)` controls on *every* qubit of c at once | an elementwise broadcast, which is two CNOTs where QCL means a Toffoli |
| `V(phi, q)` phases the all-ones state of q, and is the only phase gate QCL needs built in - `Phase` and `CPhase` are defined on top of it in `default.qcl`, using `cond` | a three-argument `CPhase` of this parser's own invention |
| an integer to an integer power is an integer | always a real, so `a/2^i mod 2` became real division and then a `mod` on a real |
| `log(n, b)` takes a base | one argument, the natural logarithm |
| `quconst` belongs to the *binding*: `qureg s=sel;` deliberately launders it, and the promise is checked where an argument is passed | the qubits themselves were marked, which refuses `modarith.qcl` outright |

Two of those deserve naming. `if (a or b) and c` parsed as a condition of `a or b` followed by
rubbish - a *plausible parse of a different program*, which no test written against this
parser's own idea of the grammar would ever have produced. And the `until` form meant that
Oemer's Shor retry loop parsed cleanly and then span forever; what caught it was the
interpreter's runaway-loop guard, which existed because a hundred million iterations of
anything is a bug - so a guard put in for one reason paid for itself in another.

Still unsupported, and refused by name rather than by syntax error: `complex` and the vector,
matrix and tensor shapes; `include`, which is parsed and skipped, so a file that needs another
must be given to `qcl_check` alongside it; `extern` declarations, skipped so that calling one
reports an unknown routine rather than an empty body.

### Against the original interpreter, on speed

Oemer's own `qcl` binary factors 15 in **0.06 s**; this interpreter takes **3.9 s** on the same
program. About 65x, and the reason is architectural rather than sloppy.

His simulator is sparse - it holds a map from basis state to amplitude, which is why it can
offer 64 qubits at startup. Measured on the state his Shor actually builds, after the
Hadamards and the modular exponentiation: **256 non-zero amplitudes out of 4,194,304**, or
0.006%. He touches 256 terms per gate where this kernel touches 4.2M, a factor of 16,384.

That he is only 65x faster overall says the rest: per amplitude this kernel is roughly 250x
faster than his is per term, since a term of his is a hash lookup and an allocation where one
of ours is two loads and two stores. **The crossover is about one non-zero amplitude in 250.**
Below that a sparse representation wins, and Shor sits far below it; above it - a random
circuit, anything after a Hadamard on every qubit, a Fourier transform of dense data - dense
wins by the same 250x, and its time and memory are the same on every input rather than
depending on what the circuit did.

Dense is the right choice for what this project is for, and the reason is the target rather
than the benchmark: a fixed allocation, no heap traffic in the gate loop, and a sweep that
streams from PSRAM. A sparse backend would be a different simulator, not a faster one.

Worth adding, because it puts the 65x in proportion: `circuits/shor15.qasm` factors the same
15 in **19 microseconds**, three thousand times faster than his run, because multiplication by
7 mod 15 is written as the bit rotation it is rather than assembled from a general modular
arithmetic circuit. His `modarith.qcl` needs 22 qubits for what a specialised circuit does in
8. How the circuit is written dominates how the state is stored.

### Where the sparse simulator wins outright

Factoring 15 is a 65x difference. Factoring **1023** is not a difference of degree:

| | original `qcl` | this simulator |
|---|---|---|
| result | `1023 = 33 * 31`, period 10 | refuses |
| time | **44 minutes** | - |
| memory | **1.2 MB** | 36 petabytes would be needed |

His Shor asks for `reg1[2*width]` and `reg2[width]` with width = 10, and the modular
arithmetic takes about `2*width+2` more: **around 52 qubits**. A dense state vector of 52
qubits is 4.5e15 amplitudes, which is 36 PB in single precision. `QSIM_MAX_QUBITS` caps this
simulator at 30, and 30 is already 8.6 GB.

The state it is holding is 2^20 non-zero amplitudes in a space of 2^52 - a density of 2e-10 -
and his map holds them in 1.2 MB. There is no constant factor that closes that gap, and no
amount of work on the kernel would: a dense simulator is a machine that spends 2^n on every
gate whatever the state contains, and that is the whole of the trade.

It is worth being precise about what this does and does not say. It says a sparse
representation is the right one for *structured* circuits, which is most of the famous
algorithms. It does not say it is the right one here: the P4 has 32 MB of PSRAM and no
virtual memory, and the number this project cares about is how many qubits fit in a fixed
allocation with a predictable sweep - 21, measurably, whatever the circuit does with them. A
sparse backend would be a good second simulator and a bad only one.

### The representation everything rests on

The interpreter does not apply gates. It *emits* operations, each one a 2x2 matrix, a target
qubit and a control mask - `qsim_apply_masked_1q`'s signature - and the three features that
would otherwise each need a compiler pass are transformations on the list of them:

| feature | what it is on the trace |
|---|---|
| `!op`, apply the inverse | walk it backwards, conjugate-transpose each matrix |
| invoke a routine under controls | OR the extra controls into every mask |
| `quscratch` uncomputation | keep the trace, apply its inverse when the scratch dies |

Uncomputation is the one that needed a rule rather than a transformation. Everything emitted
while a scratch register is live is logged; when it dies, the operations whose *target* was a
scratch qubit are replayed backwards and inverted, and the ones that targeted something else -
the result being copied out under the scratch's control - are left standing. That is compute,
copy, uncompute, written once in the interpreter instead of by hand in every routine that
needs a temporary.

Its caveat is the one that idiom always has, and it is why `quconst` exists: an operation is
only undone correctly if the qubits that controlled it still hold what they held. A routine
that computes into scratch from an input and then changes that input has broken its own
uncomputation, and the `quconst` check is what catches the common way of doing that by
accident.

No table of per-gate inverses, no special case per gate for controlled invocation. A gate's
inverse is arithmetic on eight numbers, and a controlled routine is a bitwise OR. SWAP is the
one gate that does not fit the shape, so in a traced context it becomes its three CNOTs, which
is exact and three sweeps rather than one.

### The one primitive it needed

Phase 6 is a QCL-style interpreter: Ömer's language, so classical types and control flow
beside quantum registers, four kinds of routine, application of an inverse with `!`, invoking
a routine under arbitrary controls, and automatic uncomputation of scratch registers.

That is a language rather than a parser, and it is the largest thing in this project. What
makes it tractable is a single representation choice, made before any of it was written:

**The interpreter emits a trace of uniform operations - a 2x2 matrix, a target qubit, and a
control mask - and the three hard features of the language are transformations on that
trace.**

| feature | what it is on the trace |
|---|---|
| `!op`, apply the inverse | walk it backwards, conjugate-transpose each matrix |
| invoke a routine under controls | OR the extra controls into every mask |
| `quscratch` uncomputation | keep the trace, apply its inverse when the scratch dies |

Uncomputation is the one that needed a rule rather than a transformation. Everything emitted
while a scratch register is live is logged; when it dies, the operations whose *target* was a
scratch qubit are replayed backwards and inverted, and the ones that targeted something else -
the result being copied out under the scratch's control - are left standing. That is compute,
copy, uncompute, written once in the interpreter instead of by hand in every routine that
needs a temporary.

Its caveat is the one that idiom always has, and it is why `quconst` exists: an operation is
only undone correctly if the qubits that controlled it still hold what they held. A routine
that computes into scratch from an input and then changes that input has broken its own
uncomputation, and the `quconst` check is what catches the common way of doing that by
accident.

No table of per-gate inverses, no special case per gate for controlled invocation, no
compiler pass. A gate's inverse is arithmetic on eight numbers, and a controlled routine is a
bitwise OR. SWAP is the one gate that does not fit the shape, so in a traced context it
becomes its three CNOTs, which is exact and three sweeps rather than one.

`qsim_apply_masked_1q` applies any 2x2 matrix to a target under any set of controls given as a
bitmask. It generalises the three application
functions phase 1 wrote - no controls, one control, multi-controlled X - and delegates the
first two to them, so the phase 4 specialisations still apply where they can and only two or
more controls reach the masked sweep.

`host/tests/test_masked.c` checks it three ways: against `qsim_apply_1q_ref` and
`qsim_apply_ctrl_1q_ref` where the mask has zero or one bit, bit for bit; against
`qsim_apply_mcx` for X under every mask, also bit for bit; and against a dense unitary built
from its element-by-element definition, for every mask and every target at up to 5 qubits,
agreeing to 4.5e-08.

## The demonstrations

Three programs under `host/demo/`, written to be run in front of an audience rather than to be
tested. They exist because "quantum computers will kill blockchain" is said often enough to
deserve an answer with numbers in it, and the answer is more convincing when the toy version
actually falls over on stage.

| program | what it breaks | qubits | state |
|---|---|---|---|
| `break_rsa` | N = 15, via `circuits/shor15.qasm` | 8 | 2 KB |
| `break_key` | a real 8-bit RSA key in PKCS#1 PEM, message typed in | 12 | 32 KB |
| `break_ecc` | a 6-bit key on an Edwards curve, then forges a signature | 18 | 2 MB |

A run of `break_ecc --explain` is checked in as `docs/forging-a-signature.en.md`, with a
Spanish translation beside it, so the text can be read and argued with without building
anything. Both say in their first lines exactly what was edited: markdown formatting, and the
removal of the `written to ...` progress lines.

### `--explain`

Both `break_key` and `break_ecc` take it, and it changes who the program is talking to. Without
it they print what happened; with it they print what it means, at the length a room that has to
decide something about it afterwards needs - a lawyer, a regulator, a board. The paragraphs
contain no mathematics at all. They also show the keys as files, since a PEM block is the thing
a non-specialist recognises, and `--dir D` writes those files to disk so that the deletion in
the middle of the demonstration is a fact about the filesystem rather than an assertion.

Three claims in that prose are load-bearing and are the reason it is worth writing carefully:

- **"A quantum computer tries every key at once" is wrong**, and both programs say so
  explicitly. Brute force is what these machines are bad at - the best quantum search halves
  the bits, which a longer key answers. What breaks is one specific piece of arithmetic that
  turned out to have a shortcut, and saying it the popular way makes the threat sound both
  larger and vaguer than it is.
- **Encryption and signatures are exposed differently.** Ciphertext copied today can be opened
  when the machine arrives, so long-lived confidential data is at risk *now*; a signature
  cannot be forged before the machine exists, so the exposure there is keys still in use when
  it does. Conflating the two produces bad decisions in both directions.
- **The forged signature is not detectably a forgery**, because it is not one - it is a
  genuine signature by the same key. Which means non-repudiation fails symmetrically: an owner
  can also disown a real signature and be right. What still carries a settled record is the
  ledger's own ordering, not the signature in it.

Text is wrapped by `say()` in `explain.c` rather than by hand, so the paragraphs live in the
source as prose that can be read and argued with instead of as a column of `printf` calls with
the line breaks baked in. A line indented by two spaces is passed through as written, which is
what the tables and the key files need.

`host/demo/pem.c` holds the DER and base64 both programs use. `break_key` writes a genuine
PKCS#1 file that openssl loads and prints; `break_ecc` writes an RFC 5915-shaped file labelled
`TOY EC PRIVATE KEY`, because openssl parses its structure but no toolkit will ever load a
curve over a 6-bit prime, and a file claiming to be a standard artifact while not being one is
the wrong kind of theatre.

### The elliptic-curve one

`break_ecc` is the one for a blockchain audience, because encryption is not what a chain rests
on. It builds a key pair on **-x^2 + y^2 = 1 + d*x^2*y^2 mod 61** with d = 8 and G = (1, 28) - the
Ed25519 equation over a 6-bit prime - signs a transaction with a Schnorr signature, destroys
the private key, recovers it from the public one, and then signs a *different* transaction
that the original public key verifies.

The discrete logarithm uses two counting registers over |a>|b>|aG + bP>. The order of G is 64,
a power of two, so the phase estimation is exact: every outcome satisfies **y = k*x mod 64**,
and the half of them whose x is invertible give k = y*x^-1 in one division. Measured, over
k = 0, 1, 5, 13, 20, 29, 37, 42, 47 and 63: recovered every time, in 0.02 s per run.

The seed is fixed, and chosen so that the first run lands on an outcome that says nothing and
the second one lands. That is not stage management of the result - the marginal distribution
of x is uniform and independent of k, so the sequence of measured x is the same whatever key
is being attacked, and only the count of runs is being chosen. Showing one wasted run is worth
the six seconds: half of them are wasted, and that is the algorithm rather than a fault.
`--seed` overrides it.

Two things are deliberately not hidden, and both are said in the program's output:

- **The oracle is a table.** Adding a fixed point is a permutation of the group, so it is
  applied as one through `qsim_apply_perm` instead of being built from gates. No real machine
  has that shortcut, and it is where most of the 2303 qubits of a real Ed25519 attack go.
- **The work register indexes points by coordinate, not by discrete logarithm.** The table is
  sorted by (x, y). This is the part that would be cheating if it were done the other way:
  indexing by exponent would need k to build the oracle that finds k. The permutations are
  computed by adding points, and the second register's steps come from P's coordinates alone.

The closing table counts qubits two ways, and keeping them apart is the whole point of it -
one number in a "qubits needed" column that mixes the two is the thing an audience cannot
read:

| key size | this demo, table oracle | a real machine, circuit oracle |
|---|---|---|
| 6-bit | 18 qubits, 2 MB | ~70 qubits, 9 ZB |
| 253-bit (Ed25519) | no such table | ~2303 qubits, 10^685 GB |
| 256-bit (secp256k1) | no such table | ~2330 qubits, 10^693 GB |

The right column is 9n + 2*ceil(log2 n) + 10 for an n-bit key (Roetteler and others), and 2^q
amplitudes at eight bytes for what simulating it would cost here. The 9n is the shape of the
problem: a point is two n-bit coordinates, and adding two points in superposition needs about
nine n-bit registers of working space, because nothing can be discarded - only uncomputed.

The first row is the one worth pointing at. At *six bits* the version without the lookup table
is already 70 qubits, which is nine zettabytes to simulate. So the left column is not a small
version of the right one; it is a different machine that happens to give the right answer at
this size. Both columns are arithmetic, computed rather than recalled.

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
