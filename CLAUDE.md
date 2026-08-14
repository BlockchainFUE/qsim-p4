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

`tools/mutation_test.sh` kills 37 of 41 mutants. The four survivors are known, and each is a
deliberate decision rather than an oversight:

| Survivor | Why it survives | Plan |
|---|---|---|
| `<` becomes `<=` in the sampling sweep | only differs when a draw lands exactly on a cumulative boundary, a set of measure 2^-24 | none: no test can distinguish them, and the correct convention is documented at the line |
| strays assigned to `dim-1` instead of the last supported index | the fallback after the sweep is unreachable with a normalised register | kept as defence in depth, documented as untested at the line |
| Kahan compensation removed from the sampling sweep | drift is ~1e-5 at host-testable register sizes; detecting it statistically would need ~1e10 samples | phase 5: run one seed through the float and double builds at 16 to 20 qubits and compare outcome multisets |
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
| 2 | OpenQASM 2.0 subset parser | **done**, 45 tests green, 37/41 mutants killed |
| 3 | ESP-IDF port, L2MEM/PSRAM placement, console | **deferred**, see below |
| 4 | unrolling, dual-core split, SIMD, diagonal fast path | **fast paths and the multi-core split done**; SIMD waits for the target |
| 5 | numerical verification against Qiskit, error study, benchmarks | not started; `host/bench/` exists |
| 6 | QCL-style interpreter | not requested |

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
