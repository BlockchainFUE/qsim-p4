# Native host build: qsim_core and its tests without ESP-IDF.
#
# This is the primary development loop. Design constraint 4 says the core must
# build and pass its tests on Linux and macOS, x86-64 and arm64, so that
# everything except the platform layer is verified before it ever reaches the
# ESP32-P4.
#
#   cmake -S host -B build -G Ninja
#   cmake --build build
#   ctest --test-dir build --output-on-failure
#
# Options:
#   -DQSIM_SANITIZE=ON   AddressSanitizer + UndefinedBehaviorSanitizer
#   -DCMAKE_BUILD_TYPE=  Debug | RelWithDebInfo (default) | Release

cmake_minimum_required(VERSION 3.20)
project(qsim_host LANGUAGES C)

set(CMAKE_C_STANDARD 11)
set(CMAKE_C_STANDARD_REQUIRED ON)
set(CMAKE_C_EXTENSIONS OFF) # strict C11: the target toolchain gets no GNU extensions either

if(NOT CMAKE_BUILD_TYPE AND NOT CMAKE_CONFIGURATION_TYPES)
    set(CMAKE_BUILD_TYPE RelWithDebInfo CACHE STRING "Build type" FORCE)
endif()

option(QSIM_SANITIZE "Build with ASan and UBSan" OFF)

# ThreadSanitizer is separate because it cannot be combined with AddressSanitizer
# and because it only has anything to say about the parallel gate kernel. It is
# the tool that checks the worker pool's handshake; ASan does not detect races.
option(QSIM_SANITIZE_THREAD "Build with ThreadSanitizer" OFF)

set(QSIM_ROOT "${CMAKE_CURRENT_LIST_DIR}/..")
set(QSIM_CORE_DIR "${QSIM_ROOT}/components/qsim_core")
set(QSIM_PLATFORM_DIR "${QSIM_ROOT}/components/qsim_platform")
set(QASM_DIR "${QSIM_ROOT}/components/qasm_parser")
set(QCL_DIR "${QSIM_ROOT}/components/qcl")

# ---------------------------------------------------------------------------
# Warning sets
# ---------------------------------------------------------------------------

# Layer 1 of the no-double defence (CLAUDE.md): -Wdouble-promotion catches
# implicit float->double widening, -Wfloat-conversion catches the narrowing that
# an unsuffixed literal or a double-precision libm call produces. Neither sees a
# hand-written `double`; tools/lint_no_double.sh is layer 2 for that.
set(QSIM_KERNEL_WARNINGS
    -Wall
    -Wextra
    -Werror
    -Wdouble-promotion
    -Wfloat-conversion
    -Wconversion
    -Wshadow
    -Wstrict-prototypes
    -Wmissing-prototypes
    -Wpointer-arith
    -Wvla)

# Floating-point behaviour of the kernel, as opposed to its warnings.
#
# -ffp-contract=off stops the compiler fusing a multiply and an add into an FMA,
# which it is otherwise free to do wherever it likes: Clang defaults to `on` and
# GCC to `fast`. Two reasons this project cannot have that:
#
#   - the phase 4 specialisations must agree with the frozen reference kernel to
#     the last bit, and they cannot if the same product is rounded once in one
#     path and twice in the other. That equality is the strongest check
#     available on a fast path, and it is worth more than an FMA;
#   - the phase 5 error study compares the float build against the double one to
#     measure single precision. With contraction on it would also be measuring
#     which expressions this particular compiler happened to fuse, on a target
#     whose compiler will fuse different ones.
#
# The cost is measured rather than assumed: see the phase 4 notes in CLAUDE.md.
set(QSIM_KERNEL_FP -ffp-contract=off)

# Tests are held to -Werror but not to the floating-point flags: printf's varargs
# promote to double by definition, and forcing a cast at every diagnostic print
# would add noise without protecting anything that ships.
set(QSIM_TEST_WARNINGS -Wall -Wextra -Werror -Wshadow)

if(QSIM_SANITIZE)
    add_compile_options(-fsanitize=address,undefined -fno-omit-frame-pointer -g)
    add_link_options(-fsanitize=address,undefined)
endif()

if(QSIM_SANITIZE_THREAD)
    add_compile_options(-fsanitize=thread -fno-omit-frame-pointer -g)
    add_link_options(-fsanitize=thread)
endif()

# ---------------------------------------------------------------------------
# qsim_core, built twice
# ---------------------------------------------------------------------------

set(QSIM_CORE_SOURCES
    "${QSIM_CORE_DIR}/qsim_state.c"
    "${QSIM_CORE_DIR}/qsim_gates.c"
    "${QSIM_CORE_DIR}/qsim_gates_ref.c"
    "${QSIM_CORE_DIR}/qsim_measure.c"
    "${QSIM_CORE_DIR}/qsim_rng.c"
    "${QSIM_PLATFORM_DIR}/qsim_platform_host.c")

# Extra arguments become PUBLIC compile definitions, so a test linking the
# library sees the same qs_real the library was built with.
function(qsim_define_core target)
    add_library(${target} STATIC ${QSIM_CORE_SOURCES})
    target_include_directories(${target} PUBLIC
        "${QSIM_CORE_DIR}/include"
        "${QSIM_PLATFORM_DIR}/include")
    target_include_directories(${target} PRIVATE "${QSIM_CORE_DIR}")
    target_compile_options(${target} PRIVATE ${QSIM_KERNEL_WARNINGS}
                                             ${QSIM_KERNEL_FP})
    if(ARGN)
        target_compile_definitions(${target} PUBLIC ${ARGN})
    endif()
    find_package(Threads REQUIRED)
    target_link_libraries(${target} PUBLIC Threads::Threads)
    find_library(QSIM_LIBM m)
    if(QSIM_LIBM)
        target_link_libraries(${target} PUBLIC ${QSIM_LIBM})
    endif()
endfunction()

# Production configuration: single precision, the only one built for the target.
qsim_define_core(qsim_core)

# Host-only double-precision reference for the phase 5 error study. Same sources,
# so the two cannot drift apart. Never cross-compiled.
qsim_define_core(qsim_core_f64 QSIM_REAL_DOUBLE)

# ---------------------------------------------------------------------------
# qasm_parser, once per core configuration
# ---------------------------------------------------------------------------
#
# The parser evaluates parameter expressions into qs_real, so it has to be built
# against the same width as the core it will drive; it is held to the same
# warning set as the kernel for the same reason.

set(QASM_SOURCES
    "${QASM_DIR}/qasm_lexer.c"
    "${QASM_DIR}/qasm_parser.c"
    "${QASM_DIR}/qasm_run.c")

function(qsim_define_qasm target core)
    add_library(${target} STATIC ${QASM_SOURCES})
    target_include_directories(${target} PUBLIC "${QASM_DIR}/include")
    target_include_directories(${target} PRIVATE "${QASM_DIR}")
    target_compile_options(${target} PRIVATE ${QSIM_KERNEL_WARNINGS}
                                             ${QSIM_KERNEL_FP})
    target_link_libraries(${target} PUBLIC ${core})
endfunction()

qsim_define_qasm(qasm_parser qsim_core)
qsim_define_qasm(qasm_parser_f64 qsim_core_f64)

# ---------------------------------------------------------------------------
# qcl, once per core configuration
# ---------------------------------------------------------------------------
#
# Phase 6. Held to the same warnings and the same no-double lint as the kernel:
# it computes in qs_real and is compiled twice for the same reason everything
# else is.

set(QCL_SOURCES
    "${QCL_DIR}/qcl_lexer.c"
    "${QCL_DIR}/qcl_parser.c"
    "${QCL_DIR}/qcl_eval.c")

function(qsim_define_qcl target core)
    add_library(${target} STATIC ${QCL_SOURCES})
    target_include_directories(${target} PUBLIC "${QCL_DIR}/include")
    target_include_directories(${target} PRIVATE "${QCL_DIR}")
    target_compile_options(${target} PRIVATE ${QSIM_KERNEL_WARNINGS}
                                             ${QSIM_KERNEL_FP})
    target_link_libraries(${target} PUBLIC ${core})
endfunction()

qsim_define_qcl(qcl qsim_core)
qsim_define_qcl(qcl_f64 qsim_core_f64)

# ---------------------------------------------------------------------------
# Tests
# ---------------------------------------------------------------------------

enable_testing()

# One executable per source file: a failure isolates itself, and ctest -R selects
# precisely. Suites linked against qsim_core_f64 get an _f64 suffix.
function(qsim_add_test name lib)
    set(exe "${name}")
    if(NOT "${lib}" STREQUAL "qsim_core" AND NOT "${lib}" STREQUAL "qasm_parser"
       AND NOT "${lib}" STREQUAL "qcl")
        set(exe "${name}_f64")
    endif()
    add_executable(${exe} "tests/${name}.c")
    target_link_libraries(${exe} PRIVATE ${lib})
    target_include_directories(${exe} PRIVATE "${CMAKE_CURRENT_LIST_DIR}/tests")
    target_compile_options(${exe} PRIVATE ${QSIM_TEST_WARNINGS})
    add_test(NAME ${exe} COMMAND ${exe})
endfunction()

# Every suite runs in both configurations. Tolerances are stated for the
# single-precision case, which is the weaker one, so the double build passes the
# same assertions - and stays exercised between now and phase 5, when the
# double-precision reference is first needed for the error study.
set(QSIM_SUITES
    test_sanity
    test_platform
    test_real
    test_rng
    test_state
    test_gates_vs_dense
    test_gates_basic
    test_gates_ctrl
    test_fastpath
    test_masked
    test_parallel
    test_rotations
    test_measure
    test_random)

foreach(suite IN LISTS QSIM_SUITES)
    qsim_add_test(${suite} qsim_core)
    qsim_add_test(${suite} qsim_core_f64)
endforeach()

# Parser suites. Same rule: both precisions, because a parameter expression is
# evaluated in qs_real and the qelib1 cross-check compares two circuits whose
# rounding differs.
set(QASM_SUITES
    test_qasm_lexer
    test_qasm_parse
    test_qasm_errors
    test_qasm_qelib1
    test_qasm_run
    test_qasm_circuits
    test_shor)

foreach(suite IN LISTS QASM_SUITES)
    qsim_add_test(${suite} qasm_parser)
    qsim_add_test(${suite} qasm_parser_f64)
endforeach()

# QCL suites, in both precisions like everything else.
set(QCL_SUITES test_qcl)

foreach(suite IN LISTS QCL_SUITES)
    qsim_add_test(${suite} qcl)
    qsim_add_test(${suite} qcl_f64)
endforeach()

# test_fastpath pins the matrix classification, which is internal to the core:
# without that, a bug that classified every matrix as general would leave the
# phase 4 fast paths dead and every other assertion would still pass.
target_include_directories(test_fastpath PRIVATE "${QSIM_CORE_DIR}")
target_include_directories(test_fastpath_f64 PRIVATE "${QSIM_CORE_DIR}")

# The lexer suite is the one test that reaches past the public API: tokens are
# an implementation detail of the parser, but positions in error messages are
# not, and this is where they are decided.
target_include_directories(test_qasm_lexer PRIVATE "${QASM_DIR}")
target_include_directories(test_qasm_lexer_f64 PRIVATE "${QASM_DIR}")

# The example circuits are parsed and run from where they live, so a broken
# example fails the suite instead of rotting in the repository.
foreach(exe test_qcl test_qcl_f64)
    target_compile_definitions(${exe}
                               PRIVATE QCL_EXAMPLES_DIR="${QSIM_ROOT}/examples")
endforeach()

foreach(exe test_qasm_circuits test_qasm_circuits_f64 test_shor test_shor_f64)
    target_compile_definitions(${exe}
                               PRIVATE QASM_CIRCUITS_DIR="${QSIM_ROOT}/circuits")
endforeach()

# ---------------------------------------------------------------------------
# Tools
# ---------------------------------------------------------------------------
#
# qcl_check runs a .qcl file through the parser and says what happened, so that
# the interpreter can be pointed at somebody else's QCL - which is the only way
# to find out what the language actually is rather than what our tests assume.

add_executable(qcl_check tools/qcl_check.c)
target_link_libraries(qcl_check PRIVATE qcl)
target_compile_options(qcl_check PRIVATE ${QSIM_TEST_WARNINGS})

# ---------------------------------------------------------------------------
# Demo
# ---------------------------------------------------------------------------
#
# A live demonstration: encrypt something under a toy RSA key, destroy the key,
# and get it back by factoring the modulus on the simulator. Built here and, in
# the same form, small enough for a microcontroller - the whole thing is 8
# qubits and two kilobytes of state.

add_executable(break_key demo/break_key.c demo/pem.c demo/explain.c)
target_link_libraries(break_key PRIVATE qsim_core)
target_compile_options(break_key PRIVATE ${QSIM_TEST_WARNINGS})

# The same demonstration against an elliptic curve, which is the one that
# concerns a chain: signatures rather than encryption. Recovers a private key
# from a published public one and forges a transaction with it.

add_executable(break_ecc demo/break_ecc.c demo/pem.c demo/explain.c)
target_link_libraries(break_ecc PRIVATE qsim_core)
target_compile_options(break_ecc PRIVATE ${QSIM_TEST_WARNINGS})

add_executable(break_rsa demo/break_rsa.c)
target_link_libraries(break_rsa PRIVATE qasm_parser)
target_compile_options(break_rsa PRIVATE ${QSIM_TEST_WARNINGS})
target_compile_definitions(break_rsa
                           PRIVATE QASM_CIRCUITS_DIR="${QSIM_ROOT}/circuits")

# ---------------------------------------------------------------------------
# Error study
# ---------------------------------------------------------------------------
#
# Phase 5. One binary per precision, because both cores export the same symbols
# and cannot be linked into one program: the double build writes a reference
# state and the float build reports what it cost to be float.
#
#   tools/error_study.sh              the sweep
#   tools/error_study.sh --check      the fast subset, run as a test

function(qsim_add_study target lib)
    add_executable(${target} study/error_study.c)
    target_link_libraries(${target} PRIVATE ${lib})
    target_compile_options(${target} PRIVATE ${QSIM_TEST_WARNINGS})
    target_include_directories(${target} PRIVATE "${QSIM_CORE_DIR}/include")
endfunction()

# Linked against the parser, not just the core: --qasm runs a circuit file
# through the real parser, which is what makes the Qiskit comparison a
# comparison of the same text rather than of two transcriptions of it.
qsim_add_study(error_study qasm_parser)
qsim_add_study(error_study_f64 qasm_parser_f64)

# ---------------------------------------------------------------------------
# Benchmarks
# ---------------------------------------------------------------------------
#
# Phase 5 owns benchmarking; the harness lives here from phase 2 so that phase 3
# can point it at the target instead of inventing it under time pressure. Built
# by default, so it cannot rot, but only its --quick mode runs under ctest: the
# full sweep allocates 32 MB and takes tens of seconds, which does not belong in
# a loop developers run after every edit.
#
#   ./build/qsim_bench                 the full sweep
#   ./build/qsim_bench --shor-max 14   18 qubits, 115k gates, about 20 s
#   ./build/qsim_bench_f64             the same in double, for phase 5

function(qsim_add_bench target lib)
    add_executable(${target} bench/qsim_bench.c)
    target_link_libraries(${target} PRIVATE ${lib})
    target_compile_options(${target} PRIVATE ${QSIM_TEST_WARNINGS})
endfunction()

qsim_add_bench(qsim_bench qasm_parser)
qsim_add_bench(qsim_bench_f64 qasm_parser_f64)

# The benchmark checks its own results - every Shor outcome must be a multiple
# of 2^n/4 - so the quick mode doubles as a test that the harness still measures
# something correct.
add_test(NAME bench_smoke COMMAND qsim_bench --quick)
add_test(NAME bench_smoke_f64 COMMAND qsim_bench_f64 --quick)

# The phase 5 error study, in its fast form. It is a test and not only a report
# because the bounds catch a kernel change that costs an order of magnitude of
# accuracy - and because its sampling bound is the only thing in the suite that
# can see the Kahan compensation in qsim_measure.c.
find_program(QSIM_BASH bash REQUIRED)
add_test(NAME error_study_check
         COMMAND "${QSIM_BASH}" "${QSIM_ROOT}/tools/error_study.sh" --check
                 "${CMAKE_CURRENT_BINARY_DIR}")

# The other half of phase 5: the same OpenQASM text through this simulator and
# through Qiskit. It reports 77 when Qiskit is not installed, which ctest reads
# as a skip, so a fresh clone is not required to have a Python environment.
add_test(NAME qiskit_compare
         COMMAND "${QSIM_BASH}" "${QSIM_ROOT}/tools/qiskit_compare.sh"
                 "${CMAKE_CURRENT_BINARY_DIR}")
set_tests_properties(qiskit_compare PROPERTIES SKIP_RETURN_CODE 77)

# Oemer's own QCL library through this parser, which is the only measure of the
# language that is not self-referential. Skips where the distribution is not
# unpacked next to this repository.
add_test(NAME qcl_coverage
         COMMAND "${QSIM_BASH}" "${QSIM_ROOT}/tools/qcl_coverage.sh" ""
                 "${CMAKE_CURRENT_BINARY_DIR}")
set_tests_properties(qcl_coverage PROPERTIES SKIP_RETURN_CODE 77)

# Layer 2 of the no-double defence, run as an ordinary test so a violation fails
# the same command developers already run.
set(QSIM_LINT "${QSIM_ROOT}/tools/lint_no_double.sh")

add_test(NAME lint_no_double
         COMMAND "${QSIM_BASH}" "${QSIM_LINT}"
                 "${QSIM_CORE_DIR}" "${QSIM_PLATFORM_DIR}" "${QASM_DIR}"
                 "${QCL_DIR}")

# A lint only ever run against clean code cannot be told apart from a lint that
# does nothing, so both paths are exercised against fixtures.
add_test(NAME lint_no_double_rejects_violations
         COMMAND "${QSIM_BASH}" "${QSIM_LINT}" "${QSIM_ROOT}/tools/lint_fixtures/dirty")
set_tests_properties(lint_no_double_rejects_violations PROPERTIES WILL_FAIL TRUE)

add_test(NAME lint_no_double_accepts_clean
         COMMAND "${QSIM_BASH}" "${QSIM_LINT}" "${QSIM_ROOT}/tools/lint_fixtures/clean")

# ---------------------------------------------------------------------------

message(STATUS "qsim host build: ${CMAKE_C_COMPILER_ID} ${CMAKE_C_COMPILER_VERSION}, "
               "${CMAKE_SYSTEM_NAME}/${CMAKE_SYSTEM_PROCESSOR}, "
               "type=${CMAKE_BUILD_TYPE}, sanitize=${QSIM_SANITIZE}")
