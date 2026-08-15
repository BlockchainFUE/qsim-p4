#!/usr/bin/env bash
#
# error_study.sh - what single precision costs, measured against the same kernel
# compiled as double.
#
# The two builds cannot live in one process, so this drives them in pairs: the
# double build writes a reference state, the float build reads it back and
# reports the difference. Everything else is table formatting.
#
# Usage:
#   tools/error_study.sh [build-dir]           the full sweep, a minute or two
#   tools/error_study.sh --check [build-dir]   a fast subset with bounds, run
#                                              as a ctest test
#
# The --check bounds are deliberately loose - they are there to catch a kernel
# change that costs an order of magnitude, not to pin the third digit of a
# rounding error, which would fail on any compiler but this one.

set -uo pipefail

CHECK=0
if [ "${1:-}" = "--check" ]; then
    CHECK=1
    shift
fi

ROOT=$(cd "$(dirname "$0")/.." && pwd)
BUILD=${1:-$ROOT/build}
F32=$BUILD/error_study
F64=$BUILD/error_study_f64

if [ ! -x "$F32" ] || [ ! -x "$F64" ]; then
    echo "$0: build error_study and error_study_f64 first (looked in $BUILD)" >&2
    exit 2
fi

WORK=$(mktemp -d "${TMPDIR:-/tmp}/qsim-error.XXXXXX")
trap 'rm -rf "$WORK"' EXIT

failures=0

# field <line> <name>  ->  the value of name=... in a result line
field() {
    printf '%s\n' "$1" | tr ' ' '\n' | sed -n "s/^$2=//p"
}

# run <circuit> <qubits> <depth> [seed]  ->  echoes the float build's report
run_pair() {
    local circuit=$1 qubits=$2 depth=$3 seed=${4:-1}
    local ref=$WORK/ref.bin

    if ! "$F64" --circuit "$circuit" --qubits "$qubits" --depth "$depth" \
                --seed "$seed" --write "$ref" >/dev/null; then
        echo "  (double build failed for $circuit n=$qubits depth=$depth)" >&2
        failures=$((failures + 1))
        return 1
    fi
    "$F32" --circuit "$circuit" --qubits "$qubits" --depth "$depth" \
           --seed "$seed" --compare "$ref"
}

# Compares a metric against a bound, for --check.
expect_below() {
    local label=$1 value=$2 bound=$3

    if awk -v v="$value" -v b="$bound" 'BEGIN { exit !(v <= b) }'; then
        printf '  ok    %-42s %10s <= %s\n' "$label" "$value" "$bound"
    else
        printf '  FAIL  %-42s %10s >  %s\n' "$label" "$value" "$bound"
        failures=$((failures + 1))
    fi
}

if [ "$CHECK" -eq 1 ]; then
    echo "error_study: fast check"

    line=$(run_pair ghz 10 1) || exit 1
    expect_below "ghz, 10 qubits: max amplitude error" \
                 "$(field "$line" max_amp)" 1e-7

    line=$(run_pair random 10 100) || exit 1
    expect_below "random, 10 qubits, 100 gates: max prob" \
                 "$(field "$line" max_prob)" 1e-4
    expect_below "random, 10 qubits, 100 gates: infidelity" \
                 "$(field "$line" infidelity)" 1e-4

    line=$(run_pair qft 10 1) || exit 1
    expect_below "qft, 10 qubits: max prob" "$(field "$line" max_prob)" 1e-5

    line=$(run_pair shor 8 1) || exit 1
    expect_below "shor, 8 qubits: max prob" "$(field "$line" max_prob)" 1e-5

    # The one that would notice a kernel change that damages the physics rather
    # than merely the norm - it has six orders of magnitude of headroom.
    line=$(run_pair random 10 1000) || exit 1
    expect_below "random, 10 qubits, 1000 gates: direction" \
                 "$(field "$line" direction)" 1e-8

    # The sampling sweep's Kahan compensation, which phase 1 recorded as
    # untestable and this is the experiment that tests it. Sampling walks a
    # cumulative sum over 2^n probabilities; losing the compensation lets that
    # sum drift, which moves the boundary between adjacent basis states, which
    # moves individual draws. At 19 qubits the mean displacement is 1.8 basis
    # states with the compensation and 10.1 without - the smallest register
    # where the two separate cleanly, hence the size.
    ref=$WORK/samples.bin
    if "$F64" --circuit random --qubits 19 --depth 500 --shots 50000 \
              --write "$ref" >/dev/null; then
        line=$("$F32" --circuit random --qubits 19 --depth 500 --shots 50000 \
                      --compare "$ref")
        expect_below "sampling: mean displacement at 19 qubits" \
                     "$(field "$line" mean_gap)" 5
    else
        failures=$((failures + 1))
    fi

    if [ "$failures" -ne 0 ]; then
        echo "error_study: $failures bound(s) exceeded" >&2
        exit 1
    fi
    echo "error_study: within bounds"
    exit 0
fi

# -- the sweep --------------------------------------------------------------

header() {
    printf '\n%s\n\n' "$1"
    printf '  %-7s %6s %7s   %10s %11s %11s %10s %10s\n' \
        circuit qubits depth "L2" "infidelity" "direction" "max prob" "norm"
}

row() {
    local line=$1
    printf '  %-7s %6s %7s   %10s %11s %11s %10s %10s\n' \
        "$(field "$line" circuit)" "$(field "$line" qubits)" \
        "$(field "$line" depth)" "$(field "$line" l2)" \
        "$(field "$line" infidelity)" "$(field "$line" direction)" \
        "$(field "$line" max_prob)" "$(field "$line" norm_defect)"
}

echo "error_study: single precision against the same kernel in double"

header "error against circuit depth, 16 qubits"
for depth in 10 100 1000 10000 100000; do
    line=$(run_pair random 16 "$depth") && row "$line"
done

header "error against register width, 1000 random gates"
for n in 8 12 16 20; do
    line=$(run_pair random "$n" 1000) && row "$line"
done

header "structured circuits"
for n in 8 12 16 20; do
    line=$(run_pair ghz "$n" 1) && row "$line"
done
for n in 8 12 16 20; do
    line=$(run_pair qft "$n" 1) && row "$line"
done
for n in 8 12 16 20; do
    line=$(run_pair qft "$n" 10) && row "$line"
done
for n in 8 12 16 20; do
    line=$(run_pair shor "$n" 1) && row "$line"
done

header "the same circuit under five seeds, 16 qubits, 1000 gates"
for seed in 1 2 3 4 5; do
    line=$(run_pair random 16 1000 "$seed") && row "$line"
done

# -- does it change what you measure? ---------------------------------------

printf '\n%s\n\n' "sampled outcomes, float against double, same seed and same draws"
printf '  %-7s %6s %7s %9s %10s %11s %9s %10s\n' \
    circuit qubits depth shots differing fraction "max gap" "mean gap"

for spec in "random 16 1000" "random 20 1000" "qft 16 1" "shor 16 1"; do
    set -- $spec
    ref=$WORK/samples.bin
    if "$F64" --circuit "$1" --qubits "$2" --depth "$3" --shots 100000 \
              --write "$ref" >/dev/null; then
        line=$("$F32" --circuit "$1" --qubits "$2" --depth "$3" --shots 100000 \
                      --compare "$ref")
        printf '  %-7s %6s %7s %9s %10s %11s %9s %10s\n' \
            "$(field "$line" circuit)" "$(field "$line" qubits)" \
            "$(field "$line" depth)" "$(field "$line" shots)" \
            "$(field "$line" differing)" "$(field "$line" fraction)" \
            "$(field "$line" max_gap)" "$(field "$line" mean_gap)"
    else
        failures=$((failures + 1))
    fi
done

echo
if [ "$failures" -ne 0 ]; then
    echo "$failures configuration(s) failed to run" >&2
    exit 1
fi
exit 0
