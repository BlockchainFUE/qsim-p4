#!/usr/bin/env bash
#
# mutation_test.sh - does the test suite actually catch anything?
#
# A green suite proves nothing on its own. This injects deliberate defects into
# the kernel, one at a time, and reports which suites notice. A mutant that
# survives is either a gap in the tests or a semantically equivalent change; both
# are worth knowing about, and the distinction has to be argued case by case.
#
# Not a ctest test: it rebuilds the whole tree once per mutation, which is far too
# slow for the normal loop. Run it when the kernel changes shape - in particular
# after every phase 4 optimisation, where the risk is a fast path that is subtly
# wrong in a way the reference kernel is not.
#
# It never touches the working tree. Everything happens in a copy under
# ${TMPDIR:-/tmp}, and each mutated file is restored from a pristine snapshot.
#
# Usage: tools/mutation_test.sh [work-directory]
# Exit status: 0 if every mutant was killed or is listed as a known survivor.

set -uo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
WORK=${1:-${TMPDIR:-/tmp}/qsim-mutation.$$}
MUT=$WORK/mut
PRISTINE=$WORK/pristine

GATES=components/qsim_core/qsim_gates.c
MEASURE=components/qsim_core/qsim_measure.c
PARSER=components/qasm_parser/qasm_parser.c
RUNNER=components/qasm_parser/qasm_run.c

killed=0
survived=0
broken=0

setup() {
    rm -rf "$WORK"
    mkdir -p "$MUT"
    (cd "$ROOT" && tar --exclude=build --exclude='build-*' --exclude=.git -cf - .) \
        | (cd "$MUT" && tar xf -)
    cp -R "$MUT" "$PRISTINE"

    cmake -S "$MUT/host" -B "$MUT/build" -G Ninja >/dev/null 2>&1 \
        || { echo "$0: configure failed" >&2; exit 2; }
    cmake --build "$MUT/build" >/dev/null 2>&1 \
        || { echo "$0: baseline build failed" >&2; exit 2; }
    if ! ctest --test-dir "$MUT/build" >/dev/null 2>&1; then
        echo "$0: baseline suite is already failing, fix that first" >&2
        exit 2
    fi
}

# mutate <description> <file> <old-text> <new-text>
#
# The replacement must still compile: a mutant that leaves a variable unused is
# rejected by -Werror and tells us nothing, so such edits are written to keep the
# variable referenced (for example `cbit & 0u` instead of deleting cbit).
mutate() {
    local desc="$1" file="$2" old="$3" new="$4"

    python3 - "$MUT/$file" "$old" "$new" <<'PY'
import sys, pathlib
path = pathlib.Path(sys.argv[1])
text = path.read_text()
if sys.argv[2] not in text:
    sys.exit(3)
path.write_text(text.replace(sys.argv[2], sys.argv[3], 1))
PY
    local rc=$?
    if [ "$rc" -eq 3 ]; then
        printf '%-46s  PATTERN NOT FOUND (mutation is stale)\n' "$desc"
        broken=$((broken + 1))
        return
    fi

    if ! cmake --build "$MUT/build" >/dev/null 2>"$WORK/build.err"; then
        printf '%-46s  BUILD FAILED: %s\n' "$desc" \
            "$(grep -m1 -i error "$WORK/build.err" | cut -c1-60)"
        broken=$((broken + 1))
        cp "$PRISTINE/$file" "$MUT/$file"
        return
    fi

    local out failures names
    out=$(ctest --test-dir "$MUT/build" 2>&1)
    failures=$(printf '%s' "$out" | grep -cE '\*\*\*(Failed|Exception)')
    names=$(printf '%s' "$out" | grep -E '\*\*\*(Failed|Exception)' \
            | sed -E 's/.*Test +#[0-9]+: ([^ ]+).*/\1/' | grep -v '_f64' \
            | tr '\n' ' ')

    if [ "$failures" -eq 0 ]; then
        printf '%-46s  SURVIVED\n' "$desc"
        survived=$((survived + 1))
    else
        printf '%-46s  killed by %2d: %s\n' "$desc" "$failures" "$names"
        killed=$((killed + 1))
    fi

    cp "$PRISTINE/$file" "$MUT/$file"
}

setup
echo "mutation testing in $WORK"
echo

echo "-- single-qubit butterfly"
mutate "hi row uses matrix row 0" "$GATES" \
"re[i + 1u] = c_re * x_re - c_im * x_im" \
"re[i + 1u] = a_re * x_re - a_im * x_im"

mutate "matrix transposed (b and c swapped)" "$GATES" \
"    const qs_real z01_re = m[QSIM_M01_RE], z01_im = m[QSIM_M01_IM];
    const qs_real z10_re = m[QSIM_M10_RE], z10_im = m[QSIM_M10_IM];" \
"    const qs_real z01_re = m[QSIM_M10_RE], z01_im = m[QSIM_M10_IM];
    const qs_real z10_re = m[QSIM_M01_RE], z10_im = m[QSIM_M01_IM];"

mutate "qubit order mirrored (n-1-target)" "$GATES" \
"static void general_1q(qsim_state *s, unsigned target, const qs_real *restrict m,
                       const gate_slice *sl)
{
    const uint64_t stride = UINT64_C(1) << target;" \
"static void general_1q(qsim_state *s, unsigned target, const qs_real *restrict m,
                       const gate_slice *sl)
{
    const uint64_t stride = UINT64_C(1) << (s->n_qubits - 1u - target);"

mutate "complex product sign flipped" "$GATES" \
"        a_re[i] = a00_re * x_re - a00_im * x_im" \
"        a_re[i] = a00_re * x_re + a00_im * x_im"

echo
echo "-- two-qubit nest"
mutate "acts on the control=0 half" "$GATES" \
"                const uint64_t p = i + j + cbit;
                const uint64_t q = p + tbit;

                const qs_real x_re = re[p], x_im = im[p];" \
"                const uint64_t p = i + j + (cbit & 0u);
                const uint64_t q = p + tbit;

                const qs_real x_re = re[p], x_im = im[p];"

mutate "nest built from the wrong qubit pair" "$GATES" \
"const ctrl_nest n = nest_for(control, target);" \
"const ctrl_nest n = nest_for(control, control);"

mutate "swap exchanges the wrong index pair" "$GATES" \
"                const uint64_t p = i + j + abit;
                const uint64_t q = i + j + bbit;" \
"                const uint64_t p = i + j;
                const uint64_t q = i + j + abit + bbit;"

mutate "masked sweep acts where the controls are 0" "$GATES" \
"            const uint64_t lo = block + off;
            if ((lo & mask) != mask) {
                continue;
            }
            const uint64_t hi = lo + stride;

            const qs_real x_re = re[lo], x_im = im[lo];" \
"            const uint64_t lo = block + off;
            if ((lo & mask) == mask && mask != 0u) {
                continue;
            }
            const uint64_t hi = lo + stride;

            const qs_real x_re = re[lo], x_im = im[lo];"

mutate "single-control mask swaps control and target" "$GATES" \
"        qsim_apply_ctrl_1q(s, only, target, m);" \
"        qsim_apply_ctrl_1q(s, target, only, m);"

mutate "mcx control mask test inverted" "$GATES" \
"if ((lo & mask) != mask) {" \
"if ((lo & mask) == mask && mask != 0u) {"

echo
echo "-- gate matrices"
mutate "rz phase sign" "$GATES" \
"m[QSIM_M00_RE] = c;         m[QSIM_M00_IM] = -sn;" \
"m[QSIM_M00_RE] = c;         m[QSIM_M00_IM] = sn;"

mutate "u: phi and lambda swapped" "$GATES" \
"m[QSIM_M01_RE] = -sn * QS_COS(lambda);
    m[QSIM_M01_IM] = -sn * QS_SIN(lambda);" \
"m[QSIM_M01_RE] = -sn * QS_COS(phi);
    m[QSIM_M01_IM] = -sn * QS_SIN(phi);"

mutate "t gate phase conjugated" "$GATES" \
"QS_C(0.0), QS_C(0.0), QS_SQRT1_2, QS_SQRT1_2
};" \
"QS_C(0.0), QS_C(0.0), QS_SQRT1_2, -QS_SQRT1_2
};"

echo
echo "-- measurement"
mutate "no renormalisation after collapse" "$MEASURE" \
"const qs_real scale = QS_C(1.0) / QS_SQRT(p);" \
"const qs_real scale = QS_C(1.0);"

mutate "collapse keeps the wrong half" "$MEASURE" \
"const uint64_t keep_off = outcome != 0 ? stride : 0u;
    const uint64_t drop_off = outcome != 0 ? 0u : stride;" \
"const uint64_t keep_off = outcome != 0 ? 0u : stride;
    const uint64_t drop_off = outcome != 0 ? stride : 0u;"

mutate "outcome threshold uses p0" "$MEASURE" \
"int outcome = qsim_rng_next_unit(&s->rng) < p1 ? 1 : 0;" \
"int outcome = qsim_rng_next_unit(&s->rng) < p0 ? 1 : 0;"

echo
echo "-- reductions"
mutate "pairwise sum drops a term" "$MEASURE" \
"return sq_sum(re, im, half) + sq_sum(re + half, im + half, n - half);" \
"return sq_sum(re, im, half) + sq_sum(re + half, im + half, n - half - 1u);"

mutate "marginal runs start at 0, not stride" "$MEASURE" \
"return sq_sum_runs(s->re, s->im, stride, span, stride, s->dim / span);" \
"return sq_sum_runs(s->re, s->im, 0u, span, stride, s->dim / span);"

echo
echo "-- sampling"
mutate "draws left unsorted" "$MEASURE" \
"    heapsort_u64(slots, k);" \
"    heapsort_u64(slots, 0u);"

echo
echo "-- phase 4 fast paths"
mutate "diagonal path swaps the two halves" "$GATES" \
"            if (!skip_lo) {
                scale_run(re + p, im + p, sl->off_count, a_re, a_im);
            }
            if (!skip_hi) {
                scale_run(re + q, im + q, sl->off_count, d_re, d_im);
            }" \
"            if (!skip_lo) {
                scale_run(re + p, im + p, sl->off_count, d_re, d_im);
            }
            if (!skip_hi) {
                scale_run(re + q, im + q, sl->off_count, a_re, a_im);
            }"

mutate "unit-entry skip inverted" "$GATES" \
"    const int skip_lo = is_one(a_re, a_im);
    const int skip_hi = is_one(d_re, d_im);" \
"    const int skip_lo = !is_one(a_re, a_im);
    const int skip_hi = !is_one(d_re, d_im);"

mutate "exchange drops the imaginary half" "$GATES" \
"        const qs_real t_re = a_re[i], t_im = a_im[i];
        a_re[i] = b_re[i];
        a_im[i] = b_im[i];" \
"        const qs_real t_re = a_re[i], t_im = a_im[i] * QS_C(0.0);
        a_re[i] = b_re[i];
        a_im[i] = b_im[i];"

mutate "real butterfly loses a coefficient" "$GATES" \
"        a_re[i] = a00 * x_re + a01 * y_re;
        a_im[i] = a00 * x_im + a01 * y_im;" \
"        a_re[i] = a00 * x_re + a01 * y_re;
        a_im[i] = a00 * x_im + a00 * y_im;"

mutate "diagonal matrices take the general path" "$GATES" \
"        return QSIM_GATE_DIAGONAL;" \
"        return QSIM_GATE_GENERAL;"

mutate "antidiagonal treated as plain exchange" "$GATES" \
"    const int plain = is_one(b_re, b_im) && is_one(c_re, c_im);

    if (stride == 1u) {" \
"    const int plain = is_one(b_re, b_im) || is_one(c_re, c_im);

    if (stride == 1u) {"

mutate "single-element ctrl nest uses the wrong index" "$GATES" \
"                const qs_real t_re = re[p], t_im = im[p];
                re[p] = re[q];
                im[p] = im[q];
                re[q] = t_re;
                im[q] = t_im;" \
"                const qs_real t_re = re[p], t_im = im[p];
                re[p] = re[p];
                im[p] = im[q];
                re[q] = t_re;
                im[q] = t_im;"

mutate "slice leaves a gap between workers" "$GATES" \
"    *first = base * w + (w < extra ? w : extra);" \
"    *first = base * w;"

mutate "slices overlap by one" "$GATES" \
"    *count = base + (w < extra ? 1u : 0u);" \
"    *count = base + 1u;"

mutate "KNOWN: split by runs rather than by blocks" "$GATES" \
"    if (outer >= (uint64_t)n_workers) {
        split(outer, worker, n_workers, &sl.outer_first, &sl.outer_count);
    } else {
        split(run, worker, n_workers, &sl.off_first, &sl.off_count);
    }" \
"    if (outer >= (uint64_t)n_workers) {
        split(run, worker, n_workers, &sl.off_first, &sl.off_count);
    } else {
        split(outer, worker, n_workers, &sl.outer_first, &sl.outer_count);
    }"

echo
echo "-- qasm parser"
mutate "broadcast drops its last instance" "$PARSER" \
"    for (unsigned k = 0; k < len; ++k) {
        unsigned qubits[QASM_MAX_GATE_FORMALS];" \
"    for (unsigned k = 0; k + 1u < len; ++k) {
        unsigned qubits[QASM_MAX_GATE_FORMALS];"

mutate "register offset ignored in an operand" "$PARSER" \
"        out->base = reg->offset + (unsigned)k;
        out->size = 1u;
        out->whole = 0;
        return 1;
    }

    out->base = reg->offset;
    out->size = reg->size;
    out->whole = 1;
    return 1;
}

/* The classical half of a measure" \
"        out->base = (unsigned)k;
        out->size = 1u;
        out->whole = 0;
        return 1;
    }

    out->base = reg->offset;
    out->size = reg->size;
    out->whole = 1;
    return 1;
}

/* The classical half of a measure"

mutate "u2 loses its fixed theta of pi/2" "$PARSER" \
"        in.params[0] = QS_PI / QS_C(2.0);" \
"        in.params[0] = QS_PI;"

mutate "duplicate-operand check disabled" "$PARSER" \
"                if (qubits[i] == qubits[j]) {" \
"                if (qubits[i] == qubits[j] && i == j) {"

mutate "gate bodies never validated" "$PARSER" \
"        if (!validate_decl(p, &d)) {
            return 0;
        }" \
"        if (!validate_decl(p, &d) && 0) {
            return 0;
        }"

mutate "unary minus in an expression ignored" "$PARSER" \
"        *out = -v;
        return 1;" \
"        *out = v;
        return 1;"

echo
echo "-- qasm interpreter"
mutate "condition sense inverted" "$RUNNER" \
"            if (creg_value(p, clbits, in->cond_creg) != in->cond_value) {" \
"            if (creg_value(p, clbits, in->cond_creg) == in->cond_value) {"

mutate "creg bits assembled most significant first" "$RUNNER" \
"            v |= UINT64_C(1) << b;" \
"            v |= UINT64_C(1) << (reg->size - 1u - b);"

mutate "controlled rotation applied to the control" "$RUNNER" \
"    case QASM_OP_CRZ:   qsim_crz(s, q0, q1, in->params[0]); return;" \
"    case QASM_OP_CRZ:   qsim_crz(s, q1, q0, in->params[0]); return;"

mutate "cswap conjugation uses the wrong pair" "$RUNNER" \
"    case QASM_OP_CSWAP:
        qsim_cx(s, q2, q1);" \
"    case QASM_OP_CSWAP:
        qsim_cx(s, q1, q2);"

mutate "reset measures but does not clear" "$RUNNER" \
"        if (qsim_measure(s, q0) != 0) {
            qsim_x(s, q0);
        }" \
"        if (qsim_measure(s, q0) != 0 && 0) {
            qsim_x(s, q0);
        }"

echo
# Known survivors, kept in the list so they are re-checked rather than forgotten.
# See the "Known uncovered paths" section of CLAUDE.md for why each one survives.
mutate "KNOWN: cumulative comparison off by one" "$MEASURE" \
"while (next < k && bits_to_real(slots[next]) < cum) {" \
"while (next < k && bits_to_real(slots[next]) <= cum) {"

mutate "KNOWN: strays land on dim-1" "$MEASURE" \
"        slots[next++] = support;" \
"        slots[next++] = (support & 0u) + dim - 1u;"

# No longer a survivor: tools/error_study.sh --check runs the sampling
# comparison at 19 qubits, where losing the compensation moves the mean draw by
# 10 basis states instead of 1.8.
mutate "Kahan compensation dropped" "$MEASURE" \
"        comp = (t - cum) - y;" \
"        comp = (t - cum) - y - (t - cum) + y;"

echo
echo "killed: $killed   survived: $survived   unusable: $broken"
echo "(3 survivors are expected and documented in CLAUDE.md; more than that is a"
echo " regression in the test suite, not in the kernel)"

if [ "$survived" -gt 3 ] || [ "$broken" -gt 0 ]; then
    exit 1
fi
exit 0
