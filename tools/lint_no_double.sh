#!/usr/bin/env bash
#
# lint_no_double.sh - source-level guard against double precision in the kernel.
#
# Layer 2 of the three-layer defence described in CLAUDE.md. The compiler flags
# (-Werror=double-promotion, -Werror=float-conversion) catch implicit widening
# but say nothing about a hand-written `double x = 1.0;`, which is the case that
# actually costs throughput on a single-precision FPU. This catches the spelling.
# The conclusive check is layer 3, `nm` on the target objects for __adddf3 and
# friends, and it only exists once we build with riscv32-esp-elf-gcc.
#
# Comments are stripped before matching, so prose may discuss double precision
# freely. A line of real code that must contain the token needs an explicit
# marker comment:
#
#     typedef double qs_real; /* qsim-lint: allow-double */
#
# Usage: lint_no_double.sh <dir> [<dir>...]
# Exit status: 0 clean, 1 violations found, 2 usage error.

set -uo pipefail

if [ "$#" -lt 1 ]; then
    echo "usage: $0 <dir> [<dir>...]" >&2
    exit 2
fi

marker='qsim-lint: allow-double'

# Blanks allow-listed lines, then removes // and /* */ comments while preserving
# line numbering, so grep -n reports the position in the original file.
strip_comments() {
    awk -v marker="$marker" '
    BEGIN { inblk = 0 }
    {
        if (inblk == 0 && index($0, marker) > 0) { print ""; next }
        line = $0; out = ""; i = 1; n = length(line)
        while (i <= n) {
            two = substr(line, i, 2)
            if (inblk) {
                if (two == "*/") { inblk = 0; i += 2 } else { i++ }
            } else if (two == "/*") {
                inblk = 1; i += 2
            } else if (two == "//") {
                i = n + 1
            } else {
                out = out substr(line, i, 1); i++
            }
        }
        print out
    }' "$1"
}

violations=0

# $1 file, $2 extended regex, $3 message
check() {
    local file="$1" pattern="$2" message="$3" hits
    hits=$(strip_comments "$file" | grep -nE "$pattern" || true)
    if [ -n "$hits" ]; then
        while IFS= read -r hit; do
            echo "$file:${hit%%:*}: $message" >&2
            echo "    ${hit#*:}" >&2
            violations=$((violations + 1))
        done <<< "$hits"
    fi
}

# Word boundary without \b, which BSD grep does not honour in -E.
nb='[^_[:alnum:]]'
word() { printf '(^|%s)%s(%s|$)' "$nb" "$1" "$nb"; }
call() { printf '(^|%s)(%s)[[:space:]]*\\(' "$nb" "$1"; }

libm_double='sqrt|sin|cos|tan|exp|log|log2|log10|pow|fabs|atan|atan2|asin|acos|hypot|fmod|floor|ceil|round|trunc'
allocators='malloc|calloc|realloc|aligned_alloc|alloca|free'

for dir in "$@"; do
    if [ ! -d "$dir" ]; then
        echo "$0: not a directory: $dir" >&2
        exit 2
    fi

    while IFS= read -r file; do
        check "$file" "$(word double)" \
            "double is forbidden in the kernel (see CLAUDE.md)"
        check "$file" "$(word 'long[[:space:]]+double')" \
            "long double is forbidden in the kernel"
        check "$file" "$(call "$libm_double")" \
            "double-precision libm call; use the QS_* macros from qsim_real.h"
        check "$file" "$(word '_Complex')" \
            "complex.h is forbidden; amplitudes are two separate qs_real arrays"
        check "$file" 'include[[:space:]]*<complex\.h>' \
            "complex.h is forbidden; amplitudes are two separate qs_real arrays"

        # Design constraint 3: the gate loop never touches the heap.
        case "$file" in
        *qsim_gates.c | *qsim_measure.c)
            check "$file" "$(call "$allocators")" \
                "no dynamic allocation outside qsim_state.c"
            ;;
        esac
    done < <(find "$dir" -type f \( -name '*.c' -o -name '*.h' \) | sort)
done

if [ "$violations" -ne 0 ]; then
    echo "lint_no_double: $violations violation(s)" >&2
    exit 1
fi

echo "lint_no_double: clean"
exit 0
