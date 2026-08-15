#!/usr/bin/env bash
#
# qcl_coverage.sh - run somebody else's QCL through this parser and count.
#
# A language implementation that has only ever seen its own tests knows nothing
# about the language it claims to implement. This points the parser at a
# directory of .qcl files - Bernhard Oemer's own library is the one that matters
# - and prints what parses, what runs, and where the first thing it does not
# understand is.
#
# Usage:
#   tools/qcl_coverage.sh [directory] [build-dir]
#
# The default directory is ../QCL/qcl-0.6.7/lib, which is where the reference
# distribution unpacks. Exits 77 - a skip for ctest - when it is not there,
# since it is somebody else's source and not part of this repository.

set -uo pipefail

ROOT=$(cd "$(dirname "$0")/.." && pwd)
LIB=${1:-}
if [ -z "$LIB" ]; then LIB=$ROOT/../QCL/qcl-0.6.7/lib; fi
BUILD=${2:-$ROOT/build}
CHECK=$BUILD/qcl_check

if [ ! -x "$CHECK" ]; then
    echo "$0: build qcl_check first (looked in $BUILD)" >&2
    exit 2
fi
if [ ! -d "$LIB" ]; then
    echo "qcl_coverage: $LIB is not there, skipping"
    echo "  it is Oemer's QCL distribution, unpacked next to this repository"
    exit 77
fi

files=$(find "$LIB" -name '*.qcl' | sort)
if [ -z "$files" ]; then
    echo "qcl_coverage: no .qcl files in $LIB" >&2
    exit 2
fi

total=$(printf '%s\n' "$files" | wc -l | tr -d ' ')

echo "qcl_coverage: $LIB"
echo

# One invocation with every file, so the counting happens here rather than in a
# subshell of a pipeline - where it would be lost, which it was.
report=$("$CHECK" --quiet $files)
printf '%s\n' "$report" | sed 's/^/  /'

parsed=$(printf '%s\n' "$report" | grep -c "parses")
ran=$("$CHECK" --run --quiet $files 2>/dev/null | grep -c "runs")

echo
echo "  $parsed of $total parse, $ran of them also run"

# The measure is a report rather than a pass or fail: what is missing is
# documented in CLAUDE.md, and a file that stops parsing after a change to the
# grammar is what this is for.
exit 0
