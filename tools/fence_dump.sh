#!/bin/sh
# g++'s last RTL dump of one source, for tools/fence_check.py. Without the compiler it writes a
# "skipped" file and passes.
#
# Usage (tup, CWD = checks/): sh ../tools/fence_dump.sh <g++> <out.rtl> <source.cpp> [compile flags...]
set -e

CXX=$1
OUT=$2
shift 2

command -v "$CXX" >/dev/null 2>&1 || {
    echo "skipped: no $CXX on PATH" >"$OUT"
    exit 0
}
sh "$(dirname "$0")/no_abi_note.sh" "$CXX" "$@" -S -fdump-rtl-final="$OUT" -o "${OUT%.rtl}.s"
rm -f "${OUT%.rtl}.s"
