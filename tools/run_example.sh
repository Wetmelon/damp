#!/bin/sh
# Run one example binary, then write a tup stamp.
# Usage (CWD = examples/ or checks/ as set by tup):
#   sh ../tools/run_example.sh <exe> <stamp> [skip-empty]
#
# Portable: Linux / macOS / Windows+MSYS/Git-Bash. No Python, no .bat.
set -e

if [ "$#" -lt 2 ] || [ "$#" -gt 3 ]; then
    echo "usage: run_example.sh <exe> <stamp> [skip-empty]" >&2
    exit 2
fi

exe=$1
stamp=$2

if [ ! -f "$exe" ]; then
    echo "run_example: missing $exe" >&2
    exit 1
fi

base=$(basename "$exe")
mkdir -p "$(dirname "$stamp")"

# With skip-empty (a clang build), an empty exe is one tools/clang_cxx.sh skipped: a "skipped" stamp,
# which make names on its last lines. Its size through a read, not test -s, as clang_cxx.sh does.
# Without it, an empty exe fails: sh would run it as an empty script, and pass.
if [ "$(wc -c <"$exe")" -eq 0 ]; then
    if [ "${3:-}" = skip-empty ]; then
        echo "skipped: no clang++ 19+ on PATH, or none that links -flto" >"$stamp"
        exit 0
    fi
    echo "run_example: $exe is empty" >&2
    exit 1
fi

echo "=== $base ==="

# Run once, stderr shown, and exit with the example's status when it fails. A relative path
# (build/foo.exe, as tup passes it) runs from the CWD, never looked up on PATH; an absolute one,
# Unix or a Windows drive, as given. On Windows, .exe is fine under sh.
case $exe in
    /* | [A-Za-z]:*) run=$exe ;;
    *) run=./$exe ;;
esac
status=0
"$run" || status=$?
if [ "$status" -ne 0 ]; then
    echo "run_example: $base exited with $status" >&2
    exit "$status"
fi

echo ok >"$stamp"
