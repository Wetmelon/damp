#!/bin/sh
# Run one example binary, then write a tup stamp.
# Usage (CWD = examples/ or checks/ as set by tup):
#   sh ../tools/run_example.sh <exe> <stamp>
#
# Portable: Linux / macOS / Windows+MSYS/Git-Bash. No Python, no .bat.
set -e

if [ "$#" -ne 2 ]; then
    echo "usage: run_example.sh <exe> <stamp>" >&2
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

# An empty exe is a build tools/clang_cxx.sh skipped (no clang++ 19+ on PATH): a "skipped" stamp,
# which make names on its last lines. Its size through a read, not test -s, as clang_cxx.sh does.
if [ "$(wc -c <"$exe")" -eq 0 ]; then
    echo "skipped: no clang++ 19+ on PATH" >"$stamp"
    exit 0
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
