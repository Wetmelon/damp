#!/bin/sh
# The g++ floor (AGENTS.md, Toolchains: 13.3) compiles the tests of what users write that older
# g++ rejects, syntax only: a law deduced through LQR, LQI, LQG or LQGI, which g++ 11 and 12 do not
# deduce, and float designs whose constant evaluation bit-casts a float (damp::isfinite), which
# g++ 11 and 13.2 cannot always do. The build's own g++ is newer, so nothing else checks it (#415).
#
# Usage (tup, CWD = tests/):
#   sh ../tools/gcc_floor_check.sh <g++ driver> <stamp> <file.cpp> [compile flags...]
#
# The driver is CONFIG_GCC_FLOOR in tup.config (g++-13 on PATH without it). Without that driver,
# or when it is another version than the floor, the check writes a "skipped" stamp and passes, and
# make names it on its last lines.
set -e

GXX=$1
OUT=$2
SRC=$3
shift 3

FLOOR=13.3

mkdir -p "$(dirname "$OUT")"

if ! command -v "$GXX" >/dev/null 2>&1; then
    echo "skipped: no $GXX (CONFIG_GCC_FLOOR in tup.config names g++ $FLOOR)" >"$OUT"
    exit 0
fi
version=$("$GXX" -dumpfullversion 2>/dev/null || true)
case "$version" in
    "$FLOOR" | "$FLOOR".*) ;;
    *)
        echo "skipped: $GXX is g++ ${version:-of unknown version}, not the floor $FLOOR" >"$OUT"
        exit 0
        ;;
esac
if ! "$GXX" -std=c++20 -fsyntax-only "$@" "$SRC"; then
    echo "gcc-floor-check FAILED: $SRC does not compile with g++ $version, the oldest AGENTS.md supports" >&2
    exit 1
fi
echo "ok: g++ $version" >"$OUT"
