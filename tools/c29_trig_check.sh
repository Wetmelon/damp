#!/bin/sh
# The C29 math backend (damp/math/c29_backend.hpp) puts a control tick on the CPU's trig instructions
# and calls no library function (#489): checks/c29/foc_tick.cpp, compiled by c29clang to assembly.
#
# Usage (any CWD, the stamp relative to the repository's root):
#   sh tools/c29_trig_check.sh <c29clang> <stamp>
#
# The driver is CONFIG_TI_C29_CLANG in tup.config. Without it the check writes a "skipped" stamp and
# passes.
set -e

CXX=$1
OUT=$2

cd "$(dirname "$0")/.."
mkdir -p "$(dirname "$OUT")"

if ! command -v "$CXX" >/dev/null 2>&1; then
    echo "skipped: no c29clang (CONFIG_TI_C29_CLANG in tup.config)" >"$OUT"
    exit 0
fi

# The body of one function
body() {
    printf '%s\n' "$asm" | sed -n "/^$1:/,/^\.Lfunc_end/p"
}

# expect <function> <instruction>...: it has each instruction and no call
expect() {
    fn=$1
    shift
    text=$(body "$fn")
    for op in "$@"; do
        if ! printf '%s\n' "$text" | grep -qw "$op"; then
            echo "c29-trig-check FAILED: $fn has no $op ($flags)" >&2
            exit 1
        fi
    done
    if printf '%s\n' "$text" | grep -w 'CALLD\{0,1\}' >&2; then
        echo "c29-trig-check FAILED: $fn calls a function ($flags)" >&2
        exit 1
    fi
}

# expect_no_divide <function>: it calls no software divide, which c29clang makes of every / without fast-math
expect_no_divide() {
    if body "$1" | grep -w '__divsf3' >&2; then
        echo "c29-trig-check FAILED: $1 divides in software ($flags)" >&2
        exit 1
    fi
}

# With fast-math, as firmware is built, and without: the compiler turns other <cmath> calls into its
# own fast routines with it, fmodf into an inexact one.
for flags in -O2 "-O2 -ffast-math"; do
    # shellcheck disable=SC2086 # the flags are words
    asm=$("$CXX" -std=c++20 $flags -mcpu=c29.c0 -mfpu=f32 -fno-exceptions -fno-rtti -Werror -Ichecks/c29 -Iinc -S checks/c29/foc_tick.cpp -o -)

    expect current_tick PUSINF PUCOSF
    expect turn_current_tick PUSINF PUCOSF
    expect phase_tick PUSINF PUCOSF
    expect emf_tick QUADF DIVF PUATANF SQRTF
    expect one_tan PUSINF PUCOSF DIVF
    expect one_asin SQRTF QUADF DIVF PUATANF
    expect one_acos SQRTF QUADF DIVF PUATANF
    expect one_abs ABSF
    expect one_log LOG2F
    expect one_log10 LOG2F
    expect one_exp IEXP2F DIVF
    expect one_floor FRACF
    expect one_ceil FRACF
    expect one_fmod DIVF FRACF
    expect_no_divide one_wrap_pi
    expect_no_divide one_wrap_turn
done

echo "ok" >"$OUT"
