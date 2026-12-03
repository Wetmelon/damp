#!/bin/sh
# Disassembly of one source for an ARM Cortex-M core, for checks/cycle_guesser.py and the codegen
# budget (tools/codegen_budget.py). Without its compiler it writes a "skipped" file and passes.
#
# Usage (tup, CWD = the Tupfile's directory):
#   sh <tools>/arm_asm_dump.sh [--cxx <clang++>] [--mangled] <source.cpp> <out.asm> [compile flags...]
#
# arm-none-eabi-g++ compiles by default. With --cxx, that clang++ (19 or newer, the oldest AGENTS.md
# supports) compiles for arm-none-eabi, on arm-none-eabi-g++'s libstdc++ and newlib headers for the
# same core (its multilib, from the -m flags), so both compilers read the same library;
# arm-none-eabi-g++ must be on PATH for that too. arm-none-eabi-objdump disassembles either.
# --mangled keeps the symbols mangled: objdump -C can demangle a function's label and a call to it
# differently (a requires-clause, a generic lambda), and the call graph matches them by name.
# With --cxx or --mangled, the first line names the compiler and its version.
set -e

CXX=
MANGLED=
while :; do
    case "$1" in
        --cxx)
            CXX=$2
            shift 2
            ;;
        --mangled)
            MANGLED=yes
            shift
            ;;
        *) break ;;
    esac
done
SRC=$1
OUT=$2
shift 2

skip() {
    echo "skipped: $1" >"$OUT"
    exit 0
}

command -v arm-none-eabi-g++ >/dev/null 2>&1 || skip "no arm-none-eabi-g++ on PATH"

obj="${OUT%.asm}.o"
if [ -z "$CXX" ]; then
    compiler="arm-none-eabi-g++ $(arm-none-eabi-g++ -dumpfullversion)"
    arm-none-eabi-g++ -c "$SRC" "$@" -o "$obj"
else
    command -v "$CXX" >/dev/null 2>&1 || skip "no $CXX"
    version=$("$CXX" -dumpversion 2>/dev/null || true)
    major=${version%%.*}
    case "$major" in
        '' | *[!0-9]*) skip "$CXX's version is unknown" ;;
    esac
    [ "$major" -ge 19 ] || skip "$CXX is clang $version, older than 19"
    compiler="clang $version"
    # arm-none-eabi-g++'s header search for this core, but its own builtin headers: clang keeps
    # its own (-nostdlibinc drops only the system directories). Through a response file, so a
    # directory with a space in its name stays one argument.
    arch=
    for flag in "$@"; do
        case "$flag" in
            -mcpu=* | -mfpu=* | -mfloat-abi=* | -mthumb | -march=*) arch="$arch $flag" ;;
        esac
    done
    rsp="${OUT%.asm}.rsp"
    # shellcheck disable=SC2086 # the -m flags, one word each
    echo | arm-none-eabi-g++ $arch -x c++ -E -v - 2>&1 |
        sed -n '/#include <...> search starts here/,/End of search list/p' |
        grep '^ ' | grep -v '/lib/gcc/arm-none-eabi/[^/]*/include' |
        sed 's/^ \(.*\)$/-isystem "\1"/' >"$rsp"
    "$CXX" --target=arm-none-eabi -nostdlibinc "@$rsp" -c "$SRC" "$@" -o "$obj"
    rm -f "$rsp"
fi

if [ -n "$MANGLED" ]; then
    echo "compiler: $compiler" >"$OUT"
    arm-none-eabi-objdump -dr "$obj" >>"$OUT"
elif [ -n "$CXX" ]; then
    echo "compiler: $compiler" >"$OUT"
    arm-none-eabi-objdump -drC "$obj" >>"$OUT"
else
    arm-none-eabi-objdump -drC "$obj" >"$OUT"
fi
rm -f "$obj"
