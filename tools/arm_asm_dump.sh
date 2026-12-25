#!/bin/sh
# Disassembly of one source for an ARM Cortex-M core, for checks/cycle_guesser.py and the codegen
# budget (tools/codegen_budget.py), or the compiler's own assembly, for the estimate fence
# (tools/fence_check.py). Without its compiler it writes a "skipped" file and passes.
#
# Usage (tup, CWD = the Tupfile's directory):
#   sh <tools>/arm_asm_dump.sh [--cxx <clang++> | --ti <driver>] [--mangled | --asm] <source.cpp> <out.asm> [compile flags...]
#
# arm-none-eabi-g++ compiles by default. With --cxx, that clang++ (19 or newer, the oldest AGENTS.md
# supports) compiles for arm-none-eabi, on arm-none-eabi-g++'s libstdc++ and newlib headers for the
# same core (its multilib, from the -m flags), so both compilers read the same library;
# arm-none-eabi-g++ must be on PATH for that too. arm-none-eabi-objdump disassembles either.
# With --ti, TI's own compiler (tiarmclang for a Cortex-R5F, c29clang for a C29) compiles with its own
# libraries, and the objdump beside it disassembles.
# --mangled keeps the symbols mangled: objdump -C can demangle a function's label and a call to it
# differently (a requires-clause, a generic lambda), and the call graph matches them by name.
# With --cxx, --ti or --mangled, the first line names the compiler and its version.
# --asm writes the compiler's assembly with line numbers and disassembles nothing: an empty asm
# leaves no trace in the object.
set -e

CXX=
TI=
OBJDUMP=arm-none-eabi-objdump
MANGLED=
ASM=
while :; do
    case "$1" in
        --cxx)
            CXX=$2
            shift 2
            ;;
        --ti)
            TI=$2
            shift 2
            ;;
        --mangled)
            MANGLED=yes
            shift
            ;;
        --asm)
            ASM=yes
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

if [ -n "$ASM" ]; then
    obj=$OUT
    set -- "$@" -gline-tables-only -S
else
    obj="${OUT%.asm}.o"
    set -- "$@" -c
fi
if [ -n "$TI" ]; then
    TI=$(command -v "$TI" 2>/dev/null) || skip "no TI compiler (CONFIG_TI_ARM_CLANG and CONFIG_TI_C29_CLANG in tup.config)"
    compiler=$("$TI" --version | sed -n '1s/\r*$//p')
    OBJDUMP=$(echo "$TI" | sed 's/clang\(\.exe\)*$/objdump/')
    "$TI" "$SRC" "$@" -o "$obj"
elif ! command -v arm-none-eabi-g++ >/dev/null 2>&1; then
    skip "no arm-none-eabi-g++ on PATH"
elif [ -z "$CXX" ]; then
    compiler="arm-none-eabi-g++ $(arm-none-eabi-g++ -dumpfullversion)"
    # Our other builds have -Wno-psabi, and a user's does not (#829): g++ notes each type of up to four floats with an empty
    # [[no_unique_address]] member or an empty base, as std::pair has, that a function takes or returns by value.
    said=$(arm-none-eabi-g++ "$SRC" "$@" -Wpsabi -o "$obj" 2>&1) || {
        echo "$said" >&2
        exit 1
    }
    [ -z "$said" ] || echo "$said" >&2
    case "$said" in
        *" in GCC 10.1"*)
            echo "arm_asm_dump: a user on Arm sees the note above: take and return the type by reference, or give its empty member no size (detail::NoSize)" >&2
            exit 1
            ;;
    esac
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
    rsp="${OUT%.*}.rsp"
    # shellcheck disable=SC2086 # the -m flags, one word each
    echo | arm-none-eabi-g++ $arch -x c++ -E -v - 2>&1 |
        sed -n '/#include <...> search starts here/,/End of search list/p' |
        grep '^ ' | grep -v '/lib/gcc/arm-none-eabi/[^/]*/include' |
        sed 's/^ \(.*\)$/-isystem "\1"/' >"$rsp"
    "$CXX" --target=arm-none-eabi -nostdlibinc "@$rsp" "$SRC" "$@" -o "$obj"
    rm -f "$rsp"
fi
if [ -n "$ASM" ]; then
    exit 0
fi

if [ -n "$MANGLED" ]; then
    echo "compiler: $compiler" >"$OUT"
    "$OBJDUMP" -dr "$obj" >>"$OUT"
elif [ -n "$CXX$TI" ]; then
    echo "compiler: $compiler" >"$OUT"
    "$OBJDUMP" -drC "$obj" >>"$OUT"
else
    "$OBJDUMP" -drC "$obj" >"$OUT"
fi
rm -f "$obj"
