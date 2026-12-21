#!/bin/sh
# A compile-time refusal's case (checks/refusals/, #108): the file must not compile, its errors must
# hold the text its first line names, and the same file with -DFIXED, the misuse corrected, must
# compile, so the case cannot pass on an unrelated error.
#
# Usage (tup, CWD = checks/ or clang-tests/):
#   sh ../tools/refusal_check.sh <c++ command> <stamp> <case.cpp> <flags...>
#   sh ../tools/refusal_check.sh --clang <g++ driver> <stamp> <case.cpp> <flags...>
#
# A case's first line is `// expect-error: <text>`, a part of the message the misuse must print. A
# second line `// only-on: clang` marks a misuse only clang refuses (a deduction it does not make,
# docs/known_limitations.md): another compiler must take the file both ways. --clang compiles with
# clang++ 19+ on PATH through tools/clang_cxx.sh, for make clang-tests; without it the stamp says
# "skipped" and the check passes, as the other clang checks do.

if [ "$1" = --clang ]; then
    GXX=$2
    shift 2
    major=$(clang++ -dumpversion 2>/dev/null | cut -d. -f1)
    case "$major" in
        '' | *[!0-9]*) major=0 ;;
    esac
    if [ "$major" -lt 19 ]; then
        echo "skipped (no clang++ 19+ on PATH)" >"$1"
        exit 0
    fi
    CC="sh $(dirname "$0")/clang_cxx.sh $GXX $1"
    clang=yes
else
    CC=$1
    shift
    case "$($CC --version 2>/dev/null | head -n 1)" in
        *clang*) clang=yes ;;
        *) clang= ;;
    esac
fi
STAMP=$1
CASE=$2
shift 2

fail() {
    echo "refusal_check: $CASE: $1" >&2
    # Its errors, else its first lines (a compile that passed, or a tool that failed to start).
    if printf '%s\n' "$2" | grep -q 'error'; then
        printf '%s\n' "$2" | grep 'error' | head -n 10 >&2
    elif [ -n "$2" ]; then
        printf '%s\n' "$2" | head -n 30 >&2
    fi
    exit 1
}

# The first two lines, without a CRLF checkout's carriage returns.
expect=$(head -n 1 "$CASE" | tr -d '\r' | sed -n 's,^// expect-error: ,,p')
only=$(head -n 2 "$CASE" | tail -n 1 | tr -d '\r' | sed -n 's,^// only-on: ,,p')
[ -n "$expect" ] || fail "its first line is not // expect-error: <text>"

# shellcheck disable=SC2086
if [ "$only" = clang ] && [ -z "$clang" ]; then
    out=$($CC -fsyntax-only "$@" "$CASE" 2>&1) || fail "a misuse only clang refuses does not compile here:" "$out"
else
    out=$($CC -fsyntax-only "$@" "$CASE" 2>&1) && fail "the misuse compiles"
    printf '%s\n' "$out" | grep -qF -- "$expect" || fail "the errors do not say \"$expect\":" "$out"
fi
# shellcheck disable=SC2086
out=$($CC -fsyntax-only -DFIXED "$@" "$CASE" 2>&1) || fail "the file with -DFIXED, the misuse corrected, does not compile:" "$out"
echo ok >"$STAMP"
