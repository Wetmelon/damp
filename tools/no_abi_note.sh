#!/bin/sh
# Runs a compile command of g++ for Arm, and fails where it prints a -Wpsabi note, which a user sees and our other builds turn
# off (#829): g++ notes each type of up to four floats with an empty [[no_unique_address]] member or an empty base, as
# std::pair has, that a function takes or returns by value.
#
# Usage: sh <tools>/no_abi_note.sh <g++ command...>
said=$("$@" -Wpsabi 2>&1) || {
    echo "$said" >&2
    exit 1
}
[ -z "$said" ] || echo "$said" >&2
case "$said" in
    *" in GCC 10.1"*)
        echo "no_abi_note: a user on Arm sees the note above: take and return the type by reference, return a plain struct, or give its empty member no size (detail::NoSize)" >&2
        exit 1
        ;;
esac
