#!/bin/sh
# The target's compiler makes the design its reviewed report prints (#565): compile a source that
# compares law_crc of the design with REPORT_CRC, the checksum read from the committed report.
# Syntax only, since the design and its checksum are constants. Without arm-none-eabi-g++ on PATH it
# writes a "skipped" stamp and passes, as tools/pay_for_use_check.sh does.
#
# Usage (tup, CWD = checks/):
#   sh ../tools/target_crc_check.sh <source.cpp> <report.txt> <out.ok> [compile flags...]
set -e

SRC=$1
REPORT=$2
OUT=$3
shift 3

if ! command -v arm-none-eabi-g++ >/dev/null 2>&1; then
    echo "skipped: no arm-none-eabi-g++ on PATH" >"$OUT"
    exit 0
fi

crc=$(sed -n 's/^ *checksum: law_crc \(0x[0-9A-F]*\) over .*/\1/p' "$REPORT")
case "$crc" in
    0x????????) ;;
    *)
        echo "target_crc: FAIL: $REPORT does not hold one law_crc" >&2
        exit 1
        ;;
esac

if ! arm-none-eabi-g++ -fsyntax-only "$@" -DREPORT_CRC="${crc}u" "$SRC"; then
    echo "target_crc: FAIL: $SRC does not give the law_crc $crc of $REPORT with $(arm-none-eabi-g++ -dumpfullversion)" >&2
    exit 1
fi
echo "ok: $crc" >"$OUT"
