#!/bin/sh
# Pay only for what you use (#221): compile checks/pay_for_use.cpp for a Cortex-M7 and fail when a
# bare tick is not strictly smaller than the same tick with an option added. Each tick is
# pfu__<family>__<option>__<spelling>; its bare twin is pfu__<family>__bare__<spelling>. The stamp
# lists every tick's size in bytes. Without arm-none-eabi-g++ on PATH it writes a "skipped" stamp and
# passes, as tools/arm_asm_dump.sh does.
#
# Usage (tup, CWD = checks/):
#   sh ../tools/pay_for_use_check.sh <source.cpp> <out.ok> [compile flags...]
set -e

SRC=$1
OUT=$2
shift 2

if ! command -v arm-none-eabi-g++ >/dev/null 2>&1; then
    echo "skipped: no arm-none-eabi-g++ on PATH" >"$OUT"
    exit 0
fi

obj="${OUT%.ok}-sizes.o"
sizes="${OUT%.ok}-sizes.txt"
arm-none-eabi-g++ -c "$SRC" "$@" -o "$obj"
arm-none-eabi-nm -S -t d "$obj" >"$sizes"
rm -f "$obj"

# Sizes by name, then each option against its bare twin. awk exits 1 on the first that is not larger.
if awk '
    $4 ~ /^pfu__/ { size[$4] = $2 + 0 }
    END {
        bad = 0
        for (name in size) {
            n = split(name, part, "__")
            if (n != 4 || part[3] == "bare") {
                continue
            }
            twin = "pfu__" part[2] "__bare__" part[4]
            if (!(twin in size)) {
                printf("pay_for_use: %s has no bare twin %s\n", name, twin) > "/dev/stderr"
                bad = 1
                continue
            }
            if (size[twin] >= size[name]) {
                printf("pay_for_use: FAIL: %s is %d bytes, not more than its bare twin %s, %d: the option left out still costs code\n", name, size[name], twin, size[twin]) > "/dev/stderr"
                bad = 1
            }
        }
        exit bad
    }' "$sizes"; then
    awk '$4 ~ /^pfu__/ { printf("%-40s %6d\n", $4, $2 + 0) }' "$sizes" | sort >"$OUT"
    rm -f "$sizes"
else
    rm -f "$sizes"
    exit 1
fi
