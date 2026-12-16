#!/usr/bin/env python3
"""The codegen budget of the reference ticks (#307).

checks/codegen/Tupfile.lua compiles each reference tick (checks/codegen/*.cpp) for a matrix of
compilers, optimization levels and Cortex-M cores, and disassembles it to
checks/codegen/build/<compiler>-<level>-<core>/<tick>.asm. release-checks/codegen/Tupfile.lua adds the
slower builds to its own build/: the ticks about an operating point, a soft-float Cortex-M3 and TI's
compilers, whose rows only --release compares (release_only()). This reads those dumps with
checks/cycle_guesser.py and records, for each tick and build:

  instr    the static instruction count: the tick and every function of its translation unit it
           calls, each once, whatever the compiler inlined or left out of line
  cycles   cycle_guesser's estimate, each call site expanding its callee. Static: a loop's body
           counts once, whatever its trip count
  vdiv     the VDIV instructions among them
  vsqrt    the VSQRT instructions among them
  calls    the library functions they call (memset, memcpy, __aeabi_*, sqrtf, ...)

and compares them with checks/codegen/budget.txt. It fails when a tick's instr or cycles grow past
the budget by more than MARGIN, when it gains a VDIV or a VSQRT, when it calls a library function
its row does not list, or when it calls a soft-float routine at all on a core with an FPU: these ticks
are float. Static counts do not move from run to run, so the margin only absorbs register allocation
shifting by an instruction or two. A change that moves a tick on purpose rewrites the table in the
same commit: `make codegen-budget` (this script with --write).

A compiler missing from the machine writes "skipped" dumps (tools/arm_asm_dump.sh): make reports it
on its last lines (SKIPPABLE in the Makefile). A compiler of another version than the table's is
not compared, and is reported the same way: its code is not the table's to judge. --write takes its
version and its rows.

Usage:
  py -3 tools/codegen_budget.py            check (make)
  py -3 tools/codegen_budget.py --release  check the release builds too (make codegen-release-check)
  py -3 tools/codegen_budget.py --write    rewrite the table (make codegen-budget)
"""

import argparse
import os
import re
import sys
from dataclasses import dataclass

sys.dont_write_bytecode = True  # no __pycache__ in checks/, which tup watches

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, os.path.join(ROOT, "checks"))
import cycle_guesser  # noqa: E402  (after the path)

BUILD = os.path.join(ROOT, "checks", "codegen", "build")
RELEASE_BUILD = os.path.join(ROOT, "release-checks", "codegen", "build")
TABLE = os.path.join(ROOT, "checks", "codegen", "budget.txt")
TABLE_NAME = "checks/codegen/budget.txt"

# Growth tolerated in instr and cycles, as a fraction of the budget. The counts are static, so the
# same compiler gives the same numbers every run (#307: two builds of the matrix are identical); a
# change elsewhere in a tick's translation unit can still shift its register allocation by an
# instruction or two. 2% passes that on every tick of the matrix and fails a VDIV put back in a
# loop, a closure left out of line or a lost unroll.
MARGIN = 0.02

# The roles of tup.config's compilers, as their builds are named, and what make calls them.
ROLES = {"gcc": "GCC", "clang19": "clang 19", "clang": "the newest clang", "tiarm": "TI's Arm clang", "c29": "TI's C29 clang"}
TI_ROLES = ("tiarm", "c29")
SOFT_CORE = "m3soft"  # the one core without an FPU: its ticks call the soft-float routines


def release_only(tick, build):
    """Whether only release-checks/codegen/Tupfile.lua builds this row, and not every make."""
    role, _, core = build.split("-")
    return role in TI_ROLES or core == SOFT_CORE or (tick.endswith("_point") and build != "gcc-O2-m7")


# Soft-float routines: the AEABI's and libgcc's float and double arithmetic, comparisons and
# conversions. A float tick on an FPU calls none (a double on a single-precision FPU is one).
SOFT_FLOAT = re.compile(
    r"^__aeabi_(?:[fd](?:add|sub|rsub|mul|div|neg|cmp\w*|2\w+)|[iu]l?2[fd]|l2[fd]|ul2[fd])$"
    r"|^__(?:add|sub|mul|div|neg|extend|trunc|fix|fixuns|float|floatun|cmp|eq|ne|lt|le|gt|ge|unord)[sdt]f\w*$"
)


@dataclass(frozen=True)
class Row:
    instr: int
    cycles: int
    vdiv: int
    vsqrt: int
    calls: tuple

    def cells(self):
        return [str(self.instr), str(self.cycles), str(self.vdiv), str(self.vsqrt), ",".join(self.calls) or "-"]


def read_dump(path):
    """(compiler, text, None) for a dump, (None, None, why) for a skipped one."""
    with open(path, encoding="utf-8", errors="replace") as f:
        text = f.read()
    first = text.split("\n", 1)[0]
    if first.startswith("skipped"):
        return None, None, first.split(":", 1)[-1].strip()
    if not first.startswith("compiler: "):
        sys.exit(f"codegen: {path} names no compiler on its first line: rebuild it (tup checks/codegen)")
    return first[len("compiler: "):].strip(), text, None


def tick_rows(text):
    """{tick: Row} for each tick__<name> of one dump."""
    funcs = cycle_guesser.parse_functions(text)
    incl = cycle_guesser.inclusive(funcs)
    rows = {}
    for name in funcs:
        if not name.startswith("tick__"):
            continue
        seen, external = cycle_guesser.reachable(funcs, name)
        rows[name[len("tick__"):]] = Row(
            instr=sum(funcs[f]["instr"] for f in seen),
            cycles=incl[name][0],
            vdiv=sum(funcs[f]["ops"]["vdiv"] for f in seen),
            vsqrt=sum(funcs[f]["ops"]["vsqrt"] for f in seen),
            calls=tuple(external),
        )
    return rows


def scan_build(release):
    """({role: compiler}, {role: why skipped}, {(tick, build): Row}) from the dumps, the release ones too with @p release."""
    compilers, skipped, rows = {}, {}, {}
    roots = [BUILD, RELEASE_BUILD] if release else [BUILD]
    for root, build in [(r, b) for r in roots if os.path.isdir(r) for b in sorted(os.listdir(r))]:
        role = build.split("-", 1)[0]
        directory = os.path.join(root, build)
        if role not in ROLES or not os.path.isdir(directory):
            continue
        for dump in sorted(os.listdir(directory)):
            if not dump.endswith(".asm"):
                continue
            compiler, text, why = read_dump(os.path.join(directory, dump))
            if why is not None:
                skipped.setdefault(role, why)
                continue
            if compilers.setdefault(role, compiler) != compiler:
                sys.exit(f"codegen: {build} holds dumps of {compilers[role]} and of {compiler}: rebuild it (tup checks/codegen)")
            found = tick_rows(text)
            if not found:
                sys.exit(f"codegen: {build}/{dump} has no tick__ function")
            for tick, row in found.items():
                rows[(tick, build)] = row
    return compilers, skipped, rows


def read_table():
    """({role: compiler}, {(tick, build): Row}) from budget.txt (empty without one)."""
    compilers, rows = {}, {}
    if not os.path.exists(TABLE):
        return compilers, rows
    with open(TABLE, encoding="utf-8") as f:
        for number, line in enumerate(f, 1):
            line = line.strip()
            if not line or line.startswith("#"):
                continue
            words = line.split()
            if words[0] == "compiler" and len(words) >= 3:
                compilers[words[1]] = " ".join(words[2:])
                continue
            if len(words) != 7:
                sys.exit(f"codegen: {TABLE_NAME}:{number}: a row is tick, build, instr, cycles, vdiv, vsqrt and calls")
            calls = () if words[6] == "-" else tuple(words[6].split(","))
            rows[(words[0], words[1])] = Row(int(words[2]), int(words[3]), int(words[4]), int(words[5]), calls)
    return compilers, rows


def write_table(compilers, rows):
    header = [
        "# The codegen budget of the reference ticks in checks/codegen/ (#307), one row per tick and build.",
        "# tools/codegen_budget.py checks the build against it under make, and make codegen-budget",
        "# rewrites it: a change that moves a tick on purpose commits the new rows with it.",
        "#",
        "# A build is <compiler>-<level>-<core>. Per tick:",
        "#   instr   static instructions: the tick and every function of its TU it calls, each once",
        "#   cycles  checks/cycle_guesser.py's estimate, each call site expanding its callee; a loop's",
        "#           body counts once",
        "#   vdiv    VDIV instructions, vsqrt VSQRT instructions, among instr",
        "#   calls   the library functions it calls (- for none)",
        "# On a C29 a cycle is an instruction packet, with no stall or memory wait, and vdiv and vsqrt are",
        "# DIVF and SQRTF. m3soft is a Cortex-M3 without an FPU: its arithmetic is in the calls, which the",
        "# counts leave out. make codegen-release-check alone builds it, r5f, c29 and a point tick's other builds.",
        "# make fails when instr or cycles grow past the row by more than "
        + f"{round(MARGIN * 100)}%, or the tick gains a VDIV,",
        "# a VSQRT or a call, or calls a soft-float routine on a core with an FPU.",
        "",
    ]
    lines = header + [f"compiler {role:<8} {compilers[role]}" for role in ROLES if role in compilers] + [""]
    table = [["# tick", "build", "instr", "cycles", "vdiv", "vsqrt", "calls"]]
    table += [[tick, build] + row.cells() for (tick, build), row in sorted(rows.items())]
    widths = [max(len(r[i]) for r in table) for i in range(6)]
    for r in table:
        left = f"{r[0]:<{widths[0]}}  {r[1]:<{widths[1]}}"
        nums = "  ".join(f"{r[i]:>{widths[i]}}" for i in range(2, 6))
        lines.append(f"{left}  {nums}  {r[6]}")
    with open(TABLE, "w", encoding="utf-8", newline="\n") as f:
        f.write("\n".join(lines) + "\n")


def soft_float_failures(rows):
    out = []
    for (tick, build), row in sorted(rows.items()):
        soft = [c for c in row.calls if SOFT_FLOAT.match(c)]
        if soft and not build.endswith(SOFT_CORE):
            out.append(f"codegen: FAIL: {tick} on {build} calls soft-float {', '.join(soft)}: a float tick on an FPU calls none")
    return out


def compare(budget, row, tick, build):
    """The failures of one tick against its row, and whether it is under the row by more than the margin."""
    fails = []
    for what in ("instr", "cycles"):
        have, allowed = getattr(row, what), getattr(budget, what)
        if have > allowed * (1 + MARGIN):
            fails.append(f"{what} {have}, over its budget {allowed} by {100 * (have - allowed) / allowed:.1f}%")
    for what in ("vdiv", "vsqrt"):
        have, allowed = getattr(row, what), getattr(budget, what)
        if have > allowed:
            fails.append(f"{have} {what.upper()}, its budget {allowed}")
    new_calls = [c for c in row.calls if c not in budget.calls]
    if new_calls:
        fails.append(f"calls {', '.join(new_calls)}, which its row does not list")
    under = row.instr < budget.instr * (1 - MARGIN) or row.cycles < budget.cycles * (1 - MARGIN)
    return [f"codegen: FAIL: {tick} on {build}: {f}" for f in fails], under


def check(release):
    built_compilers, skipped, built = scan_build(release)
    table_compilers, budget = read_table()
    failures = soft_float_failures(built)
    notes = []
    compared = set()
    for role in ROLES:
        if role in skipped or role not in built_compilers:
            if release and role in TI_ROLES:
                notes.append(f"make: the codegen budget on {ROLES[role]} did not run (skipped: {skipped.get(role, 'not built')})")
            continue  # make's report_skips names the others (SKIPPABLE)
        if table_compilers.get(role) != built_compilers[role]:
            if role in table_compilers:
                why = f"{built_compilers[role]} is not {TABLE_NAME}'s {table_compilers[role]}"
            else:
                why = f"{TABLE_NAME} has no rows of {built_compilers[role]}"
            notes.append(f"make: the codegen budget on {ROLES[role]} did not run (skipped: {why}; make codegen-budget takes it)")
            continue
        compared.add(role)
    under = []
    for (tick, build), row in sorted(built.items()):
        if build.split("-", 1)[0] not in compared:
            continue
        if (tick, build) not in budget:
            failures.append(f"codegen: FAIL: {tick} on {build} has no row in {TABLE_NAME}")
            continue
        fails, is_under = compare(budget[(tick, build)], row, tick, build)
        failures += fails
        if is_under:
            under.append(f"{tick} on {build}")
    for tick, build in sorted(budget):
        if build.split("-", 1)[0] in compared and (tick, build) not in built and (release or not release_only(tick, build)):
            failures.append(f"codegen: FAIL: {TABLE_NAME} has a row for {tick} on {build}, which the build no longer makes")
    for line in failures:
        print(line, file=sys.stderr)
    if failures:
        print(f"codegen: a change that moves a tick on purpose updates {TABLE_NAME} in the same commit: make codegen-budget",
              file=sys.stderr)
        return 1
    if under:
        print(f"codegen: {len(under)} tick builds are under their budget by more than {round(MARGIN * 100)}% "
              f"(first {under[0]}): make codegen-budget locks the gain in")
    for line in notes:
        print(line)
    return 1 if notes and os.environ.get("STRICT") else 0  # make STRICT=1: a skipped check fails


def write():
    if not os.path.isdir(RELEASE_BUILD):
        sys.exit("codegen: the release builds' rows are not built: make codegen-budget builds them")
    built_compilers, skipped, built = scan_build(release=True)
    table_compilers, budget = read_table()
    failures = soft_float_failures(built)
    if failures:
        for line in failures:
            print(line, file=sys.stderr)
        return 1
    # A compiler not built here keeps its rows and its version: one machine without clang 19
    # rewrites the others' rows and leaves those be.
    compilers = {r: v for r, v in table_compilers.items() if r not in built_compilers}
    compilers.update(built_compilers)
    rows = {k: v for k, v in budget.items() if k[1].split("-", 1)[0] not in built_compilers}
    rows.update(built)
    write_table(compilers, rows)
    kept = sorted(set(table_compilers) - set(built_compilers))
    print(f"codegen: wrote {TABLE_NAME}: {len(built)} rows from the build"
          + (f", the rows of {', '.join(kept)} kept ({'; '.join(skipped.get(r, 'not built') for r in kept)})" if kept else ""))
    return 0


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n", 1)[0])
    parser.add_argument("--write", action="store_true", help="rewrite the table from the build")
    parser.add_argument("--release", action="store_true", help="check release-checks/codegen's builds too")
    args = parser.parse_args()
    return write() if args.write else check(args.release)


if __name__ == "__main__":
    sys.exit(main())
