#!/usr/bin/env python3
"""The estimate fence is in the generated code of every runtime that needs it (#174, #333).

detail::EstimateFence (estimation/detail/estimate.hpp) keeps a filter's innovation and its correction on one stored
estimate. Under -ffast-math g++ 14 and 15 once carried two, and the one the readings did not correct
diverged (#174). The code has changed since, and no loop tried on today's compilers diverges without
the fence, so no test of behavior would notice it going missing. This reads the assembly instead.

checks/fence/fence.cpp holds one update of each runtime that fences its estimate, tick__<name>,
which tup compiles at -O3 -ffast-math for x86-64-v3 and for a Cortex-M7, with g++ and clang++ each
(checks/Tupfile.lua), and with TI's compilers for a Cortex-R5F and a C29
(release-checks/codegen/Tupfile.lua, make codegen-release-check). The fence is an empty asm, which
leaves no trace in g++'s assembly, so g++'s is read from its last RTL dump (-fdump-rtl-final), where
the asm names the line it came from; clang, TI's compilers included, marks it in the assembly, after
the .loc of that line (-gline-tables-only).

A tick may run more than one fenced update (an INS update on the ErrorStateKalmanFilter's, a PLL on
its SOGI's), so its name says how many, tick__<name>__<count>, and none says one. The check fails for a
tick that reaches another number of different updates' fences, itself or in the functions it calls
(#610). It counts the updates, not the asms, which the compiler may copy (an unrolled loop, a SOGI per
axis) or leave in a function two ticks share:
  - clang's .loc lists the calls the asm was inlined through: the first line outside estimate.hpp is
    the update's. With none, correct_estimate was left out of line, and its symbol names the update.
    A detail::formed (a tick about an operating point) counts as one too; no tick here has any.
    clang 19's .loc lists no calls, so its ticks are asked for one fence, not their count, which this
    names as a skip.
  - g++'s dump names the asm's own line alone, so fence.cpp has the fence take a number for its update
    as an operand that no instruction reads (DAMP_FENCE_SITE). Only fence.cpp defines it: in a
    user's build the marker could keep g++ from folding two functions that are otherwise the same.

A compiler missing from the machine leaves an empty or "skipped" dump, which this names and passes.

Usage:
  py -3 tools/fence_check.py                  the dumps of checks/build (make)
  py -3 tools/fence_check.py <.rtl | .s> ...  those (make codegen-release-check: TI's)
"""

import glob
import os
import re
import sys

BUILD = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "checks", "build")
HEADER = "estimation/detail/estimate.hpp"
TICK_COUNT = re.compile(r"__(\d+)$")

# g++'s RTL: ";; Function name (mangled, funcdef_no=…", an asm "(asm_operands/v:TI ("") ("=m") 0 [", its
# update's number on the next line, "(const_int 434272537 [0x19e27919])", then an operand
# "(asm_input:TI ("m") …/estimate.hpp:165)", a callee "(symbol_ref:DI ("mangled")".
RTL_FUNCTION = re.compile(r"^;; Function .*?\(([\w.$]+), funcdef_no=")
RTL_FENCE = re.compile(r"\(asm_input\S* .*" + re.escape(HEADER) + r":\d+\)")
RTL_ASM = "(asm_operands"
RTL_SITE = re.compile(r"^\s*\(const_int (-?\d+)\b")
RTL_SYMBOL = re.compile(r'\(symbol_ref\S* \("([\w.$]+)"\)')

# clang's assembly. A .loc's comment is the line, then "@[" and the calls it was inlined through.
# An asm opens with "#APP" on x86, "@APP" on ARM, and "; begin inline asm" on a C29. A callee is any
# symbol an instruction names, whatever the target calls its calls (callq, bl, LB): what is no
# function of the file is not followed. A directive (.section, .size) names symbols and calls none.
LABEL = re.compile(r'^"?([A-Za-z_][\w.$]*)"?:')
ASM = re.compile(r"^\s+(?:[#@]APP|; begin inline asm)$")
INSTRUCTION = re.compile(r"^\s+[^\s.]")
SYMBOL = re.compile(r"(?<![\w.$])[A-Za-z_][\w.$]*")


def scan_rtl(text):
    """{function: (the updates whose fence it holds, its callees)} of g++'s -fdump-rtl-final."""
    functions, current, site, previous = {}, (set(), set()), None, ""
    for line in text.splitlines():
        function = RTL_FUNCTION.match(line)
        if function:
            current = functions.setdefault(function.group(1), (set(), set()))
        elif RTL_FENCE.search(line):
            if site:
                current[0].add(site)
        else:
            current[1].update(RTL_SYMBOL.findall(line))
        if RTL_ASM in previous:
            number = RTL_SITE.match(line)
            site = number.group(1) if number else None
        previous = line
    return functions


def fenced_update(loc, function):
    """The update whose fence a .loc of clang's in @p function is at, or None at any other line."""
    frames = [frame.strip(" ]").replace("\\", "/") for frame in loc.split("@[")]
    if HEADER not in frames[0]:
        return None
    for frame in frames[1:]:
        if HEADER not in frame:
            return frame.rsplit("/", 1)[-1].rsplit(":", 1)[0]
    return function


def scan_asm(text):
    """The same of clang's assembly."""
    functions, name, current, update = {}, "", (set(), set()), None
    for line in text.splitlines():
        label = LABEL.match(line)
        if label:
            name = label.group(1)
            current = functions.setdefault(name, (set(), set()))
        elif line.lstrip().startswith(".loc"):
            update = fenced_update(line, name)
        elif ASM.match(line):
            if update:
                current[0].add(update)
        elif INSTRUCTION.match(line):
            current[1].update(SYMBOL.findall(line))
    return functions


def fenced_updates(functions, root):
    """The updates whose fence @p root holds, itself or in a function it calls."""
    seen, todo, updates = set(), [root], set()
    while todo:
        name = todo.pop()
        if name in seen or name not in functions:
            continue
        seen.add(name)
        updates |= functions[name][0]
        todo.extend(functions[name][1])
    return updates


def main():
    paths = sys.argv[1:] or sorted(glob.glob(os.path.join(BUILD, "fence_*.rtl")) + glob.glob(os.path.join(BUILD, "fence_*.s")))
    if not paths:
        sys.exit("fence: no dump in checks/build: build it (tup checks)")
    failed = skipped = False
    for path in paths:
        with open(path, encoding="utf-8", errors="replace") as f:
            text = f.read()
        if not text.strip() or text.startswith("skipped"):
            why = text.strip() or "skipped: no clang++ 19+ on PATH"
            print(f"make: the estimate fence check on {os.path.basename(path)} did not run ({why})")
            skipped = True
            continue
        rtl = path.endswith(".rtl")
        functions = scan_rtl(text) if rtl else scan_asm(text)
        countable = rtl or "@[" in text
        if not countable:
            print(f"make: the estimate fence check on {os.path.basename(path)} did not count a tick's fences (this clang's .loc lists no inlined calls: use a newer one)")
            skipped = True
        ticks = sorted(n for n in functions if n.startswith("tick__"))
        if not ticks:
            sys.exit(f"fence: {path} has no tick__ function")
        for tick in ticks:
            count = TICK_COUNT.search(tick)
            expected = int(count.group(1)) if count else 1
            updates = fenced_updates(functions, tick)
            if not updates or (countable and len(updates) != expected):
                found = f" ({', '.join(sorted(updates))})" if updates else ""
                print(
                    f"fence: FAIL: {os.path.basename(path)}: {tick} holds the detail::EstimateFence of {len(updates)} update(s){found}, not of {expected} (#174)",
                    file=sys.stderr,
                )
                failed = True
    return 1 if failed or (skipped and os.environ.get("STRICT")) else 0


if __name__ == "__main__":
    sys.exit(main())
