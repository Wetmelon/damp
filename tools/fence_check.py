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
the .loc of that line (-gline-tables-only). The check fails for a tick that reaches no asm of
estimate.hpp, itself or in a function it calls. One asm is enough: a tick that runs two fenced
updates (an INS update on the ErrorStateKalmanFilter's, a PLL on its SOGI's) passes with either.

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

# g++'s RTL: ";; Function name (mangled, funcdef_no=…", an asm's operand "(asm_input:TI ("m") …/estimate.hpp:165)",
# a callee "(symbol_ref:DI ("mangled")".
RTL_FUNCTION = re.compile(r"^;; Function .*?\(([\w.$]+), funcdef_no=")
RTL_FENCE = re.compile(r"\(asm_input\S* .*" + re.escape(HEADER) + r":\d+\)")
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
    """{function: [it holds an asm of HEADER, its callees]} of g++'s -fdump-rtl-final."""
    functions, current = {}, [False, set()]
    for line in text.splitlines():
        function = RTL_FUNCTION.match(line)
        if function:
            current = functions.setdefault(function.group(1), [False, set()])
        elif RTL_FENCE.search(line):
            current[0] = True
        else:
            current[1].update(RTL_SYMBOL.findall(line))
    return functions


def scan_asm(text):
    """The same of clang's assembly."""
    functions, current, at_fence = {}, [False, set()], False
    for line in text.splitlines():
        label = LABEL.match(line)
        if label:
            current = functions.setdefault(label.group(1), [False, set()])
        elif line.lstrip().startswith(".loc"):
            at_fence = HEADER in line.split("@[", 1)[0].replace("\\", "/")
        elif ASM.match(line):
            current[0] = current[0] or at_fence
        elif INSTRUCTION.match(line):
            current[1].update(SYMBOL.findall(line))
    return functions


def reaches_fence(functions, root):
    seen, todo = set(), [root]
    while todo:
        name = todo.pop()
        if name in seen or name not in functions:
            continue
        seen.add(name)
        if functions[name][0]:
            return True
        todo.extend(functions[name][1])
    return False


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
        functions = scan_rtl(text) if path.endswith(".rtl") else scan_asm(text)
        ticks = sorted(n for n in functions if n.startswith("tick__"))
        if not ticks:
            sys.exit(f"fence: {path} has no tick__ function")
        for tick in ticks:
            if not reaches_fence(functions, tick):
                print(f"fence: FAIL: {os.path.basename(path)}: {tick} corrects its estimate with no detail::EstimateFence (#174)", file=sys.stderr)
                failed = True
    return 1 if failed or (skipped and os.environ.get("STRICT")) else 0


if __name__ == "__main__":
    sys.exit(main())
