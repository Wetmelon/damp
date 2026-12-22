#!/usr/bin/env python3
"""Each tool Damp's checks use: whether this machine has it, its version and what it covers (make doctor).

A check whose tool is missing is skipped, and make passes. This names what a pass here does not
cover, and the tup.config key that points at a tool off PATH. Under STRICT=1 (make release-check) it
fails when a tool those checks need is missing.
"""

import os
import re
import shutil
import subprocess
import sys

from codegen_budget import ROOT, read_table


def config():
    path = os.path.join(ROOT, "tup.config")
    if not os.path.exists(path):
        path += ".default"
    with open(path, encoding="utf-8") as f:
        return dict(re.findall(r"^CONFIG_(\w+)=(\S+)", f.read(), re.M))


def first_line(tool):
    """The version line of @p tool, or None when it does not run."""
    if not shutil.which(tool):
        return None
    done = subprocess.run([shutil.which(tool), "--version"], capture_output=True, text=True, errors="replace")
    lines = (done.stdout or done.stderr).strip().splitlines()
    return lines[0].strip() if lines else "?"


def at_least(*floor):
    def check(line):
        found = re.search(r"(\d+)\.(\d+)", line)
        return None if found and tuple(map(int, found.groups())) >= floor else "older than " + ".".join(map(str, floor))
    return check


def exactly(version):
    return lambda line: None if version in line else f"not {version}"


def main():
    cfg = config()
    table = {role: compiler.split()[-1] for role, compiler in read_table()[0].items()}  # the budget's versions
    cxx = cfg.get("CXX") or os.path.join(cfg.get("COMPILER_PATH", ""), "g++")
    # tool, its check, what it covers, its tup.config key ("" when only PATH finds it)
    needed = [
        ("tup", None, "every build", ""),
        (cxx, at_least(19, 0) if "clang" in cxx else at_least(13, 3), "every build", "COMPILER_PATH or CONFIG_CXX"),
        ("clang-format", None, "make format, which make starts with", ""),
        ("clang++", at_least(19, 0), "clang-tests (the refusal cases too), the flag matrix, the -flto builds, the sketches' constexpr budget, the estimate fence on x86-64-v3", ""),
        (cfg.get("GCC_FLOOR", "g++-13"), exactly("13.3"), "the g++ floor", "GCC_FLOOR"),
        ("arm-none-eabi-g++", exactly(table["gcc"]), "the codegen budget on GCC, pay for use, the estimate fence, the asm dumps", ""),
        (cfg.get("CODEGEN_CLANG19", "clang++-19"), exactly(table["clang19"]), "the codegen budget on clang 19", "CODEGEN_CLANG19"),
        (cfg.get("CODEGEN_CLANG", "clang++"), exactly(table["clang"]), "the codegen budget on the newest clang, the estimate fence on a Cortex-M7", "CODEGEN_CLANG"),
        (cfg.get("TI_ARM_CLANG", "tiarmclang"), exactly(table["tiarm"]), "codegen-release-check on a Cortex-R5F, the estimate fence too", "TI_ARM_CLANG"),
        (cfg.get("TI_C29_CLANG", "c29clang"), exactly(table["c29"]), "codegen-release-check on a C29, the estimate fence too", "TI_C29_CLANG"),
    ]
    optional = [
        ("llvm-mca", None, "the trig report's cycles", ""),
        ("pio", None, "make targets", ""),
        ("doxygen", None, "make docs", ""),
    ]

    missing = 0
    # make site looks for MrDocs itself and names it (tools/gen_site.py).
    for tools, label in ((needed, "MISSING"), (optional, "absent ")):
        for tool, check, covers, key in tools:
            line = first_line(tool)
            wrong = "not found" if line is None else check and check(line)
            missing += bool(wrong) and tools is needed
            print(f"{label if wrong else 'ok     '}  {os.path.basename(tool):<18} {wrong + (f' ({line})' if line else '') if wrong else line}")
            print(f"{'':<9}{covers}" + (f"; CONFIG_{key} in tup.config" if key else ""))
    macros = subprocess.run([cxx, "-march=native", "-dM", "-E", "-x", "c++", os.devnull], capture_output=True, text=True).stdout if shutil.which(cxx) else ""
    v3 = "__AVX2__" in macros and "__FMA__" in macros
    missing += not v3
    print(f"{'ok     ' if v3 else 'MISSING'}  AVX2 and FMA in this CPU\n{'':<9}test_v3 and lto-check")

    print(f"doctor: {missing} missing: make skips what they cover" if missing else "doctor: nothing a check needs is missing")
    return 1 if missing and os.environ.get("STRICT") else 0


if __name__ == "__main__":
    sys.exit(main())
