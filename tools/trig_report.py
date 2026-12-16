#!/usr/bin/env python3
"""Accuracy, bits, size and latency of Damp's trig (math/trig.hpp) against what is at hand (#253).

Accuracy: checks/trig/accuracy.cpp built with each host compiler and flag set, every function over its
documented domains against libquadmath, next to the host's libm. Damp's functions fence their order
of evaluation, so without fused multiply-adds every compiler and flag set must return the same bits:
the report fails where two builds differ. With them a compiler chooses what it fuses, so a
difference there is only named.

Targets: checks/trig/size.cpp links one function alone, Damp's or the target library's own (newlib
on a Cortex-M, TI's run-time library on the R5F and C29), for its linked size in bytes, code and data.
Damp's latency on a Cortex-M is llvm-mca's for the hot path, first instruction to return.

Run by hand or by make release-check: about two and a half minutes. A missing compiler is named and skipped.

Usage: py -3 tools/trig_report.py [--quick]     (--quick: one flag set per compiler, for the script itself)
"""

import argparse
import concurrent.futures
import os
import re
import shutil
import subprocess
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
OUT = os.path.join(ROOT, "checks", "trig", "build")
FLAGS = {"O2": "-O2", "fast-math": "-O3 -ffast-math", "no-assoc": "-O3 -ffast-math -fno-associative-math"}
ARCHS = {"x86-64": "", "v3 (fused)": "-march=x86-64-v3"}
FUNCTIONS = ("sin", "cos", "atan", "asin", "sincos_turns")


def run(cmd):
    done = subprocess.run(cmd, capture_output=True, text=True, cwd=ROOT)
    if done.returncode != 0:
        sys.exit(f"trig: {' '.join(cmd)}\n{done.stderr}")
    return done.stdout


def config(key, default):
    """CONFIG_<key> of tup.config, the one place a checkout names its compilers."""
    path = os.path.join(ROOT, "tup.config")
    if os.path.exists(path):
        with open(path, encoding="utf-8") as f:
            for line in f:
                if line.startswith(f"CONFIG_{key}=") and line.split("=", 1)[1].strip():
                    return line.split("=", 1)[1].strip()
    return default


def accuracy(compilers, quick):
    """{(compiler, flags, arch): {(function, domain, library): [abs, rms, ulp, hash]}}"""
    jobs = {}
    for compiler, (driver, extra) in compilers.items():
        for flags in list(FLAGS)[1:2] if quick else FLAGS:
            for arch, march in ARCHS.items():
                exe = os.path.join(OUT, f"{compiler}-{flags}-{arch[:2]}.exe")
                jobs[(compiler, flags, arch)] = (
                    [driver, *extra, "-std=c++20", *FLAGS[flags].split(), *march.split(), "-Iinc", "checks/trig/accuracy.cpp", "-o", exe, "-static", "-lquadmath"],
                    exe,
                )

    def measure(job):
        run(job[0])
        rows = {}
        for line in run([job[1]]).splitlines():
            function, domain, library, *values = line.split()
            rows[(function, domain, library)] = values
        return rows

    with concurrent.futures.ThreadPoolExecutor(max_workers=4) as pool:
        return dict(zip(jobs, pool.map(measure, jobs.values())))


def print_accuracy(results):
    """The worst of every build per function, and the functions whose bits differ between builds of one architecture."""
    print(f"{'function':<18}{'domain':<13}{'Damp: max abs':>14}{'rms':>10}{'ulp':>10}   {'libm: max abs':>14}{'rms':>10}")
    differ = []
    for (function, domain, library) in next(iter(results.values())):
        if library != "damp":
            continue
        worst = [max(float(r[(function, domain, "damp")][i]) for r in results.values()) for i in range(3)]
        libm = [max(float(r[(function, domain, "libm")][i]) for r in results.values()) for i in range(2)]
        print(f"{function:<18}{domain:<13}{worst[0]:>14.2g}{worst[1]:>10.2g}{worst[2]:>10.3g}   {libm[0]:>14.2g}{libm[1]:>10.2g}")
        for arch in ARCHS:
            hashes = {}
            for (compiler, flags, a), rows in results.items():
                if a == arch:
                    hashes.setdefault(rows[(function, domain, "damp")][3], []).append(f"{compiler} {flags}")
            if len(hashes) > 1:
                differ.append(f"{function} {domain} on {arch}: " + " | ".join(", ".join(b) for b in hashes.values()))
    return differ


def targets():
    """{name: (compiler, flags, link flags, size tool)} of the target compilers on this machine."""
    out = {}
    if shutil.which("arm-none-eabi-g++"):
        link = ["-nostartfiles", "-Wl,-e,entry", "-Wl,--gc-sections", "--specs=nosys.specs", "-Wno-psabi"]
        for core, fpu in (("cortex-m4", "fpv4-sp-d16"), ("cortex-m7", "fpv5-d16")):
            out[core] = ("arm-none-eabi-g++", [f"-mcpu={core}", "-mthumb", "-mfloat-abi=hard", f"-mfpu={fpu}"], link, "arm-none-eabi-size")
    for name, key, driver, size, flags in (
        ("cortex-r5f", "TI_ARM_CLANG", "tiarmclang", "tiarmsize", ["-mcpu=cortex-r5", "-mfloat-abi=hard", "-mfpu=vfpv3-d16"]),
        ("c29", "TI_C29_CLANG", "c29clang", "c29size", ["-mcpu=c29.c0", "-mfpu=f32"]),
    ):
        cxx = shutil.which(config(key, driver))
        if cxx:
            out[name] = (cxx, flags, ["-Wl,-e,entry"], os.path.join(os.path.dirname(cxx), size))
        else:
            print(f"trig: {name} skipped: no {driver} (CONFIG_{key} in tup.config)")
    return out


def linked_size(target, function, libm):
    cxx, flags, link, size = target
    elf = os.path.join(OUT, "size.elf")
    run([cxx, *flags, "-std=c++20", "-O2", "-ffast-math", "-fno-exceptions", "-fno-rtti", "-ffunction-sections", "-Iinc", f"-DFN={function}",
         *(["-DLIBM"] if libm else []), "checks/trig/size.cpp", *link, "-o", elf])
    text, data = run([size, elf]).splitlines()[1].split()[:2]
    return int(text) + int(data)


def hot_latency(target, core, function):
    """llvm-mca's cycles from the entry to the first return: GCC places the cold reduction after it."""
    if not shutil.which("llvm-mca") or not core.startswith("cortex-m"):
        return "-"
    asm = run([target[0], *target[1], "-std=c++20", "-O2", "-ffast-math", "-Wno-psabi", "-fno-asynchronous-unwind-tables", "-Iinc", f"-DFN={function}",
               "-S", "checks/trig/size.cpp", "-o", "-"])
    body = re.search(r"^entry:\n(.*?)\tbx\tlr", asm, re.M | re.S)
    if not body:
        return "-"
    code = "\n".join(l for l in body.group(1).splitlines() if re.match(r"\t[a-z]", l)) + "\n\tbx\tlr\n"
    done = subprocess.run(["llvm-mca", "-mtriple=thumbv7em-none-eabihf", f"-mcpu={core}", "-iterations=1", "-skip-unsupported-instructions=lack-sched"],
                          input=code, capture_output=True, text=True)
    cycles = re.search(r"Total Cycles:\s+(\d+)", done.stdout)
    return cycles.group(1) if cycles else "-"


def main():
    parser = argparse.ArgumentParser(description=__doc__.split("\n\n", 1)[0])
    parser.add_argument("--quick", action="store_true", help="one flag set per compiler, for a change to this script")
    args = parser.parse_args()
    os.makedirs(OUT, exist_ok=True)

    gxx = config("CXX", "") or os.path.join(config("COMPILER_PATH", ""), "g++")
    compilers = {"g++": (gxx, [])}
    if shutil.which("clang++"):
        extra = []
        if os.name == "nt":  # MinGW's libraries, as tools/clang_cxx.sh does
            extra = ["--target=x86_64-w64-mingw32", "--sysroot=" + run([gxx, "-print-libgcc-file-name"]).split("/lib/gcc/")[0]]
        compilers["clang++"] = ("clang++", extra)
    else:
        print("trig: clang++ skipped: not on PATH")
    differ = print_accuracy(accuracy(compilers, args.quick))

    print(f"\n{'target':<12}{'function':<14}{'Damp [B]':>9}{'library [B]':>13}{'hot path [cycles]':>19}")
    for name, target in targets().items():
        for function in FUNCTIONS:
            libm = "-" if function == "sincos_turns" else linked_size(target, function, True)
            print(f"{name:<12}{function:<14}{linked_size(target, function, False):>9}{libm:>13}{hot_latency(target, name, function):>19}")

    for line in differ:
        fused = "(fused)" in line
        print(f"trig: {'note' if fused else 'FAIL'}: different bits: {line}", file=sys.stdout if fused else sys.stderr)
    return 1 if any("(fused)" not in line for line in differ) else 0


if __name__ == "__main__":
    sys.exit(main())
