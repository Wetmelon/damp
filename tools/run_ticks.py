#!/usr/bin/env python3
"""Runs the reference ticks of checks/codegen/ in an emulator of a Cortex-M4F, and counts what each of them executes (#380).

The codegen budget (tools/codegen_budget.py) is static: a loop's body counts once, whatever its trip count, and so does a QP
that takes more iterations on one tick than on the next. This compiles each tick with arm-none-eabi-g++, links it with newlib, and calls it a few
hundred times in Unicorn, on inputs that move. For each it prints:

  median, most   the instructions that a tick executes, memcpy and memset among them: the median of the calls, and the most of one
  vdiv, vsqrt    how many of the slowest tick's are divisions and square roots, of 14 cycles each
  stack          the deepest stack of a call [bytes]
  state          the RAM that the law keeps between its ticks, .data and .bss [bytes]

It counts instructions and not cycles: no flash wait states, no caches, and no pipeline. A tick's time on a board is #380's.

Needs `pip install unicorn capstone`, and arm-none-eabi-g++ on PATH. Nothing in make runs it.

Usage:
  py -3 tools/run_ticks.py                        every reference tick at -O2
  py -3 tools/run_ticks.py -O Os lqg mpc          two of them at -Os
  py -3 tools/run_ticks.py mine.cpp               a file of your own, with one `extern "C" T tick__<name>(const float* a, ...)`
"""

import argparse
import random
import re
import shutil
import statistics
import struct
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
TICKS = ROOT / "checks" / "codegen"
CORE = "-mcpu=cortex-m4 -mthumb -mfloat-abi=hard -mfpu=fpv4-sp-d16"
FLAGS = "-std=c++20 -ffast-math -fno-exceptions -fno-rtti -fno-threadsafe-statics -ffunction-sections -fdata-sections -w -fconstexpr-ops-limit=1000000000"  # as checks/codegen/rules.lua builds them
CODE, RAM, STACK, INPUTS, BACK = 0x00010000, 0x20000000, 0x30000000, 0x40000000, 0x0F000000
STACK_SIZE, MARK = 0x40000, 0xA5


def compiled(source: Path, level: str, work: Path) -> tuple[Path, str, int]:
    """The tick linked as an image, its name, and how many arrays it reads."""
    text = source.read_text(encoding="utf-8")
    m = re.search(r'extern "C" \w+ (tick__\w+)\(([^)]*)\)', text)
    if m is None or not all(re.fullmatch(r"\s*const float\*\s*\w+\s*", a) for a in m.group(2).split(",")):
        sys.exit(f'run_ticks: {source} has no extern "C" T tick__<name>(const float* a, ...)')
    image = work / f"{source.stem}.elf"
    includes = f"-I{ROOT / 'checks'} -I{ROOT / 'checks' / 'codegen'} -I{ROOT / 'inc'} -isystem{ROOT / 'libs'} -isystem{ROOT / 'libs' / 'etl' / 'include'}"
    link = f"-nostartfiles -specs=nosys.specs -Wl,--gc-sections,-e,{m.group(1)},-Ttext={CODE:#x},-Tdata={RAM:#x}"
    run = subprocess.run(["arm-none-eabi-g++", str(source), f"-{level}", *CORE.split(), *FLAGS.split(), *includes.split(), *link.split(), "-o", str(image)], capture_output=True, text=True)
    if run.returncode != 0:
        sys.exit(f"run_ticks: {source.name} does not compile:\n{run.stderr[-2000:]}")
    return image, m.group(1), len(m.group(2).split(","))


def sections(image: Path) -> tuple[list[tuple[int, bytes]], int, int]:
    """What an image loads, each at its address, the size of its .data and .bss, and its entry."""
    raw = image.read_bytes()
    entry, phoff, shoff = struct.unpack_from("<III", raw, 24)
    phsize, phnum, shsize, shnum, _ = struct.unpack_from("<HHHHH", raw, 42)
    loads = []
    for i in range(phnum):
        kind, at, address, _, size, room = struct.unpack_from("<IIIIII", raw, phoff + (i * phsize))
        if kind == 1:
            loads.append((address, raw[at : at + size] + bytes(room - size)))
    kept = 0
    for i in range(shnum):
        _, _, flags, _, _, size = struct.unpack_from("<IIIIII", raw, shoff + (i * shsize))
        kept += size if (flags & 3) == 3 else 0  # written and loaded
    return loads, kept, entry


class Machine:
    """A Cortex-M4F with one tick in it."""

    def __init__(self, image: Path):
        import capstone
        import unicorn
        from unicorn import arm_const

        self.reg = arm_const
        loads, self.state, self.entry = sections(image)
        self.mu = mu = unicorn.Uc(unicorn.UC_ARCH_ARM, unicorn.UC_MODE_THUMB | unicorn.UC_MODE_MCLASS)
        mu.ctl_set_cpu_model(arm_const.UC_CPU_ARM_CORTEX_M4)
        for base, size in ((0, 0x400000), (RAM, 0x400000), (STACK, STACK_SIZE), (INPUTS, 0x10000), (BACK, 0x1000)):
            mu.mem_map(base, size)
        for address, data in loads:
            mu.mem_write(address, data)
        mu.reg_write(arm_const.UC_ARM_REG_C1_C0_2, mu.reg_read(arm_const.UC_ARM_REG_C1_C0_2) | (0xF << 20))  # the FPU on
        mu.reg_write(arm_const.UC_ARM_REG_FPEXC, 0x40000000)
        self.decoder = capstone.Cs(capstone.CS_ARCH_ARM, capstone.CS_MODE_THUMB | capstone.CS_MODE_MCLASS)
        self.blocks: dict[tuple[int, int], tuple[int, int, int]] = {}
        self.count = [0, 0, 0]
        mu.hook_add(unicorn.UC_HOOK_BLOCK, self.block)

    def block(self, mu, address: int, size: int, _) -> None:
        """Counts a block that runs: its instructions, its divisions, and its square roots."""
        found = self.blocks.get((address, size))
        if found is None:
            names = [name for _, _, name, _ in self.decoder.disasm_lite(bytes(mu.mem_read(address, size)), address)]
            found = self.blocks[(address, size)] = (len(names), sum(n.startswith("vdiv") for n in names), sum(n.startswith("vsqrt") for n in names))
        for i, n in enumerate(found):
            self.count[i] += n

    def call(self, arrays: list[list[float]]) -> tuple[int, int, int]:
        """One tick on @p arrays: what it executed."""
        r, mu = self.reg, self.mu
        for i, a in enumerate(arrays):
            at = INPUTS + (i * 0x100)
            mu.mem_write(at, struct.pack(f"<{len(a)}f", *a))
            mu.reg_write((r.UC_ARM_REG_R0, r.UC_ARM_REG_R1, r.UC_ARM_REG_R2, r.UC_ARM_REG_R3)[i], at)
        mu.reg_write(r.UC_ARM_REG_SP, STACK + STACK_SIZE)
        mu.reg_write(r.UC_ARM_REG_LR, BACK | 1)
        self.count = [0, 0, 0]
        mu.emu_start(self.entry | 1, BACK)
        return tuple(self.count)


def measure(source: Path, level: str, calls: int, work: Path) -> list[str]:
    image, name, arity = compiled(source, level, work)
    if arity > 4:
        sys.exit(f"run_ticks: {name} reads {arity} arrays, and the emulated call has room for 4")
    machine = Machine(image)
    machine.mu.mem_write(STACK, bytes([MARK]) * STACK_SIZE)
    draw = random.Random(1)
    runs = []
    at = [[0.0] * 16 for _ in range(arity)]
    for k in range(calls):
        kick = 1.0 if k % 50 == 0 else 0.02  # every 50th tick jumps, so that a law meets its limits and a QP works
        at = [[(0.97 * v) + (kick * draw.uniform(-1.0, 1.0)) for v in a] for a in at]
        runs.append(machine.call(at))
    used = machine.mu.mem_read(STACK, STACK_SIZE)
    deepest = STACK_SIZE - next((i for i, b in enumerate(used) if b != MARK), STACK_SIZE)
    most = max(runs)
    return [name.removeprefix("tick__"), f"{statistics.median(r[0] for r in runs):.0f}", str(most[0]), str(most[1]), str(most[2]), str(deepest), str(machine.state)]


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("ticks", nargs="*", help="names in checks/codegen/, or files (default: every reference tick)")
    ap.add_argument("-O", dest="level", default="O2", help="the optimization level: O2, O3, or Os")
    ap.add_argument("--calls", type=int, default=400)
    args = ap.parse_args()
    try:
        import capstone  # noqa: F401
        import unicorn  # noqa: F401
    except ImportError:
        sys.exit("run_ticks: pip install unicorn capstone")
    if shutil.which("arm-none-eabi-g++") is None:
        sys.exit("run_ticks: no arm-none-eabi-g++ on PATH")
    sources = [Path(t) if t.endswith(".cpp") else TICKS / f"{t}.cpp" for t in args.ticks] or sorted(TICKS.glob("*.cpp"))
    head = ["tick", "median", "most", "vdiv", "vsqrt", "stack", "state"]
    print(f"{head[0]:<14}" + "".join(f"{h:>9}" for h in head[1:]), flush=True)
    with tempfile.TemporaryDirectory(prefix="run-ticks-") as work:
        for s in sources:
            row = measure(s, args.level.lstrip("-"), args.calls, Path(work))
            print(f"{row[0]:<14}" + "".join(f"{c:>9}" for c in row[1:]), flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
