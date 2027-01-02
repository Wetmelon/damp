#!/usr/bin/env python3
"""Compiles the examples in the headers' comments, each @code block, for syntax with clang (make doc-examples).

An example leaves out what the reader has: a plant, a reading, the law of an example above. So a name that an example does not
declare is not an error here. Everything else is: an option or a field that is gone, a call that no overload takes, a design that
a static_assert refuses. The usual plants and periods below stand in where an example names one, so that the call on it is checked.

A block that is no C++ of the reader's own, such as the shape of a template, starts with `// sketch`.

    py -3 tools/doc_examples.py [header ...] [--clang clang++]
"""

import argparse
import concurrent.futures
import os
import re
import shutil
import subprocess
import sys
import tempfile
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent

# What an example may name without declaring it: the declaration for the ones that do, $ the name.
PLANT = "constexpr StateSpace ${.A = Matrix{{0.0, 1.0}, {0.0, -2.0}}, .B = Matrix{{0.0}, {3.0}}, .C = Matrix{{1.0, 0.0}}};"
READERS = {
    **{name: PLANT for name in ("plant", "kPlant", "sys")},
    "discrete_plant": "constexpr auto $ = *discretize(StateSpace{.A = Matrix{{0.0, 1.0}, {0.0, -2.0}}, .B = Matrix{{0.0}, {3.0}}, .C = Matrix{{1.0, 0.0}}}, 1e-3);",
    "kTs": "constexpr double $ = 1e-3;",
    "Ts": "constexpr double $ = 1e-3;",
}
# What the examples of one header name, where the usual one does not fit: a plant of other sizes, or a function of the reader's.
AXES = "constexpr StateSpace ${.A = Matrix{{-1.0, 0.0}, {0.0, -2.0}}, .B = Matrix{{1.0, 0.0}, {0.0, 1.0}}, .C = Matrix{{1.0, 0.0}, {0.0, 1.0}}};"  # two inputs and two outputs
LAG = "constexpr StateSpace ${.A = Matrix{{-2.0}}, .B = Matrix{{3.0}}, .C = Matrix{{1.0}}};"  # one state
SWEPT = "constexpr auto $ = [](double p) { return StateSpace{.A = Matrix{{-100.0 - p}}, .B = Matrix{{200.0}}, .C = Matrix{{1.0}}}; };"  # a plant at each p
ARM = {
    "arm": "constexpr kinematics::SerialArm ${design::scara_arm(kinematics::SCARAGeometry{.link1 = 0.4, .link2 = 0.3, .base_height = 0.2, .z_stroke = 0.15})};",
    "tool": "constexpr auto $ = Quaternion<double>::identity();",
    "seed": "constexpr damp::array<double, 4> ${0.3, 1.2, 0.07, -1.5};",
}
GIVEN = {
    "controllers/mpc.hpp": {"sys": "constexpr auto $ = *discretize(StateSpace{.A = Matrix{{-1.0}}, .B = Matrix{{1.0}}, .C = Matrix{{1.0}}}, 0.1);"},
    "controllers/scheduled.hpp": {"current_loop_at": SWEPT, "flow_at": SWEPT},
    "design/bryson_weights.hpp": {"plant": "constexpr StateSpace ${.A = Matrix{{0.0, 0.0, 1.0}, {0.0, -1.0, 1.0}, {0.0, 0.0, -2.0}}, .B = Matrix{{0.0}, {0.0}, {1.0}}, .C = Matrix{{1.0, 0.0, 0.0}}};"},
    "design/model_inverse.hpp": {"plant": AXES},
    "design/pid_design.hpp": {"plant": LAG},
    "identification/parameter_estimator.hpp": {"my_design": "constexpr auto $ = [](const auto& sys) { return design::state_feedback(sys, 0.01, design::LQRCost{.Q = diag(1.0, 0.1), .R = 0.1}, design::TrackedOutputs{0}, design::KalmanNoise{.Q = diag(0.0, 1e-3), .R = 1e-8}); };"},
    "simulation/sweep.hpp": {
        "run": "constexpr auto $ = [](const auto& m) { return sim::simulate_sampled([m](const ColVec<1>& x, const ColVec<1>& u) { return ColVec{((m.K * u[0]) - x[0]) / m.tau}; }, "
               "[](const ColVec<1>& x) { return x; }, [](double /*t*/, const ColVec<1>& y) { return ColVec{50.0 - y[0]}; }, "
               "sim::FixedStepSolver(sim::RK4<1>{}, 1e-3), 1e-2, ColVec{0.0}, {0.0, 1.0}); };"
    },
    "systems/discretization.hpp": {"plant": AXES, "plant2": AXES},
    "trajectory/cartesian_move.hpp": ARM,
    "trajectory/topp.hpp": ARM,
}
UNKNOWN = re.compile(r"(?:use of undeclared identifier|unknown type name|no template named|use of undeclared template name) '(\w+)'")


def blocks(header: Path):
    """The @code blocks of a header: the line each starts on, and its code."""
    start = None
    lines = header.read_text(encoding="utf-8").splitlines()
    for i, line in enumerate(lines):
        if re.search(r"[@\\]code\b", line):
            start = i
        elif start is not None and re.search(r"[@\\]endcode\b", line):
            code = [re.sub(r"^\s*(?:\*|///|//!) ?", "", text) for text in lines[start + 1 : i]]
            if not code[0].startswith("// sketch"):
                yield start + 2, "\n".join(code)
            start = None


def prelude(header: Path) -> str:
    """What the reader of @p header has above an example: the header that has it, and the namespaces."""
    folder = header.relative_to(ROOT / "inc" / "damp").parts[0]
    pack = [f"{d}/{h.name}" for d in ("motor", "power", "thermal") for h in sorted((ROOT / "inc" / "damp" / d).glob("*.hpp"))]  # the packs outside control.hpp, which go together
    packs = {"motor": pack, "power": pack, "thermal": pack, "power_pack.hpp": pack, "motor_pack.hpp": pack, "trajectory": ["motion_pack.hpp"], "kinematics": ["motion_pack.hpp"], "identification": ["motion_pack.hpp"], "motion_pack.hpp": ["motion_pack.hpp"]}
    includes = ["workbench.hpp", *packs.get(folder, [])]
    spaces = {"trajectory": "trajectory", "kinematics": "kinematics", "motor": "motor", "power": "power", "thermal": "thermal", "simulation": "sim", "analysis": "analysis"}
    return "".join(f'#include "damp/{i}"\n' for i in includes) + "#include <fstream>\n#include <iostream>\n#include <sstream>\nusing namespace damp;\n" + (
        f"using namespace damp::{spaces[folder]};\n" if folder in spaces else "")


def main() -> int:
    args = argparse.ArgumentParser()
    args.add_argument("headers", nargs="*")
    args.add_argument("--clang", default="clang++")
    args.add_argument("--jobs", type=int, default=max(1, (os.cpu_count() or 2) // 2))
    opt = args.parse_args()
    sys.stdout.reconfigure(encoding="utf-8")
    headers = [Path(h).resolve() for h in opt.headers] or sorted((ROOT / "inc" / "damp").rglob("*.hpp"))

    version = subprocess.run([opt.clang, "-dumpversion"], capture_output=True, text=True).stdout if shutil.which(opt.clang) else ""
    if not version or int(version.split(".")[0]) < 19:
        print("doc-examples: skipped: no clang++ 19 or newer on PATH")
        return 0
    target = subprocess.run(["g++", "-dumpmachine"], capture_output=True, text=True).stdout.strip()
    base = [opt.clang, *([f"--target={target}"] if "mingw" in target else []), "-std=c++20", "-fsyntax-only", "-ferror-limit=0", "-fno-spell-checking", "-fconstexpr-steps=100000000", "-Xclang", "-fincremental-extensions",
            f"-I{ROOT / 'inc'}", *(f"-isystem{ROOT / 'libs' / lib}" for lib in ("", "fmt/include", "plotlypp/include", "json/single_include"))]
    with tempfile.TemporaryDirectory() as tmp:
        pch = {}
        for text in {prelude(h) for h in headers}:
            name = Path(tmp) / f"prelude{len(pch)}.hpp"
            name.write_text(text, encoding="utf-8")
            subprocess.run([*[a for a in base if a != "-fsyntax-only"], "-x", "c++-header", str(name), "-o", f"{name}.pch"], check=True)
            pch[text] = f"{name}.pch"

        def errors(header: Path, line: int, code: str) -> list[str]:
            """What clang finds in an example at file scope, or in a function, as an example whose lambdas capture its variables is."""
            return compiled(header, line, code, "") and compiled(header, line, code, "void example() {")

        def compiled(header: Path, line: int, code: str, opens: str) -> list[str]:
            file = Path(tmp) / f"{header.stem}_{line}_{len(opens)}_{abs(hash(str(header)))}.cpp"
            readers = READERS | GIVEN.get(header.relative_to(ROOT / "inc" / "damp").as_posix(), {})
            given: dict[str, str] = {}
            while True:
                file.write_text("".join(f"{text}\n" for text in given.values()) + f"{opens}\n#line 1\n{code}\n{'}' if opens else ''}\n", encoding="utf-8")
                run = subprocess.run([*base, "-include-pch", pch[prelude(header)], str(file)], capture_output=True)
                found = [text for text in run.stderr.decode("utf-8", "replace").splitlines() if " error: " in text or "fatal error: " in text]
                new = {name: readers[name].replace("$", name) for text in found for name in UNKNOWN.findall(text) if name in readers and name not in given}
                if "design" not in given and any(name[0].isupper() for text in found for name in UNKNOWN.findall(text)):
                    new["design"] = "using namespace damp::design;"  # an option without its design::
                if not new:
                    break
                given |= new
            at = [(re.search(rf"^.*{re.escape(file.name)}:(\d+):\d+: (error: .*)", text), text) for text in found]
            vague = {where[1] for where, text in at if where and UNKNOWN.search(text)}  # an unknown name on a line upsets what is deduced from it
            out = []
            for where, text in at:
                if not UNKNOWN.search(text) and not (where and where[1] in vague):
                    out.append(f"{header.relative_to(ROOT).as_posix()}:{line + int(where[1]) - 1 if where else line}: {where[2] if where else text}")
            return out

        jobs = [(h, line, code) for h in headers for line, code in blocks(h)]
        with concurrent.futures.ThreadPoolExecutor(opt.jobs) as pool:
            failed = [found for found in pool.map(lambda job: errors(*job), jobs) if found]
    for found in failed:
        print("\n".join(found))
    print(f"doc-examples: {len(jobs) - len(failed)} of {len(jobs)} examples compile")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
