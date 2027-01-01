#!/usr/bin/env python3
"""Every internal in the detail of the side that calls it, with no redirect through ::damp.

AGENTS.md: an internal lives in the `detail` of the namespace whose code calls it: damp::detail for
the runtimes and systems, design::detail for the designs, mat::detail, sim::detail and so on.
Inside `damp::design`, `detail::` means `design::detail`, so `::damp::detail::` spelled there says
a name is on the wrong side. A helper both sides call stays in damp::detail, and the other side's
detail names it once with a using-declaration, in the header that defines it, as
design/status.hpp does `refused` and `set_status`:

    namespace damp::design::detail {
    using ::damp::detail::refused;
    }

This script reads every header under inc/damp, follows its namespaces, and fails (exit 1) on

  - `damp::detail::` (with or without the leading ::) inside a side with a detail of its own
    (damp::design, damp::mat, damp::sim, ...: any damp::X that has a damp::X::detail), except a
    using-declaration at namespace scope directly in that side's detail;
  - `damp::detail::` anywhere else in damp, where `detail::` already means damp::detail;
  - `design::detail::` in a runtime: a design internal a runtime calls is shared, so it lives in
    damp::detail and design::detail names it (the host layers above the designs may call it);
  - the same name brought into one side's detail by two using-declarations (one place per name);
  - another side's `X::detail::` (mat::detail, stability::detail, design::detail, ...) spelled from
    a side that is not above it in LAYERS: a lower layer's detail is called from the layers above
    it, never from beside or below. A side's own detail, spelled in full, is its own.

damp::matlab is left out of the damp::detail rules: its aliases call into both sides, and its own
detail means `detail::` there is matlab::detail, so it names the others in full; it is the top layer.
Comments and string literals are not read.

--list prints every spelling the rules read, with the namespace it is in.

Usage (from repo root):
  python3 tools/detail_namespace_check.py          # check
  python3 tools/detail_namespace_check.py --list   # every spelling and its namespace
  # Windows without python3 on PATH:  py -3 tools/detail_namespace_check.py
  # Or:  make detail-namespace-check
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
HEADERS = ROOT / "inc" / "damp"

FACADES = ("damp::matlab",)  # names both sides in full (see above)

# The sides' layers, low to high. A side may spell the detail of a side in a lower layer, never one in
# its own layer (beside it) or above. damp::detail is the shared detail every side names, under the
# rules above, so it has no layer of its own here; `damp` is the runtimes and the systems, beside the
# designs. A new side with a detail of its own is added here, or the check fails and says so.
LAYERS = {
    "damp::mat": 0,  # the matrices and their decompositions
    "damp::stability": 1,  # the analyses the designs and the Riccati solvers certify with
    "damp": 2,  # the systems, the runtimes and their shared damp::detail
    "damp::design": 2,  # the designs, beside the runtimes
    "damp::kinematics": 3,  # the motion pack's robot kinematics, over the runtimes and the designs
    "damp::trajectory": 3,  # the motion pack's trajectories, beside them
    "damp::power": 3,  # the power pack's maps and models
    "damp::thermal": 3,  # the power pack's thermal networks, beside them
    "damp::motor": 3,  # the motor pack's models and maps
    "damp::analysis": 3,  # host analysis over both
    "damp::sim": 3,  # host simulation
    "damp::plot": 4,  # host plots, over the analysis and the simulation they draw
    "damp::matlab": 5,  # the aliases, over everything
}

# Comments, string and character literals, which may hold braces or a spelling themselves.
LEXEMES = re.compile(r'//[^\n]*|/\*.*?\*/|"(?:\\.|[^"\\\n])*"|\'(?:\\.|[^\'\\\n])*\'', re.S)
TOKENS = re.compile(
    r"\bnamespace\b\s*(?P<ns>[A-Za-z_][\w:]*)?\s*(?P<open>[{=])"
    r"|(?P<brace>[{}])"
    r"|(?<![\w:])(?:::)?(?P<shared>damp::detail::)"
    r"|(?<![\w:])(?:::)?(?:damp::)?(?P<design>design::detail::)"
    r"|(?<![\w:])(?:::)?(?:damp::)?(?P<other>(?!damp::|design::)\w+)::detail::"
)
USING = re.compile(r"\busing\s+::damp::detail::(operator\s*\W{1,2}|\w+)\s*;")


def blank(match: re.Match[str]) -> str:
    """The lexeme with every character but a newline blanked, so offsets and lines stay put."""
    return re.sub(r"[^\n]", " ", match.group(0))


def scan(path: Path):
    """Yield (kind, line, namespace, at namespace scope, using-declared name or None) per spelling,
    then ("namespace", 0, name, True, None) for each namespace the header opens."""
    text = LEXEMES.sub(blank, path.read_text(encoding="utf-8"))
    stack: list[list[str] | None] = []  # per open brace: the namespaces it opened, or None
    for m in TOKENS.finditer(text):
        if m.group("open"):
            if m.group("open") == "{":
                stack.append((m.group("ns") or "(anonymous)").split("::"))
                yield "namespace", 0, "::".join(n for names in stack if names for n in names), True, None
        elif m.group("brace") == "{":
            stack.append(None)
        elif m.group("brace") == "}":
            if stack:
                stack.pop()
        else:
            namespace = "::".join(name for names in stack if names for name in names)
            line = text.count("\n", 0, m.start()) + 1
            start = text.rfind("\n", 0, m.start()) + 1
            end = text.find("\n", m.end())
            using = USING.search(text, start, end if end >= 0 else len(text))
            name = using.group(1) if using and using.start() <= m.start() < using.end() else None
            if m.group("other"):
                yield "other:damp::" + m.group("other"), line, namespace, True, None
                continue
            kind = "shared" if m.group("shared") else "design"
            yield kind, line, namespace, all(names is not None for names in stack), name


def side_of(namespace: str, sides: set[str]) -> str | None:
    """The side (damp::X with a detail of its own) @p namespace is in, or None."""
    parts = namespace.split("::")
    if len(parts) >= 2 and parts[0] == "damp" and "damp::" + parts[1] in sides:
        return "damp::" + parts[1]
    return None


def layer_side(namespace: str, sides: set[str]) -> str:
    """The side whose layer @p namespace is in: its damp::X with a detail of its own, else damp."""
    return side_of(namespace, sides) or "damp"


def layer_failure(where: str, target: str, namespace: str, sides: set[str]) -> str | None:
    """Why @p target's detail may not be spelled from @p namespace (beside it, below it, or a side the
    layers do not list), or None when the caller is above it or is that side."""
    caller = layer_side(namespace, sides)
    if caller == target:
        return None
    for side in (caller, target):
        if side not in LAYERS:
            return f"{where}: {side} has a detail but no layer: add it to LAYERS in tools/detail_namespace_check.py"
    if LAYERS[caller] > LAYERS[target]:
        return None
    where_is = "beside" if LAYERS[caller] == LAYERS[target] else "below"
    return (f"{where}: {target}::detail:: in {namespace}, {where_is} it: a lower layer's detail is called from the "
            "layers above it, never from beside or below (LAYERS): move the name down to a layer both sides "
            "are above, or to the caller's own detail")


def main() -> int:
    listing = "--list" in sys.argv[1:]
    found = []
    namespaces: set[str] = set()
    for path in sorted(HEADERS.rglob("*.hpp")):
        rel = path.relative_to(ROOT).as_posix()
        for kind, line, namespace, scoped, name in scan(path):
            if kind == "namespace":
                namespaces.add(namespace)
            else:
                found.append((f"{rel}:{line}", kind, namespace, scoped, name))
    sides = {ns[: -len("::detail")] for ns in namespaces if re.fullmatch(r"damp::\w+::detail", ns)}
    sides -= {"damp::detail"}

    failures: list[str] = []
    declared: dict[tuple[str, str], str] = {}
    for where, kind, namespace, scoped, name in found:
        if listing:
            spelled = {"shared": "damp::detail::", "design": "design::detail::"}.get(kind, kind[len("other:damp::"):] + "::detail::")
            print(f"{where}: {spelled} in {namespace or '(global)'}{'  using ' + name if name else ''}")
        if not (namespace == "damp" or namespace.startswith("damp::")):
            continue
        if kind.startswith("other:"):
            failure = layer_failure(where, kind[len("other:"):], namespace, sides)
            if failure:
                failures.append(failure)
            continue
        if namespace.startswith(FACADES):
            continue
        side = side_of(namespace, sides)
        if kind == "design":
            if side != "damp::design" and LAYERS.get(side or "damp", 0) <= LAYERS["damp::design"]:
                failures.append(f"{where}: design::detail:: in {namespace}: a design internal this side calls too is "
                                "shared: define it in damp::detail and name it in design::detail with a using-declaration")
            continue
        if side is None:
            failures.append(f"{where}: damp::detail:: in {namespace}, where detail:: already means damp::detail")
        elif name is None or not scoped or namespace != side + "::detail":
            failures.append(f"{where}: damp::detail:: in {namespace}: move the name to the detail of the side that "
                            f"calls it, or name a shared one once with a using-declaration in {side}::detail")
        elif (side, name) in declared:
            failures.append(f"{where}: using ::damp::detail::{name} again in {side}::detail (first at "
                            f"{declared[side, name]}): one using-declaration per name, where it is defined")
        else:
            declared[side, name] = where
    for failure in failures:
        print(failure)
    if failures:
        print(f"detail-namespace-check: {len(failures)} internal(s) named from the wrong side "
              "(AGENTS.md, `detail` namespaces)")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
