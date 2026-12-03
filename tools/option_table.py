#!/usr/bin/env python3
"""The option matrices of docs/design_calls.md, printed from each design's option list.

Each design lists the kinds of option it takes in one place, in its header's design::detail:

    using pid_options = option_set<kind::InputLimits, kind::DerivativeFilter, ...>;
    using kalman_options = observer_options;   // another design's list

Its call checks against that list, its refusal names it, and tests/test_option_table.cpp pins
it. This script reads the same lines and prints, between the markers in docs/design_calls.md,

    <!-- option-matrix: pid pr lead_lag -->
    ...
    <!-- /option-matrix -->

one table per marker: a column per design named there (its list, `<design>_options`), a row per
kind any of them takes, in the order of namespace design::kind in design/options.hpp, labelled
with the option types that kind's comment starts with.

With no argument it checks the matrices and fails (exit 1) when one differs from the headers, or
when a design's list is in no matrix; make runs it so. --write rewrites them.

Usage (from repo root):
  python3 tools/option_table.py           # check
  python3 tools/option_table.py --write   # rewrite the matrices
  # Windows without python3 on PATH:  py -3 tools/option_table.py
  # Or:  make option-table-check / make option-table
"""
from __future__ import annotations

import difflib
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
HEADERS = ROOT / "inc" / "damp"
OPTIONS = HEADERS / "design" / "options.hpp"
DOC = ROOT / "docs" / "design_calls.md"

KIND = re.compile(r"^struct (\w+) \{\};\s*///< (.*)$", re.M)
LIST = re.compile(r"^[ \t]*using (\w+)_options = (?:option_set<([^;]*)>|(\w+)_options);", re.M)
DECLARED = re.compile(r"^[ \t]*using (\w+)_options\s*=", re.M)
MATRIX = re.compile(r"(<!-- option-matrix: ([\w ]+) -->\n)(.*?)(<!-- /option-matrix -->)", re.S)


def kinds() -> dict[str, str]:
    """Each kind of design::kind, in order, with its label: the option types its comment starts with."""
    text = OPTIONS.read_text(encoding="utf-8")
    body = text[text.index("namespace kind {"):text.index("} // namespace kind")]
    out = {}
    for name, comment in KIND.findall(body):
        spelled = comment.split(": ", 1)[0]
        out[name] = re.sub(r"\b([A-Z]\w*)\b", r"`\1`", spelled)
    return out


def lists() -> dict[str, list[str]]:
    """Each design's list of kinds, by design name, an alias resolved to the list it names."""
    found: dict[str, list[str] | str] = {}
    for header in sorted(HEADERS.rglob("*.hpp")):
        text = header.read_text(encoding="utf-8")
        unread = sorted(set(DECLARED.findall(text)) - {design for design, _, _ in LIST.findall(text)})
        if unread:
            sys.exit(f"option_table: {header.relative_to(ROOT)} declares {', '.join(d + '_options' for d in unread)} in a form "
                     "this script does not read: write `using <design>_options = option_set<kind::…>;` or `= <other>_options;`")
        for design, listed, alias in LIST.findall(text):
            if design in found:
                sys.exit(f"option_table: {design}_options is declared twice ({header.relative_to(ROOT)})")
            found[design] = alias if alias else re.findall(r"kind::(\w+)", listed)
    resolved = {}
    for design, value in found.items():
        seen = [design]
        while isinstance(value, str):
            if value not in found or value in seen:
                sys.exit(f"option_table: {design}_options names {value}_options, which is not a list")
            seen.append(value)
            value = found[value]
        resolved[design] = value
    return resolved


def matrix(designs: list[str], taken: dict[str, list[str]], labels: dict[str, str]) -> str:
    """The table of @p designs: a column each, a row per kind any of them takes."""
    rows = [kind for kind in labels if any(kind in taken[d] for d in designs)]
    lines = ["| Option | " + " | ".join(f"`{d}`" for d in designs) + " |",
             "| --- |" + " --- |" * len(designs)]
    for kind in rows:
        cells = ["✓" if kind in taken[d] else "" for d in designs]
        lines.append(f"| {labels[kind]} | " + " | ".join(cells) + " |")
    return "\n".join(lines) + "\n"


def main() -> int:
    write = "--write" in sys.argv[1:]
    labels = kinds()
    taken = lists()
    for design, listed in taken.items():
        unknown = [k for k in listed if k not in labels]
        if unknown:
            sys.exit(f"option_table: {design}_options lists {', '.join(unknown)}, not a kind of design/options.hpp")

    doc = DOC.read_text(encoding="utf-8")
    placed: list[str] = []
    stale: list[str] = []

    def render(m: re.Match[str]) -> str:
        designs = m.group(2).split()
        missing = [d for d in designs if d not in taken]
        if missing:
            sys.exit(f"option_table: {DOC.relative_to(ROOT)} names {', '.join(missing)}, which no header lists as <design>_options")
        placed.extend(designs)
        table = matrix(designs, taken, labels)
        if table != m.group(3):
            stale.append(" ".join(designs))
            if not write:
                sys.stdout.writelines(difflib.unified_diff(m.group(3).splitlines(True), table.splitlines(True), "docs", "headers"))
        return m.group(1) + table + m.group(4)

    updated = MATRIX.sub(render, doc)
    unplaced = sorted(set(taken) - set(placed))
    if unplaced:
        print(f"option_table: no option matrix in {DOC.relative_to(ROOT)} has {', '.join(unplaced)}: add it to a <!-- option-matrix: ... --> marker")
        return 1
    if write:
        if updated != doc:
            DOC.write_text(updated, encoding="utf-8", newline="\r\n" if b"\r\n" in DOC.read_bytes() else "\n")
        return 0
    if stale:
        print(f"option_table: the matrices of {', '.join(stale)} differ from the headers: make option-table rewrites them")
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
