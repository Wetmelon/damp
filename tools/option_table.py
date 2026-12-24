#!/usr/bin/env python3
"""The option matrices of docs/design_calls.md, printed from each design's option list.

Each design lists the kinds of option it takes in one place, in its header's design::detail:

    using pid_options = option_set<kind::ActuatorLimits, kind::DerivativeFilter, ...>;
    using kalman_options = observer_options;   // another design's list

Its call checks against that list, its refusal names it, and tests/test_option_table.cpp pins
it. This script reads the same lines and prints, between the markers in docs/design_calls.md,

    <!-- option-matrix: pid pr lead_lag -->
    ...
    <!-- /option-matrix -->

one table per marker: a column per design named there (its list, `<design>_options`), a row per
kind any of them takes, in the order of namespace design::kind in design/options.hpp, labelled
with the option types that kind's comment starts with.

A runtime that is built from its model takes options too, and lists them the same way: RUNTIMES gives its
type, which heads its column and which the refusals name.

A list may hold groups of kinds that exclude each other, `one_of<kind::A, kind::B>`: a call gives
one option of a group at most. Each group of a table gets a superscript marker on its rows, ¹ ²
…, and a line under the table names it. The groups of a table's designs merge where they share a
kind (an MPC's TrackedOutputs and disturbance model are the LQ law's group without the
IntegralAction), and a design that takes two kinds of a merged group outside one group of its own
stops the script: a row's marker would not hold for every column.

A kind that needs others is listed with them, `needs<kind::A, kind::B, one_of<kind::C, kind::D>>`:
the list takes A, and a call that gives an A gives a B too, and a C or a D. A line under the table
says so, one for the kinds that need the same, and names the designs where another of the table's
takes the kind without the need. A group may hold a kind with its needs. A group that several lists name has one name in design/options.hpp,
`using one_filter = one_of<…>;`, which the script reads as the group.

Every option is spelled design::X (#363), so the matrices name the types bare, and the script fails
on a `using option_kind = …;` declared in any namespace but damp::design.

With no argument it checks the matrices and fails (exit 1) when one differs from the headers, when
a design's list is in no matrix, or when the message that refuses an option elsewhere
(refuse_known_option) does not name every design that takes it; make runs it so. --write rewrites
the matrices.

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
GROUP = re.compile(r"one_of<([^<>]*)>")
NAMED_GROUP = re.compile(r"^using (\w+) = (one_of<[^;]*>);", re.M)
NEED = re.compile(r"needs<\s*kind::(\w+)\s*,((?:[^<>]|<[^<>]*>)*)>")
MATRIX = re.compile(r"(<!-- option-matrix: ([\w ]+) -->\n)(.*?)(<!-- /option-matrix -->)", re.S)
MARKS = "¹²³⁴⁵⁶⁷⁸⁹"
RUNTIMES = {  # the runtimes whose constructor takes options, a filter built from its model: each one's list, `<name>_options`, and its type
    "kalman_filter": "KalmanFilter",
    "extended_kalman_filter": "ExtendedKalmanFilter",
    "unscented_kalman_filter": "UnscentedKalmanFilter",
    "error_state_kalman_filter": "ErrorStateKalmanFilter",
    "fixed_gain_observer": "FixedGainObserver",
}


def named_groups() -> dict[str, str]:
    """The groups design/options.hpp names, `using one_filter = one_of<…>;`, by their name."""
    return dict(NAMED_GROUP.findall(OPTIONS.read_text(encoding="utf-8")))


class Listed:
    """A design's list: the kinds it takes, in order, its groups of kinds that exclude each other, and what a kind needs: for
    each such kind, a list of the kinds that would do for each thing it needs."""

    def __init__(self, listed: str, named: dict[str, str] = {}):
        listed = re.sub(r"\w+", lambda m: named.get(m.group(0), m.group(0)), listed)
        self.needs = {kind: [re.findall(r"kind::(\w+)", one) for one in re.findall(r"one_of<[^<>]*>|kind::\w+", needed)] for kind, needed in NEED.findall(listed)}
        listed = NEED.sub(r"kind::\1", listed)
        self.kinds = re.findall(r"kind::(\w+)", listed)
        self.groups = [re.findall(r"kind::(\w+)", group) for group in GROUP.findall(listed)]

    def __contains__(self, kind: str) -> bool:
        return kind in self.kinds

    def group_of(self, kind: str) -> set[str]:
        """The group @p kind is in, else the kind alone."""
        return next((set(g) for g in self.groups if kind in g), {kind})


def kinds() -> tuple[dict[str, str], dict[str, str]]:
    """Each kind of design::kind, in order, with its label, the option types its comment starts with, and what it is, the rest."""
    text = OPTIONS.read_text(encoding="utf-8")
    body = text[text.index("namespace kind {"):text.index("} // namespace kind")]
    labels, meanings = {}, {}
    for name, comment in KIND.findall(body):
        spelled, _, meaning = comment.partition(": ")
        labels[name] = re.sub(r"\b([A-Z]\w*)\b", r"`\1`", spelled)
        meanings[name] = meaning
    return labels, meanings


def lists() -> dict[str, Listed]:
    """Each design's list of kinds, by design name, an alias resolved to the list it names."""
    found: dict[str, Listed | str] = {}
    named = named_groups()
    for header in sorted(HEADERS.rglob("*.hpp")):
        text = header.read_text(encoding="utf-8")
        unread = sorted(set(DECLARED.findall(text)) - {design for design, _, _ in LIST.findall(text)})
        if unread:
            sys.exit(f"option_table: {header.relative_to(ROOT)} declares {', '.join(d + '_options' for d in unread)} in a form "
                     "this script does not read: write `using <design>_options = option_set<kind::…>;` or `= <other>_options;`")
        for design, listed, alias in LIST.findall(text):
            if words := set(re.findall(r"\w+", re.sub(r"//.*|\bkind::\w+", "", listed))) - {"design", "detail", "one_of", "needs", *named}:
                sys.exit(f"option_table: {design}_options has {', '.join(sorted(words))}, which this script does not read: list kinds, needs<…>, one_of<…>, or a group design/options.hpp names")
            if design in found:
                sys.exit(f"option_table: {design}_options is declared twice ({header.relative_to(ROOT)})")
            found[design] = alias if alias else Listed(listed, named)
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


NAMESPACE_OPEN = re.compile(r"^\s*namespace\s+([\w:]*)\s*\{")
NAMESPACE_CLOSE = re.compile(r"^\s*\}\s*//\s*namespace\b")
OPTION_KIND = re.compile(r"^\s*using option_kind\s*=")


def outside_design() -> list[str]:
    """Every option type declared outside namespace damp::design, as header:line: each is spelled design::X (AGENTS.md).
    design::detail::Absent, the stand-in for a kind left out, is no option a user spells."""
    found = []
    for header in sorted(HEADERS.rglob("*.hpp")):
        stack: list[str] = []
        for number, line in enumerate(header.read_text(encoding="utf-8").splitlines(), 1):
            opened = NAMESPACE_OPEN.match(line)
            if opened:
                stack.append(opened.group(1))
                if "}" in line[opened.end():]:
                    stack.pop()
            elif NAMESPACE_CLOSE.match(line):
                stack.pop()
            elif OPTION_KIND.match(line) and "::".join(stack) not in ("damp::design", "damp::design::detail"):
                found.append(f"{header.relative_to(ROOT).as_posix()}:{number} (in {'::'.join(stack) or 'the global namespace'})")
    return found


LIMITS_STRUCT = re.compile(r"^\s*struct\s+(?:\[\[nodiscard\]\]\s+)?(\w+Limits)\b(?!.*;)")
LIMITS_WAITING = {  # each a limits struct that is no option yet: what retires it (#701)
    "TrajectoryLimits": "part 4 of #701, the motion pack",
}


def limits_no_option() -> list[str]:
    """Every public struct …Limits that is no design option, as header:line: a law's limits are read and set as the options
    its design takes, and the struct that stores them is in a detail namespace (#701). LIMITS_WAITING names the ones left."""
    found, seen = [], set()
    for header in sorted(HEADERS.rglob("*.hpp")):
        lines = header.read_text(encoding="utf-8").splitlines()
        stack: list[str] = []
        for number, line in enumerate(lines, 1):
            opened = NAMESPACE_OPEN.match(line)
            if opened:
                stack.append(opened.group(1))
                if "}" in line[opened.end():]:
                    stack.pop()
                continue
            if NAMESPACE_CLOSE.match(line):
                stack.pop()
                continue
            named = LIMITS_STRUCT.match(line)
            where = "::".join(stack).split("::")
            if not named or "detail" in where or "kind" in where:
                continue
            body = []
            for text in lines[number:]:
                if text.startswith("};"):
                    break
                body.append(text)
            if named.group(1) in LIMITS_WAITING:
                seen.add(named.group(1))
            elif not any(OPTION_KIND.match(text) for text in body):
                found.append(f"{header.relative_to(ROOT).as_posix()}:{number}: {named.group(1)}")
    return found + [f"LIMITS_WAITING names {name}, which no header declares: take it off the list" for name in sorted(set(LIMITS_WAITING) - seen)]


REFUSAL = re.compile(r"if constexpr \(\s*((?:damp::is_same_v<K, kind::\w+>[\s|]*)+)\) \{\s*static_assert\((.*?)\n        \);", re.S)


def unnamed(taken: dict[str, Listed]) -> list[str]:
    """Each design that takes an option whose refusal elsewhere (refuse_known_option) does not name it among the designs that do."""
    found = []
    for tested, message in REFUSAL.findall(OPTIONS.read_text(encoding="utf-8")):
        words = set(re.findall(r"\w+", message.replace("lead-lag designs", "lead_lag").replace("sampled simulations", "simulate_sampled")))
        for kind in re.findall(r"kind::(\w+)", tested):
            found += [f"{kind}: {design}" for design, listed in taken.items() if kind in listed and RUNTIMES.get(design, design) not in words]
    return found


def groups(designs: list[str], taken: dict[str, Listed], rows: list[str]) -> list[list[str]]:
    """The groups of @p designs' table, each its kinds in row order: every design's, merged where they share a kind."""
    merged: list[set[str]] = []
    for d in designs:
        for group in taken[d].groups:
            joined = set(group)
            for other in [m for m in merged if m & joined]:
                joined |= other
                merged.remove(other)
            merged.append(joined)
    for group in merged:
        for d in designs:
            held = {kind for kind in group if kind in taken[d]}
            if len(held) > 1 and not held <= taken[d].group_of(next(iter(held))):
                sys.exit(f"option_table: {d}_options takes {', '.join(sorted(held))} outside one group, which another design of "
                         "its matrix groups: a row's marker would not hold for every column")
    return sorted(([k for k in rows if k in g] for g in merged), key=lambda g: rows.index(g[0]))


def legend_name(kind: str, labels: dict[str, str], meanings: dict[str, str]) -> str:
    """The name of @p kind in a legend: its option type, or what it is when several types are of the kind."""
    return meanings[kind] if " or " in labels[kind] else labels[kind]


def listing(names: list[str], word: str = "and") -> str:
    """A; A and B; A, B, and C."""
    return names[0] if len(names) == 1 else ", ".join(names[:-1]) + (f", {word} " if len(names) > 2 else f" {word} ") + names[-1]


def needs_lines(designs: list[str], taken: dict[str, Listed], rows: list[str], labels: dict[str, str], meanings: dict[str, str]) -> list[str]:
    """What the kinds of @p designs' table need: a line for the kinds that need the same on the same designs, which it names where not every design that takes the kind has the need."""
    lines: dict[tuple[str, str], list[str]] = {}
    for kind in rows:
        takers = [d for d in designs if kind in taken[d]]
        for need in dict.fromkeys(tuple(map(tuple, taken[d].needs[kind])) for d in takers if kind in taken[d].needs):
            having = [d for d in takers if tuple(map(tuple, taken[d].needs.get(kind, []))) == need]
            where = "" if having == takers else "On " + listing([f"`{RUNTIMES.get(d, d)}`" for d in having]) + ", "
            what = listing([listing([legend_name(k, labels, meanings) for k in one], "or") for one in need])
            lines.setdefault((where, what), []).append(legend_name(kind, labels, meanings))
    return [f"- {(s := where + listing(kinds))[0].upper() + s[1:]} {'needs' if len(kinds) == 1 else 'each need'} {what}." for (where, what), kinds in lines.items()]


def matrix(designs: list[str], taken: dict[str, Listed], labels: dict[str, str], meanings: dict[str, str]) -> str:
    """The table of @p designs: a column each, a row per kind any of them takes, a group's rows marked and named under it, and what a kind needs."""
    rows = [kind for kind in labels if any(kind in taken[d] for d in designs)]
    grouped = groups(designs, taken, rows)
    marker = {kind: MARKS[i] for i, group in enumerate(grouped) for kind in group}
    lines = ["| Option | " + " | ".join(f"`{RUNTIMES.get(d, d)}`" for d in designs) + " |",
             "| --- |" + " --- |" * len(designs)]
    for kind in rows:
        cells = ["✓" if kind in taken[d] else "" for d in designs]
        label = f"{labels[kind]} {marker[kind]}" if kind in marker else labels[kind]
        lines.append(f"| {label} | " + " | ".join(cells) + " |")
    under = [f"- {MARKS[i]} At most one of {listing([legend_name(k, labels, meanings) for k in group])} per call." for i, group in enumerate(grouped)]
    under += needs_lines(designs, taken, rows, labels, meanings)
    if under:
        lines += ["", *under]
    return "\n".join(lines) + "\n"


def main() -> int:
    write = "--write" in sys.argv[1:]
    sys.stdout.reconfigure(encoding="utf-8")  # a stale matrix's difference has its ✓, which a Windows pipe's code page has not
    labels, meanings = kinds()
    taken = lists()
    for design, listed in taken.items():
        unknown = [k for k in listed.kinds if k not in labels]
        if unknown:
            sys.exit(f"option_table: {design}_options lists {', '.join(unknown)}, not a kind of design/options.hpp")
        for kind, needed in listed.needs.items():
            if missing := [k for one in needed for k in one if k not in listed]:
                sys.exit(f"option_table: {design}_options says that {kind} needs {', '.join(missing)}, which the design does not take")
    misplaced = outside_design()
    if misplaced:
        print("option_table: an option type is spelled design::X, so it is declared in namespace damp::design; these are not:\n  " + "\n  ".join(misplaced))
        return 1

    storage = limits_no_option()
    if storage:
        print("option_table: a public limits struct that is no design option (#701): set and read a law's limits as its design's options "
              "(design/detail/limit_options.hpp), and keep their storage in a detail namespace:\n  " + "\n  ".join(storage))
        return 1

    left_out = unnamed(taken)
    if left_out:
        print("option_table: refuse_known_option's message for an option (design/options.hpp) names the designs that take it; it leaves out:\n  "
              + "\n  ".join(left_out))
        return 1

    doc = DOC.read_text(encoding="utf-8")
    placed: list[str] = []
    stale: list[str] = []

    def render(m: re.Match[str]) -> str:
        designs = m.group(2).split()
        missing = [d for d in designs if d not in taken]
        if missing:
            sys.exit(f"option_table: {DOC.relative_to(ROOT)} names {', '.join(missing)}, which no header lists as <design>_options")
        placed.extend(designs)
        table = matrix(designs, taken, labels, meanings)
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
