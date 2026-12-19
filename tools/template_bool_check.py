#!/usr/bin/env python3
"""No template parameter in inc/damp is a bool.

AGENTS.md, Code style: `HeldObserver<…, true, false>` says nothing where it is read. What a store or a
result holds beyond its base is one parameter of a parts enum (detail/parts.hpp: an enum class whose values
are bits, combined with | and read with has()), and a choice between two behaviors is a two-valued enum
class named for the choice.

This script reads every header under inc/damp, finds each template parameter list, and lists the bool
parameters it declares, of type templates (struct, class, using, concept) and of function templates apart.
`detail::maybe<present, T, Slot>` is left out: it selects a member's type from a named condition, as
std::conditional_t does, and every use passes a named constant (`maybe<kFitted, …>`), never a bare true or false.
Comments are not read. Without --strict it prints one line, the count left, and exits 0; with --strict, or
--list, it names each and --strict exits 1 when any is left.
"""

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
INC = ROOT / "inc" / "damp"
EXEMPT = {"maybe"}  # a type chosen by a named condition, as std::conditional_t: see the docstring
COMMENT = re.compile(r"//[^\n]*|/\*.*?\*/", re.S)


def parameter_lists(text: str):
    """Each template parameter list of @p text: (its offset, its text, what follows it)."""
    for m in re.finditer(r"\btemplate\s*<", text):
        i, depth = m.end(), 1
        while depth and i < len(text):
            depth += {"<": 1, ">": -1}.get(text[i], 0)
            i += 1
        yield m.start(), text[m.end():i - 1], text[i:i + 400]


def bool_parameters():
    """(file, line, kind, name, parameters) for each template with a bool parameter."""
    for path in sorted(INC.rglob("*.hpp")):
        text = COMMENT.sub(lambda c: re.sub(r"[^\n]", " ", c.group(0)), path.read_text(encoding="utf-8"))
        for at, params, rest in parameter_lists(text):
            bools = re.findall(r"\bbool\s+(\w+)", params)
            if not bools:
                continue
            rest = re.sub(r"^\s*requires\b[^\n]*\n", "", rest.lstrip())
            declared = re.match(r"\s*(?:inline\s+)?(?:constexpr\s+)?(struct|class|using|concept)\s+(?:\[\[[^\]]*\]\]\s*)?(\w+)", rest)
            kind = "type" if declared else "function"
            name = declared.group(2) if declared else (re.search(r"(\w+)\s*\(", rest) or re.search(r"(\w+)", rest)).group(1)
            if name in EXEMPT:
                continue
            yield path.relative_to(ROOT).as_posix(), text.count("\n", 0, at) + 1, kind, name, bools


def main() -> int:
    strict, listed = "--strict" in sys.argv, "--list" in sys.argv or "--strict" in sys.argv
    found = list(bool_parameters())
    types = [f for f in found if f[2] == "type"]
    if listed:
        for path, line, kind, name, bools in found:
            print(f"{path}:{line}: {kind} {name}: bool {', bool '.join(bools)}")
    print(f"template-bool-check: {sum(len(f[4]) for f in found)} bool template parameters left, on {len(types)} type templates "
          f"and {len(found) - len(types)} function templates (tools/template_bool_check.py --list names them)")
    return 1 if strict and found else 0


if __name__ == "__main__":
    sys.exit(main())
