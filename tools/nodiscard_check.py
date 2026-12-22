#!/usr/bin/env python3
"""No function in inc/damp repeats the [[nodiscard]] that its return type has.

AGENTS.md, Annotations: [[nodiscard]] goes on the type where it can (`struct [[nodiscard]] FooResult`, Matrix,
ColVec, the status enums), and a function that returns one by value carries none of its own. A function that
returns a bool, a scalar, an optional, a reference, or another unmarked type keeps it.

This script reads every header under inc/damp, collects the marked types, and finds each [[nodiscard]] on a
function that returns one. make runs it with no argument, which names each and exits 1 on any; --fix takes them out.
"""

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
INC = ROOT / "inc" / "damp"
MARKED = re.compile(r"\b(?:struct|class|enum class)\s+\[\[nodiscard\]\]\s+(\w+)")
DECLARED = re.compile(r"\[\[nodiscard\]\]\s+(?=(?:(?:static|constexpr|consteval|inline|friend)\s+)*(?:::)?(?:\w+::)*(\w+))")
FUNCTION = re.compile(r"\s+(?:operator\s*\S+?|\w+)\s*\(")


def past_arguments(text: str, i: int) -> int:
    """The end of the template arguments that open at @p i, or @p i without any."""
    depth = 0
    while i < len(text) and (depth or text[i] == "<"):
        depth += {"<": 1, ">": -1}.get(text[i], 0)
        i += 1
    return i


def repeats(text: str, marked: set[str]) -> list[re.Match]:
    """The [[nodiscard]] of @p text on functions that return a type of @p marked by value."""
    return [m for m in DECLARED.finditer(text) if m.group(1) in marked and FUNCTION.match(text, past_arguments(text, m.end(1)))]


def main() -> int:
    texts = {path: path.read_text(encoding="utf-8") for path in sorted(INC.rglob("*.hpp"))}
    marked = {name for text in texts.values() for name in MARKED.findall(text)}
    count = 0
    for path, text in texts.items():
        found = repeats(text, marked)
        count += len(found)
        if "--fix" in sys.argv:
            for m in reversed(found):
                text = text[:m.start()] + text[m.end():]
            if found:
                path.write_text(text, encoding="utf-8", newline="\n")
        else:
            for m in found:
                print(f"{path.relative_to(ROOT).as_posix()}:{text.count(chr(10), 0, m.start()) + 1}: {m.group(1)} is [[nodiscard]] itself: leave it off the function (tools/nodiscard_check.py --fix)")
    print(f"nodiscard-check: {count} {'taken out' if '--fix' in sys.argv else 'repeated'}")
    return 0 if "--fix" in sys.argv else int(count > 0)


if __name__ == "__main__":
    sys.exit(main())
