#!/usr/bin/env python3
"""A test constant-evaluates every public design:: and mat:: function.

AGENTS.md, Tenets: `constexpr` is guaranteed, and a function declared so may still not be one that a
compiler can evaluate. This script lists the constexpr functions of namespaces damp::design and
damp::mat under inc/damp, and names each that no file of tests/ calls, by its own name, in a constant
expression: a static_assert, or the initializer of a constexpr variable. The compiler then checks that
the call is one. A call in a decltype, sizeof, noexcept, or requires, or in a lambda that is only
defined, evaluates nothing and is not counted, and one inside a test's own helper is not seen.

It reads text: a test's own function of a design's name stands in for it. make runs it, with its own
small cases first, and it exits 1 on any name.
"""

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
NOISE = re.compile(r'//[^\n]*|/\*.*?\*/|"(?:\\.|[^"\\\n])*"|^[ \t]*#[^\n]*', re.S | re.M)
NAMESPACE = re.compile(r"\bnamespace (?:damp::)?(?:design|mat)\s*(?=\{)")
FUNCTION = re.compile(r"\bconstexpr\b[^;=]*?\b(?<!detail::)(?!requires|decltype|noexcept|operator)([a-z]\w*)\s*\(")
CONSTANT = re.compile(r"\bstatic_assert\s*(?=\()|\bconstexpr\b[^;(){}=]*(?:=|(?=\{))")
UNEVALUATED = re.compile(r"\b(?:decltype|sizeof|noexcept|requires\s*(?:\([^(){}]*\)\s*(?=\{))?)\s*(?=[({])")
CALL = re.compile(r"(?<![\w.>:])(?:(?:damp::)?(?:design|mat)::)?([a-z]\w*)\s*(?=[(<])")


def group_end(text: str, i: int) -> int:
    """The end of the bracketed group that opens at @p i, or i + 1 where none does."""
    depth = 0
    while i < len(text):
        depth += (text[i] in "({[") - (text[i] in ")}]")
        i += 1
        if depth <= 0:
            break
    return i


def without(text: str, opening: re.Pattern, stand_in: str) -> str:
    """@p text with each group that follows a match of @p opening, and the match, replaced."""
    out, i = "", 0
    while m := opening.search(text, i):
        out, i = out + text[i:m.start()] + stand_in, group_end(text, m.end())
    return out + text[i:]


def functions(header: str) -> set[str]:
    """The public constexpr functions of a header's design and mat namespaces."""
    text = NOISE.sub(" ", header)
    bodies = [text[m.end() + 1:group_end(text, m.end()) - 1] for m in NAMESPACE.finditer(text)]
    return {f.group(1) for body in bodies for part in without(body, re.compile(r"(?=\{)"), ";").split(";") if (f := FUNCTION.search(part))}


def evaluated(test: str) -> set[str]:
    """The names a test calls in its constant expressions."""
    text, names = NOISE.sub(" ", test), set()
    for m in CONSTANT.finditer(text):
        end = m.end()
        while end < len(text) and text[end] != ";":
            end = group_end(text, end)
        expression = text[m.end():end].strip()
        if not (expression.startswith("[") and expression.endswith("}")):  # else a lambda that is only defined
            names |= set(CALL.findall(without(expression, UNEVALUATED, "")))
    return names


def self_check() -> None:
    """The two readers on a small case each."""
    header = """namespace damp::design {
    namespace detail { constexpr int hidden(int x) { return x; } }
    template<typename T> requires(sizeof(T) > 1)
    [[nodiscard]] constexpr T gain(T k) { return other(k); } // constexpr int noted(int)
    struct Spec { constexpr int member() const { return 1; } };
    inline constexpr int kCount = count(3);
    constexpr Result<2> notch(const Spec& spec, double Ts = {});
    } namespace damp { constexpr int outside(int x) { return x; } }"""
    assert functions(header) == {"gain", "notch"}, functions(header)
    test = """constexpr auto a = design::asserted(1); static_assert([] { auto l = called(2); return l.member(); }());
    const auto b = design::at_run_time(1); constexpr auto c = [](int x) { return defined(x); };
    static_assert(sizeof(decltype(typed(1))) > 0 && requires(int x) { required(x); }); constexpr int helper(int x) { return within(x); }"""
    assert evaluated(test) == {"asserted", "called"}, evaluated(test)


def main() -> int:
    self_check()
    public = {name: path for path in sorted((ROOT / "inc" / "damp").rglob("*.hpp")) if "detail" not in path.parts for name in functions(path.read_text(encoding="utf-8"))}
    called = set().union(*(evaluated(path.read_text(encoding="utf-8")) for path in (ROOT / "tests").glob("*.cpp")))
    missing = sorted(public.keys() - called)
    for name in missing:
        print(f"{public[name].relative_to(ROOT).as_posix()}: no test constant-evaluates {name}: add a static_assert or a constexpr result of it to the suite that tests it (AGENTS.md, Tenets)")
    print(f"constexpr-check: {len(public)} functions, {len(missing)} that no test constant-evaluates")
    return int(bool(missing))


if __name__ == "__main__":
    sys.exit(main())
