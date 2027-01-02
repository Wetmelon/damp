#!/usr/bin/env python3
"""House-style greps for Doxygen comments under inc/damp.

Fails (exit 1) if any of the following appear in inc/damp/**/*.hpp:

  - //! < member-doc dialect (use ///<)
  - leading /// declaration docs (use /** @brief … */; ///< stays for members)
  - Markdown **bold** used as *editorial emphasis* (not math symbols)
  - @note Equivalent to MATLAB… / @note Mirrors MATLAB… (use Compare with)
  - LaTeX @f$ / @f[ on one-line API tags (@brief / @param / @return /
    @retval / @tparam) or on ///< member one-liners — use Unicode there;
    LaTeX is fine in the detailed description body
  - a /** doc block right after another: the first documents nothing
  - an @see that names the author before the title: "Title" (Author, Year), §…
  - a public @brief that opens with a noun and a colon ("The … of …: …"), not
    with its verb (AGENTS.md, "A brief's voice")

Also requires every header to contain exactly one @file tag.

**bold** policy
  Allowed — math symbols / vectors / short notation tokens, e.g. **v**, **x**,
  **R0**, **i_q**, a single Greek letter. Display math in detailed docs may use
  @f$\\mathbf{v}@f$; markdown bold is fine for a short symbol in prose.
  Forbidden — emphasis on English prose: **not**, **Host-only.**, **out of
  scope**, multi-word phrases, section labels. State the fact without markup.

Math placement
  One-liners that feed REFERENCE / IDE hover (@brief, @param, @return, @retval,
  @tparam, ///< …): Unicode (α, ≤, Kᵢ, L_g h, …). Detailed description blocks
  may use @f$...@f$ / @f[...@f].

Public briefs
  Checked: @file's, and every declaration's outside `detail` (a folder or a
  namespace) and outside a class's private and protected parts. Left alone: an
  enumerator's, which names a condition, and a deduction guide's, which opens
  with the call it serves (`TrackedOutputs{0, 2}: NZ from the indices`).

Usage (from repo root):
  python3 tools/doxygen_style_check.py
  # Windows without python3 on PATH:  py -3 tools/doxygen_style_check.py
  # Or:  make doxygen-style-check
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
WET = ROOT / "inc" / "damp"

BANG_MEMBER = re.compile(r"//!<")
# Leading /// declaration doc (not the ///< member form, not a //// rule line).
LEADING_TRIPLE = re.compile(r"^\s*///(?![/<])")
NOTE_EQUIV = re.compile(r"@note\s+Equivalent to MATLAB")
NOTE_MIRROR = re.compile(r"@note\s+Mirrors MATLAB")
SEE_AUTHOR_FIRST = re.compile(r'@see (?:[^"`@]*, "|[^"`@(]*\((?:19|20)\d\d\))')
# **bold** that is not the /** comment opener or **/ closer
BOLD = re.compile(r"(?<!/)\*\*(?!\*)([^*\n]+)\*\*")

# One-line API / member tags that must stay Unicode-friendly for REFERENCE + hover.
ONE_LINE_TAG = re.compile(r"@(?:brief|param|return|retval|tparam)\b")
MEMBER_ONE_LINE = re.compile(r"///(?:/)?<")  # ///< or ////<
LATEX_INLINE = re.compile(r"@f[\$\[]")
DOC_OPEN = re.compile(r"^\s*/\*\*(?![<*])")

# What decides whether a brief is public: its doc block, access labels, and braces, past the comments
# and literals that may hold a brace themselves.
SCOPE = re.compile(
    r"(?P<doc>/\*\*(?![*/]).*?\*/)|//[^\n]*|/\*.*?\*/|\"(?:\\.|[^\"\\\n])*\"|(?<!\w)'(?:\\.|[^'\\\n])*'"
    r"|\b(?P<access>public|protected|private)\s*:(?!:)|(?P<mark>[{};])",
    re.S,
)
NAMESPACE = re.compile(r"\bnamespace\s+([\w:]+)\s*$")
RECORD = re.compile(r"\b(class|struct|union|enum)\s+(?:class\s+)?(?:\[\[\w+\]\]\s*)?[\w:]+\s*(?:<.*>)?\s*(?:final\s*)?(?::[^:].*)?$", re.S)
INTO_DETAIL = re.compile(r"\s*namespace\s+(?:\w+::)*detail\b")
GUIDE = re.compile(r"[^;]*?\b([A-Z]\w*)\s*\([^;]*\)\s*->\s*\1\b")
BRIEF = re.compile(r"@brief\s+(.*?)(?=\n[\s*]*(?:\n|@(?!(?:p|c|ref)\s))|\s*\*/)", re.S)
ASIDE = re.compile(r"`[^`]*`|\([^()]*\)|\[[^\[\]]*\]")
# A verb in the third person, by its s (not -ss, -is, or -us: Loss, This, Continuous), and the nouns that look like one.
VERB = re.compile(r"(?!(?:As|Axes|Dynamics|Errors|Gains|Inputs|Its|Outputs|Poles|Results|States|Terms|Zeros) )[A-Z][a-z]*[a-hj-rtv-z]s\s")

# Math-symbol shapes (no spaces, no sentence punctuation):
#   v, x, A, R0, x1, i_q, v_d, ω (single Greek)
_MATH_SYMBOL = re.compile(
    r"^(?:"
    r"[A-Za-z]"  # single Latin letter (vector / matrix / scalar)
    r"|[A-Za-z][0-9]+"  # R0, x1
    # Multi-letter only with underscore parts so English words (not, only) fail:
    # i_q, x_d, omega_m
    r"|[A-Za-z][A-Za-z0-9]*(?:_[A-Za-z0-9]+)+"
    r"|[\u0370-\u03FF]"  # single Greek letter
    r")$"
)


def is_math_bold(inner: str) -> bool:
    """True if **inner** is a math symbol, not editorial emphasis."""
    s = inner.strip()
    if not s:
        return False
    if any(c.isspace() for c in s):
        return False
    if any(c in s for c in ".,:;!?"):
        return False
    return _MATH_SYMBOL.fullmatch(s) is not None


def is_one_line_api_doc(line: str) -> bool:
    """True if this line is a brief/param/return/… tag or a ///< one-liner."""
    if ONE_LINE_TAG.search(line):
        return True
    # Member docs: "///< text" on the same line as the tag
    if MEMBER_ONE_LINE.search(line):
        return True
    return False


def block_open_after(line: str, in_block: bool) -> bool:
    """Whether a /* … */ comment is still open at the end of `line`."""
    i, n = 0, len(line)
    while i < n:
        if in_block:
            j = line.find("*/", i)
            if j < 0:
                return True
            in_block, i = False, j + 2
        elif line[i] == '"' or (line[i] == "'" and (i == 0 or not (line[i - 1].isalnum() or line[i - 1] == "_"))):
            q, i = line[i], i + 1  # string or char literal (a ' after a digit is a separator)
            while i < n and line[i] != q:
                i += 2 if line[i] == "\\" else 1
            i += 1
        elif line.startswith("//", i):
            return False
        elif line.startswith("/*", i):
            in_block, i = True, i + 2
        else:
            i += 1
    return in_block


def public_briefs(text: str):
    """Yield (line, text) of each public @brief in @p text (see "Public briefs" above)."""
    scopes: list[bool] = []  # per open brace: whether what it holds is public
    head, last = "", 0  # the code since the last brace or semicolon, and where the scan is
    for m in SCOPE.finditer(text):
        head += text[last : m.start()]
        last = m.end()
        if m.group("doc"):
            brief = BRIEF.search(m.group())
            if brief and all(scopes) and not INTO_DETAIL.match(text, last) and not GUIDE.match(text, last):
                yield text.count("\n", 0, m.start() + brief.start()) + 1, " ".join(re.sub(r"\n\s*\*", " ", brief.group(1)).split())
        elif m.group("access"):
            if scopes:
                scopes[-1] = m.group("access") == "public"
            head = ""
        elif m.group("mark"):
            if m.group() == "{":
                namespace, record = NAMESPACE.search(head), RECORD.search(head)
                if namespace:
                    scopes.append("detail" not in namespace.group(1).split("::"))
                else:
                    scopes.append(record is not None and record.group(1) in ("struct", "union"))
            elif m.group() == "}" and scopes:
                scopes.pop()
            head = ""


def opens_with_a_noun(brief: str) -> bool:
    """Whether the first sentence of @p brief has a colon, outside code and parentheses, and no verb first."""
    bare, asides = brief, 1
    while asides:
        bare, asides = ASIDE.subn("", bare)
    return VERB.match(brief) is None and re.search(r"(?<!:):(?:\s|$)", re.split(r"\.\s", bare)[0]) is not None


def check_file(path: Path) -> list[str]:
    text = path.read_text(encoding="utf-8")
    rel = path.relative_to(ROOT).as_posix()
    issues: list[str] = []

    n_file = text.count("@file")
    if n_file == 0:
        issues.append(f"{rel}: missing @file")
    elif n_file > 1:
        issues.append(f"{rel}: multiple @file tags ({n_file})")

    in_block = False
    in_doc = False  # inside a /** block that is not @file's
    after_doc = False  # the line before closed one
    for i, line in enumerate(text.splitlines(), 1):
        if not in_block and LEADING_TRIPLE.match(line):
            issues.append(f"{rel}:{i}: use a /** @brief … */ block, not a leading /// doc (///< is for members)")
        opens_doc = not in_block and bool(DOC_OPEN.match(line))
        if opens_doc and after_doc:
            issues.append(f"{rel}:{i - 1}: a doc block right before another documents nothing: move it to its declaration")
        in_doc = (in_doc or opens_doc) and "@file" not in line
        in_block = block_open_after(line, in_block)
        after_doc = in_doc and not in_block
        in_doc = in_doc and in_block
        if BANG_MEMBER.search(line):
            issues.append(f"{rel}:{i}: use ///< not //! < for member docs")
        if NOTE_EQUIV.search(line):
            issues.append(f"{rel}:{i}: use '@note Compare with MATLAB' not 'Equivalent to'")
        if NOTE_MIRROR.search(line):
            issues.append(f"{rel}:{i}: use '@note Compare with MATLAB' not 'Mirrors'")
        if is_one_line_api_doc(line) and LATEX_INLINE.search(line):
            issues.append(
                f"{rel}:{i}: use Unicode math on @brief/@param/@return/@tparam/member one-liners "
                f"(LaTeX @f$ ok in detailed body only)"
            )
        if SEE_AUTHOR_FIRST.search(line) and rel != "inc/damp/motor/modulation.hpp":  # that file moves to the power pack (#468)
            issues.append(f'{rel}:{i}: cite the title first: @see "Title" (Author, Year)')
        # strip /** and **/ noise for bold search
        stripped = line.replace("/**", "").replace("**/", "")
        for m in BOLD.finditer(stripped):
            inner = m.group(1)
            if not is_math_bold(inner):
                issues.append(
                    f"{rel}:{i}: editorial **bold** (use for math symbols only, "
                    f"not emphasis; saw **{inner}**)"
                )

    if "detail" not in path.relative_to(WET).parts:
        for line, brief in public_briefs(text):
            if opens_with_a_noun(brief):
                issues.append(f"{rel}:{line}: open a public @brief with its verb, not a noun and a colon: {brief[:60]}")

    return issues


def main() -> int:
    if not WET.is_dir():
        print(f"doxygen_style_check: {WET} not found", file=sys.stderr)
        return 2

    issues: list[str] = []
    for path in sorted(WET.rglob("*.hpp")):
        issues.extend(check_file(path))

    if issues:
        print("doxygen-style-check FAILED:", file=sys.stderr)
        for msg in issues:
            print(f"  {msg}", file=sys.stderr)
        print(f"({len(issues)} issue(s))", file=sys.stderr)
        return 1

    print("doxygen-style-check OK")
    return 0


if __name__ == "__main__":
    sys.exit(main())
