#!/usr/bin/env python3
"""Damp's reference site: a page per design and per option, written from the headers.

MrDocs (Clang) reads inc/damp into XML, tools/option_table.py gives each design's option list,
and this script writes static HTML into docs/site/build/, ready for GitHub Pages:

    docs/site/build/index.html
    docs/site/build/design.<name>.html     one per design in DESIGNS
    docs/site/build/option.<Type>.html     one per option type those designs take

The text is the headers' Doxygen, as MrDocs parses it: a paragraph, a list, @f$ and @f[ math, a code
block, @note, @see, @param, @return, @ref, and @par Title for a heading. Markdown headings and
tables are not parsed: they come out as plain text.

MrDocs: --mrdocs PATH, else $MRDOCS, else the newest C:/Tools/MrDocs-*/bin/mrdocs.exe, else mrdocs on PATH.

Usage (from repo root):
  python3 tools/gen_site.py             # or: make site
  py -3 tools/gen_site.py --mrdocs C:/Tools/MrDocs-0.8.0/bin/mrdocs.exe
"""
from __future__ import annotations

import argparse
import glob
import html
import os
import re
import shutil
import subprocess
import sys
import tempfile
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
INC = ROOT / "inc"
SITE = ROOT / "docs" / "site"
BUILD = SITE / "build"
sys.path.insert(0, str(ROOT / "tools"))
import option_table  # noqa: E402

# Every design option_table.py knows: each lists its options in one place, so each gets a page.
DESIGNS = sorted(option_table.lists())

# Headers MrDocs never reads: simulation/ needs plotlypp, and the alternative math backends
# redefine MathBackend when compiled alone.
SKIP_DIRS = {"simulation"}
SKIP_FILES = {"series_backend.hpp", "damp_backend.hpp", "matlab.hpp", "workbench.hpp"}

GITHUB = "https://github.com/Wetmelon/damp"


# --- MrDocs -------------------------------------------------------------------------------------

def find_mrdocs(given: str | None) -> Path:
    for c in [given, os.environ.get("MRDOCS")]:
        if c:
            return Path(c)
    found = sorted(glob.glob("C:/Tools/MrDocs-*/bin/mrdocs.exe"))
    if found:
        return Path(found[-1])
    on_path = shutil.which("mrdocs")
    if on_path:
        return Path(on_path)
    sys.exit("gen_site: MrDocs not found (--mrdocs PATH, or MRDOCS=...)")


def page_headers() -> list[Path]:
    """The headers that hold a page's symbols: each design in DESIGNS, every result type and every option type.

    MrDocs compiles each input header as its own translation unit, so reading only these (about
    40 of 188) is what keeps a run short; the rest still reach it through their includes.
    """
    defines = re.compile(
        r"using option_kind\s*=|^struct\s+\[\[nodiscard\]\]\s+\w+Result\b|^(?:\[\[nodiscard\]\]\s*)?(?:constexpr|consteval|inline)\b[^;={]*?\b(" + "|".join(DESIGNS) + r")\s*\(",
        re.M,
    )
    return sorted(
        p for p in (INC / "damp").rglob("*.hpp")
        if p.name not in SKIP_FILES and not SKIP_DIRS & set(p.relative_to(INC / "damp").parts) and defines.search(p.read_text(encoding="utf-8"))
    )


# MrDocs (0.8.0 to 2026.11.10) drops the space after a "]" that opens no link, in prose and in code
# spans alike ("[s] back" becomes "[s]back"), and links "[u] (left)" to "left": cppalliance/mrdocs#1394
# and #1395. Its copy of the headers carries this character there instead, which Corpus reads as a space.
SPACE = ""


def mask_brackets(text: str) -> str:
    """@p text with each "] " in a comment written "]" + SPACE; the code is left as it is."""
    out, in_block = [], False
    for line in text.splitlines(keepends=True):
        if in_block or line.lstrip().startswith("/*"):
            in_block = "*/" not in line
            line = line.replace("] ", "]" + SPACE)
        elif "//" in line:
            code, _, note = line.partition("//")
            line = code + "//" + note.replace("] ", "]" + SPACE)
        out.append(line)
    return "".join(out)


def run_mrdocs(mrdocs: Path, work: Path) -> Path:
    """Runs MrDocs on a copy of inc/damp (mask_brackets) with its bundled libc++ and returns the XML's path."""
    work.mkdir(parents=True, exist_ok=True)
    share = mrdocs.resolve().parents[1] / "share" / "mrdocs" / "headers"
    names = sorted({p.name for p in page_headers()})
    inc = work / "inc"
    for p in INC.rglob("*.hpp"):
        dst = inc / p.relative_to(INC)
        dst.parent.mkdir(parents=True, exist_ok=True)
        dst.write_text(mask_brackets(p.read_text(encoding="utf-8")), encoding="utf-8")
    tu = work / "tu.cpp"
    tu.write_text('#include "damp/control.hpp"\n')
    (work / "compile_commands.json").write_text(
        '[{"directory": "%s", "file": "%s", "arguments": ["clang++", "-std=c++20", "-I%s", "-c", "tu.cpp"]}]'
        % (work.as_posix(), tu.as_posix(), inc.as_posix())
    )
    yml = [
        f"source-root: {work.as_posix()}",
        f"input: [{(inc / 'damp').as_posix()}]",
        "recursive: true",
        "exclude: [" + ", ".join((inc / "damp" / d).as_posix() for d in sorted(SKIP_DIRS)) + "]",
        "file-patterns: [" + ", ".join(f'"{n}"' for n in names) + "]",
        "generator: xml",
        "multipage: false",
        f"includes: [{inc.as_posix()}]",
        "use-system-stdlib: false",
        "use-system-libc: false",
        f"stdlib-includes: [{(share / 'libcxx').as_posix()}, {(share / 'clang' / 'include').as_posix()}]",
        f"libc-includes: [{(share / 'libc-stubs').as_posix()}]",
    ]
    (work / "mrdocs.yml").write_text("\n".join(yml) + "\n")
    out = work / "xml"
    run = subprocess.run([str(mrdocs), "mrdocs.yml", "compile_commands.json", f"--output={out.as_posix()}"], cwd=work, capture_output=True, text=True, encoding="utf-8", errors="replace")
    log = BUILD / "mrdocs.log"
    log.write_text(run.stdout + run.stderr, encoding="utf-8")
    if run.returncode != 0:
        sys.exit(f"gen_site: MrDocs failed (exit {run.returncode}); its log is {log.relative_to(ROOT).as_posix()}\n" + (run.stdout + run.stderr)[-2000:])
    return out / "reference.xml"


# --- The corpus ---------------------------------------------------------------------------------

class Corpus:
    """MrDocs' symbols by id, the option types by kind, and the pages that exist."""

    def __init__(self, xml: Path):
        self.root = ET.fromstring(xml.read_text(encoding="utf-8").replace(SPACE, " "))
        self.by_id: dict[str, ET.Element] = {}
        for e in self.root.iter():
            i = e.find("id")
            if i is not None and e.find("name") is not None and e.tag not in ("param", "identifier", "reference"):
                self.by_id.setdefault(i.text, e)
        self.options: dict[str, list[ET.Element]] = {}
        for rec in self.root.iter("record"):
            k = self.option_kind(rec)
            if k:
                self.options.setdefault(k, [])
                names = [r.findtext("name") for r in self.options[k]]
                if rec.findtext("name") not in names:
                    self.options[k].append(rec)
                elif rec.find("template/primary") is None:  # the primary template, not a specialization
                    self.options[k][names.index(rec.findtext("name"))] = rec
        self.pages: dict[str, str] = {}  # symbol id -> page file

    def members(self, rec: ET.Element, what: str) -> list[ET.Element]:
        """A record's public members of one kind, in the order the header declares them."""
        ms = [self.by_id[i] for i in (rec.findtext(f"interface/public/{what}") or "").split() if i in self.by_id]
        return sorted(ms, key=lambda m: int(m.findtext(".//loc//lineNumber") or 0))  # a member's location sits one level deeper

    def option_kind(self, rec: ET.Element) -> str | None:
        for t in self.members(rec, "typedefs"):
            if t.findtext("name") == "option_kind":
                return type_text(t.find("type")).split("::")[-1]
        return None

    def functions(self, name: str) -> list[ET.Element]:
        fs = [
            f for f in self.root.iter("function")
            if f.findtext("name") == name and f.find("loc/defLoc") is not None and self.by_id.get(f.findtext("parent") or "", ET.Element("x")).findtext("name") == "design"
        ]
        return sorted(fs, key=lambda f: int(f.findtext("loc/defLoc/lineNumber") or 0))


# --- Types and signatures -----------------------------------------------------------------------

def name_text(n: ET.Element | None) -> str:
    if n is None:
        return "?"
    idn = n.find("identifier")
    if idn is None:
        idn = n.find("specialization")
    if idn is None:
        return "?"
    s = idn.findtext("identifier") or ""
    pre = idn.find("prefix")
    if pre is not None:
        s = name_text(pre) + "::" + s
    args = idn.find("templateArgs")
    if args is not None:
        s += "<" + ", ".join(targ_text(a) for a in args) + ">"
    return s


def targ_text(a: ET.Element) -> str:
    t = a.find("type")
    if t is not None:
        return type_text(t)
    for path in ("value/written", "value", "written", "name"):
        v = a.findtext(path)
        if v and v.strip():
            return v.strip()
    return "?"


def type_text(t: ET.Element | None) -> str:
    """A type as written, with damp::type_identity_t<X> shown as X (it only stops deduction)."""
    if t is None:
        return "?"
    for c in t:
        k = c.tag
        if k == "named":
            s = name_text(c.find("name"))
            for wrapper in ("damp::type_identity_t<", "type_identity_t<"):
                if s.startswith(wrapper) and s.endswith(">"):
                    s = s[len(wrapper):-1]
            return ("const " if c.find("isConst") is not None else "") + s
        if k in ("lValueReference", "rValueReference"):
            amp = "&" if k == "lValueReference" else "&&"
            return type_text(c.find("pointeeType")) + amp + ("..." if c.find("isPackExpansion") is not None else "")
        if k == "pointer":
            return type_text(c.find("pointeeType")) + "*"
        if k == "array":
            return type_text(c.find("elementType")) + "[" + (c.findtext("bounds/written") or "") + "]"
        if k == "auto":
            return "auto"
        if k in ("pointeeType", "elementType", "type"):
            return type_text(c)
    return "?"


def signature(f: ET.Element, qualified: str) -> str:
    ps = ", ".join(f"{type_text(p.find('type'))} {p.findtext('name') or ''}".strip() for p in f.findall("params/param"))
    return f"{qualified}({ps})"


# --- Doc comments to HTML -----------------------------------------------------------------------

def esc(s: str | None) -> str:
    return html.escape(s or "", quote=True)


def inline_nodes(nodes: list[ET.Element], c: Corpus) -> str:
    out = []
    for n in nodes:
        k = n.tag
        if k == "text":
            out.append(esc(n.findtext("literal")))
        elif k == "code":
            out.append(f"<code>{inlines(n, c) or esc(n.findtext('literal'))}</code>")
        elif k == "math":
            out.append(f"\\({esc(n.findtext('literal'))}\\)")
        elif k == "reference":
            page = c.pages.get(n.findtext("id") or "")
            txt = esc(n.findtext("literal"))
            out.append(f'<a href="{page}"><code>{txt}</code></a>' if page else f"<code>{txt}</code>")
        elif k in ("emph", "strong"):
            tag = "em" if k == "emph" else "strong"
            out.append(f"<{tag}>{inlines(n, c)}</{tag}>")
        elif k == "link":
            out.append(f'<a href="{esc(n.findtext("href"))}">{inlines(n, c)}</a>')
        else:
            out.append(inlines(n, c) or esc(n.findtext("literal")))
    return "".join(out).strip()


def inlines(e: ET.Element | None, c: Corpus) -> str:
    if e is None:
        return ""
    ch = e.find("children")
    return inline_nodes(list(ch) if ch is not None else [], c)


def block(b: ET.Element, c: Corpus) -> str:
    k = b.tag
    if k == "paragraph":
        return f"<p>{inlines(b, c)}</p>"
    if k == "list":
        tag = "ol" if b.findtext("listKind") == "ordered" else "ul"
        items = "".join(f"<li>{blocks(li.find('blocks'), c)}</li>" for li in b.findall("items/listItem"))
        return f"<{tag} class=plain>{items}</{tag}>"
    if k == "math":
        return f"<p>\\[{esc(b.findtext('literal'))}\\]</p>"
    if k == "code":
        return f"<pre><code class=hl>{esc(b.findtext('literal'))}</code></pre>"
    if k == "admonition":
        kind = b.findtext("admonish") or "note"
        return f'<div class="adm"><b>{esc(kind.capitalize())}</b>{blocks(b.find("blocks"), c)}</div>'
    if k == "heading":
        return f"<h4>{inlines(b, c)}</h4>"
    return ""


def blocks(parent: ET.Element | list[ET.Element] | None, c: Corpus) -> str:
    if parent is None:
        return ""
    return "".join(block(b, c) for b in parent)


def brief(e: ET.Element, c: Corpus) -> str:
    return inlines(e.find("doc/brief"), c)


def sees(e: ET.Element, c: Corpus) -> list[str]:
    return [inlines(s, c) for s in e.findall("doc/sees/see")]


# --- The conventions (AGENTS.md, "Reference pages") ---------------------------------------------

SECTIONS = ("Options", "Errors", "Algorithm")


def heading_text(b: ET.Element) -> str:
    return "".join(t.text or "" for t in b.iter("literal")).strip()


def split_sections(doc: ET.Element | None) -> tuple[list[ET.Element], dict[str, list[ET.Element]]]:
    """A comment's body, and the blocks under each @par this generator reads (Options, Errors, Algorithm)."""
    body: list[ET.Element] = []
    secs: dict[str, list[ET.Element]] = {}
    cur = body
    for b in list(doc) if doc is not None else []:
        if b.tag == "heading" and heading_text(b) in SECTIONS:
            cur = secs.setdefault(heading_text(b), [])
            continue
        if b.tag == "heading":
            cur = body
        if b.tag == "admonition" and "Compare with MATLAB" in "".join(t.text or "" for t in b.iter("literal")):
            secs.setdefault("MATLAB", []).append(b)
            continue
        cur.append(b)
    return body, secs


def keyed_items(blocks_: list[ET.Element], c: Corpus) -> list[tuple[list[str], str]]:
    """The items of an @par list, each split into the names its leading code spans give and the rest, as HTML."""
    out = []
    for lst in (b for b in blocks_ if b.tag == "list"):
        for li in lst.findall("items/listItem"):
            blk = li.find("blocks")
            bs = list(blk) if blk is not None else []
            if not bs or bs[0].tag != "paragraph":
                continue
            ch = bs[0].find("children")
            nodes = list(ch) if ch is not None else []
            names: list[str] = []
            i = 0
            while i < len(nodes):
                n = nodes[i]
                lit = (n.findtext("literal") or "") if n.tag == "text" else ""
                if n.tag == "code":
                    names.append("".join(t.text or "" for t in n.iter("literal")).strip())
                elif n.tag == "text" and lit.strip() in (",", "", "or", ", or"):
                    pass
                elif n.tag == "text" and lit.lstrip().startswith(":"):
                    rest = ET.Element("text")
                    ET.SubElement(rest, "literal").text = lit.lstrip()[1:]
                    nodes = [rest] + nodes[i + 1:]
                    break
                else:
                    break
                i += 1
            if names:
                html_ = "<p>" + inline_nodes(nodes, c) + "</p>" + blocks(bs[1:], c)
                out.append((names, html_))
    return out


# Types the field tables show under another name: a maintainer's expression, not something to write.
DISPLAY_TYPES = {"Bounds<detail::weight_size<TQ>(), T>": "Bounds<NI, T>"}


def shown_type(t: ET.Element | None) -> str:
    s = type_text(t)
    return DISPLAY_TYPES.get(s, s)


def example_uses(name: str) -> list[tuple[str, str]]:
    """The examples whose deploy header calls design::<name>, with that header's @brief."""
    out = []
    for h in sorted((ROOT / "examples").glob("*/*/*_controller.hpp")):
        text = h.read_text(encoding="utf-8")
        if f"design::{name}(" in text:
            m = re.search(r"@brief\s+(.*)", text)
            out.append((h.parent.relative_to(ROOT).as_posix(), m.group(1).strip() if m else ""))
    return out


# --- Pages --------------------------------------------------------------------------------------

def layout(title: str, crumb: str, body: str, nav: str, toc: list[tuple[str, str]]) -> str:
    toc_html = "".join(f'<a href="#{a}">{esc(t)}</a>' for a, t in toc)
    return f"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8">
<meta name="viewport" content="width=device-width, initial-scale=1">
<title>{esc(title)} · Damp</title>
<link rel="stylesheet" href="https://fonts.googleapis.com/css2?family=Inter+Tight:wght@600;700&family=Inter:wght@400;500;600&family=JetBrains+Mono:wght@400;600&display=swap">
<link rel="stylesheet" href="style.css">
<script>try{{const t=localStorage.getItem("damp-theme");if(t)document.documentElement.dataset.theme=t}}catch(e){{}}</script>
</head>
<body>
<header class="top">
  <a class="logo" href="index.html">damp</a><span class="ver">C++20, header-only</span>
  <input id="q" type="search" placeholder="Filter the reference" aria-label="Filter the reference">
  <div class="theme" role="group" aria-label="Theme"><button type="button" data-t="light">Light</button><button type="button" data-t="dark">Dark</button><button type="button" data-t="">Auto</button></div>
</header>
<div class="shell">
<nav class="side" id="side" aria-label="Reference">{nav}</nav>
<main>
<div class="crumb">{crumb}</div>
{body}
</main>
<nav class="toc" aria-label="On this page"><b>On this page</b>{toc_html}</nav>
</div>
<script src="site.js"></script>
<script>window.MathJax={{tex:{{inlineMath:[["\\\\(","\\\\)"]]}},svg:{{fontCache:"global"}}}};</script>
<script defer src="https://cdnjs.cloudflare.com/ajax/libs/mathjax/3.2.2/es5/tex-svg.min.js"></script>
</body>
</html>
"""


def details(summary: str, inner: str, sub: str = "", open_: bool = False) -> str:
    f = f'<span class="f">{sub}</span>' if sub else ""
    return f'<details{" open" if open_ else ""}><summary>{summary}{f}</summary><div class="body">{inner}</div></details>'


def section(id_: str, title: str, inner: str, toc: list[tuple[str, str]], body: list[str]) -> None:
    if inner:
        toc.append((id_, title))
        body.append(f'<h2 id="{id_}">{esc(title)}</h2>{inner}')


class Design:
    """A design's overloads, read by the conventions: their bodies, parameters and @par sections."""

    def __init__(self, name: str, c: Corpus):
        self.name, self.c = name, c
        # An overload whose @brief starts "Refuses" exists only to fail a wrong call at compile time: not a form.
        self.fs = [f for f in c.functions(name) if not inlines(f.find("doc/brief"), c).startswith("Refuses")]
        self.parts = [split_sections(f.find("doc/document")) for f in self.fs]
        self.option_notes: dict[str, list[str]] = {}
        for _, secs in self.parts:
            for names, html_ in keyed_items(secs.get("Options", []), c):
                for n in names:
                    self.option_notes.setdefault(n, []).append(html_)

    def call(self, f: ET.Element) -> str:
        """The form's short label, name(params); with the parameters' types when another form has the same names."""
        def plain(f: ET.Element) -> str:
            return f"{self.name}(" + ", ".join(p.findtext("name") or "" for p in f.findall("params/param")) + ")"

        if sum(plain(g) == plain(f) for g in self.fs) < 2:
            return plain(f)
        typed = []
        for p in f.findall("params/param"):
            t = type_text(p.find("type")).replace("const ", "").replace("&", "").replace("...", "")
            while re.search(r"<[^<>]*>", t):
                t = re.sub(r"<[^<>]*>", "", t)
            typed.append(f"{t.split('::')[-1]} {p.findtext('name') or ''}".strip())
        return f"{self.name}(" + ", ".join(typed) + ")"


def design_page(d: Design, taken: list[str]) -> tuple[str, list[tuple[str, str]]]:
    c, fs, name = d.c, d.fs, d.name
    q = f"design::{name}"
    header = fs[0].findtext("loc/defLoc/shortPath") or ""
    first_body = d.parts[0][0]
    lede = inlines(first_body[0], c) if first_body and first_body[0].tag == "paragraph" else brief(fs[0], c)
    body = [f"<h1>{esc(q)}</h1>", f'<p class="lede">{lede}</p>', f'<div class="meta"><span>Header <b>&lt;{esc(header)}&gt;</b></span></div>']
    toc: list[tuple[str, str]] = []

    syn = "".join(f"<pre><code class=hl>{esc(signature(f, q))}</code></pre><p>{brief(f, c)}</p>" for f in fs)
    section("syntax", "Syntax", f'<div class="syn">{syn}</div>', toc, body)

    desc = '<button class="reset" id="expand" type="button">Expand all</button>'
    for i, f in enumerate(fs):
        bs = d.parts[i][0][1:] if i == 0 and lede != brief(fs[0], c) else d.parts[i][0]
        desc += details(f"<code>{esc(d.call(f))}</code><span class=s>— {brief(f, c)}</span>", blocks(bs, c), open_=(i == 0))
    section("description", "Description", desc, toc, body)

    # Required inputs: every @param, once by name, with the forms that read it differently.
    params: dict[str, list[tuple[str, str, str]]] = {}
    for f in fs:
        docs = {p.findtext("name"): p for p in f.findall("doc/params/param")}
        for p in f.findall("params/param"):
            n = p.findtext("name") or ""
            params.setdefault(n, []).append((d.call(f), shown_type(p.find("type")), inlines(docs.get(n), c)))
    order = sorted(params, key=lambda n: (n == "opts", list(params).index(n)))
    req = ""
    for n in order:
        uses = params[n]
        texts = list(dict.fromkeys(t for _, _, t in uses if t))
        types = list(dict.fromkeys(ty for _, ty, _ in uses))
        if len(texts) > 1:
            inner = "".join(f"<p><code>{esc(next(u[0] for u in uses if u[2] == t))}</code>: {t}</p>" for t in texts)
        else:
            inner = f"<p>{texts[0]}</p>" if texts else ""
        req += details(f"<code>{esc(n)}</code><span class=s>— {texts[0] if texts else ''}</span>", inner, esc(" | ".join(types)))
    section("inputs", "Input arguments", req, toc, body)

    opt = "<p>The options trail in any order, at most one of each kind.</p>" if taken else ""
    for k in taken:
        recs = c.options.get(k, [])
        if not recs:
            continue
        names = [r.findtext("name") or "" for r in recs]
        notes = list(dict.fromkeys(h for n in names for h in d.option_notes.get(n, [])))
        inner = "".join(f'<p><a href="{c.pages.get(r.findtext("id") or "", "#")}"><code>{esc(r.findtext("name"))}</code></a>: {brief(r, c)}</p>' for r in recs) if len(recs) > 1 else ""
        if notes:
            inner += f"<h4>On {esc(q)}</h4>" + "".join(notes)
        inner += f'<a class="more" href="{c.pages.get(recs[0].findtext("id") or "", "#")}">Read more about {esc(names[0]) if len(recs) == 1 else "each"} →</a>'
        summary = brief(recs[0], c) if len(recs) == 1 else "one of these."
        opt += details(f"<code>{esc(', '.join(names))}</code><span class=s>— {summary}</span>", inner)
    section("opt", "Options", opt, toc, body)

    out = ""
    for f in fs:
        ret = f.find("doc/returns/returns")
        if ret is None:
            continue
        out = f"<p>{inlines(ret, c)}</p>"
        ref = next((r for r in ret.iter("reference")), None)
        rec = c.by_id.get(ref.findtext("id") or "") if ref is not None else None
        if rec is not None:
            rows = "".join(
                f'<tr><td data-l="Member"><code>{esc(v.findtext("name"))}</code></td><td data-l="Meaning">{brief(v, c)}</td></tr>'
                for v in c.members(rec, "variables")
            )
            out += f'<div class="scroll"><table class="stack"><thead><tr><th>Member</th><th>Meaning</th></tr></thead><tbody>{rows}</tbody></table></div>'
        break
    section("returns", "Output arguments", out, toc, body)

    errs: dict[str, list[str]] = {}
    for i, (_, secs) in enumerate(d.parts):
        label = "" if i == 0 else f"<code>{esc(d.call(fs[i]))}</code>: "
        for names, html_ in keyed_items(secs.get("Errors", []), c):
            html_ = html_.replace("<p>", "<p>" + label, 1)
            for n in names:
                errs.setdefault(n, [])
                if html_ not in errs[n]:
                    errs[n].append(html_)
    rows = "".join(f'<tr><td data-l="DesignStatus"><code>{esc(s)}</code></td><td data-l="When">{"".join(h)}</td></tr>' for s, h in errs.items())
    section("errors", "Errors", f'<div class="scroll"><table class="stack"><thead><tr><th>DesignStatus</th><th>When</th></tr></thead><tbody>{rows}</tbody></table></div>' if errs else "", toc, body)

    algo = "".join(blocks(secs.get("Algorithm", []), c) for _, secs in d.parts)
    section("algorithm", "Algorithm", algo, toc, body)

    mat = list(dict.fromkeys(blocks(a.find("blocks"), c) for _, secs in d.parts for a in secs.get("MATLAB", [])))
    section("matlab", "Compare with MATLAB®", "".join(mat), toc, body)

    refs = list(dict.fromkeys(s for f in fs for s in sees(f, c)))
    section("see", "References", '<ul class="plain">' + "".join(f"<li>{r}</li>" for r in refs) + "</ul>" if refs else "", toc, body)

    ex = example_uses(name)
    section("examples", "Examples", '<div class="ex">' + "".join(
        f'<a href="{GITHUB}/tree/main/{esc(p)}"><b>{esc(p.split("/")[-1])}</b><p>{esc(b)}</p></a>' for p, b in ex) + "</div>" if ex else "", toc, body)
    return "\n".join(body), toc


def option_page(rec: ET.Element, kind: str, c: Corpus, lists: dict[str, list[str]], designs: list[Design]) -> tuple[str, list[tuple[str, str]]]:
    name = rec.findtext("name") or ""
    header = rec.findtext("loc/defLoc/shortPath") or ""
    fields = c.members(rec, "variables")
    body = [f"<h1>{esc(name)}</h1>", f'<p class="lede">{brief(rec, c)}</p>',
            f'<div class="meta"><span>Header <b>&lt;{esc(header)}&gt;</b></span><span>Kind <b>design::kind::{esc(kind)}</b></span></div>']
    toc: list[tuple[str, str]] = []
    ns = c.by_id.get(rec.findtext("parent") or "", ET.Element("x")).findtext("name")
    spelled = f"{ns}::{name}" if ns and ns != "damp" else name  # as the examples write it, inside namespace damp
    section("syntax", "Syntax", '<pre><code class=hl>' + esc(f"{spelled}{{" + ", ".join(f".{f.findtext('name')} = …" for f in fields) + "}") + "</code></pre>", toc, body)
    section("description", "Description", blocks(rec.find("doc/document"), c), toc, body)
    rows = "".join(
        f'<tr><td data-l="Field"><code>.{esc(f.findtext("name"))}</code></td><td data-l="Type"><code>{esc(shown_type(f.find("type")))}</code></td><td data-l="Meaning">{brief(f, c)}</td></tr>'
        for f in fields
    )
    section("fields", "Fields", f'<div class="scroll"><table class="stack fields"><thead><tr><th>Field</th><th>Type</th><th>Meaning</th></tr></thead><tbody>{rows}</tbody></table></div>' if fields else "", toc, body)
    on = "".join(f'<h3><a href="design.{d.name}.html"><code>design::{esc(d.name)}</code></a></h3>' + "".join(d.option_notes[name]) for d in designs if name in d.option_notes)
    section("designs", "On each design", on, toc, body)
    by = sorted(d for d, ks in lists.items() if kind in ks)
    links = ", ".join(f'<a href="design.{d}.html"><code>design::{d}</code></a>' if d in DESIGNS else f"<code>design::{d}</code>" for d in by)
    section("taken", "Taken by", f"<p>{links}</p>", toc, body)
    refs = sees(rec, c)
    section("see", "References", '<ul class="plain">' + "".join(f"<li>{r}</li>" for r in refs) + "</ul>" if refs else "", toc, body)
    return "\n".join(body), toc


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--mrdocs")
    ap.add_argument("--xml", help="reuse an existing MrDocs reference.xml instead of running MrDocs")
    args = ap.parse_args()
    if args.xml:
        c = Corpus(Path(args.xml))
    else:
        BUILD.mkdir(parents=True, exist_ok=True)
        with tempfile.TemporaryDirectory(prefix="mrdocs-", dir=BUILD) as work:  # one per run: two runs at once don't share it
            c = Corpus(run_mrdocs(find_mrdocs(args.mrdocs), Path(work)))
    lists = option_table.lists()

    kinds = list(dict.fromkeys(k for d in DESIGNS for k in lists[d].kinds))
    option_recs = [(k, r) for k in kinds for r in c.options.get(k, [])]
    for d in DESIGNS:
        for f in c.functions(d):
            c.pages[f.findtext("id") or ""] = f"design.{d}.html"
    for _, r in option_recs:
        c.pages[r.findtext("id") or ""] = f"option.{r.findtext('name')}.html"
    designs = [Design(d, c) for d in DESIGNS]

    nav = "<h4>Designs</h4>" + "".join(f'<a href="design.{d}.html">{esc(d)}</a>' for d in DESIGNS)
    nav += "<h4>Options</h4>" + "".join(f'<a href="option.{r.findtext("name")}.html">{esc(r.findtext("name"))}</a>' for _, r in sorted(option_recs, key=lambda kr: kr[1].findtext("name") or ""))

    BUILD.mkdir(parents=True, exist_ok=True)
    written = 0
    for d in designs:
        body, toc = design_page(d, lists[d.name].kinds)
        (BUILD / f"design.{d.name}.html").write_text(layout(f"design::{d.name}", "Designs", body, nav, toc), encoding="utf-8", newline="\n")
        written += 1
    for k, r in option_recs:
        body, toc = option_page(r, k, c, lists, designs)
        (BUILD / f"option.{r.findtext('name')}.html").write_text(layout(r.findtext("name") or "", "Options", body, nav, toc), encoding="utf-8", newline="\n")
        written += 1
    def row(href: str, name: str, text: str) -> str:
        return f'<tr><td data-l="Name"><a href="{href}"><code>{esc(name)}</code></a></td><td data-l="What it is">{text}</td></tr>'

    table = '<div class="scroll"><table class="stack"><thead><tr><th>Name</th><th>What it is</th></tr></thead><tbody>{}</tbody></table></div>'
    index = "<h1>Damp reference</h1><p class=lede>A page per design and per option, generated from the headers.</p>"
    index += '<h2 id="designs">Designs</h2>' + table.format("".join(row(f"design.{d.name}.html", f"design::{d.name}", brief(d.fs[0], c) if d.fs else "") for d in designs))
    index += '<h2 id="options">Options</h2>' + table.format("".join(
        row(f"option.{r.findtext('name')}.html", r.findtext("name") or "", brief(r, c)) for _, r in sorted(option_recs, key=lambda kr: kr[1].findtext("name") or "")))
    (BUILD / "index.html").write_text(layout("Reference", "", index, nav, [("designs", "Designs"), ("options", "Options")]), encoding="utf-8", newline="\n")
    for f in ("style.css", "site.js"):
        shutil.copyfile(SITE / f, BUILD / f)
    print(f"gen_site: {written + 1} pages in {BUILD.relative_to(ROOT).as_posix()}/")
    return 0


if __name__ == "__main__":
    sys.exit(main())
