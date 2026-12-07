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
import xml.etree.ElementTree as ET
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
INC = ROOT / "inc"
SITE = ROOT / "docs" / "site"
BUILD = SITE / "build"
sys.path.insert(0, str(ROOT / "tools"))
import option_table  # noqa: E402

# ponytail: one design for now; a design joins this list when its page has been reviewed.
DESIGNS = ["state_feedback"]

# Headers MrDocs never reads: simulation/ needs plotlypp, and the alternative math backends
# redefine MathBackend when compiled alone.
SKIP_DIRS = {"simulation"}
SKIP_FILES = {"series_backend.hpp", "damp_backend.hpp"}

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
    """The headers that hold a page's symbols: each design in DESIGNS, and every option type.

    MrDocs compiles each input header as its own translation unit, so reading only these (22 of
    188 today) is what keeps a run to seconds; the rest still reach it through their includes.
    """
    defines = re.compile(r"using option_kind\s*=|\bauto (" + "|".join(DESIGNS) + r")\(")
    return sorted(
        p for p in (INC / "damp").rglob("*.hpp")
        if p.name not in SKIP_FILES and not SKIP_DIRS & set(p.relative_to(INC / "damp").parts) and defines.search(p.read_text(encoding="utf-8"))
    )


def run_mrdocs(mrdocs: Path, work: Path) -> Path:
    """Runs MrDocs on inc/damp with its bundled libc++ and returns the XML's path."""
    work.mkdir(parents=True, exist_ok=True)
    share = mrdocs.resolve().parents[1] / "share" / "mrdocs" / "headers"
    names = sorted({p.name for p in page_headers()})
    tu = work / "tu.cpp"
    tu.write_text('#include "damp/control.hpp"\n')
    (work / "compile_commands.json").write_text(
        '[{"directory": "%s", "file": "%s", "arguments": ["clang++", "-std=c++20", "-I%s", "-c", "tu.cpp"]}]'
        % (work.as_posix(), tu.as_posix(), INC.as_posix())
    )
    yml = [
        f"source-root: {ROOT.as_posix()}",
        f"input: [{(INC / 'damp').as_posix()}]",
        "recursive: true",
        "exclude: [" + ", ".join((INC / "damp" / d).as_posix() for d in sorted(SKIP_DIRS)) + "]",
        "file-patterns: [" + ", ".join(f'"{n}"' for n in names) + "]",
        "generator: xml",
        "multipage: false",
        f"includes: [{INC.as_posix()}]",
        "use-system-stdlib: false",
        "use-system-libc: false",
        f"stdlib-includes: [{(share / 'libcxx').as_posix()}, {(share / 'clang' / 'include').as_posix()}]",
        f"libc-includes: [{(share / 'libc-stubs').as_posix()}]",
    ]
    (work / "mrdocs.yml").write_text("\n".join(yml) + "\n")
    out = work / "xml"
    run = subprocess.run([str(mrdocs), "mrdocs.yml", "compile_commands.json", f"--output={out.as_posix()}"], cwd=work, capture_output=True, text=True, encoding="utf-8", errors="replace")
    if run.returncode != 0:
        sys.exit("gen_site: MrDocs failed\n" + run.stdout[-3000:] + run.stderr[-3000:])
    return out / "reference.xml"


# --- The corpus ---------------------------------------------------------------------------------

class Corpus:
    """MrDocs' symbols by id, the option types by kind, and the pages that exist."""

    def __init__(self, xml: Path):
        self.root = ET.parse(xml).getroot()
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
                elif rec.find("doc") is not None:  # the documented one of a primary and its specializations
                    self.options[k][names.index(rec.findtext("name"))] = rec
        self.pages: dict[str, str] = {}  # symbol id -> page file

    def members(self, rec: ET.Element, what: str) -> list[ET.Element]:
        return [self.by_id[i] for i in (rec.findtext(f"interface/public/{what}") or "").split() if i in self.by_id]

    def option_kind(self, rec: ET.Element) -> str | None:
        for t in self.members(rec, "typedefs"):
            if t.findtext("name") == "option_kind":
                return type_text(t.find("type")).split("::")[-1]
        return None

    def functions(self, name: str) -> list[ET.Element]:
        fs = [f for f in self.root.iter("function") if f.findtext("name") == name and f.find("loc/defLoc") is not None]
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


def inlines(e: ET.Element | None, c: Corpus) -> str:
    if e is None:
        return ""
    ch = e.find("children")
    nodes = list(ch) if ch is not None else []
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


def blocks(parent: ET.Element | None, c: Corpus) -> str:
    if parent is None:
        return ""
    out = []
    for b in parent:
        k = b.tag
        if k == "paragraph":
            out.append(f"<p>{inlines(b, c)}</p>")
        elif k == "list":
            tag = "ol" if b.findtext("listKind") == "ordered" else "ul"
            items = "".join(f"<li>{blocks(li.find('blocks'), c)}</li>" for li in b.findall("items/listItem"))
            out.append(f"<{tag} class=plain>{items}</{tag}>")
        elif k == "math":
            out.append(f"<p>\\[{esc(b.findtext('literal'))}\\]</p>")
        elif k == "code":
            out.append(f"<pre><code class=hl>{esc(b.findtext('literal'))}</code></pre>")
        elif k == "admonition":
            kind = b.findtext("admonish") or "note"
            out.append(f'<div class="adm"><b>{esc(kind.capitalize())}</b>{blocks(b.find("blocks"), c)}</div>')
        elif k == "heading":
            out.append(f"<h4>{inlines(b, c)}</h4>")
    return "".join(out)


def brief(e: ET.Element, c: Corpus) -> str:
    return inlines(e.find("doc/brief"), c)


def sees(e: ET.Element, c: Corpus) -> list[str]:
    return [inlines(s, c) for s in e.findall("doc/sees/see")]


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


def design_page(name: str, c: Corpus, taken: list[str]) -> tuple[str, list[tuple[str, str]]]:
    fs = c.functions(name)
    q = f"design::{name}"
    header = fs[0].findtext("loc/defLoc/shortPath") or ""
    body = [f"<h1>{esc(q)}</h1>", f'<p class="lede">{brief(fs[0], c)}</p>', f'<div class="meta"><span>Header <b>&lt;{esc(header)}&gt;</b></span></div>']
    toc = [("syntax", "Syntax"), ("description", "Description"), ("opt", "Options")]

    body.append('<h2 id="syntax">Syntax</h2><div class="syn">')
    for f in fs:
        body.append(f"<pre><code class=hl>{esc(signature(f, q))}</code></pre><p>{brief(f, c)}</p>")
    body.append("</div>")

    body.append('<h2 id="description">Description</h2><button class="reset" id="expand" type="button">Expand all</button>')
    for i, f in enumerate(fs):
        params = ", ".join(p.findtext("name") or "" for p in f.findall("params/param"))
        body.append(f'<details{" open" if i == 0 else ""}><summary><code>{esc(name)}({esc(params)})</code></summary><div class="body">{blocks(f.find("doc/document"), c)}</div></details>')

    body.append('<h2 id="opt">Options</h2><p>The options trail in any order, at most one of each kind.</p>')
    for k in taken:
        recs = c.options.get(k, [])
        if not recs:
            continue
        names = ", ".join(esc(r.findtext("name")) for r in recs)
        first = recs[0]
        inner = "".join(
            f'<p><a href="{c.pages.get(r.findtext("id") or "", "#")}"><code>{esc(r.findtext("name"))}</code></a>: {brief(r, c)}</p>' for r in recs
        )
        summary = brief(first, c) if len(recs) == 1 else "one of these."
        body.append(f'<details><summary><code>{names}</code><span class="s">— {summary}</span></summary><div class="body">{inner}'
                    f'<a class="more" href="{c.pages.get(first.findtext("id") or "", "#")}">Read more →</a></div></details>')

    refs = list(dict.fromkeys(s for f in fs for s in sees(f, c)))
    if refs:
        toc.append(("see", "References"))
        body.append('<h2 id="see">References</h2><ul class="plain">' + "".join(f"<li>{r}</li>" for r in refs) + "</ul>")
    return "\n".join(body), toc


def option_page(rec: ET.Element, kind: str, c: Corpus, lists: dict[str, list[str]]) -> tuple[str, list[tuple[str, str]]]:
    name = rec.findtext("name") or ""
    header = rec.findtext("loc/defLoc/shortPath") or ""
    fields = c.members(rec, "variables")
    body = [f"<h1>{esc(name)}</h1>", f'<p class="lede">{brief(rec, c)}</p>',
            f'<div class="meta"><span>Header <b>&lt;{esc(header)}&gt;</b></span><span>Kind <b>design::kind::{esc(kind)}</b></span></div>']
    toc = [("syntax", "Syntax"), ("description", "Description"), ("fields", "Fields"), ("taken", "Taken by")]
    body.append('<h2 id="syntax">Syntax</h2><pre><code class=hl>' + esc(f"design::{name}{{" + ", ".join(f".{f.findtext('name')} = …" for f in fields) + "}") + "</code></pre>")
    body.append('<h2 id="description">Description</h2>' + (blocks(rec.find("doc/document"), c) or "<p>—</p>"))
    rows = "".join(
        f'<tr><td data-l="Field"><code>.{esc(f.findtext("name"))}</code></td><td data-l="Type"><code>{esc(type_text(f.find("type")))}</code></td><td data-l="Meaning">{brief(f, c)}</td></tr>'
        for f in fields
    )
    body.append(f'<h2 id="fields">Fields</h2><div class="scroll"><table class="stack fields"><thead><tr><th>Field</th><th>Type</th><th>Meaning</th></tr></thead><tbody>{rows}</tbody></table></div>')
    by = sorted(d for d, ks in lists.items() if kind in ks)
    links = ", ".join(f'<a href="design.{d}.html"><code>design::{d}</code></a>' if d in DESIGNS else f"<code>design::{d}</code>" for d in by)
    body.append(f'<h2 id="taken">Taken by</h2><p>{links}</p>')
    refs = sees(rec, c)
    if refs:
        toc.append(("see", "References"))
        body.append('<h2 id="see">References</h2><ul class="plain">' + "".join(f"<li>{r}</li>" for r in refs) + "</ul>")
    return "\n".join(body), toc


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    ap.add_argument("--mrdocs")
    ap.add_argument("--xml", help="reuse an existing MrDocs reference.xml instead of running MrDocs")
    args = ap.parse_args()
    xml = Path(args.xml) if args.xml else run_mrdocs(find_mrdocs(args.mrdocs), BUILD / "mrdocs")
    c = Corpus(xml)
    lists = option_table.lists()

    kinds = list(dict.fromkeys(k for d in DESIGNS for k in lists[d]))
    option_recs = [(k, r) for k in kinds for r in c.options.get(k, [])]
    for d in DESIGNS:
        for f in c.functions(d):
            c.pages[f.findtext("id") or ""] = f"design.{d}.html"
    for _, r in option_recs:
        c.pages[r.findtext("id") or ""] = f"option.{r.findtext('name')}.html"

    nav = "<h4>Designs</h4>" + "".join(f'<a href="design.{d}.html">{esc(d)}</a>' for d in DESIGNS)
    nav += "<h4>Options</h4>" + "".join(f'<a href="option.{r.findtext("name")}.html">{esc(r.findtext("name"))}</a>' for _, r in sorted(option_recs, key=lambda kr: kr[1].findtext("name") or ""))

    BUILD.mkdir(parents=True, exist_ok=True)
    written = 0
    for d in DESIGNS:
        body, toc = design_page(d, c, lists[d])
        (BUILD / f"design.{d}.html").write_text(layout(f"design::{d}", "Designs", body, nav, toc), encoding="utf-8", newline="\n")
        written += 1
    for k, r in option_recs:
        body, toc = option_page(r, k, c, lists)
        (BUILD / f"option.{r.findtext('name')}.html").write_text(layout(r.findtext("name") or "", "Options", body, nav, toc), encoding="utf-8", newline="\n")
        written += 1
    index = "<h1>Damp reference</h1><p class=lede>A page per design and per option, generated from the headers.</p>"
    (BUILD / "index.html").write_text(layout("Reference", "", index, nav, []), encoding="utf-8", newline="\n")
    for f in ("style.css", "site.js"):
        shutil.copyfile(SITE / f, BUILD / f)
    print(f"gen_site: {written + 1} pages in {BUILD.relative_to(ROOT).as_posix()}/")
    return 0


if __name__ == "__main__":
    sys.exit(main())
