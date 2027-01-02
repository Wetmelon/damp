#!/usr/bin/env python3
"""Tests of gen_site.py's own logic: which designs take each type, what an option needs, what is a spec, how overloads merge into forms, and which name in the text links where.

They need neither MrDocs nor markdown-it. Each builds a small library in the XML MrDocs writes (Xml) and reads it through
gen_site's Corpus, so they check what the pages say of it, not of inc/damp.

Usage (from repo root):
  python3 tools/test_gen_site.py        # or: make site-test, which make and make site-check run
"""
from __future__ import annotations

import re
import sys
import tempfile
import unittest
from pathlib import Path
from unittest import mock

sys.path.insert(0, str(Path(__file__).resolve().parent))
import gen_site  # noqa: E402
from gen_site import esc  # noqa: E402
from option_table import Listed, needs_lines  # noqa: E402

HEADER = "damp/design/fixture.hpp"
LABELS = {"Limits": "`Limits`", "Noise": "`Noise`", "Cost": "`Cost`", "Rule": "`RuleA` or `RuleB`"}


def text(s: str) -> str:
    """Prose as MrDocs nests it, a `word` in backticks as its code node."""
    return "<children>" + "".join(f"<code><children><text><literal>{esc(x)}</literal></text></children></code>" if i % 2 else f"<text><literal>{esc(x)}</literal></text>"
                                  for i, x in enumerate(s.split("`")) if x) + "</children>"


def type_xml(t: str) -> str:
    """A parameter's or a field's type: a name with its arguments, `Plant<T>`, or a pack, `Opts...`."""
    if t.endswith("..."):
        return f"<type><lValueReference><pointeeType>{type_xml(t[:-3]).removeprefix('<type>').removesuffix('</type>')}</pointeeType><isPackExpansion/></lValueReference></type>"
    name, _, args = t.partition("<")
    targs = "".join(f"<type>{type_xml(a.strip())}</type>" for a in args.removesuffix(">").split(",")) if args else ""
    scope, _, last = name.rpartition("::")
    prefix = f"<prefix><identifier><identifier>{scope}</identifier></identifier></prefix>" if scope else ""
    tag = "specialization" if args else "identifier"
    return f"<type><named><name><{tag}><id>{last}</id><identifier>{last}</identifier>{prefix}" + (f"<templateArgs>{targs}</templateArgs>" if args else "") + f"</{tag}></name></named></type>"


class Xml:
    """A library in MrDocs' XML: namespaces damp, damp::design, damp::design::detail, and damp::plc, and the symbols a test adds."""

    def __init__(self) -> None:
        self.line = 0
        self.out = [f"<namespace><name>{n}</name><id>{n}</id><parent>{p}</parent></namespace>" for n, p in (("damp", ""), ("design", "damp"), ("detail", "design"), ("plc", "damp"))]

    def head(self, name: str, id_: str, parent: str) -> str:
        self.line += 1
        return f"<name>{name}</name><id>{id_}</id><parent>{parent}</parent><loc><defLoc><shortPath>{HEADER}</shortPath><lineNumber>{self.line}</lineNumber></defLoc></loc>"

    def record(self, name: str, kind: str = "", fields: tuple[str, ...] = ("a",), scope: str = "design", takes: tuple[str, ...] = (), functions: dict[str, str] = {}, sizes: dict[str, int] = {}) -> None:
        """A type with its fields, of an option kind when @p kind names one, a constructor from each type of @p takes, @p functions, each of one argument, and the constants @p sizes."""
        ids: dict[str, list[str]] = {"variables": [], "staticVariables": [], "typedefs": [], "functions": []}
        for n, value in sizes.items():
            ids["staticVariables"].append(f"{name}.{n}")
            self.out.append(f"<variable>{self.head(n, f'{name}.{n}', name)}{type_xml('size_t')}<initializer>{value}</initializer></variable>")
        for f in fields:
            ids["variables"].append(f"{name}.{f}")
            self.out.append(f"<variable>{self.head(f, f'{name}.{f}', name)}<doc><brief>{text('What it is')}</brief></doc>{type_xml('detail::NamedEnds<T>' if f == 'named' else 'double')}</variable>")
        if kind:
            ids["typedefs"].append(f"{name}.option_kind")
            self.out.append(f"<typedef>{self.head('option_kind', f'{name}.option_kind', name)}{type_xml('kind::' + kind)}</typedef>")
        for i, (f, t) in enumerate([(name, t) for t in takes] + list(functions.items())):
            ids["functions"].append(f"{name}.{i}")
            self.out.append(f"<function>{self.head(f, f'{name}.{i}', name)}<funcClass>{'constructor' if f == name else 'normal'}</funcClass><params><param><name>res</name>{type_xml(t)}</param></params></function>")
        members = "".join(f"<{k}>{' '.join(v)}</{k}>" for k, v in ids.items())
        self.out.append(f"<record>{self.head(name, name, scope)}<doc><brief>{text(f'Holds {name}.')}</brief></doc><interface><public>{members}</public></interface></record>")

    def alias(self, name: str, type_: str, brief: str = "", scope: str = "damp") -> None:
        doc = f"<doc><brief>{text(brief)}</brief></doc>" if brief else ""
        self.out.append(f"<typedef>{self.head(name, name, scope)}{doc}{type_xml(type_)}</typedef>")

    def function(self, name: str, brief: str = "Does it.", scope: str = "damp", tag: str = "function", takes: str = "") -> None:
        """A free function, of one parameter where @p takes gives its type, or with @p tag "variable" a constant."""
        params = f"<params><param><name>x</name>{type_xml(takes)}</param></params>" if takes else ""
        self.out.append(f"<{tag}>{self.head(name, f'{scope}.{name}', scope)}<doc><brief>{text(brief)}</brief></doc>{type_xml('double')}{params}</{tag}>")

    def design(self, name: str, params: str, brief: str = "", returns: str = "FixResult", concepts: dict[str, str] = {}, **said: str) -> None:
        """An overload of design::@p name: its parameters as `Plant<T> sys, double Ts, Opts... opts`, the text of a @param by its
        name, and the items of an @par list by its title, Errors=\"`bad`: why; `worse`: why\", a paragraph after them past a |. @p concepts constrains its
        type parameters by name, {"Sys": "StateSpaceModel"}."""
        ps = [p.rsplit(" ", 1) for p in re.split(r",\s*(?![^<]*>)", params)]
        items = lambda s: "".join(f"<listItem><blocks><paragraph>{text(x.strip())}</paragraph></blocks></listItem>" for x in s.split(";"))  # noqa: E731
        after = lambda s: f"<paragraph>{text(s.strip())}</paragraph>" if s else ""  # noqa: E731
        sections = "".join(f"<heading>{text(k)}</heading><list><items>{items(v.partition('|')[0])}</items></list>{after(v.partition('|')[2])}" for k, v in said.items() if k in gen_site.SECTIONS)
        docs = "".join(f"<param><name>{n}</name>{text(said[n])}</param>" for _, n in ps if n in said)
        tps = "".join(f"<type><name>{n}</name><keyKind>class</keyKind><constraint><identifier><identifier>{k}</identifier></identifier></constraint></type>" for n, k in concepts.items())
        template = f"<template><params>{tps}</params></template>" if tps else ""
        self.out.append(f"<function>{self.head(name, f'{name}-{self.line}', 'design')}{template}<returnType>{type_xml(returns)}</returnType>"
                        f"<doc><document><paragraph>{text(brief or f'Designs {name}.')}</paragraph>{sections}</document><brief>{text(brief or f'Designs {name}.')}</brief><params>{docs}</params></doc>"
                        f"<params>{''.join(f'<param><name>{n}</name>{type_xml(t)}</param>' for t, n in ps)}</params></function>")

    def corpus(self) -> gen_site.Corpus:
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "reference.xml"
            path.write_text(f"<mrdocs>{''.join(self.out)}</mrdocs>", encoding="utf-8")
            c = gen_site.Corpus(path)
        c.labels = LABELS
        return c


def library() -> Xml:
    """Two options, a cost, two rules, a spec without a kind, a plant, and a result."""
    x = Xml()
    for name, kind in (("Limits", "Limits"), ("Noise", "Noise"), ("Cost", "Cost"), ("RuleA", "Rule"), ("RuleB", "Rule"), ("BandSpec", ""), ("StateSpace", ""), ("FixResult", ""), ("SplineResult", "")):
        x.record(name, kind)
    x.record("Absent", "Limits", scope="detail")
    return x


def rows(page: str, id_: str) -> list[list[str]]:
    """The cells of a page's first table under the section @p id_, as plain text."""
    part = page.split(f'<h2 id="{id_}">', 1)[1].split("<h2 ", 1)[0]
    return [[gen_site.plain_text(td) for td in re.findall(r"<td[^>]*>(.*?)</td>", tr, re.S)] for tr in re.findall(r"<tr>(.*?)</tr>", part, re.S)[1:]]


def design_page(d: gen_site.Design, listed: str = "") -> str:
    return gen_site.design_page(d, Listed(listed), (LABELS, {}), "Fixtures")[0]


class Takers(unittest.TestCase):
    """Every option's and spec's page lists every design that takes the type, by each way a design takes one."""

    def takers(self, x: Xml, lists: dict[str, str], specs: dict[str, list[str]] = {}, slots: dict[tuple[str, str], list[str]] = {}) -> gen_site.Takers:
        c = x.corpus()
        with mock.patch.object(gen_site, "SPECS", specs), mock.patch.object(gen_site, "SLOT_TYPES", slots):
            return gen_site.takers_of({n: gen_site.Design(n, c) for n in c.design_calls}, {n: Listed(lists.get(n, "")) for n in c.design_calls}, LABELS)

    def test_option_list(self) -> None:
        x = library()
        x.design("one", "StateSpace<T> sys, Opts... opts")
        x.design("two", "StateSpace<T> sys, Opts... opts")
        t = self.takers(x, {"one": "kind::Limits, kind::Noise", "two": "one_of<kind::Noise, kind::Rule>"})
        self.assertEqual({n: t.get(n) for n in ("Limits", "Noise", "RuleA", "RuleB")},
                         {"Limits": {"one": ""}, "Noise": {"one": "", "two": ""}, "RuleA": {"two": ""}, "RuleB": {"two": ""}})

    def test_spec_list(self) -> None:
        """A spec list names the last argument before the options, on the form whose spec follows Ts."""
        x = library()
        x.design("one", "Spec weights, double Ts, Opts... opts")
        x.design("one", "StateSpace<T> plant, double Ts, Spec weights, Opts... opts")
        t = self.takers(x, {}, specs={"one": ["Cost", "Rule"]})
        self.assertEqual([t.get(n) for n in ("Cost", "RuleA", "RuleB")], [{"one": "weights"}] * 3)

    def test_slot_types(self) -> None:
        x = library()
        x.design("one", "StateSpace<T> plant, double Ts, Rule rule")
        t = self.takers(x, {}, slots={("one", "rule"): ["RuleA", "RuleB"], ("other", "rule"): ["Cost"]})
        self.assertEqual((t.get("RuleA"), t.get("RuleB"), t.get("Cost")), ({"one": "rule"}, {"one": "rule"}, None))

    def test_positional(self) -> None:
        """A type any overload takes, not the first alone, and none that only an overload that refuses names."""
        x = library()
        x.design("one", "StateSpace<T> sys, double Ts")
        x.design("one", "design::BandSpec<T> band, double Ts, Opts... opts")
        x.design("one", "Cost cost, double Ts", brief="Refuses a cost.")
        t = self.takers(x, {})
        self.assertEqual((t.get("BandSpec"), t.get("StateSpace"), t.get("Cost")), ({"one": "band"}, {"one": "sys"}, None))
        self.assertFalse({"double", "Opts"} & set(t), "a period and the pack are no types a page lists")

    def test_page_lists_them(self) -> None:
        x = library()
        x.design("one", "BandSpec<T> band, double Ts", Options="`Limits`: on one only")
        x.design("two", "BandSpec<T> spec, double Ts")
        c = x.corpus()
        designs = {n: gen_site.Design(n, c) for n in c.design_calls}
        takers = gen_site.takers_of(designs, {"one": Listed("kind::Limits"), "two": Listed("")}, LABELS)
        band = gen_site.type_page(c.records["BandSpec"][0], "", c, takers, designs, "Specs")[0]
        self.assertEqual(re.findall(r'href="design\.(\w+)\.html"', band), ["one", "two"])
        self.assertEqual(re.findall(r'href="design\.(\w+)\.html"', gen_site.taken_by("BandSpec", takers)), ["one", "two"], "and so does its row of the index")
        limits = gen_site.type_page(c.records["Limits"][0], "Limits", c, takers, designs, "Options")[0]
        self.assertEqual(re.findall(r'href="design\.(\w+)\.html"', limits), ["one"])
        self.assertIn("On one only", limits)

    def test_header_to_include(self) -> None:
        """A type's page shows the header a user includes: for a private one, the one its IWYU pragma names."""
        x = library()
        x.design("one", "BandSpec<T> band, double Ts")
        for declared in ("damp/filters/fir_types.hpp", "damp/filters/fir.hpp"):
            c = x.corpus()
            rec = c.records["BandSpec"][0]
            rec.find("loc/defLoc/shortPath").text = declared
            page = gen_site.type_page(rec, "", c, {}, {}, "Specs")[0]
            self.assertIn("<b>&lt;damp/filters/fir.hpp&gt;</b>", page)
            self.assertNotIn("fir_types", page)

    def test_named_ends(self) -> None:
        """A type's fields leave out its detail::NamedEnds, which refuses a value without a name: no call writes it."""
        x = Xml()
        x.record("Limits", "Limits", fields=("named", "lower", "upper"))
        c = x.corpus()
        self.assertEqual([f.findtext("name") for f in c.members(c.records["Limits"][0], "variables")], ["lower", "upper"])

    def test_types_header_in_a_block(self) -> None:
        """A block page that lists a public header and its types header opens with the public one's brief alone."""
        x = library()
        with mock.patch.object(gen_site, "BLOCKS", {"Fixtures": ["design/riccati.hpp", "design/riccati_types.hpp"]}):
            page = gen_site.block_page("Fixtures", x.corpus(), "Blocks")[0]
        lede = re.search(r'<p class="lede">(.*?)</p>', page, re.S).group(1)
        self.assertIn(gen_site.md_inline(gen_site.file_brief("design/riccati.hpp")), lede)
        self.assertNotIn("DAREMethod", lede)

    def test_pages_checked(self) -> None:
        """check_takers warns of a type a design's page links as an argument or an option whose page leaves the design out."""
        pages = {
            "design.one.html": '<td data-l="Type"><a href="spec.Cost.html">Cost</a></td><td data-l="Meaning"><a href="spec.RuleA.html">RuleA</a></td><a class="more" href="option.Limits.html">',
            "design.two.html": '<td data-l="Type"><a href="spec.Cost.html">Cost</a></td>',
            "spec.Cost.html": '<h2 id="designs">Designs</h2><a href="design.one.html">',
            "spec.RuleA.html": "", "option.Limits.html": '<p><a href="design.one.html"></p><h2 id="designs">Designs</h2>',
        }
        with tempfile.TemporaryDirectory() as d, mock.patch.object(gen_site, "BUILD", Path(d)), mock.patch.object(gen_site, "WARNINGS", []):
            for n, s in pages.items():
                (Path(d) / n).write_text(s, encoding="utf-8")
            gen_site.check_takers()
            self.assertEqual(gen_site.WARNINGS, ["option.Limits.html does not list design::one, which takes it", "spec.Cost.html does not list design::two, which takes it"])


class SpecTypes(unittest.TestCase):
    def test_classified(self) -> None:
        """A spec is a type of a kind no design takes as an option, a record a design takes by position, or a slot's type; an option,
        the plant, another design's result, and a scalar are none."""
        x = library()
        x.record("Slot")
        x.record("Unused")
        x.design("one", "StateSpace<T> sys, double Ts, BandSpec<T> band, Limits lim, SplineResult<T> spline, Opts... opts")
        c = x.corpus()
        with mock.patch.object(gen_site, "SLOT_TYPES", {("one", "slot"): ["Slot"]}):
            found = [(r.findtext("name"), k) for k, r in gen_site.spec_types(c, {"Limits", "Noise"}, {"Limits", "Noise"}, LABELS)]
        self.assertEqual(sorted(found), [("BandSpec", ""), ("Cost", "Cost"), ("RuleA", "Rule"), ("RuleB", "Rule"), ("Slot", "")])


class Overloads(unittest.TestCase):
    """Overloads merge into a page's forms with nothing dropped and nothing said twice."""

    def setUp(self) -> None:
        patch = mock.patch.object(gen_site, "WARNINGS", [])
        self.warnings = patch.start()
        self.addCleanup(patch.stop)

    def test_twins(self) -> None:
        """The forms with and without Ts show as one; a form with an argument more is its own."""
        x = library()
        x.design("one", "StateSpace<T> sys, Cost cost, Opts... opts", sys="A discrete plant", cost="The weights", opts="Options")
        x.design("one", "StateSpace<T> plant, double Ts, Cost cost, Opts... opts", plant="A continuous plant", Ts="The period", cost="The weights", opts="Options")
        x.design("one", "StateSpace<T> plant, double Ts, Cost cost, Noise noise, Opts... opts", noise="The noise")
        d = gen_site.Design("one", x.corpus())
        self.assertEqual((d.twin, [d.call(i) for i in range(3) if i not in d.twin]), ({1: 0}, ["design::one(sys, [Ts,] cost, opts...)", "design::one(plant, Ts, cost, noise, opts...)"]))
        args = rows(design_page(d, "kind::Limits"), "inputs")
        self.assertEqual(sorted(r[0] for r in args), ["Ts", "cost", "noise", "opts", "plant", "sys"], "each argument once")
        self.assertEqual(next(r[2] for r in args if r[0] == "sys"), "Without Ts: A discrete plant.With Ts: A continuous plant.")
        self.assertEqual(next(r[2] for r in args if r[0] == "cost"), "The weights.", "a text both forms share is said once")
        self.assertEqual(self.warnings, [])

    def test_same_names(self) -> None:
        """Two forms whose arguments differ in type alone: each named by its type, and both types shown."""
        x = library()
        x.design("one", "BandSpec<T> model, double Ts")
        x.design("one", "SplineResult<T> model, double Ts")
        d = gen_site.Design("one", x.corpus())
        self.assertEqual([d.call(i) for i in range(2)], ["design::one(band_spec, Ts)", "design::one(spline_result, Ts)"])
        self.assertEqual([r[:2] for r in rows(design_page(d), "inputs")], [["band_spec", "BandSpec<T>"], ["spline_result", "SplineResult<T>"], ["Ts", "double"]])

    def test_types_of_one_argument(self) -> None:
        """An argument the forms type differently shows every type; forms that differ in a size alone say so, without a warning."""
        x = library()
        x.design("one", "StateSpace<1, T> sys, double Ts")
        x.design("one", "StateSpace<2, T> sys, double Ts")
        d = gen_site.Design("one", x.corpus())
        self.assertEqual([d.call(i) for i in range(2)], ["design::one(StateSpace<1, T> sys, double Ts)", "design::one(StateSpace<2, T> sys, double Ts)"])
        self.assertEqual(rows(design_page(d), "inputs")[0][:2], ["sys", "StateSpace<1, T> or StateSpace<2, T>"])
        self.assertEqual(self.warnings, [])

    def test_model_argument(self) -> None:
        """A model's argument, `const Sys& sys` with StateSpaceModel Sys, shows as a StateSpace, a number in its scalar in words, and the concept in the declaration."""
        x = library()
        x.design("one", "Sys sys, Sys::scalar tol", concepts={"Sys": "StateSpaceModel"})
        x.design("one", "BandSpec<T> sys, T tol")
        d = gen_site.Design("one", x.corpus())
        self.assertEqual([d.call(i) for i in range(2)], ["design::one(state_space, tol)", "design::one(band_spec, tol)"], "a scalar is no clash")
        self.assertEqual([r[:2] for r in rows(design_page(d), "inputs")], [["state_space", "StateSpace"], ["band_spec", "BandSpec<T>"], ["tol", "the model's scalar or T"]])
        self.assertTrue(gen_site.declaration(d.fs[0], "design::one").startswith("template<StateSpaceModel Sys>\n"))

    def test_same_line_warned(self) -> None:
        x = library()
        x.design("one", "StateSpace<T> sys")
        x.design("one", "StateSpace<T> sys")
        gen_site.Design("one", x.corpus())
        self.assertEqual(len(self.warnings), 1)

    def test_option_notes(self) -> None:
        """A note every form gives alike is said once, and one they give otherwise is labelled by its form."""
        x = library()
        x.design("one", "StateSpace<T> sys, Opts... opts", Options="`Limits`: on u; `Noise`: per sample")
        x.design("one", "StateSpace<T> plant, double Ts, Opts... opts", Options="`Limits`: on u; `Noise`: a density")
        d = gen_site.Design("one", x.corpus())
        self.assertEqual({n: [gen_site.plain_text(h) for h in hs] for n, hs in d.option_notes.items()},
                         {"Limits": ["On u"], "Noise": ["Without Ts: Per sample", "With Ts: A density"]})

    def test_option_left_out(self) -> None:
        """A paragraph after the options, which says why the design takes none of a kind, closes the section, once for every form that says it."""
        x = library()
        for params in ("Cost cost, Opts... opts", "StateSpace<T> plant, Cost cost, Opts... opts"):
            x.design("one", params, Options="`Limits`: on u|It takes no `Noise`: it reads none.")
        c = x.corpus()
        c.lists = {"one": Listed("kind::Limits")}
        page = design_page(gen_site.Design("one", c), "kind::Limits")
        self.assertEqual(gen_site.plain_text(page.split('<h2 id="opt">', 1)[1].split("<h2 ", 1)[0]).count("It takes no Noise: it reads none."), 1)


    def test_empty_pack(self) -> None:
        """A pack that takes no option yet is in no call and has no row; one that takes some has both."""
        x = library()
        x.design("one", "Cost cost, double Ts, Opts... opts", opts="None yet")
        for listed, call, args in (("", "design::one(cost, Ts)", ["cost", "Ts"]), ("kind::Limits", "design::one(cost, Ts, opts...)", ["cost", "Ts", "opts"])):
            c = x.corpus()
            c.lists = {"one": Listed(listed)}
            d = gen_site.Design("one", c)
            self.assertEqual((d.call(0), [r[0] for r in rows(design_page(d, listed), "inputs")]), (call, args))


class Errors(unittest.TestCase):
    """The Errors table has a row per status and form."""

    def errors(self, *forms: tuple[str, str]) -> list[list[str]]:
        x = library()
        for params, said in forms:
            x.design("one", params, Errors=said)
        return rows(design_page(gen_site.Design("one", x.corpus())), "errors")

    def test_twins(self) -> None:
        """What both forms share, or the first alone says, names no form; what the forms say otherwise, and what the second adds, does."""
        self.assertEqual(self.errors(("StateSpace<T> sys, Cost cost", "`period`: not discrete; `weights`: not finite; `model`: not finite"),
                                     ("StateSpace<T> plant, double Ts, Cost cost", "`period`: not continuous; `model`: not finite; `overflow`: the sampled model")),
                         [["period", "Without Ts", "Not discrete"], ["period", "With Ts", "Not continuous"], ["weights", "", "Not finite"], ["model", "", "Not finite"], ["overflow", "With Ts", "The sampled model"]])

    def test_many_forms(self) -> None:
        """Each form by its call, a pair's as one, and two notes of one form on one status in one row."""
        self.assertEqual(self.errors(("BandSpec<T> band, double Ts, Opts... opts", "`number`: a band; `number`: a limit"),
                                     ("StateSpace<T> plant, double Ts, Cost cost, Opts... opts", "`number`: a weight; `model`: not finite"),
                                     ("StateSpace<T> sys, Cost cost, Opts... opts", "`number`: a period")),
                         [["number", "one(band, Ts)", "A bandA limit"], ["number", "one(sys, Ts, cost)", "A weight"], ["number", "one(sys, cost)", "A period"], ["model", "one(sys, [Ts,] cost)", "Not finite"]])

    def test_one_form(self) -> None:
        """No Form column where no row needs it."""
        self.assertEqual(self.errors(("Cost cost, double Ts", "`period`: not finite")), [["period", "Not finite"]])


class Refusals(unittest.TestCase):
    def test_refusal_cases(self) -> None:
        """A case of checks/refusals/ gives its message, what was wrong without the file that checks it, and the call both ways."""
        with tempfile.TemporaryDirectory() as folder:
            (Path(folder) / "twice.cpp").write_text(
                "// expect-error: one thing twice\n// only-on: clang\n// Copyright\n// SPDX\n// A filter given\n// twice (design/options.hpp, at_most_one).\n"
                '#include "plants.hpp"\n\nconstexpr auto k = design::pid(kTs, Tf{}\n#ifndef FIXED\n                     , Tf{}\n#endif\n);\n', encoding="utf-8")
            (Path(folder) / "wrong.cpp").write_text(
                '// expect-error: bad_weights\n// A weight.\n#include "damp/control.hpp"\n\nusing namespace damp;\n\n#ifdef FIXED\nint good;\n#else\nint bad;\n#endif\n', encoding="utf-8")
            weight, twice = gen_site.refusal_cases(Path(folder))
        self.assertEqual(weight, ("bad_weights", "A weight.", "int bad;", "int good;"))
        self.assertEqual(twice, ("one thing twice", "A filter given twice.", "constexpr auto k = design::pid(kTs, Tf{}, Tf{});", "constexpr auto k = design::pid(kTs, Tf{});"))


class Words(unittest.TestCase):
    def test_capitalized(self) -> None:
        for said, shown in (("not finite", "Not finite"), ("a PI at it", "A PI at it"), ("a <code>Limits</code>", "A <code>Limits</code>"), ("x over its length", "x over its length"), ("wc_max is", "wc_max is")):
            self.assertEqual(gen_site.capitalized(f"<p>{said}</p>"), f"<p>{shown}</p>")

    def test_table_labels(self) -> None:
        """A cell's data-l, its heading on a phone, is plain text."""
        self.assertIn('<td data-l="The f">1</td>', gen_site.table(["The <code>f</code>"], [["1"]]))


class Blocks(unittest.TestCase):
    def test_names(self) -> None:
        """A type's heading has its namespace, and the aliases are listed but one whose type is computed."""
        x = library()
        x.record("TON", scope="plc")
        x.record("Latch", scope="damp")
        x.alias("REAL", "float", scope="plc")
        x.alias("ResetLatch", "Latch<Reset>", brief="Names the latch in which reset wins")
        x.alias("scalar_t", "detail::scalar_of<T>")
        with mock.patch.object(gen_site, "BLOCKS", {"Fixtures": [HEADER.removeprefix("damp/")]}), mock.patch.object(gen_site, "file_brief", lambda h: ""):
            page = gen_site.block_page("Fixtures", x.corpus(), "Blocks")[0]
        self.assertEqual(re.findall(r'<h2 id="(\w+)">(.*?)</h2>', page), [("TON", "plc::TON"), ("Latch", "Latch"), ("names", "Other names")])
        self.assertEqual(rows(page, "names"), [["plc::REAL", "float"], ["ResetLatch", "Names the latch in which reset wins."]])

    def test_alias_of_a_store(self) -> None:
        """A function of a user's PatternMatrix is on the page, by the alias they write, though it takes the detail:: type behind it; one of another detail:: type is not."""
        x = library()
        x.function("times", takes="detail::PatternMatrix<P, T>")
        x.function("walk", takes="detail::Walker<T>")
        with mock.patch.object(gen_site, "BLOCKS", {"Fixtures": [HEADER.removeprefix("damp/")]}), mock.patch.object(gen_site, "file_brief", lambda h: ""):
            page = gen_site.block_page("Fixtures", x.corpus(), "Blocks")[0]
        self.assertIn("PatternMatrix&lt;P, T&gt;", page)
        self.assertNotIn("detail::", page)
        self.assertNotIn("walk", page)


class Names(unittest.TestCase):
    """A name in code goes to its page or its row, and no other word does."""

    def setUp(self) -> None:
        x = library()
        x.design("notch", "Cost cost")
        x.design("spline", "Cost cost", returns="SplineResult")
        x.design("step", "Cost cost")
        x.design("trim", "Cost observer")
        x.design("observer", "Cost cost")
        x.design("fix", "Cost cost")
        x.record("Runner", fields=(), scope="damp", functions={"step": "Cost"})
        x.alias("Jogger", "Runner<Fast>")
        x.alias("CurveResult", "SplineResult", scope="design")
        x.function("fractional_delay")
        x.function("pick", scope="plc")
        x.function("twin")
        x.function("twin", scope="plc", takes="double")
        x.function("kGravity", tag="variable")
        self.c = x.corpus()
        self.c.type_pages = {"Limits": "option.Limits.html", "Cost": "spec.Cost.html", "Runner": "runtime.Runner.html"}
        self.index("Fixtures")

    def index(self, *blocks: str) -> None:
        designs = {n: gen_site.Design(n, self.c) for n in self.c.design_calls}
        with mock.patch.object(gen_site, "BLOCKS", {b: [HEADER.removeprefix("damp/")] for b in blocks}), mock.patch.object(gen_site, "matlab_functions", lambda c: {}), \
                mock.patch.object(gen_site, "CATEGORIES", {"design": [("Fixtures", ["notch", "spline", "step", "trim", "observer", "fix"])], "runtime": [("Fixtures", ["Runner"])]}):
            gen_site.index_rows(self.c, ["Runner"], designs)

    def page(self, name: str, here: str = "runtime.Other.html", **how: bool) -> str:
        return re.sub(r"-\d+$", "", gen_site.name_page(name, here, self.c, **how))

    def test_pages(self) -> None:
        for name, page in (("design::notch", "design.notch.html"), ("notch", "design.notch.html"), ("notch()", "design.notch.html"), ("design::step", "design.step.html"), ("Limits{}", "option.Limits.html"),
                           ("design::Limits", "option.Limits.html"), ("damp::Runner", "runtime.Runner.html"), ("Jogger", "runtime.Runner.html#names"), ("notches", ""), ("sim::notch", ""), ("notch.step", "")):
            self.assertEqual(self.page(name), page, name)

    def test_rows(self) -> None:
        for name, page in (("fractional_delay()", "block.fixtures.html#f-fractional-delay"), ("plc::pick", "block.fixtures.html#f-pick"), ("pick", "block.fixtures.html#f-pick"),
                           ("plc::twin", "block.fixtures.html#f-twin"), ("twin", ""), ("kGravity", "block.fixtures.html#c-kGravity")):
            self.assertEqual(self.page(name), page, name)

    def test_two_rows(self) -> None:
        """A name with a row on two pages goes to neither."""
        self.index("Fixtures", "Others")
        self.assertEqual([self.page(n) for n in ("plc::pick", "pick")], ["", ""])

    def test_words(self) -> None:
        """A word that a member has is not the design, one that a parameter has is only on a design's page, and one of another tool's never."""
        self.assertEqual(self.page("step"), "")
        self.assertEqual(self.page("step", "design.notch.html"), "")
        self.assertEqual(self.page("observer"), "")
        self.assertEqual(self.page("observer", "design.notch.html"), "design.observer.html")
        self.assertEqual(self.page("notch", foreign=True), "")
        self.assertEqual(self.page("design::notch", foreign=True), "design.notch.html")
        self.assertEqual(self.page("notch", prose=False), "")
        self.assertEqual(self.page("fractional_delay", prose=False), "block.fixtures.html#f-fractional-delay")

    def test_own_page(self) -> None:
        self.assertEqual(self.page("design::notch", "design.notch.html"), "")
        self.assertEqual(self.page("fractional_delay", "block.fixtures.html"), "")

    def test_results(self) -> None:
        """A result goes to the design it is named for, and nowhere from a page that shows it."""
        self.assertEqual(self.page("SplineResult"), "design.spline.html#returns")
        self.assertEqual(self.page("CurveResult"), "design.spline.html#returns")
        self.assertEqual(self.c.result_pages["FixResult"][:2], ["design.fix.html", "design.notch.html"])
        self.assertEqual(self.page("FixResult", "design.trim.html"), "")

    def test_link_names(self) -> None:
        row = r'<a href="block\.fixtures\.html#f-fractional-delay-\d+"><code>fractional_delay</code></a>'
        for body, shown in (
            ("<p>Use fractional_delay, then fractional_delay.</p>", rf"<p>Use {row}, then <code>fractional_delay</code>\.</p>"),
            ("<p>See <code>notch</code>.</p>", r'<p>See <a href="design\.notch\.html"><code>notch</code></a>\.</p>'),
            ("<p>MATLAB®'s <code>notch</code>.</p><p><code>notch</code></p>", r"<p>MATLAB®'s <code>notch</code>\.</p><p><a href=.*</a></p>"),
            ('<h2 id="matlab">M</h2><p><code>notch</code></p><h2 id="see">S</h2><p><code>notch</code></p>', r'<h2 id="matlab">M</h2><p><code>notch</code></p><h2 id="see">S</h2><p><a href=.*</a></p>'),
            ("<p>A notch, in fractional_delay.hpp.</p>", r"<p>A notch, in fractional_delay\.hpp\.</p>"),
            ("<p>kGravity and kOther</p>", r'<p><a href="block\.fixtures\.html#c-kGravity"><code>kGravity</code></a> and kOther</p>'),
            ("<p>its <code class=arg>notch</code> argument</p>", r"<p>its <code class=arg>notch</code> argument</p>"),
            ('<table><tr><td data-l="Value"><code>notch</code></td></tr></table>', r'<table><tr><td data-l="Value"><code>notch</code></td></tr></table>'),
            ('<p><a href="runtime.Other.html#f-1"><code>x</code></a></p>', r'<p><a href="#f-1"><code>x</code></a></p>'),
        ):
            self.assertRegex(gen_site.link_names(body, "runtime.Other.html", self.c, True), f"^{shown}$")

    def test_jump_in_place(self) -> None:
        """An option or a spec the page lists opens there, from anywhere but its own entry."""
        option, spec = ('<a href="{}.{}.html"><code>{}</code></a>'.format(k, n, n) for k, n in (("option", "Limits"), ("spec", "Cost")))
        other = option.replace("Limits", "Noise")
        entry = f'<details id="opt-Limits"><summary>L</summary><div class="body">{option} {spec} {other}</div></details>'
        row = f'<tr><td data-l="Argument"><code id="arg-cost">cost</code></td><td data-l="Type">{spec}</td><td data-l="Meaning">{option}</td></tr>'
        here = ('<a href="#opt-Limits"><code>Limits</code></a>', '<a href="#arg-cost"><code>Cost</code></a>')
        self.assertEqual(gen_site.jump_in_place(f"<p>{option} {spec} {other}</p>{row}{entry}"),
                         f"<p>{here[0]} {here[1]} {other}</p>" + row.replace(option, here[0]) + entry.replace(option, "<code>Limits</code>").replace(spec, here[1]))

    def test_spec_row(self) -> None:
        """A design's page gives each argument the id its specs' links go to."""
        self.assertIn('<code id="arg-cost">cost</code>', design_page(gen_site.Design("notch", self.c)))


class TopicTypes(unittest.TestCase):
    def test_own(self) -> None:
        """A type that several groups' designs take is on the page of the topic it is filed under, and on none where it is under no topic's name."""
        x = library()
        for n in ("one", "two", "three"):
            x.design(n, "Cost cost")
        c = x.corpus()
        cats = {"design": [("A", ["one"]), ("B", ["two"]), ("C", ["three"])], "option": [("B", ["Noise"]), ("Shared", ["Limits"])], "spec": [("A", ["Cost"])], "runtime": [], "block": []}
        takers = {"Noise": {"one": "", "two": "", "three": ""}, "Limits": {"one": "", "three": ""}, "Cost": {"one": "", "two": ""}}
        with mock.patch.object(gen_site, "CATEGORIES", cats), mock.patch.object(gen_site, "GROUP_OF", {"A": "G", "B": "G", "C": "H"}), mock.patch.object(gen_site, "TOPIC_ORDER", {}):
            tree = gen_site.nav_tree({n: gen_site.Design(n, c) for n in c.design_calls}, takers, c)
        self.assertEqual({t.title: t.types for t in tree}, {"A": [("Specs", [("spec.Cost.html", "Cost")])], "B": [("Options", [("option.Noise.html", "Noise")]), ("Specs", [("spec.Cost.html", "Cost")])], "C": []})


class Glance(unittest.TestCase):
    """at-a-glance.html: a row for each design call, and the options that several topics share."""

    CATS = {"design": [("A", ["one", "two", "helper"]), ("B", ["three"]), ("Empty", [])], "option": [("A", ["Noise"]), ("Limits", ["Limits"])],
            "spec": [("A", ["Cost", "RuleA", "RuleB", "BandSpec"])], "runtime": [("A", ["Runner"])], "block": []}

    def setUp(self) -> None:
        x = library()
        x.design("one", "StateSpace<T> sys, Cost cost, Opts... opts", "Designs one. More on it.")
        x.design("one", "StateSpace<T> plant, double Ts, Cost cost, Opts... opts")
        x.design("one", "BandSpec band_spec, double Ts, Opts... opts")
        x.design("two", "StateSpace<T> plant, FixResult res", "Measures two.")
        x.design("two", "BandSpec band_spec, FixResult res")
        x.design("three", "StateSpace<T> plant, Rule rule, Limits given", returns="SplineResult")
        x.design("helper", "double x", "Helps.")
        x.record("Runner", fields=(), scope="damp")
        self.c = x.corpus()
        self.c.type_pages = {"Cost": "spec.Cost.html", "RuleA": "spec.RuleA.html", "RuleB": "spec.RuleB.html", "BandSpec": "spec.BandSpec.html", "Runner": "runtime.Runner.html"}
        self.c.runs = {"one": ["Runner"]}
        for name, value in (("CATEGORIES", self.CATS), ("GROUP_OF", {"A": "G", "B": "G"}), ("MORE", {"helper"}), ("SUBLISTS", {}), ("APART", set()), ("SPECS", {}), ("SLOT_TYPES", {("three", "rule"): ["RuleA", "RuleB"]})):
            patch = mock.patch.object(gen_site, name, value)
            patch.start()
            self.addCleanup(patch.stop)
        self.designs = {n: gen_site.Design(n, self.c) for n in self.c.design_calls}

    def test_specs(self) -> None:
        """A design's specs by argument, in any of its forms, an option it takes by position too, and none where a form does without one."""
        self.assertEqual({n: gen_site.spec_args(d) for n, d in self.designs.items()}, {"one": {"cost": ["Cost"], "band_spec": ["BandSpec"]}, "two": {}, "three": {"rule": ["RuleA", "RuleB"], "given": ["Limits"]}, "helper": {}})

    def test_designs(self) -> None:
        """A form and its twin in one line, an argument named where its type's name does not say it, what a design without a spec does, and
        the result's type where no runtime takes it. A helper is a link under the table, and a topic without a design is left out."""
        toc: list[tuple[str, str]] = []
        page = gen_site.glance_designs(self.designs, self.c, toc)
        self.assertEqual(toc, [("a", "A"), ("b", "B")])
        cells = [[[gen_site.plain_text(p) for p in re.findall(r"<p>(.*?)</p>", td)] or [gen_site.plain_text(td)] for td in re.findall(r"<td[^>]*>(.*?)</td>", tr)] for tr in re.findall(r"<tr>(.*?)</tr>", page) if "<td" in tr]
        self.assertEqual(cells, [
            [["one(sys, [Ts,] cost, opts...)", "one(band_spec, Ts, opts...)"], ["Cost", "BandSpec"], ["Runner"]],
            [["two(plant, res)", "two(band_spec, res)"], ["Measures two."], ["FixResult"]],
            [["three(plant, rule, given)"], ["rule: RuleA or RuleB", "given: Limits"], ["SplineResult"]],
        ])
        self.assertIn("More functions: helper.", gen_site.plain_text(page))

    def test_options(self) -> None:
        """A limit whoever takes it, and another option where designs of several topics do, in the topics' order, not one a design takes by position alone."""
        row = lambda takers: [[gen_site.plain_text(td) for td in re.findall(r"<td[^>]*>(.*?)</td>", tr)] for tr in re.findall(r"<tr>(.*?)</tr>", gen_site.glance_options(takers, self.c)) if "<td" in tr]  # noqa: E731
        self.assertEqual(row({"Noise": {"three": "", "one": ""}, "Limits": {"two": ""}}), [["Noise", "one, three"], ["Limits", "two"]])
        self.assertEqual(row({"Noise": {"two": "", "one": "", "three": "noise"}, "Limits": {"three": "given"}}), [])

    def test_sample(self) -> None:
        """A sample is compiled where checks/llms_sample.cpp holds its code, however it is commented and broken into lines."""
        self.assertTrue(gen_site.compiled("static constinit // the law\n    Law<kLqi, float> lqi;"))
        self.assertFalse(gen_site.compiled("static constinit Law<kOther, float> lqi;"))


class DocLinks(unittest.TestCase):
    def test_own_site(self) -> None:
        """A doc's link to the published site is the page beside it, in a local build and offline too."""
        self.assertEqual(gen_site.doc_href(gen_site.SITE_URL + "matlab.html", "docs/guide.md"), "matlab.html")
        self.assertEqual(gen_site.doc_href(gen_site.SITE_URL + "block.bounds.html#Bounds", "docs/guide.md"), "block.bounds.html#Bounds")
        self.assertEqual(gen_site.doc_href(gen_site.SITE_URL, "docs/guide.md"), "index.html")
        self.assertEqual(gen_site.doc_href("https://example.com/a.html", "docs/guide.md"), "https://example.com/a.html")


class Rows(unittest.TestCase):
    def test_constants(self) -> None:
        x = library()
        x.function("kGravity", "Gives g.", tag="variable")
        with mock.patch.object(gen_site, "BLOCKS", {"Fixtures": [HEADER.removeprefix("damp/")]}), mock.patch.object(gen_site, "file_brief", lambda h: ""):
            page = gen_site.block_page("Fixtures", x.corpus(), "Blocks")[0]
        self.assertEqual(rows(page, "constants"), [["kGravity", "Gives g."]])
        self.assertIn('id="c-kGravity"', page)

    def test_one_home(self) -> None:
        """A free function of a header with several runtimes is on one page: the one its comment names, else the next the header
        declares, else the first of its topic."""
        x = library()
        x.function("helper")
        x.function("named", "Splits it for `Second`.")
        x.record("First", fields=(), scope="damp", functions={"update": "Cost"})
        x.function("late")
        x.record("Second", fields=(), scope="damp", functions={"update": "Cost"})
        x.function("last")
        c = x.corpus()
        fs = {f.findtext("name"): f for f in c.symbols_of(HEADER.removeprefix("damp/"), ("function",))}
        self.assertEqual({n: gen_site.home_of(f, ["Second", "First"], c) for n, f in fs.items()}, {"helper": "First", "named": "Second", "late": "Second", "last": "Second"})
        with mock.patch.object(gen_site, "CATEGORIES", {"runtime": [("Fixtures", ["First", "Second"])]}), mock.patch.object(gen_site, "BLOCKS", {}):
            pages = {n: gen_site.runtime_page(n, c, {}, "Fixtures")[0].split('<h2 id="related">')[1] for n in ("First", "Second")}
        self.assertEqual({n: [f for f in fs if f'id="f-{f}-' in page] for n, page in pages.items()}, {"First": ["helper", "last"], "Second": ["named", "late"]})
        self.assertIn("named and late are on Second's page.", gen_site.plain_text(pages["First"]))


class Notes(unittest.TestCase):
    def test_note_of_several_types(self) -> None:
        """A note that tells the types of a kind apart names all it is said of on each one's page, and one that does not names none."""
        x = library()
        x.design("one", "Cost cost, Opts... opts", Options="`RuleA`, `RuleB`: a RuleB's rate is per second")
        x.design("two", "Cost cost, Opts... opts", Options="`RuleA`, `RuleB`: tunes it")
        c = x.corpus()
        self.assertEqual([gen_site.plain_text(gen_site.Design(n, c).notes_on("RuleA")) for n in ("one", "two")], ["RuleA and RuleB: A RuleB's rate is per second", "Tunes it"])


class Needs(unittest.TestCase):
    """What an option needs, needs<kind::A, kind::B, …> in a design's list, under the option matrices and in the call builder's data."""

    ANY = {"any_filter": "one_of<kind::Noise, kind::Rule>"}  # a group that options.hpp names

    def test_read(self) -> None:
        """The kind is listed where its need is, a group by its name or written out, and what it needs is not listed again."""
        for group in ("any_filter", "one_of<kind::Noise,\n    kind::Rule>"):
            listed = Listed(f"needs<kind::Cost, kind::Limits, {group}>, kind::Limits, {group}", self.ANY)
            self.assertEqual((listed.kinds, listed.groups, listed.needs), (["Cost", "Limits", "Noise", "Rule"], [["Noise", "Rule"]], {"Cost": [["Limits"], ["Noise", "Rule"]]}))
        self.assertEqual(Listed("kind::Limits, one_of<kind::Noise, kind::Rule>").needs, {})

    def test_builder(self) -> None:
        """The builder's data names the option types to choose first, each of a kind of several."""
        x = library()
        x.design("one", "StateSpace<T> sys, Opts... opts")
        data = gen_site.builder_data(gen_site.Design("one", x.corpus()), Listed("needs<kind::Cost, any_filter>, needs<kind::Limits, kind::Cost, kind::Noise>, any_filter", self.ANY), LABELS, {})
        self.assertEqual(data and data["needs"], {"Cost": {"any": [["Noise", "Rule"]], "title": "Needs Noise, RuleA, or RuleB"}, "Limits": {"any": [["Cost"], ["Noise"]], "title": "Needs Cost and Noise"}})
        self.assertEqual(data and (data["groups"], data["chips"]), ([["Noise", "Rule"]], ["Cost", "Limits"]))

    def test_group(self) -> None:
        """A group may hold a kind with its needs, and one whose kinds have rows of their own stays there, its kinds apart."""
        listed = Listed("one_of<kind::Noise, needs<kind::Limits, kind::Cost>>, kind::Cost")
        self.assertEqual((listed.kinds, listed.groups, listed.needs), (["Noise", "Limits", "Cost"], [["Noise", "Limits"]], {"Limits": [["Cost"]]}))
        x = library()
        x.design("one", "StateSpace<T> sys, Opts... opts")
        for row, groups, apart, chips in (("A", [["Noise", "Limits"]], [], ["Cost"]), ("B", [], [["Noise", "Limits"]], ["Noise", "Limits", "Cost"])):
            with mock.patch.object(gen_site, "BUILDER_ROW", {"Noise": "A", "Limits": row}):
                data = gen_site.builder_data(gen_site.Design("one", x.corpus()), listed, LABELS, {})
            self.assertEqual(data and (data["groups"], data["apart"], data["chips"]), (groups, apart, chips))

    def test_matrix(self) -> None:
        """A line for the kinds that need the same, on the designs it names where another takes the kind alone."""
        lines = lambda **lists: needs_lines(list(lists), {d: Listed(s, self.ANY) for d, s in lists.items()}, ["Limits", "Noise", "Cost", "Rule"], LABELS, {"Rule": "a tuning rule"})  # noqa: E731
        self.assertEqual(lines(one="needs<kind::Limits, any_filter>, needs<kind::Cost, any_filter>, any_filter"), ["- `Limits` and `Cost` each need `Noise` or a tuning rule."])
        self.assertEqual(lines(one="needs<kind::Limits, kind::Cost>, kind::Cost", two="kind::Cost"), ["- `Limits` needs `Cost`."])
        self.assertEqual(lines(one="needs<kind::Limits, kind::Cost>, kind::Cost", two="kind::Limits"), ["- On `one`, `Limits` needs `Cost`."])
        self.assertEqual(lines(one="needs<kind::Rule, kind::Cost, kind::Noise>", two="any_filter"), ["- On `one`, a tuning rule needs `Cost` and `Noise`."])
        self.assertEqual(lines(one="kind::Limits"), [])


class SpecCall(unittest.TestCase):
    def call(self, x: Xml, name: str, cats: list[tuple[str, list[str]]], slots: dict[tuple[str, str], list[str]] = {}) -> str:
        c = x.corpus()
        designs = {n: gen_site.Design(n, c) for n in c.design_calls}
        with mock.patch.object(gen_site, "CATEGORIES", {"design": cats}), mock.patch.object(gen_site, "SLOT_TYPES", slots), mock.patch.object(gen_site, "SPECS", {}), mock.patch.object(gen_site, "MORE", {"helper"}):
            takers = gen_site.takers_of(designs, {n: Listed("") for n in designs}, LABELS)
            return gen_site.spec_call(c.records[name][0], c, takers, designs, "Own")

    def test_design(self) -> None:
        """The first main design of the spec's own category, in its form with Ts."""
        x = library()
        for n in ("far", "helper", "near"):
            x.design(n, "StateSpace sys, Cost cost, Opts... opts")
            x.design(n, "StateSpace plant, double Ts, Cost cost, Opts... opts")
        self.assertEqual(self.call(x, "Cost", [("Else", ["far"]), ("Own", ["helper", "near"])]), "constexpr auto kRes = design::near(sys, kTs, design::Cost{.a = …});")
        self.assertEqual(self.call(x, "Limits", [("Own", ["near"])]), "")

    def test_form(self) -> None:
        """A rule goes with the form whose @param names it."""
        x = library()
        x.design("tune", "BandSpec band, double Ts, Rule rule", rule="Tuning rule, `RuleA`.")
        x.design("tune", "StateSpace plant, double Ts, Rule rule", rule="Tuning rule, `RuleB`.")
        got = [self.call(x, n, [("Own", ["tune"])], {("tune", "rule"): ["RuleA", "RuleB"]}) for n in ("RuleA", "RuleB")]
        self.assertEqual(got, ["constexpr auto kRes = design::tune(band, kTs, design::RuleA{.a = …});", "constexpr auto kRes = design::tune(plant, kTs, design::RuleB{.a = …});"])


class Comments(unittest.TestCase):
    """What MrDocs would run together, a formula's lines and a numbered list, keeps its lines."""

    def prepared(self, comment: str) -> str:
        source = "/**\n" + "\n".join(f" * {ln}".rstrip() for ln in comment.split("\n")) + "\n */"
        out = gen_site.formulas_and_numbers(source)
        self.assertEqual(out.count("\n"), source.count("\n"))
        return "\n".join(ln[3:] for ln in out.split("\n")[1:-1])

    def test_formula(self) -> None:
        self.assertEqual(self.prepared("The step:\n\n    a = b\n    c = d\n\nand on"), f"The step:\n@code\n    {gen_site.FORMULA}a = b\n    c = d\n@endcode\nand on")
        for same in ("@code\nf();\n\n    g();\n\n@endcode", "@f[\n\n    a\n\n@f]", "- An item\n\n  goes on", "Text\n    indented at once", "- a\n\n    - b\n"):
            self.assertEqual(self.prepared(same), same)

    def test_numbers(self) -> None:
        self.assertEqual(self.prepared("So:\n1. One\n   more\n2. Two\n   @f[ x @f]\n3. Three"), "So:\n- 1. One\n   more\n- 2. Two\n   @f[ x @f]\n- 3. Three")
        for same in ("The gain is\n1. Otherwise it is", "It ends at\n0. Another\n2. More"):
            self.assertEqual(self.prepared(same), same)

    def block(self, xml: str) -> str:
        return gen_site.block(gen_site.ET.fromstring(xml), library().corpus())

    def test_shown(self) -> None:
        items = lambda *ns: "<list><items>" + "".join(f"<listItem><blocks><paragraph>{text(n)}</paragraph></blocks></listItem>" for n in ns) + "</items></list>"  # noqa: E731
        first, on, dashes = self.block(items("1. One", "2. Two")), self.block(items("3. Three")), self.block(items("1. One", "Two"))
        self.assertEqual(first, "<ol class=plain><li><p>One</p></li><li><p>Two</p></li></ol>")
        self.assertEqual(on, "<ol class=plain start=3><li><p>Three</p></li></ol>")
        self.assertEqual(dashes, "<ul class=plain><li><p>1. One</p></li><li><p>Two</p></li></ul>")
        self.assertEqual(gen_site.to_markdown(first + on), "1. One\n\n2. Two\n\n3. Three\n")
        self.assertEqual(self.block(f"<code><literal>    {gen_site.FORMULA}a = b\n    c</literal></code>"), "<pre><code>a = b\nc</code></pre>")

    def test_split_character(self) -> None:
        """MrDocs breaks a line inside a character of a code block that holds the byte 85."""
        with tempfile.TemporaryDirectory() as d:
            path = Path(d) / "reference.xml"
            path.write_bytes("<mrdocs><literal>(Åström, — a\nb)</literal></mrdocs>".encode().replace(b"\xc3\x85", b"\xc3\n"))
            self.assertEqual(gen_site.Corpus(path).root.findtext("literal"), "(Åström, — a\nb)")


class BuiltFrom(unittest.TestCase):
    def test_result_another_design_takes(self) -> None:
        """design::mpc's result builds MPC though design::explicit_mpc takes it as its data."""
        x = library()
        x.record("MPCResult")
        x.design("mpc", "Cost cost", returns="MPCResult<T>")
        x.design("explicit_mpc", "MPCResult<T> ctrl")
        d = gen_site.Design("mpc", x.corpus())
        self.assertEqual(getattr(d.result(d.fs[0]), "tag", None), "record")

    def test_law_without_a_runtime(self) -> None:
        x = library()
        x.design("one", "Cost cost")
        x.design("two", "Cost cost", returns="SplineResult")
        c = x.corpus()
        c.law_results = {"FixResult"}
        with mock.patch.object(gen_site, "WARNINGS", []) as warnings:
            designs = {n: gen_site.Design(n, c) for n in c.design_calls}
            gen_site.check_runs(designs, c)
            self.assertEqual(warnings, ["design::one's result deploys as a Law, and no runtime lists the design"])
            c.runs["one"] = ["Runner"]
            warnings.clear()
            gen_site.check_runs(designs, c)
            self.assertEqual(warnings, [])

    def test_runtimes_of_a_spec(self) -> None:
        """A spec's page lists the runtimes that take it, in an array too, and by which function."""
        x = library()
        x.record("Runner", fields=(), scope="damp", takes=("design::BandSpec<T>",))
        x.record("Setter", fields=(), scope="damp", functions={"set_gains": "damp::array<design::BandSpec<T>, NS>", "retune": "design::BandSpec<T>", "step": "Cost"})
        c = x.corpus()
        c.type_pages = {n: f"runtime.{n}.html" for n in ("Runner", "Setter")}
        c.spec_runtimes = gen_site.runtimes_taking({"BandSpec"}, ["Runner", "Setter"], c)
        self.assertEqual(c.spec_runtimes, {"BandSpec": {"Runner": [""], "Setter": ["set_gains", "retune"]}})
        page = gen_site.type_page(c.records["BandSpec"][0], "", c, {}, {}, "Specs")[0].split('<h2 id="runtimes">')[1]
        self.assertEqual([gen_site.plain_text(li) for li in re.findall(r"<li>(.*?)</li>", page)], ["Runner its constructor", "Setter its set_gains and retune"])

    def test_runtimes_of_an_option(self) -> None:
        """An option's page and its row of the index list the runtimes built from a model that take it, with no design that does."""
        x = library()
        x.record("Runner", fields=(), scope="damp")
        c = x.corpus()
        c.type_pages = {"Runner": "runtime.Runner.html"}
        with mock.patch.object(gen_site.option_table, "RUNTIMES", {"runner": "Runner"}):
            c.spec_runtimes = gen_site.options_of_runtimes({"runner": Listed("kind::Limits")}, LABELS, c)
        self.assertEqual(c.spec_runtimes, {"Limits": {"Runner": [""]}})
        page = gen_site.type_page(c.records["Limits"][0], "Limits", c, {}, {}, "Options")[0]
        self.assertNotIn('<h2 id="designs">', page)
        self.assertIn("Runner its constructor", gen_site.plain_text(page.split('<h2 id="runtimes">')[1]))
        with mock.patch.object(gen_site, "CATEGORIES", {"option": [("Own", ["Limits"])]}), mock.patch.object(gen_site, "TYPE_NOTES", {"option": {"Own": "Its own."}}):
            index = gen_site.types_index("option", [("Limits", c.records["Limits"][0])], c, {})[0]
        self.assertIn('href="runtime.Runner.html"', index)

    def test_runtime_of_a_result(self) -> None:
        """A runtime runs the results its constructors take, but one of another size, also a size the class fixes by name."""
        x = library()
        x.record("Fixed", fields=(), scope="damp", takes=("design::FixResult<NDX, NY>",), sizes={"NDX": 6})
        x.record("Runner", fields=(), scope="damp", takes=("design::FixResult<3, T>",))
        x.design("three", "Cost cost", returns="FixResult<3, T>")
        x.design("four", "Cost cost", returns="FixResult<4, T>")
        x.design("any", "Cost cost", returns="FixResult<NX, T>")
        x.design("other", "Cost cost", returns="SplineResult<3, T>")
        c = x.corpus()
        takes = gen_site.built_from(c.records["Runner"][0], c)
        self.assertEqual(takes, [("FixResult", ["3", "T"])])
        self.assertEqual(gen_site.built_from(c.records["Fixed"][0], c), [("FixResult", ["6", "NY"])])
        rec = {"other": c.records["SplineResult"][0]}
        self.assertEqual([n for n in ("three", "four", "any", "other") if gen_site.builds(takes, c.functions(n)[0], rec.get(n, c.records["FixResult"][0]))], ["three", "any"])


if __name__ == "__main__":
    unittest.main()
