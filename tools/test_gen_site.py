#!/usr/bin/env python3
"""Tests of gen_site.py's own logic: which designs take each type, what is a spec, and how overloads merge into forms.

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
from option_table import Listed  # noqa: E402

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

    def record(self, name: str, kind: str = "", fields: tuple[str, ...] = ("a",), scope: str = "design", takes: tuple[str, ...] = (), functions: dict[str, str] = {}) -> None:
        """A type with its fields, of an option kind when @p kind names one, a constructor from each type of @p takes, and @p functions, each of one argument."""
        ids: dict[str, list[str]] = {"variables": [], "typedefs": [], "functions": []}
        for f in fields:
            ids["variables"].append(f"{name}.{f}")
            self.out.append(f"<variable>{self.head(f, f'{name}.{f}', name)}<doc><brief>{text('What it is')}</brief></doc>{type_xml('double')}</variable>")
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

    def design(self, name: str, params: str, brief: str = "", returns: str = "FixResult", **said: str) -> None:
        """An overload of design::@p name: its parameters as `Plant<T> sys, double Ts, Opts... opts`, the text of a @param by its
        name, and the items of an @par list by its title, Errors=\"`bad`: why; `worse`: why\"."""
        ps = [p.rsplit(" ", 1) for p in re.split(r",\s*(?![^<]*>)", params)]
        items = lambda s: "".join(f"<listItem><blocks><paragraph>{text(x.strip())}</paragraph></blocks></listItem>" for x in s.split(";"))  # noqa: E731
        sections = "".join(f"<heading>{text(k)}</heading><list><items>{items(v)}</items></list>" for k, v in said.items() if k in gen_site.SECTIONS)
        docs = "".join(f"<param><name>{n}</name>{text(said[n])}</param>" for _, n in ps if n in said)
        self.out.append(f"<function>{self.head(name, f'{name}-{self.line}', 'design')}<returnType>{type_xml(returns)}</returnType>"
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

    def test_runtime_of_a_result(self) -> None:
        """A runtime runs the results its constructors take, but one of another size."""
        x = library()
        x.record("Runner", fields=(), scope="damp", takes=("design::FixResult<3, T>",))
        x.design("three", "Cost cost", returns="FixResult<3, T>")
        x.design("four", "Cost cost", returns="FixResult<4, T>")
        x.design("any", "Cost cost", returns="FixResult<NX, T>")
        x.design("other", "Cost cost", returns="SplineResult<3, T>")
        c = x.corpus()
        takes = gen_site.built_from(c.records["Runner"][0], c)
        self.assertEqual(takes, [("FixResult", ["3", "T"])])
        rec = {"other": c.records["SplineResult"][0]}
        self.assertEqual([n for n in ("three", "four", "any", "other") if gen_site.builds(takes, c.functions(n)[0], rec.get(n, c.records["FixResult"][0]))], ["three", "any"])


if __name__ == "__main__":
    unittest.main()
