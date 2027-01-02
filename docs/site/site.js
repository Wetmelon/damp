// Damp reference site: C++ highlighting in VS Code's Light+ and Dark+ token colors, the theme
// switch, the category tree and its filter, "Expand all", a linked entry opening, and the call builder.
{
    const esc = s => String(s).replace(/[&<>"']/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));

    // --- C++ highlighting -----------------------------------------------------------------------
    // A lexer, then a pass that names each identifier from its neighbours, as a TextMate grammar
    // with semantic tokens would: k keyword, c control keyword, t type (the built-in ones too),
    // N namespace, f function, v variable, K named constant (true, false, nullptr too), s string,
    // n number, m comment, p preprocessor directive, o operator and punctuation.
    const words = s => new Set(s.split(/\s+/));
    const KEYWORDS = words(`alignas alignof asm auto class concept const consteval constexpr constinit const_cast
        decltype dynamic_cast enum explicit export extern friend inline mutable namespace noexcept private protected
        public register reinterpret_cast requires sizeof static static_assert static_cast struct template this
        thread_local typedef typeid typename union virtual volatile`);
    const BUILTIN = words("bool char char8_t char16_t char32_t double float int long short signed unsigned void wchar_t");
    const LITERAL = words("true false nullptr");
    const CONTROL = words("break case catch co_await co_return co_yield continue default delete do else for goto if new operator return switch throw try using while");
    const LEX = /(\/\/[^\n]*|\/\*[\s\S]*?\*\/)|(^[ \t]*#[ \t]*[a-z]+)|("(?:\\.|[^"\\\n])*"|'(?:\\.|[^'\\\n])+')|((?:0[xX][\da-fA-F']+|0[bB][01']+|(?:\d[\d']*\.?[\d']*|\.\d[\d']*)(?:[eE][+-]?\d+)?)[a-zA-Z]*)|([A-Za-z_]\w*)|(\s+)|(::|->|\.\.\.|[\s\S])/gm;
    const KINDS = ["m", "p", "s", "n", "id", "ws", "op"];

    const tokenize = text => {
        const toks = [];
        for (const m of text.matchAll(LEX)) {
            const i = m.slice(1).findIndex(g => g !== undefined);
            toks.push({ t: KINDS[i], s: m[0] });
        }
        return toks;
    };

    const hl = text => {
        const toks = tokenize(text), L = toks.length;
        const skip = k => { while (k < L && toks[k].t === "ws") k++; return k; };
        const back = k => { while (k >= 0 && toks[k].t === "ws") k--; return k; };
        const pastAngles = k => { // the index past the ">" that closes the "<" at k, or -1
            let depth = 0;
            for (let j = k; j < L; j++) {
                const s = toks[j].s;
                if (s === "<") depth++;
                else if (s === ">" && --depth === 0) return j + 1;
                else if (s === ";" || s === "{" || s === "}") return -1;
            }
            return -1;
        };
        let directive = "";
        for (let i = 0; i < L; i++) {
            const tk = toks[i];
            if (tk.t === "p") { directive = tk.s.replace(/[#\s]/g, ""); continue; }
            if (tk.s.includes("\n")) directive = "";
            if (directive === "include" && tk.s === "<") { // #include <header>: one string
                let j = i;
                while (j < L && toks[j].s !== ">" && !toks[j].s.includes("\n")) j++;
                if (j < L && toks[j].s === ">") {
                    tk.t = "s"; tk.s = toks.slice(i, j + 1).map(x => x.s).join("");
                    for (let k = i + 1; k <= j; k++) { toks[k].s = ""; toks[k].t = "ws"; }
                }
                continue;
            }
            if (tk.t !== "id") continue;
            const s = tk.s, p = back(i - 1), n = skip(i + 1);
            const ps = p >= 0 ? toks[p].s : "", ns = n < L ? toks[n].s : "";
            let after = ns;
            if (ns === "<") { const q = pastAngles(n); if (q > 0) after = toks[skip(q)]?.s ?? ""; }
            if (directive && (directive === "define" || directive === "ifdef" || directive === "ifndef" || directive === "pragma")) { tk.t = "f"; directive = "x"; }
            else if (KEYWORDS.has(s)) tk.t = "k";
            else if (CONTROL.has(s)) tk.t = "c";
            else if (BUILTIN.has(s)) tk.t = "t";
            else if (LITERAL.has(s)) tk.t = "K";
            else if (ns === "::" && /^[a-z]/.test(s)) tk.t = "N"; // design::, damp::, std::
            else if (after === "::" || /_t$/.test(s)) tk.t = "t";
            else if (ps === "." || ps === "->") tk.t = after === "(" ? "f" : "v";
            else if (/^k[A-Z]/.test(s)) tk.t = "K";
            else if (/^[A-Z][A-Z0-9]*_[A-Z0-9_]+$/.test(s)) tk.t = "f"; // a macro
            else if (/^[A-Z](?:[A-Z0-9]*|[a-z0-9])$/.test(s)) { // NX, T, FOPDT, Ts, L: a type only where a type stands
                const caps = /^[A-Z][A-Z0-9]*$/.test(s);
                const declares = n < L && (toks[n].t === "id" || /^(?:[{<&]|::|\.\.\.)$/.test(ns)); // T Ts, FOPDT<T>, AMIGO{}
                const targ = caps && (ps === "<" || ps === ",") && (ns === "," || ns === ">"); // <NX, NU, T>
                const declared = caps && p >= 0 && (toks[p].t === "k" || toks[p].t === "t"); // size_t NX, typename T
                tk.t = declares || targ || declared ? "t" : "v";
            }
            else if (/^[A-Z]/.test(s)) tk.t = "t";
            else tk.t = after === "(" ? "f" : "v";
        }
        return toks.map(x => x.t === "ws" || x.t === "id" ? esc(x.s) : `<span class=tk-${x.t === "op" ? "o" : x.t}>${esc(x.s)}</span>`).join("");
    };
    window.dampHighlight = hl;
    for (const el of document.querySelectorAll("code.hl")) {
        const links = el.querySelectorAll("a");
        el.innerHTML = hl(el.textContent);
        for (const a of links) { // a link on one word, such as a call's name, goes back around its token
            const token = [...el.children].find(x => x.textContent === a.textContent);
            if (token) { token.replaceWith(a); a.replaceChildren(token); }
        }
    }

    // --- The theme: light, dark or the OS's; ?theme=dark forces one without saving it -------------
    const root = document.documentElement, tb = [...document.querySelectorAll(".theme button")];
    // The theme rides along in every link to another page, ?theme=, which the page's head reads
    // first: a browser that keeps no localStorage for file:// pages or a sandboxed frame keeps it too.
    const carry = t => {
        for (const a of document.querySelectorAll("a[href]")) {
            const h = a.getAttribute("href"), m = /^([A-Za-z0-9._-]+\.html)(?:\?[^#]*)?(#.*)?$/.exec(h);
            if (m) a.setAttribute("href", m[1] + "?theme=" + encodeURIComponent(t) + (m[2] || ""));
        }
    };
    const setTheme = (t, save) => {
        if (t) root.dataset.theme = t; else delete root.dataset.theme;
        for (const b of tb) b.setAttribute("aria-pressed", b.dataset.t === (t || ""));
        if (save) {
            try { localStorage.setItem("damp-theme", t); } catch (e) { }
            // the page's own ?theme= too: a refresh reads it before localStorage, and would bring the old theme back
            const u = new URL(location.href);
            if (u.searchParams.has("theme")) { u.searchParams.set("theme", t || ""); try { history.replaceState(history.state, "", u); } catch (e) { } }
        }
        carry(t || "");
    };
    let saved = null;
    try { saved = localStorage.getItem("damp-theme"); } catch (e) { }
    const forced = new URLSearchParams(location.search).get("theme");
    setTheme(forced !== null ? forced : saved !== null ? saved : (root.dataset.theme || ""), false);
    for (const b of tb) b.addEventListener("click", () => setTheme(b.dataset.t, true));

    // --- Hover tips: a title shows on hover, or waits in data-tip while tips are off; one choice, kept --
    let tips = true;
    try { tips = localStorage.getItem("damp-tips") !== "0"; } catch (e) { }
    const tipButton = document.querySelector("button.tips");
    const applyTips = scope => {
        for (const el of scope.querySelectorAll(tips ? "[data-tip]" : "[title]")) {
            if (tips) { el.title = el.dataset.tip; delete el.dataset.tip; } else { el.dataset.tip = el.title; el.removeAttribute("title"); }
        }
    };
    const setTips = on => {
        tips = on;
        if (tipButton) tipButton.setAttribute("aria-pressed", on);
        try { localStorage.setItem("damp-tips", on ? "1" : "0"); } catch (e) { }
        applyTips(document);
    };
    if (tipButton) tipButton.addEventListener("click", () => setTips(!tips));
    setTips(tips);

    // --- Code blocks wrap their long lines, or scroll them: one choice for every block, kept -------
    let wrap = true;
    try { wrap = localStorage.getItem("damp-wrap") !== "0"; } catch (e) { }
    const wraps = [];
    const setWrap = on => {
        wrap = on;
        root.classList.toggle("wrap", on);
        for (const b of wraps) { b.textContent = on ? "No wrap" : "Wrap"; b.setAttribute("aria-pressed", on); }
        try { localStorage.setItem("damp-wrap", on ? "1" : "0"); } catch (e) { }
    };
    for (const pre of document.querySelectorAll("main pre")) {
        const box = document.createElement("div");
        box.className = "code";
        pre.replaceWith(box);
        box.append(pre);
        const b = document.createElement("button");
        b.type = "button";
        b.className = "wrapbtn";
        b.addEventListener("click", () => setWrap(!wrap));
        box.append(b);
        wraps.push(b);
    }
    setWrap(wrap);

    // --- On a phone the tree, the tabs and the theme sit behind the Menu button ------------------
    const menu = document.querySelector(".top .menu");
    if (menu) menu.addEventListener("click", () => menu.setAttribute("aria-expanded", document.body.classList.toggle("menu-open")));

    // --- The sidebar: the current page in view, and the search, which shows its results in the tree's place ---
    const side = document.getElementById("side"), q = document.getElementById("q");
    if (side) {
        const on = side.querySelector("a.on");
        if (on && on.offsetTop + on.offsetHeight > side.clientHeight) side.scrollTop = on.offsetTop - side.clientHeight / 2; // only when it is out of view
        // An option's or a spec's page, which many topics share, keeps open the topic of the page the reader came from.
        if (/(?:^|\/)(?:option|spec)\.[^/]*$/.test(location.pathname) && document.referrer) {
            const from = new URL(document.referrer).pathname.split("/").pop();
            const a = from && [...side.querySelectorAll("#tree a")].find(l => l.getAttribute("href") === from);
            for (let d = a && a.closest("details"); d; d = d.parentElement.closest("details")) d.open = true;
        }
    }
    if (side && q) {
        const tree = document.getElementById("tree"), box = document.getElementById("qres");
        const all = (window.dampSearch || []).map(([href, name, where, about, more, known, tasks, also]) => ({
            href, name, where, about, known: known.split(" "), also: also.split(" "), low: name.toLowerCase(), // What an entry's kind adds to its fit: a name with no page, only its header on GitHub, comes after every one with, and a helper's type after a design.
            kind: href.includes("/blob/") ? 100 : where === "Spec" || where === "Example" || /^(option|spec)s\.html#/.test(href) ? 1.5 : /^(block|runtime)\..*#/.test(href) ? 0.5 : 0, // a member after its page, before a page whose name only starts so
            parts: name.replace(/_/g, " ").replace(/([a-z0-9])([A-Z])/g, "$1 $2").toLowerCase(), lede: about.toLowerCase(), tasks: tasks.toLowerCase(),
            text: `${about} ${where} ${more} ${tasks}`.toLowerCase(),
        }));
        const quote = w => w.replace(/[.*+?^${}()|[\]\\]/g, "\\$&");
        const starts = w => new RegExp("(?:^|[^\\p{L}\\p{N}])" + quote(w), "u"); // a word that starts so: imu is not in maximum
        // How well one word of the query fits an entry, 0 the best: its name here or elsewhere, the start of it, a name a MATLAB® note gives it, a word of its name,
        // of a task it is the tool for, of its summary, of the words about it, a part of its name. No fit: undefined.
        const fit = (e, w, rx) => e.low === w ? 0 : e.known.includes(w) ? 0.25 : e.low.startsWith(w) ? 1 : e.also.includes(w) ? 1.5 : rx.test(e.parts) ? 2
            : rx.test(e.tasks) ? 2.5 : rx.test(e.lede) ? 2.75 : rx.test(e.text) ? 3 : e.low.includes(w) && w.length > 3 ? 4 : undefined;
        // A query of several words an entry has as a phrase: in its name or its summary's first words (what it is: "Designs a disturbance observer"),
        // further in its summary, in a task, or in the words about it. At most that score, above the same words apart ("extended state observer"
        // finds eso before ExtendedKalmanFilter). None: Infinity.
        const phrased = (e, px, head) => px.test(e.parts) || head.test(e.lede) ? 0.5 : px.test(e.lede) ? 0.75 : px.test(e.tasks) ? 1 : px.test(e.text) ? 1.5 : Infinity;
        const find = query => {
            const text = query.replace(/^.*?static assertion failed(?: due to requirement '.*?')?[:\s]+"?/i, ""); // a compiler's line, pasted whole
            const ws = text.toLowerCase().split(/\s+/).filter(Boolean), rx = ws.map(starts), hits = [];
            const phrase = ws.map(quote).join("[\\s_-]+"); // first-order, first_order
            const px = new RegExp("(?:^|[^\\p{L}\\p{N}])" + phrase, "u"), head = new RegExp("^(?:\\S+\\s+){0,3}" + phrase, "u");
            all.forEach((e, i) => {
                const fits = ws.map((w, k) => fit(e, w, rx[k]));
                if (!fits.includes(undefined)) hits.push([Math.min(fits.reduce((a, b) => a + b, 0), ws.length > 1 ? phrased(e, px, head) : Infinity) + e.kind, i, e]);
            });
            return hits.sort((a, b) => a[0] - b[0] || a[1] - b[1]).map(h => h[2]);
        };
        const show = () => {
            const v = q.value.trim();
            tree.hidden = !!v;
            box.hidden = !v;
            if (!v) return;
            const hits = find(v), shown = hits.slice(0, 40);
            box.innerHTML = shown.map(e => `<a href="${esc(e.href)}"><b>${esc(e.name)}</b><small>${esc(e.where)}</small><span>${esc(e.about)}</span></a>`).join("")
                + (shown.length ? hits.length > shown.length ? `<p class="none">${hits.length - shown.length} more. Add a word to narrow them.</p>` : "" : `<p class="none">Nothing matches. Try the task in <a href="find-a-tool.html">Find a tool</a>.</p>`);
            side.scrollTop = 0;
        };
        q.addEventListener("input", show);
        if (q.value) show(); // back to a page the browser kept the query of
        side.addEventListener("keydown", e => {
            const links = [...box.querySelectorAll("a")], at = links.indexOf(document.activeElement);
            if (e.key === "Escape") { q.value = ""; show(); q.focus(); }
            else if (box.hidden || !links.length) return;
            else if (e.key === "Enter" && e.target === q) location.href = links[0].href;
            else if (e.key === "ArrowDown") { e.preventDefault(); (links[at + 1] || links[0]).focus(); }
            else if (e.key === "ArrowUp") { e.preventDefault(); (at > 0 ? links[at - 1] : q).focus(); }
        });
        document.addEventListener("keydown", e => {
            if (e.key === "/" && !e.ctrlKey && !e.metaKey && !e.altKey && !/^(?:INPUT|TEXTAREA|SELECT)$/.test(document.activeElement.tagName)) { e.preventDefault(); q.focus(); q.select(); }
        });
    }

    // --- A link to each heading, shown on hover ----------------------------------------------------
    for (const h of document.querySelectorAll("main :is(h2, h3, h4)[id]")) {
        const a = document.createElement("a");
        a.className = "anchor";
        a.href = "#" + h.id;
        a.setAttribute("aria-label", "Link to this section");
        a.innerHTML = '<svg viewBox="0 0 24 24" width="16" height="16" fill="none" stroke="currentColor" stroke-width="2" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">'
            + '<path d="M10 13a5 5 0 0 0 7.54.54l3-3a5 5 0 0 0-7.07-7.07l-1.72 1.71"/><path d="M14 11a5 5 0 0 0-7.54-.54l-3 3a5 5 0 0 0 7.07 7.07l1.71-1.71"/></svg>';
        a.title = "Copy the link to this section";
        a.addEventListener("click", () => {  // the link is followed too, so the address bar shows it
            const url = location.href.split("#")[0] + "#" + h.id;
            if (navigator.clipboard) navigator.clipboard.writeText(url).then(() => {
                a.classList.add("copied");
                setTimeout(() => a.classList.remove("copied"), 1200);
            }, () => { });
        });
        h.prepend(a);
    }

    // --- "Expand all", and an entry opened when a link names it ----------------------------------
    const ex = document.getElementById("expand");
    if (ex) ex.addEventListener("click", () => {
        const ds = [...document.querySelectorAll("main details")];
        const open = !ds.every(d => d.open);
        for (const d of ds) d.open = open;
        ex.textContent = open ? "Collapse all" : "Expand all";
    });
    const openNamed = id => {
        const el = id && document.getElementById(id);
        if (el && el.tagName === "DETAILS") el.open = true;
    };
    openNamed(decodeURIComponent(location.hash.slice(1)));
    addEventListener("hashchange", () => openNamed(decodeURIComponent(location.hash.slice(1))));
    document.addEventListener("click", e => {
        const a = e.target.closest && e.target.closest('a[href^="#"]');
        if (a) openNamed(decodeURIComponent(a.getAttribute("href").slice(1)));
    });

    // --- The call builder: the form, one choice per group of options that exclude each other, the
    // other options as chips, each once what it needs is chosen, and the call they spell ----------
    const data = document.getElementById("build-data");
    if (data) {
        const D = JSON.parse(data.textContent);
        const st = { form: 0, spec: 0, pick: D.groups.map(() => ""), on: new Set(D.on || []), type: {} };
        const ctl = document.getElementById("bctl"), out = document.getElementById("bcall");
        const takes = k => D.forms[st.form].sampled || !(D.sampledOnly || []).includes(k); // a delay only where the form samples the plant
        const chosen = k => (st.on.has(k) || st.pick.includes(k)) && takes(k);
        const typeOf = k => D.kinds[k].types[st.type[k] || 0];
        const needs = k => (D.needs && D.needs[k] ? D.needs[k].any : []); // for each thing it needs, the kinds that would do
        const lacks = k => needs(k).filter(any => !any.some(chosen));
        const mates = k => lacks(k).map(any => any.find(n => needs(n).some(back => back.includes(k)))); // what needs it in turn is chosen with it: VelocityLimit and AccelerationLimit
        const open = k => takes(k) && mates(k).every(Boolean);
        const title = (k, said) => open(k) ? said : takes(k) ? D.needs[k].title : "Available only with Ts: delays are discretized with the continuous plant";
        const put = (k, on) => {
            if (on) (D.apart || []).filter(g => g.includes(k)).flat().forEach(o => o !== k && put(o, false)); // exclude each other from rows of their own: a move's limits and its Times
            const g = D.groups.findIndex(ks => ks.includes(k));
            if (g >= 0) st.pick[g] = on ? k : "";
            else if (on) st.on.add(k);
            else st.on.delete(k);
        };
        const btn = (attrs, label, title, pressed, off) =>
            `<button type="button" ${Object.entries(attrs).map(([a, v]) => `data-${a}="${esc(v)}"`).join(" ")} aria-pressed="${pressed}"${title ? ` title="${esc(title)}"` : ""}${off ? " disabled" : ""}>${esc(label)}</button>`;
        // A row: its name and hint in the first column, its choices in the second, so every row's buttons start in one column.
        const row = (title, hint, body) => `<div class="lab g-${title.toLowerCase().replace(/[^a-z0-9]+/g, "-")}">${esc(title)}${hint ? `<i>${esc(hint)}</i>` : ""}</div><div class="opts">${body}</div>`;
        const set = (title, cls, buttons) => `<div class="${cls}" role="group" aria-label="${esc(title)}">${buttons.join("")}</div>`;

        const render = () => {
            const f = D.forms[st.form], off = !f.pack;
            let h = "";
            if (D.forms.length > 1) {
                h += row("Form", "pick one", set("Form", "seg", D.forms.map((x, i) => btn({ act: "form", v: i }, x.label, x.title, i === st.form, false))));
            }
            if (D.spec && f.args.includes(D.spec.name)) { // the picked spec's page, its fields and what they mean, linked after its buttons
                const t = D.spec.types[st.spec];
                const link = t.href ? `<a class="speclink" href="${esc(t.href)}">${esc(t.name)} fields ↗</a>` : "";
                if (D.spec.types.length > 1) {
                    h += row(D.spec.name, "pick one", set(D.spec.name, "seg", D.spec.types.map((t, i) => btn({ act: "spec", v: i }, t.name, t.title, i === st.spec, false))) + link);
                } else if (link) {
                    h += row(D.spec.name, "", link);
                }
            }
            for (const r of D.rows) { // a group that excludes its kinds in its first kind's row, then the row's other options
                D.groups.forEach((g, gi) => {
                    if (!g.length || D.kinds[g[0]].row !== r) return;
                    const bs = [btn({ act: "pick", g: gi, v: "" }, "none", "", !st.pick[gi], off)];
                    for (const k of g) { // a kind of several types offers each type: InputDisturbance, not Disturbance and then its type
                        D.kinds[k].types.forEach((t, i) => {
                            const many = D.kinds[k].types.length > 1;
                            bs.push(btn({ act: "pick", g: gi, v: k, t: i }, many ? t.name : D.kinds[k].label, title(k, many ? t.title : D.kinds[k].title), st.pick[gi] === k && (st.type[k] || 0) === i, off || !open(k)));
                        });
                    }
                    h += row(r, "pick one", set(r, "seg", bs));
                });
                const cs = D.chips.filter(k => D.kinds[k].row === r);
                if (cs.length) {
                    h += row(r, "any of", set(r, "chips", cs.map(k => btn({ act: "chip", v: k }, D.kinds[k].label, title(k, D.kinds[k].title), st.on.has(k) && takes(k), off || !open(k)))));
                }
            }
            ctl.innerHTML = h;
            applyTips(ctl);

            const opts = off ? [] : D.order.filter(chosen).map(typeOf);
            const args = f.args.map(a => D.spec && a === D.spec.name ? D.spec.types[st.spec].call : a);
            const head = `constexpr auto kRes = ${f.head}(${args.join(", ")}`;
            const text = opts.length ? `${head},\n${opts.map(t => "    " + t.call).join(",\n")});` : `${head});`;
            out.innerHTML = hl(text);
            out.dataset.text = text;
        };
        ctl.addEventListener("click", e => {
            const b = e.target.closest("button");
            if (!b || b.disabled) return;
            const { act, v, g, k, t } = b.dataset;
            if (act === "form") st.form = +v;
            else if (act === "spec") st.spec = +v;
            else if (act === "pick") { st.pick[+g] = v; if (t !== undefined) st.type[v] = +t; }
            else if (act === "chip") put(v, !st.on.has(v));
            if ((act === "pick" || act === "chip") && chosen(v)) mates(v).forEach(n => put(n, true));
            for (let k; (k = D.order.find(k => chosen(k) && lacks(k).length)); ) put(k, false); // and what needed an option taken away goes with it
            render();
            const again = ctl.querySelector(`button[data-act="${act}"][data-v="${CSS.escape(v)}"]${g !== undefined ? `[data-g="${g}"]` : ""}${k !== undefined ? `[data-k="${CSS.escape(k)}"]` : ""}${t !== undefined ? `[data-t="${t}"]` : ""}`);
            if (again) again.focus();
        });
        const copy = document.getElementById("bcopy");
        copy.addEventListener("click", async () => {
            const done = label => { copy.textContent = label; setTimeout(() => { copy.textContent = "Copy"; }, 1400); };
            try {
                await navigator.clipboard.writeText(out.dataset.text);
                done("Copied");
            } catch (e) {
                const r = document.createRange();
                r.selectNodeContents(out);
                getSelection().removeAllRanges();
                getSelection().addRange(r);
                done("Selected");
            }
        });
        render();
    }
}
