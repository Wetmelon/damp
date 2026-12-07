// Damp reference site: code highlighting, the theme switch, the nav filter and "Expand all".
{
    const esc = s => String(s).replace(/[&<>"']/g, c => ({ "&": "&amp;", "<": "&lt;", ">": "&gt;", '"': "&quot;", "'": "&#39;" }[c]));
    const hl = t => t.replace(/(\/\/[^\n]*)|\b(constexpr|consteval|static|constinit|auto|const|double|float|template|typename|size_t|bool)\b|\b(design::\w+|Law|ColVec|Matrix|StateSpace)\b|(-?\b\d+(?:\.\d+)?\b)/g,
        (m, c, k, ty, n) => c ? `<span class=c>${c}</span>` : k ? `<span class=k>${k}</span>` : ty ? `<span class=t>${ty}</span>` : `<span class=n>${n}</span>`);
    for (const el of document.querySelectorAll("code.hl")) el.innerHTML = hl(esc(el.textContent));

    const root = document.documentElement, tb = [...document.querySelectorAll(".theme button")];
    const setTheme = t => {
        if (t) root.dataset.theme = t; else delete root.dataset.theme;
        for (const b of tb) b.setAttribute("aria-pressed", b.dataset.t === (t || ""));
        try { localStorage.setItem("damp-theme", t); } catch (e) { }
    };
    let saved = null;
    try { saved = localStorage.getItem("damp-theme"); } catch (e) { }
    setTheme(saved !== null ? saved : (root.dataset.theme || ""));
    for (const b of tb) b.addEventListener("click", () => setTheme(b.dataset.t));

    const q = document.getElementById("q");
    if (q) q.addEventListener("input", () => {
        const v = q.value.trim().toLowerCase();
        for (const a of document.querySelectorAll("#side a")) a.style.display = !v || a.textContent.toLowerCase().includes(v) ? "" : "none";
    });

    const ex = document.getElementById("expand");
    if (ex) ex.addEventListener("click", () => {
        const ds = [...document.querySelectorAll("main details")];
        const open = !ds.every(d => d.open);
        for (const d of ds) d.open = open;
        ex.textContent = open ? "Collapse all" : "Expand all";
    });
}
