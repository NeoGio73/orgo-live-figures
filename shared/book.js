/* Book shell, added to every page by tools/build.py (BOOK and HERE are set there).
   Adapted section pages get a navigation bar at the top and bottom: Contents,
   Previous and Next. A figure opened by itself gets a link back to the Contents;
   a figure shown inside another page gets nothing visible, and its own title is
   announced as a second-level heading so the embedding page keeps one h1. */
(function () {
  "use strict";
  var ROOT = "../../";
  var pages = [], figs = [];
  BOOK.chapters.forEach(function (c) {
    c.pages.forEach(function (p) { pages.push({ path: p.path, label: p.sections + " " + p.title, ch: c.n }); });
    c.figures.forEach(function (f) { figs.push({ path: f.path, label: f.title, ch: c.n }); });
  });
  var embedded = window.parent !== window;
  // remember where the reader is, but not for a figure shown inside another page
  if (!embedded) try {
    var seen = JSON.parse(localStorage.getItem("ly-visited") || "[]");
    if (seen.indexOf(HERE) < 0) { seen.push(HERE); localStorage.setItem("ly-visited", JSON.stringify(seen)); }
    localStorage.setItem("ly-last", HERE);
  } catch (e) {}

  var css = ".bk-nav{display:flex;flex-wrap:wrap;align-items:center;gap:8px 16px;font-size:13.5px;padding:8px 0;margin:0 0 6px;border-bottom:1px solid var(--line,#ddd)}" +
    ".bk-nav.bottom{border-bottom:0;border-top:1px solid var(--line,#ddd);margin:18px 0 6px;padding-top:12px}" +
    ".bk-nav a{color:var(--accent,#0f766e);text-decoration:none}.bk-nav a:hover,.bk-nav a:focus-visible{text-decoration:underline}" +
    ".bk-nav .bk-home{font-weight:600}.bk-nav .bk-step{margin-left:auto;display:flex;flex-wrap:wrap;gap:8px 16px}" +
    ".bk-nav .bk-off{color:var(--muted,#777)}" +
    "@media (max-width:640px){.bk-nav .bk-step{margin-left:0;width:100%;justify-content:space-between}}";
  function addStyle() { var s = document.createElement("style"); s.textContent = css; document.head.appendChild(s); }
  function link(href, text, cls) { var a = document.createElement("a"); a.href = href; a.textContent = text; if (cls) a.className = cls; return a; }

  var i = -1;
  pages.forEach(function (p, k) { if (p.path === HERE) i = k; });

  if (i >= 0) {
    addStyle();
    var prev = pages[i - 1], next = pages[i + 1];
    var make = function (bottom) {
      var nav = document.createElement("nav");
      nav.className = "bk-nav" + (bottom ? " bottom" : "");
      nav.setAttribute("aria-label", bottom ? "Book, end of page" : "Book");
      nav.appendChild(link(ROOT, "☰ Contents", "bk-home"));
      var step = document.createElement("span"); step.className = "bk-step";
      if (prev) { var a = link(ROOT + prev.path + "/", "← " + prev.label); a.rel = "prev"; step.appendChild(a); }
      else { var s1 = document.createElement("span"); s1.className = "bk-off"; s1.textContent = "First section"; step.appendChild(s1); }
      if (next) { var b = link(ROOT + next.path + "/", next.label + " →"); b.rel = "next"; step.appendChild(b); }
      else { var s2 = document.createElement("span"); s2.className = "bk-off"; s2.textContent = "Last section so far"; step.appendChild(s2); }
      nav.appendChild(step);
      return nav;
    };
    var main = document.querySelector("main") || document.body;
    main.insertBefore(make(false), main.firstChild);
    var foot = main.querySelector("footer.ly-credit");
    if (foot) main.insertBefore(make(true), foot); else main.appendChild(make(true));
  } else if (!embedded) {
    addStyle();
    var bar = document.createElement("nav");
    bar.className = "bk-nav"; bar.setAttribute("aria-label", "Book");
    bar.appendChild(link(ROOT, "☰ Contents: all figures and section pages", "bk-home"));
    document.body.insertBefore(bar, document.body.firstChild);
  } else {
    var h = document.querySelector("h1");
    if (h) { h.setAttribute("role", "heading"); h.setAttribute("aria-level", "2"); }
  }
})();
