"""Make an adapted-section page template from the Chapter 12 IR page template.

The IR page's general machinery (reading view, interests, slides, audio, mind
map, quiz, live-figure embedding, worked examples, practice drill, units with
dimensional analysis) is kept; its IR-specific tools are replaced by the
page's own tools from a JavaScript file, which must define:
    var TOOLS = { type: function (v, partId) { return element; }, ... };
    function makeProblem(kind) { ... }      // used by the practice drill
    window.__page = { ... }                  // test hooks (optional)

Usage: python3 tools/make_learn_page.py <page folder> <tools.js> <config.json>
config: {"title", "sections", "store", "mapLabel", "figTitle", "footer": [html, html, html], "css", "data": [extra json names]}
"""
import json, sys
from pathlib import Path

root = Path(__file__).resolve().parents[1]
base = (root / "ch12/learn-12-ir/source/figure.template.html").read_text()
page, js_path, cfg_path = Path(sys.argv[1]), Path(sys.argv[2]), Path(sys.argv[3])
cfg = json.loads(cfg_path.read_text())
js = js_path.read_text()


def cut(s, start, end, new):
    a = s.index(start); b = s.index(end, a)
    return s[:a] + new + s[b:]


s = base
s = s.replace("<title>Chapter 12: Infrared Spectroscopy — Study It Your Way</title>", f"<title>{cfg['title']} — Study It Your Way</title>")
word = "Sections" if "–" in cfg["sections"] else "Section"      # a page on one section says "Section 10.4"
s = s.replace("Organic Chemistry, Sections 12.5–12.8 ·", f"Organic Chemistry, {word} {cfg['sections']} ·")
s = s.replace('aria-label="Mind map of infrared spectroscopy"', f'aria-label="Mind map of {cfg["mapLabel"]}"')
s = s.replace('"ly-12-ir"', f'"{cfg["store"]}"')
s = s.replace('<script id="spectra" type="application/json">/*DATA:ir_spectra.json*/</script>\n', "")
s = s.replace('  var SP = JSON.parse(document.getElementById("spectra").textContent);\n', "")
s = s.replace('f.title = "Live figure: molecular vibrations and IR spectra, computed";', f'f.title = v.title ? "Live figure: " + v.title : "Live figure: {cfg["figTitle"]}";')
s = s.replace('figs.push({ part: partId, f: f });', 'figs.push({ part: partId, f: f, main: !v.url });', 1)
s = s.replace('var g = figs.filter(function (x) { return x.part === partId; }).pop() || figs[figs.length - 1];',
              'var mains = figs.filter(function (x) { return x.main; }); var g = mains.filter(function (x) { return x.part === partId; }).pop() || mains[mains.length - 1];\n    if (!g) return;', 1)
# a figure visual may name its own figure: {"type": "figure", "url": "../other/index.html", "param": "set", "view": "14.4", "title": "..."}
s = s.replace('    f.src = L.figureUrl + "?view=" + (v.view || "");', '    f.src = (v.url || L.figureUrl) + "?" + (v.param || "view") + "=" + encodeURIComponent(v.view || "");', 1)
# page tools replace the IR tools (energy calculator ... computed spectra)
s = cut(s, "  // energy of one mole of photons from a wavelength in metres", "  // ================= the live 3D figure =================", js + "\n")
# the IR practice problems are replaced by the page's makeProblem (in js)
s = cut(s, "  // ================= practice problems (new each time) =================", "  function drill(v) {", "  function aOrAn(w) { return (/^[aeiou]/.test(w) ? \"an \" : \"a \") + w; }\n")
# the worked example no longer shows IR spectra
s = s.replace("      if (st.compare) extra.appendChild(spectraBlock(st.compare, null, \"\"));\n", "      if (st.html) extra.innerHTML = st.html;\n")
# visual dispatch
a = s.index('        if (v.type === "energy") sec.appendChild(energyTool());')
b = s.index('        else if (v.type === "worked")', a)
s = s[:a] + '        if (v.type === "figure") sec.appendChild(figureBlock(v, p.id));\n        else if (TOOLS[v.type]) sec.appendChild(TOOLS[v.type](v, p.id));\n' + s[b:]
s = s.replace("  window.__ir = { sci: sci, parseNum: parseNum, energySteps: energySteps, makeProblem: makeProblem, SP: SP };\n", "")
# footer
a = s.index("  <footer class=\"ly-credit\">"); b = s.index("  </footer>", a)
s = s[:a] + "  <footer class=\"ly-credit\">\n" + "".join(f"    <p>{p}</p>\n" for p in cfg["footer"]) + s[b:]
for name in cfg.get("data", []):
    s = s.replace('<script id="structs" type="application/json">/*DATA:structures.json*/</script>\n',
                  '<script id="structs" type="application/json">/*DATA:structures.json*/</script>\n<script id="%s" type="application/json">/*DATA:%s.json*/</script>\n' % (name, name), 1)
# the drill can show a drawing with the question (P.figure: SVG markup)
s = s.replace('box.appendChild(qd); box.appendChild(opts); box.appendChild(fb); box.appendChild(row);',
              'var qfig = el("div", "mols"); box.appendChild(qd); box.appendChild(qfig); box.appendChild(opts); box.appendChild(fb); box.appendChild(row);', 1)
s = s.replace('      qd.innerHTML = cur.q; fb.innerHTML = ""; opts.innerHTML = "";',
              '      qd.innerHTML = cur.q; fb.innerHTML = ""; opts.innerHTML = ""; qfig.innerHTML = cur.figure ? \'<span class="mol">\' + cur.figure + "</span>" : "";', 1)
if cfg.get("css"):
    s = s.replace("</style>", cfg["css"] + "\n</style>", 1)
assert "SP[" not in s and "spectraBlock" not in s.replace("function spectraBlock", ""), "IR leftovers"
(page / "source").mkdir(parents=True, exist_ok=True)
(page / "source/figure.template.html").write_text(s)
print("wrote", page / "source/figure.template.html", len(s), "bytes")
