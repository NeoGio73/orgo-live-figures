  // ================= Shared data-driven tools (Chapters 18 onward) =================
  // Data comes from structures.json (S): S.rx, S.plan, S.steps, S.nmr, S.ir, S.bars, S.names, S.bank.
  // A page's own code may add tools to TOOLS and kinds to EXTRA_PROBLEMS.
  function subF(f) { return String(f).replace(/(\d+)/g, "<sub>$1</sub>"); }
  function svgMol(svg, scale, name) {
    var w = el("span", "mol"); w.innerHTML = svg;
    var s = w.querySelector("svg");
    if (s && scale) { var vb = s.getAttribute("viewBox").split(/\s+/).map(Number); s.style.width = Math.round(vb[2] * scale) + "px"; s.style.height = Math.round(vb[3] * scale) + "px"; }
    if (name) w.appendChild(el("span", "nm", name));
    return w;
  }
  function molRow(row, items, scale) {
    items.forEach(function (x, i) {
      if (typeof x === "string") row.appendChild(el("span", "arrowtxt", x));
      else row.appendChild(svgMol(x.svg, scale || 0.85, x.label || x.name));
    });
  }
  function chips(box, labels, onPick) {
    var ins = el("div", "ins");
    labels.forEach(function (l, i) { var b = el("button", "chip", l); b.setAttribute("data-i", i); b.addEventListener("click", function () { onPick(i); }); ins.appendChild(b); });
    box.appendChild(ins);
    return function (i) { each(ins.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(Number(b.getAttribute("data-i")) === i)); }); };
  }
  function noteP(box, txt) { if (txt) box.appendChild(el("p", "simpl", txt)); }

  // ---------- a step-through ----------
  function stepper(title, STEPS, note) {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, title));
    var row = el("div", "mols"), say = el("p", "out"), nav = el("div", "ins");
    var back = el("button", "btn ghost", "&larr; Back"), next = el("button", "btn", "Next step &rarr;"), lab = el("span", "lab");
    nav.appendChild(back); nav.appendChild(next); nav.appendChild(lab);
    box.appendChild(row); box.appendChild(say); box.appendChild(nav); noteP(box, note);
    var i = 0;
    function draw() {
      row.innerHTML = ""; molRow(row, STEPS[i].d);
      say.innerHTML = STEPS[i].t; back.disabled = i === 0; next.disabled = i === STEPS.length - 1; lab.textContent = "Step " + (i + 1) + " of " + STEPS.length;
    }
    back.addEventListener("click", function () { if (i > 0) { i--; draw(); } });
    next.addEventListener("click", function () { if (i < STEPS.length - 1) { i++; draw(); } });
    draw();
    return box;
  }
  function stepsTool(v) { var d = S.steps[v.id]; return stepper(d.title, d.steps, d.note); }

  // ---------- a reaction chooser: pick a case, see reactants, conditions, products and why ----------
  function rxTool(v) {
    var d = S.rx[v.id], box = el("div", "tool");
    box.appendChild(el("h3", null, d.title));
    if (d.intro) box.appendChild(el("p", "lab", d.intro));
    var row = el("div", "mols"), say = el("p", "out"), reveal = el("button", "btn", d.ask || "Show the product");
    var mark = chips(box, d.cases.map(function (c) { return c.label; }), go);
    box.appendChild(row); box.appendChild(reveal); box.appendChild(say); noteP(box, d.note);
    var cur = 0, shown = false;
    function draw() {
      var c = d.cases[cur]; row.innerHTML = "";
      molRow(row, c.react.concat([c.cond + " →"]));
      if (shown) molRow(row, c.prods); else row.appendChild(el("span", "arrowtxt", "?"));
      reveal.style.display = shown ? "none" : "";
      say.innerHTML = shown ? c.why : "";
    }
    function go(i) { cur = i; shown = !!d.open; mark(i); draw(); }
    reveal.addEventListener("click", function () { shown = true; draw(); });
    go(0);
    return box;
  }

  // ---------- a planner: pick a target, see each possible route judged ----------
  function planTool(v) {
    var d = S.plan[v.id], box = el("div", "tool");
    box.appendChild(el("h3", null, d.title));
    if (d.intro) box.appendChild(el("p", "lab", d.intro));
    var tgt = el("div", "mols"), out = el("div", "routes");
    var mark = chips(box, d.targets.map(function (t) { return t.label; }), go);
    box.appendChild(tgt); box.appendChild(out); noteP(box, d.note);
    function go(i) {
      mark(i); var t = d.targets[i]; tgt.innerHTML = ""; tgt.appendChild(svgMol(t.mol.svg, 0.95, "target: " + t.mol.name));
      out.innerHTML = "";
      t.routes.forEach(function (r, k) {
        var card = el("div", "route " + (r.ok ? "ok" : "bad"));
        var h = el("p", "lab", "<b>" + (r.ok ? "✓ Works" : "✗ Poor choice") + ":</b> " + r.label); card.appendChild(h);
        var rr = el("div", "mols"); molRow(rr, r.react.concat([r.cond + " →"]).concat(r.prods), 0.7); card.appendChild(rr);
        card.appendChild(el("p", "out", r.why)); out.appendChild(card);
      });
    }
    go(0);
    return box;
  }

  // ---------- name it: structure, four names ----------
  function namesTool(v) {
    var d = S.names[v.id], box = el("div", "tool");
    box.appendChild(el("h3", null, d.title));
    var row = el("div", "mols"), opts = el("div", "ins"), say = el("p", "out"), nxt = el("button", "btn ghost", "Another one");
    box.appendChild(row); box.appendChild(opts); box.appendChild(say); box.appendChild(nxt); noteP(box, d.note);
    var order = shuffle(d.items.map(function (_x, i) { return i; })), pos = 0;
    function go() {
      var it = d.items[order[pos % order.length]]; pos++;
      row.innerHTML = ""; row.appendChild(svgMol(it.mol.svg, 1, null)); say.innerHTML = ""; opts.innerHTML = "";
      var others = d.items.filter(function (x) { return x !== it; }),   // items with the same formula first (a stereoisomer), so the name can't be picked from the constitution alone
          same = shuffle(others.filter(function (x) { return x.mol && it.mol && x.mol.formula && x.mol.formula === it.mol.formula; })),
          wrong = same.slice(0, 1).concat(shuffle(others.filter(function (x) { return same.slice(0, 1).indexOf(x) < 0; }))).slice(0, 3).map(function (x) { return x.name; });
      shuffle([it.name].concat(wrong)).forEach(function (n) {
        var b = el("button", "chip", n);
        b.addEventListener("click", function () {
          var ok = n === it.name; b.setAttribute("aria-pressed", "true");
          say.innerHTML = (ok ? "<b>Right.</b> " : "<b>Not quite:</b> this is <b>" + it.name + "</b>. ") + (it.why || "");
        });
        opts.appendChild(b);
      });
    }
    nxt.addEventListener("click", go); go();
    return box;
  }

  // ---------- paired bars (for example boiling points) ----------
  function barsTool(v) {
    var d = S.bars[v.id], box = el("div", "tool");
    box.appendChild(el("h3", null, d.title));
    var vals = []; d.rows.forEach(function (r) { vals.push(r[1], r[3]); });
    var single = d.rows.every(function (r) { return !r[2]; }), lo = Math.min(0, Math.min.apply(null, vals)), hi = Math.max.apply(null, vals), W = 640, rowH = single ? 30 : 54, L = 250;
    var longest = 0; d.rows.forEach(function (r) { [[r[1], r[4]], [r[3], r[5]]].forEach(function (b) { var t = b[1] != null ? String(b[1]) : String(b[0]) + " " + d.unit; longest = Math.max(longest, t.length); }); });
    var R = Math.max(440, Math.min(560, W - 12 - longest * 7.4));   // leave room for the value label after the longest bar
    var X = function (x) { return L + (x - lo) / (hi - lo) * (R - L); }, s = "";
    d.rows.forEach(function (r, i) {
      var y = 14 + i * rowH;
      [[r[0], r[1], "var(--accent)", 0, r[4]], [r[2], r[3], "#c0611a", 22, r[5]]].forEach(function (b) {   // r[4], r[5]: optional text shown instead of "value unit" (e.g. for a log scale)
        if (!b[0]) return;   // a row with only one bar
        var x0 = X(0), x1 = X(b[1]);
        s += '<text x="' + (L - 8) + '" y="' + (y + b[3] + 13) + '" text-anchor="end" style="font:12.5px var(--font-ui)">' + b[0] + '</text>' +
          '<rect x="' + Math.min(x0, x1) + '" y="' + (y + b[3]) + '" width="' + Math.max(1, Math.abs(x1 - x0)) + '" height="18" rx="3" fill="' + b[2] + '" opacity=".85"/>' +
          '<text x="' + (Math.max(x0, x1) + 6) + '" y="' + (y + b[3] + 13) + '" style="font:12px var(--font-num)">' + (b[4] != null ? b[4] : String(b[1]).replace("-", "−") + " " + d.unit) + "</text>";
      });
    });
    s += '<line x1="' + X(0) + '" x2="' + X(0) + '" y1="6" y2="' + (d.rows.length * rowH + 6) + '" stroke="currentColor" opacity=".4"/>';
    var w = el("div", "mols"); w.innerHTML = '<svg viewBox="0 0 ' + W + " " + (d.rows.length * rowH + 14) + '" style="width:' + W + 'px;max-width:100%;color:var(--ink)" role="img" aria-label="' + d.title + '">' + s + "</svg>";
    box.appendChild(w);
    var key = el("p", "lab", '<span style="color:var(--accent)">■</span> ' + d.keyA + (d.keyB ? ' &nbsp; <span style="color:#c0611a">■</span> ' + d.keyB : "")); box.appendChild(key);
    if (d.text) box.appendChild(el("p", "out", d.text)); noteP(box, d.note);
    return box;
  }

  // ---------- schematic ¹H NMR with optional exchange (D₂O) ----------
  function pascal(n) { var r = [1]; for (var i = 1; i < n; i++) { var x = [1]; for (var j = 1; j < i; j++) x.push(r[j - 1] + r[j]); x.push(1); r = x; } return r; }
  function nmrTool(v) {
    var d = S.nmr[v.id], box = el("div", "tool");
    box.appendChild(el("h3", null, d.title));
    var mark = d.spectra.length > 1 ? chips(box, d.spectra.map(function (x) { return x.label; }), function (i) { cur = i; mark(i); draw(); }) : null;
    var mrow = el("div", "mols"), plot = el("div", "mols"), say = el("p", "out");
    box.appendChild(mrow); box.appendChild(plot); box.appendChild(say); noteP(box, d.note);
    var cur = 0;
    function draw() {
      var sp = d.spectra[cur], W = 640, H = 232, L0 = 30, R0 = 620, max = sp.max || 4.5, X = function (q) { return R0 - q / max * (R0 - L0); }, s = "";
      mrow.innerHTML = ""; if (sp.mol) mrow.appendChild(svgMol(sp.mol.svg, 0.9, sp.mol.name));
      var hmax = Math.max.apply(null, sp.signals.map(function (g) { return g[2]; }));
      sp.signals.forEach(function (g, gi) {
        var p = pascal(g[1]), tot = p.reduce(function (a, b) { return a + b; }, 0), x0 = X(g[0]), peak = 0;
        p.forEach(function (val, k) {
          var x = x0 + (k - (p.length - 1) / 2) * 4.2, h = val / tot * g[2] / hmax * 120; peak = Math.max(peak, h);
          s += '<line x1="' + x.toFixed(1) + '" y1="' + (H - 30) + '" x2="' + x.toFixed(1) + '" y2="' + (H - 30 - h).toFixed(1) + '" stroke="var(--accent)" stroke-width="1.6"/>';
        });
        var dy = (g[4] || 0);
        s += '<text x="' + x0 + '" y="' + (H - 36 - peak - dy) + '" text-anchor="' + (g[5] || "middle") + '" style="font:11px var(--font-ui)">' + g[3] + "</text>";
      });
      for (var t = 0; t <= max + 0.01; t += 0.5) s += '<line x1="' + X(t) + '" y1="' + (H - 30) + '" x2="' + X(t) + '" y2="' + (H - 25) + '" stroke="currentColor"/><text x="' + X(t) + '" y="' + (H - 12) + '" text-anchor="middle" style="font:11px var(--font-num);fill:var(--muted)">' + t.toFixed(1) + "</text>";
      s += '<line x1="' + L0 + '" y1="' + (H - 30) + '" x2="' + R0 + '" y2="' + (H - 30) + '" stroke="currentColor" opacity=".5"/><text x="' + ((L0 + R0) / 2) + '" y="' + (H - 1) + '" text-anchor="middle" style="font:11px var(--font-ui);fill:var(--muted)">chemical shift, δ (ppm)</text>';
      plot.innerHTML = '<svg viewBox="0 0 ' + W + " " + H + '" style="width:' + W + 'px;max-width:100%;color:var(--ink)" role="img" aria-label="Schematic 1H NMR spectrum of ' + sp.label + '">' + s + "</svg>";
      say.innerHTML = sp.text;
    }
    if (mark) mark(0); draw();
    return box;
  }

  // ---------- schematic IR ----------
  function irTool(v) {
    var d = S.ir[v.id], box = el("div", "tool");
    box.appendChild(el("h3", null, d.title));
    var cur = 0, mark = d.spectra.length > 1 ? chips(box, d.spectra.map(function (x) { return x.label; }), function (i) { cur = i; mark(i); draw(); }) : null;
    var plot = el("div", "mols"), say = el("p", "out");
    box.appendChild(plot); box.appendChild(say); noteP(box, d.note);
    function draw() {
      var sp = d.spectra[cur], W = 640, H = 200, L0 = 40, R0 = 620, X = function (n) { return L0 + (4000 - n) / 3500 * (R0 - L0); }, pts = [], s = "";
      for (var n = 4000; n >= 500; n -= 5) {
        var a = 0; sp.bands.forEach(function (b) { a += b[2] * Math.exp(-Math.pow((n - b[0]) / (b[1] / 2), 2)); });
        pts.push(X(n).toFixed(1) + "," + (20 + Math.min(a, 1) * (H - 50)).toFixed(1));
      }
      s += '<polyline fill="none" stroke="var(--accent)" stroke-width="1.8" points="' + pts.join(" ") + '"/>';
      sp.bands.forEach(function (b) { if (b[3]) s += '<text x="' + X(b[0]) + '" y="' + (32 + b[2] * (H - 50)) + '" text-anchor="middle" style="font:11px var(--font-ui);fill:var(--ink)">' + b[3] + "</text>"; });
      for (var t = 4000; t >= 500; t -= 500) s += '<line x1="' + X(t) + '" y1="' + (H - 25) + '" x2="' + X(t) + '" y2="' + (H - 20) + '" stroke="currentColor"/><text x="' + X(t) + '" y="' + (H - 8) + '" text-anchor="middle" style="font:11px var(--font-num);fill:var(--muted)">' + t + "</text>";
      s += '<line x1="' + L0 + '" y1="' + (H - 25) + '" x2="' + R0 + '" y2="' + (H - 25) + '" stroke="currentColor" opacity=".5"/><text x="' + R0 + '" y="14" text-anchor="end" style="font:11px var(--font-ui);fill:var(--muted)">absorption ↓ (schematic) · wavenumber, cm⁻¹</text>';
      plot.innerHTML = '<svg viewBox="0 0 ' + W + " " + H + '" style="width:' + W + 'px;max-width:100%;color:var(--ink)" role="img" aria-label="Schematic IR spectrum of ' + sp.label + '">' + s + "</svg>";
      say.innerHTML = sp.text;
    }
    if (mark) mark(0); draw();
    return box;
  }

  var TOOLS = { steps: stepsTool, rx: rxTool, plan: planTool, names: namesTool, bars: barsTool, nmr: nmrTool, ir: irTool };

  // ---------------- practice problems ----------------
  // kind "rx:<id>": predict the product of a random case of that reaction chooser;
  // kind "plan:<id>": which route works for a random target;
  // any other kind: a question from S.bank[kind] ([q, options, index of answer, why]).
  var EXTRA_PROBLEMS = {};
  function strip(h) { return String(h || "").replace(/<[^>]+>/g, ""); }
  // a case label as the question's reactants: what comes before any "→" (the rest names the answer), without a
  // "+ reagent" part that the conditions name again (tools/audit_drills.py mirrors this)
  function drillStem(label, cond) {   // a case label as the question's reactants: no "→ answer", and no part (", then CH₃I", "+ NaOH", "(chymotrypsin)") that the conditions repeat
    var cn = strip(cond).toLowerCase(), said = function (x) { var w = strip(x).toLowerCase().replace(/^(then|with|by)\s+/, "").trim(); return !w || cn.indexOf(w) >= 0; };
    var segs = [], depth = 0, cur = "", l = String(label).split("→")[0].trim();
    for (var k = 0; k < l.length; k++) { var ch = l[k]; depth += ch === "(" ? 1 : ch === ")" ? -1 : 0; if (!depth && l.substr(k, 2) === ", ") { segs.push(cur); cur = ""; k++; } else cur += ch; }
    segs.push(cur);
    segs = segs.filter(function (x, i) { return i === 0 || !said(x); }).map(function (seg, si) {
      var parts = seg.split(" + ").map(function (p) { return p.replace(/\s*\(([^()]*)\)\s*$/, function (m, x) { return said(x) ? "" : m; }); });
      return parts.filter(function (p, i) { return (si === 0 && i === 0) || !said(p); }).join(" + ");
    });
    return segs.filter(function (x) { return x.trim(); }).join(", ");
  }

  function makeProblem(kind) {
    var P = { kind: kind }, x, idx;
    if (EXTRA_PROBLEMS[kind]) return EXTRA_PROBLEMS[kind](P);
    if (kind.indexOf("rx:") === 0) {
      var d = S.rx[kind.slice(3)], c = pick(d.cases), nm = function (cc) { var s; if (cc.answer) s = cc.answer; else { var m = cc.prods.filter(function (p) { return typeof p !== "string"; }); s = m.length ? m.map(function (p) { return p.name; }).join(" + ") : cc.prods.join(" "); } return s.replace(/\s*\([^()]*\d\s*%[^()]*\)/g, ""); };   // a case whose product is only words ("no reaction") uses the words; yields and ratios are dropped from the options (they would mark the answer) and stay in the explanation
      var right = nm(c), others = shuffle(d.cases.map(nm).filter(function (n, i, a) { return n !== right && a.indexOf(n) === i; })).slice(0, 3);
      if (c.alt) others = shuffle(c.alt.concat(others).filter(function (n, i, a) { return n !== right && a.indexOf(n) === i; })).slice(0, 3);
      P.q = (d.q || "What forms?") + " <b>" + (c.drill || drillStem(c.label, c.cond)) + "</b>" + (strip(c.cond).trim() ? ", " + c.cond : "") + ".";   // drill: the question's own text for the reactants
      P.options = shuffle([right].concat(others)); P.a = P.options.indexOf(right);
      P.why = P.options.map(function (o) { return o === right ? "" : c.why.replace(/<[^>]+>/g, ""); }); P.steps = c.why.replace(/<[^>]+>/g, "");
      return P;
    }
    if (kind.indexOf("plan:") === 0) {
      var dp = S.plan[kind.slice(5)], both = dp.targets.filter(function (tt) { return tt.routes.some(function (r) { return r.ok; }) && tt.routes.some(function (r) { return !r.ok; }); });
      var t = pick(both.length ? both : dp.targets);   // targets with a ✓ and a ✗ route make the question; an empty filter falls back
      var good = pick(t.routes.filter(function (r) { return r.ok; })), bad = t.routes.filter(function (r) { return !r.ok; });
      var opts = shuffle([good].concat(shuffle(bad).slice(0, 3)));
      P.q = (dp.q || "Which route works best for") + " <b>" + t.mol.name + "</b>?"; P.options = opts.map(function (r) { return r.label; }); P.a = opts.indexOf(good);
      P.why = opts.map(function (r) { return r === good ? "" : r.why.replace(/<[^>]+>/g, ""); }); P.steps = good.why.replace(/<[^>]+>/g, "");
      return P;
    }
    x = pick(S.bank[kind]); idx = shuffle(x[1].map(function (_o, i) { return i; }));
    P.q = x[0]; P.options = idx.map(function (i) { return x[1][i]; }); P.a = idx.indexOf(x[2]);
    P.why = idx.map(function (i) { return i === x[2] ? "" : x[3]; }); P.steps = x[3];
    return P;
  }
  window.__page = { makeProblem: makeProblem };

  // ---------- Table 28.1: the codon table, read first base (rows), second base (columns), third base (within a cell) ----------
  TOOLS.codons = function () {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Table 28.1: codon assignments of base triplets (mRNA, 5′ → 3′)"));
    var B = ["U", "C", "A", "G"];
    var AA = {   // the standard genetic code; three-letter amino acid abbreviations, as in the textbook
      UUU: "Phe", UUC: "Phe", UUA: "Leu", UUG: "Leu", CUU: "Leu", CUC: "Leu", CUA: "Leu", CUG: "Leu",
      AUU: "Ile", AUC: "Ile", AUA: "Ile", AUG: "Met", GUU: "Val", GUC: "Val", GUA: "Val", GUG: "Val",
      UCU: "Ser", UCC: "Ser", UCA: "Ser", UCG: "Ser", CCU: "Pro", CCC: "Pro", CCA: "Pro", CCG: "Pro",
      ACU: "Thr", ACC: "Thr", ACA: "Thr", ACG: "Thr", GCU: "Ala", GCC: "Ala", GCA: "Ala", GCG: "Ala",
      UAU: "Tyr", UAC: "Tyr", UAA: "Stop", UAG: "Stop", CAU: "His", CAC: "His", CAA: "Gln", CAG: "Gln",
      AAU: "Asn", AAC: "Asn", AAA: "Lys", AAG: "Lys", GAU: "Asp", GAC: "Asp", GAA: "Glu", GAG: "Glu",
      UGU: "Cys", UGC: "Cys", UGA: "Stop", UGG: "Trp", CGU: "Arg", CGC: "Arg", CGA: "Arg", CGG: "Arg",
      AGU: "Ser", AGC: "Ser", AGA: "Arg", AGG: "Arg", GGU: "Gly", GGC: "Gly", GGA: "Gly", GGG: "Gly"
    };
    var ins = el("div", "ins"), lab = el("label", "lab", "Look up a codon "), inp = document.createElement("input"), out = el("b", null, "");
    inp.type = "text"; inp.maxLength = 3; inp.size = 4; inp.value = "AUG"; inp.setAttribute("aria-label", "codon, three letters of U, C, A, G");
    lab.appendChild(inp); ins.appendChild(lab); ins.appendChild(out); box.appendChild(ins);
    var t = "<table class='codons' style='border-collapse:collapse;font:13px var(--font-num);margin-top:8px'><thead><tr><th style='padding:4px 8px'>1st ↓ 2nd →</th>";
    B.forEach(function (b) { t += "<th style='padding:4px 8px'>" + b + "</th>"; });
    t += "<th style='padding:4px 8px'>3rd</th></tr></thead><tbody>";
    B.forEach(function (b1) {
      B.forEach(function (b3, k) {
        t += "<tr>" + (k === 0 ? "<th rowspan='4' style='padding:4px 8px;border-top:1px solid var(--line)'>" + b1 + "</th>" : "");
        B.forEach(function (b2) { var c = b1 + b2 + b3; t += "<td data-c='" + c + "' style='padding:2px 8px;" + (k === 0 ? "border-top:1px solid var(--line);" : "") + "'>" + c + " " + AA[c] + "</td>"; });
        t += "<td style='padding:2px 8px;color:var(--muted);" + (k === 0 ? "border-top:1px solid var(--line);" : "") + "'>" + b3 + "</td></tr>";
      });
    });
    t += "</tbody></table>";
    var wrap = el("div", null, ""); wrap.style.overflowX = "auto"; wrap.innerHTML = t; box.appendChild(wrap);
    noteP(box, "Table 28.1. AUG (Met) also starts a protein; UAA, UAG and UGA are stop codons.");
    function look() {
      var c = (inp.value || "").toUpperCase().replace(/T/g, "U");
      wrap.querySelectorAll("td[data-c]").forEach(function (td) { td.style.background = td.getAttribute("data-c") === c ? "color-mix(in srgb, var(--accent) 22%, transparent)" : ""; });
      out.textContent = AA[c] ? " " + c + " → " + AA[c] + (c === "AUG" ? " (start)" : "") : (c.length === 3 ? " not a codon (use U, C, A, G)" : "");
    }
    inp.addEventListener("input", look); look();
    return box;
  };
