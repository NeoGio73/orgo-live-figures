  // ================= Chapter 16, Sections 16.4–16.5 =================
  function svgMol(svg, scale, name) {
    var w = el("span", "mol"); w.innerHTML = svg;
    var s = w.querySelector("svg");
    if (s && scale) { var vb = s.getAttribute("viewBox").split(/\s+/).map(Number); s.style.width = Math.round(vb[2] * scale) + "px"; s.style.height = Math.round(vb[3] * scale) + "px"; }
    if (name) w.appendChild(el("span", "nm", name));
    return w;
  }
  var CLS = { m: "meta-directing deactivator", opd: "ortho- and para-directing deactivator", opa: "ortho- and para-directing activator" };
  var RATES = [["NO2", "nitrobenzene", 6e-8], ["Cl", "chlorobenzene", 0.033], ["H", "benzene", 1], ["OH", "phenol", 1000]];

  // ---------- 1. Table 16.2 and the relative rates ----------
  function t162Tool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Table 16.2: where does nitration go, and how fast?"));
    var ins = el("div", "ins"), row = el("div", "mols"), bars = el("div"), say = el("p", "out"), note = el("p", "simpl");
    S.t162.forEach(function (r) { var b = el("button", "chip", r.label); b.setAttribute("data-k", r.key); b.addEventListener("click", function () { go(r); }); ins.appendChild(b); });
    box.appendChild(ins); box.appendChild(row); box.appendChild(bars); box.appendChild(say);
    var rate = el("div"); box.appendChild(el("h3", null, "Relative rates of nitration (benzene = 1), log scale")); box.appendChild(rate); box.appendChild(note);
    note.textContent = "Isomer percentages from Table 16.2 and relative rates from the textbook's figure in Section 16.4 (nitration with HNO₃/H₂SO₄ at 25 °C).";
    // rates, log scale
    var s = "", X = function (v) { return 150 + (Math.log10(v) + 8) / 11.5 * 470; };
    [-8, -6, -4, -2, 0, 2].forEach(function (e) { s += '<line x1="' + X(Math.pow(10, e)) + '" y1="8" x2="' + X(Math.pow(10, e)) + '" y2="150" style="stroke:var(--line)"/><text x="' + X(Math.pow(10, e)) + '" y="166" text-anchor="middle" style="font:500 11px var(--font-ui);fill:var(--muted)">10' + (e < 0 ? "⁻" : "") + String(Math.abs(e)).split("").map(function (c) { return "⁰¹²³⁴⁵⁶⁷⁸⁹"[c]; }).join("") + "</text>"; });
    RATES.forEach(function (r, i) {
      var y = 16 + i * 34, col = r[2] < 1 ? "var(--bad,#c0392b)" : r[2] > 1 ? "var(--good,#1a7f4b)" : "var(--muted)";
      s += '<text x="140" y="' + (y + 15) + '" text-anchor="end" style="font:500 13px var(--font-ui);fill:currentColor">' + r[1] + "</text>";
      s += '<rect x="150" y="' + y + '" width="' + Math.max(2, X(r[2]) - 150) + '" height="20" rx="3" style="fill:' + col + ';opacity:.75"/>';
      s += '<text x="' + (X(r[2]) + 6) + '" y="' + (y + 15) + '" style="font:500 12px var(--font-num);fill:currentColor">' + (r[2] < 0.001 ? "6 × 10⁻⁸" : r[2]) + "</text>";
    });
    rate.innerHTML = '<svg viewBox="0 0 680 172" style="width:680px;max-width:100%;color:var(--ink)" role="img" aria-label="relative rates of nitration: nitrobenzene 6 times 10 to the minus 8, chlorobenzene 0.033, benzene 1, phenol 1000">' + s + "</svg>";
    function go(r) {
      each(ins.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-k") === r.key)); });
      row.innerHTML = "";
      if (r.svg) row.appendChild(svgMol(r.svg, 0.85, "C₆H₅" + r.label.slice(1)));
      else row.appendChild(el("span", "mol", '<span class="formula">C₆H₅–N(CH₃)₃<span class="fc">+</span></span><span class="nm">trimethylanilinium ion</span>'));
      var b = "";
      [["ortho", r.o], ["meta", r.m], ["para", r.p]].forEach(function (x, i) {
        var y = 10 + i * 30;
        b += '<text x="60" y="' + (y + 15) + '" text-anchor="end" style="font:500 13px var(--font-ui);fill:currentColor">' + x[0] + "</text>";
        b += '<rect x="70" y="' + y + '" width="' + (x[1] * 5) + '" height="20" rx="3" style="fill:var(--accent);opacity:' + (x[1] >= 50 ? ".9" : ".45") + '"/>';
        b += '<text x="' + (76 + x[1] * 5) + '" y="' + (y + 15) + '" style="font:500 12px var(--font-num);fill:currentColor">' + x[1] + " %</text>";
      });
      bars.innerHTML = '<svg viewBox="0 0 640 100" style="width:640px;max-width:100%;color:var(--ink)" role="img" aria-label="' + r.label + ': ' + r.o + '% ortho, ' + r.m + '% meta, ' + r.p + '% para">' + b + "</svg>";
      say.innerHTML = "<b>" + fcSpan(r.label.replace("⁺", "(+)")) + "</b> is a <b>" + CLS[r.cls] + "</b>: " + r.o + "% ortho, " + r.m + "% meta, " + r.p + "% para." +
        (r.cls === "m" ? " Mostly meta, and the ring reacts more slowly than benzene." : r.cls === "opd" ? " Ortho and para, but the ring reacts more slowly than benzene: halogens are the unusual group." : " Ortho and para, and the ring reacts faster than benzene.");
    }
    go(S.t162.filter(function (r) { return r.key === "CH3"; })[0]);
    return box;
  }

  // ---------- 2. Table 16.3: inductive and resonance effects ----------
  function effectsTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Table 16.3: inductive and resonance effects, and what they add up to"));
    var ins = el("div", "ins"), card = el("div"), note = el("p", "simpl");
    var E = [
      { k: "CH3", t: "–CH₃ (alkyl)", ind: "weak donating", res: "none", react: "activating", orient: "ortho, para", why: "Alkyl groups donate electrons inductively (by hyperconjugation), the same effect that stabilizes alkenes and carbocations.", ring: { 1: "CH₃" }, arrowsIn: true },
      { k: "OH", t: "–OH, –NH₂, –OR", ind: "weak withdrawing", res: "strong donating", react: "activating", orient: "ortho, para", why: "The electronegative O or N pulls electrons through the σ bond, but its lone pair pushes much more electron density into the ring through the π system. Resonance wins: activator.", ring: { 1: "OH" }, lone: true },
      { k: "Cl", t: "–F, –Cl, –Br, –I", ind: "strong withdrawing", res: "weak donating", react: "deactivating", orient: "ortho, para", why: "The halogen pulls strongly through the σ bond, and its lone pair donates only weakly. Induction wins on reactivity (deactivator), but the lone pair still decides the orientation (ortho, para).", ring: { 1: "Cl" }, lone: true },
      { k: "C=O", t: "–CHO, –COR, –CO₂R, –CO₂H", ind: "strong withdrawing", res: "strong withdrawing", react: "deactivating", orient: "meta", why: "Groups of the form –Y=Z, with Z more electronegative than Y, pull π electrons out of the ring and onto Z, leaving positive charge in the ring.", ring: { 1: "CHO" } },
      { k: "NO2", t: "–NO₂, –CN", ind: "strong withdrawing", res: "strong withdrawing", react: "deactivating", orient: "meta", why: "Both effects pull electrons out of the ring: the strongest deactivators.", ring: { 1: "NO₂" } }
    ];
    E.forEach(function (x) { var b = el("button", "chip", x.t); b.setAttribute("data-k", x.k); b.addEventListener("click", function () { go(x); }); ins.appendChild(b); });
    box.appendChild(ins); box.appendChild(card); box.appendChild(note);
    note.textContent = "Entries from Table 16.3 of the textbook. Inductive effects act through σ bonds (electronegativity); resonance effects act through π bonds (overlap of a p orbital on the group with the ring's p orbitals).";
    function go(x) {
      each(ins.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-k") === x.k)); });
      var good = x.react === "activating";
      card.innerHTML = '<div class="effgrid"><div class="mols">' + '<span class="mol">' + ring16(x.ring, { label: x.t }) + "</span></div>" +
        '<table class="efftab"><tr><th>Inductive effect (σ)</th><td>' + x.ind + "</td></tr><tr><th>Resonance effect (π)</th><td>" + x.res + "</td></tr>" +
        '<tr><th>Reactivity</th><td class="' + (good ? "good" : "bad") + '">' + x.react + "</td></tr><tr><th>Orientation</th><td><b>" + x.orient + "</b></td></tr></table></div>" +
        '<p class="out">' + x.why + "</p>";
    }
    go(E[0]);
    return box;
  }

  // ---------- 3. the arenium-ion explorer ----------
  var AR = [
    { k: "CH3", lab: "CH₃", kind: "alkyl" }, { k: "OH", lab: "OH", kind: "lp" }, { k: "Cl", lab: "Cl", kind: "lp" },
    { k: "Br", lab: "Br", kind: "lp" }, { k: "CHO", lab: "CHO", kind: "wd" }, { k: "CN", lab: "CN", kind: "wd" },
    { k: "COOH", lab: "CO₂H", kind: "wd" }, { k: "NO2", lab: "NO₂", kind: "wd" }
  ];
  var SITEPOS = { o: 2, m: 3, p: 4 };   // the substituent's ring position when the electrophile is on carbon 1
  function aremTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Arenium-ion explorer: draw the intermediate for ortho, meta or para attack"));
    var ins = el("div", "ins"), ins2 = el("div", "ins"), row = el("div", "mols"), say = el("div"), comp = el("div"), note = el("p", "simpl");
    var cur = { y: AR[0], site: "p" };
    AR.forEach(function (a) { var b = el("button", "chip", "–" + a.lab); b.setAttribute("data-y", a.k); b.addEventListener("click", function () { cur.y = a; go(); }); ins.appendChild(b); });
    [["o", "ortho attack"], ["m", "meta attack"], ["p", "para attack"]].forEach(function (s) { var b = el("button", "chip", s[1]); b.setAttribute("data-s", s[0]); b.addEventListener("click", function () { cur.site = s[0]; go(); }); ins2.appendChild(b); });
    box.appendChild(ins); box.appendChild(ins2); box.appendChild(row); box.appendChild(say); box.appendChild(comp); box.appendChild(note);
    note.innerHTML = "The electrophile E has bonded to carbon 1 (top). Each resonance form puts the positive charge on carbon 2, 4 or 6. A charge circled in green is stabilized by the group on that carbon; one circled in red is destabilized. Computed energies: B3LYP/6-31G* protonation energies in water (IEF-PCM) (H<span class=\"fc\">+</span> as the electrophile) relative to benzene; see the live figure.";
    function go() {
      each(ins.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-y") === cur.y.k)); });
      each(ins2.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-s") === cur.site)); });
      var y = cur.y, pos = SITEPOS[cur.site], subs = {}; subs[pos] = y.lab;
      var verdict = y.kind === "wd" ? "bad" : "good";
      row.innerHTML = "";
      [0, 1, 2].forEach(function (f, i) {
        if (i) row.appendChild(el("span", "arrowtxt", "↔"));
        var onY = [2, 4, 6][f] === pos;
        row.appendChild(svgMol(dienyl16(f, subs, { verdict: onY ? verdict : null, label: "resonance form " + (i + 1) }), 0.95, onY ? (verdict === "good" ? "<b>favorable</b>" : "<b>unfavorable</b>") : ""));
      });
      var hit = cur.site !== "m";
      if (hit && y.kind === "lp") { row.appendChild(el("span", "arrowtxt", "↔")); row.appendChild(svgMol(dienylExo16(pos, y.lab), 0.95, "<b>4th form: lone-pair donation</b>")); }
      var t;
      if (!hit) t = "Meta attack: the positive charge lands on carbons 2, 4 and 6, never on the carbon that carries –" + y.lab + " (carbon 3). The group can neither help nor hurt directly: three ordinary secondary-carbocation forms.";
      else if (y.kind === "alkyl") t = "In one form the charge sits on the carbon that carries –CH₃, a <b>tertiary</b> carbocation, stabilized by the methyl group's electron-donating inductive effect. Ortho and para intermediates are lower in energy than meta: ortho/para director.";
      else if (y.kind === "lp") t = "In one form the charge sits on the carbon that carries –" + y.lab + ", and the lone pair on " + (y.k === "OH" ? "oxygen" : y.k) + " can then share it, giving a <b>fourth resonance form</b> in which every atom has an octet. That extra stabilization exists only for ortho and para attack: ortho/para director." + (y.k !== "OH" ? " (For a halogen the donation is weak, so the ring is still deactivated overall.)" : "");
      else t = "In one form the charge sits on the carbon that carries –" + y.lab + ", right next to its positively polarized (δ+) atom: two positive centers side by side, an <b>unfavorable</b> form. Meta attack avoids this, so meta wins: meta director.";
      say.innerHTML = '<p class="out">' + t + "</p>";
      comp.innerHTML = "";
      var C = S.computed && S.computed.groups && S.computed.groups[y.k];
      if (C) {
        var vals = ["o", "m", "p"].map(function (s) { return [s, C.dE[s]]; });
        var min = Math.min.apply(null, vals.map(function (v) { return v[1]; }));
        var h = '<p class="out"><b>Computed</b> (energy to protonate that site in water, relative to benzene; negative = easier than benzene): ' + vals.map(function (v) {
          var txt = { o: "ortho", m: "meta", p: "para" }[v[0]] + " " + (v[1] > 0 ? "+" : v[1] < 0 ? "−" : "") + Math.abs(v[1]) + " kJ/mol";
          return v[1] === min ? "<b>" + txt + "</b>" : txt;
        }).join(", ") + ". Lowest: <b>" + vals.filter(function (v) { return v[1] === min; }).map(function (v) { return { o: "ortho", m: "meta", p: "para" }[v[0]]; }).join("</b> and <b>") + "</b>" + (vals.filter(function (v) { return v[1] === min; }).length > 1 ? " (a tie)" : "") + ".</p>";
        if (y.kind !== "alkyl" && y.kind !== "lp" && C.dE.o - C.dE.m <= 6) h += '<p class="out">Ortho is close to meta here, and para is the hardest. Table 16.2 also shows a real amount of ortho product but very little para: these groups are sometimes called ortho, meta directors with a preference for meta (P. R. Rablen, <i>J. Org. Chem.</i> 2025).</p>';
        comp.innerHTML = h;
        var go3 = el("button", "goto", "Show this ion in the 3D figure");
        go3.addEventListener("click", function () { showInFigure(y.k + ":" + cur.site, "p3"); });
        comp.appendChild(go3);
      }
    }
    go();
    return box;
  }

  // ---------- 4. additivity of effects (Section 16.5) ----------
  var ADD = [
    { t: "p-nitrotoluene + Br₂", ring: ["CH3", null, null, "NO2", null, null], E: "Br", book: "2-bromo-4-nitrotoluene (single product)" },
    { t: "p-methylphenol + Br₂", ring: ["OH", null, null, "CH3", null, null], E: "Br", book: "mainly 2-bromo-4-methylphenol" },
    { t: "m-chlorotoluene + Cl₂", ring: ["CH3", null, "Cl", null, null, null], E: "Cl", book: "3,4-dichlorotoluene and 2,5-dichlorotoluene; not between the groups" },
    { t: "o-nitrotoluene + Cl₂", ring: ["CH3", "NO2", null, null, null, null], E: "Cl", book: "2-chloro-6-nitrotoluene and 4-chloro-2-nitrotoluene" },
    { t: "p-methylbenzoic acid + Br₂", ring: ["CO2H", null, null, "CH3", null, null], E: "Br", book: "3-bromo-4-methylbenzoic acid" }
  ];
  var ADDG = ["CH3", "OH", "NH2", "OCH3", "Cl", "Br", "NO2", "CO2H", "CHO", "CN"];
  function additiveTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Predict the product: two groups already on the ring"));
    var ins = el("div", "ins"), ins2 = el("div", "ins"), row = el("div", "mols"), say = el("div"), note = el("p", "simpl");
    ADD.forEach(function (a, i) { var b = el("button", "chip", a.t); b.setAttribute("data-i", i); b.addEventListener("click", function () { show(a.ring, a.E, a); mark(i); }); ins.appendChild(b); });
    var ga = el("select"), gb = el("select"), rl = el("select"), btn = el("button", "btn ghost", "Predict");
    ADDG.forEach(function (g) { [ga, gb].forEach(function (s) { var o = el("option", null, GRP16[g].label); o.value = g; s.appendChild(o); }); });
    [["2", "ortho (1,2)"], ["3", "meta (1,3)"], ["4", "para (1,4)"]].forEach(function (r) { var o = el("option", null, r[1]); o.value = r[0]; rl.appendChild(o); });
    ga.value = "OCH3"; gb.value = "NO2"; rl.value = "4";
    ga.setAttribute("aria-label", "First group"); gb.setAttribute("aria-label", "Second group"); rl.setAttribute("aria-label", "Relationship");
    ins2.appendChild(el("span", "lab", "Or build one:")); ins2.appendChild(ga); ins2.appendChild(el("span", "lab", "and")); ins2.appendChild(gb); ins2.appendChild(rl); ins2.appendChild(btn);
    btn.addEventListener("click", function () { var r = [ga.value, null, null, null, null, null]; r[Number(rl.value) - 1] = gb.value; mark(-1); show(r, "Br", null); });
    box.appendChild(ins); box.appendChild(ins2); box.appendChild(row); box.appendChild(say); box.appendChild(note);
    note.textContent = "Rules from Section 16.5: (1) reinforcing groups give one site; (2) when they oppose, the stronger activator wins (strength order NH₂, OH > OCH₃ > NHCOCH₃ > alkyl > halogen > meta directors); (3) almost no substitution between two groups that are meta to each other. Mixtures are common; steric effects beyond rule 3 are not modeled.";
    function mark(i) { each(ins.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(Number(b.getAttribute("data-i")) === i)); }); }
    function show(ring, E, a) {
      var P = predict16(ring), m = {}, hl = {};
      P.info.forEach(function (x) { if (x.by.length) m[x.pos + 1] = x.flanked ? "✗" : x.by.length === 2 ? "2" : "1"; });
      P.sites.forEach(function (i) { m[i + 1] = "★"; });
      row.innerHTML = "";
      row.appendChild(svgMol(ringArr16(ring, { mark: m, label: "starting ring with predicted sites" }), 1, "★ predicted · 1 or 2 = groups pointing there · ✗ too hindered"));
      var res = products16(ring, E);
      res.list.forEach(function (p) { row.appendChild(el("span", "arrowtxt", "→")); row.appendChild(svgMol(ringArr16(p.ring, { hl: (function () { var h = {}; h[p.at + 1] = 1; return h; })() }), 1, "product")); });
      var names = ring.map(function (g, i) { return g ? GRP16[g].label + " (C" + (i + 1) + ", " + (GRP16[g].dir === "op" ? "o,p" : "m") + " director)" : null; }).filter(Boolean).join(" and ");
      var t = { reinforce: "<b>Rule 1:</b> the groups reinforce each other: every predicted site is directed by both.", oppose: "<b>Rule 2:</b> the groups oppose each other, so the stronger activator decides.", deactivated: "Both groups are meta-directing deactivators; the ring is very unreactive, and substitution goes meta to both if it happens at all." }[P.rule] || "";
      if (P.hindered && P.hindered.length) t += " <b>Rule 3:</b> the site between two meta groups (✗) is too hindered.";
      say.innerHTML = '<p class="out">' + names + ". " + t + (a ? " Textbook: <b>" + a.book + "</b>." : "") + (res.list.length > 1 ? " Two products form and must be separated." : "") + "</p>";
    }
    show(ADD[0].ring, ADD[0].E, ADD[0]); mark(0);
    return box;
  }

  var TOOLS = { t162: t162Tool, effects: effectsTool, arenium: aremTool, additive: additiveTool };

  // Worked examples 16.2 and 16.3: structures
  if (L.worked && L.worked.ex162) {
    var W2 = L.worked.ex162.steps;
    W2[0].html = '<div class="mols"><span class="mol">' + S.toluene.svg + '<span class="nm">toluene</span></span><span class="arrowtxt">SO₃, H₂SO₄ → ?</span></div>';
    W2[2].html = '<div class="mols"><span class="mol">' + S.otsa.svg + '<span class="nm">o-toluenesulfonic acid</span></span><span class="arrowtxt">+</span><span class="mol">' + S.ptsa.svg + '<span class="nm">p-toluenesulfonic acid</span></span></div>';
  }
  if (L.worked && L.worked.ex163) {
    var W3 = L.worked.ex163.steps;
    W3[0].html = '<div class="mols"><span class="mol">' + S.pmba.svg + '<span class="nm">p-methylbenzoic acid</span></span><span class="arrowtxt">Br₂, FeBr₃ → ?</span></div>';
    W3[2].html = '<div class="mols"><span class="mol">' + ringArr16(["CO2H", null, null, "CH3", null, null], { mark: { 3: "★", 5: "★" } }) + '<span class="nm">both groups point to ★</span></span></div>';
    W3[3].html = '<div class="mols"><span class="mol">' + S.bmba.svg + '<span class="nm">3-bromo-4-methylbenzoic acid</span></span></div>';
  }

  // ---------------- practice problems for this page (new each time) ----------------
  function makeProblem(kind) {
    var P = { kind: kind };
    if (kind === "direct") {
      var r = pick(S.t162.filter(function (x) { return x.key !== "NMe3"; }));
      var right = r.cls === "m" ? "mainly meta" : "ortho and para";
      var opts = ["ortho and para", "mainly meta", "equally at all positions"];
      P.q = "Where does nitration of C₆H₅" + r.label.slice(1) + " go?";
      if (r.svg) P.figure = r.svg;
      P.options = opts; P.a = opts.indexOf(right);
      P.why = opts.map(function (x) { return x === right ? "" : "Table 16.2: " + r.o + "% ortho, " + r.m + "% meta, " + r.p + "% para."; });
      P.steps = r.label + " is a " + CLS[r.cls] + ": " + r.o + "% o, " + r.m + "% m, " + r.p + "% p.";
    } else if (kind === "class") {
      var r2 = pick(S.t162);
      var o2 = [CLS.opa, CLS.opd, CLS.m];
      P.q = "Classify the substituent <b>" + fcSpan(r2.label.replace("⁺", "(+)")) + "</b> in electrophilic aromatic substitution.";
      P.options = o2; P.a = o2.indexOf(CLS[r2.cls]);
      P.why = o2.map(function (x) { return x === CLS[r2.cls] ? "" : "Remember: all activators are o,p directors; halogens are o,p-directing deactivators; all other deactivators are meta directors (Figure 16.12)."; });
      P.steps = r2.label + ": " + CLS[r2.cls] + ".";
    } else if (kind === "additive") {
      var a = pick(ADD), res = products16(a.ring, a.E);
      var correct = res.list.map(function (p) { return p.ring; });
      var wrong = [];
      for (var i = 0; i < 6; i++) if (!a.ring[i]) { var rr = a.ring.slice(); rr[i] = a.E; var k = canon16(rr); if (!correct.some(function (c) { return canon16(c) === k; }) && !wrong.some(function (w) { return canon16(w) === k; })) wrong.push(rr); }
      var right2 = correct[0], choices = shuffle([right2].concat(shuffle(wrong).slice(0, 2)));
      P.q = "Major product of <b>" + a.t + "</b> (catalyst present)" + (correct.length > 1 ? " (one of the major products)" : "") + "?";
      P.figure = ringArr16(a.ring, { label: "starting compound" });
      P.options = choices.map(function (c) { return '<span class="mol">' + ringArr16(c, { w: 150, h: 132, R: 24 }) + "</span>"; });
      P.a = choices.indexOf(right2);
      P.why = choices.map(function (c) { return c === right2 ? "" : "Mark the positions each group directs to; use the stronger activator if they disagree, and avoid the spot between two meta-related groups."; });
      P.steps = "Textbook: " + a.book + ".";
    } else if (kind === "rate") {
      var Q = pick([
        ["Which reacts fastest in nitration?", ["phenol", "benzene", "chlorobenzene", "nitrobenzene"], 0, "Relative rates: phenol 1000, benzene 1, chlorobenzene 0.033, nitrobenzene 6 × 10⁻⁸."],
        ["Which reacts slowest in nitration?", ["nitrobenzene", "chlorobenzene", "benzene", "toluene"], 0, "–NO₂ is the strongest deactivator here (6 × 10⁻⁸ relative to benzene)."],
        ["Halogens are deactivating but ortho/para directing because:", ["induction (withdrawing) controls reactivity, while the lone pair's resonance donation controls orientation", "they are too large", "they withdraw by resonance", "they donate by induction"], 0, "Strong inductive withdrawal, weak resonance donation felt only at o and p."],
        ["Why is –CHO a meta director?", ["ortho and para attack put the positive charge next to the δ+ carbonyl carbon", "it donates electrons by resonance", "it is too bulky for ortho", "meta attack gives a tertiary carbocation"], 0, "Two positive centers side by side make the o and p intermediates unfavorable."],
        ["Why is –OH an activator, even though oxygen is electronegative?", ["its lone-pair resonance donation outweighs its inductive withdrawal", "it is an alkyl group", "it withdraws by resonance", "it has no inductive effect"], 0, "Resonance donation wins for OH, OR and NH₂."],
        ["Are there any meta-directing activators?", ["no", "yes, alkyl groups", "yes, halogens", "yes, –NO₂"], 0, "All activators are ortho/para directors."]
      ]);
      var idx = shuffle([0, 1, 2, 3]);
      P.q = Q[0]; P.options = idx.map(function (i) { return Q[1][i]; }); P.a = idx.indexOf(Q[2]);
      P.why = idx.map(function (i) { return i === Q[2] ? "" : Q[3]; }); P.steps = Q[3];
    }
    return P;
  }
  window.__page = { makeProblem: makeProblem, predict16: predict16, products16: products16, canon16: canon16 };
