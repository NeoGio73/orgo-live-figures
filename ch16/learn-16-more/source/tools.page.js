  // ================= Chapter 16, Sections 16.6–16.10 =================
  function svgMol(svg, scale, name) {
    var w = el("span", "mol"); w.innerHTML = svg;
    var s = w.querySelector("svg");
    if (s && scale) { var vb = s.getAttribute("viewBox").split(/\s+/).map(Number); s.style.width = Math.round(vb[2] * scale) + "px"; s.style.height = Math.round(vb[3] * scale) + "px"; }
    if (name) w.appendChild(el("span", "nm", name));
    return w;
  }

  // ---------- 1. nucleophilic aromatic substitution: which chloronitrobenzene reacts? ----------
  function nasTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Nucleophilic aromatic substitution: where can the negative charge go?"));
    var ins = el("div", "ins"), row = el("div", "mols"), say = el("div"), note = el("p", "simpl");
    var C = [["o", "o-chloronitrobenzene", 2, "ocnb", "onp"], ["m", "m-chloronitrobenzene", 3, "mcnb", null], ["p", "p-chloronitrobenzene", 4, "pcnb", "pnp"]];
    C.forEach(function (c) { var b = el("button", "chip", c[1]); b.setAttribute("data-c", c[0]); b.addEventListener("click", function () { go(c); }); ins.appendChild(b); });
    box.appendChild(ins); box.appendChild(row); box.appendChild(say); box.appendChild(note);
    note.innerHTML = "The hydroxide has added to carbon 1 (top), the carbon that carries Cl: this is the Meisenheimer complex, an anion. Its resonance forms put the negative charge (circled) on carbons 2, 4 and 6. A charge circled in green sits on the carbon bonded to –NO₂, which can take it onto its oxygens. Reactions from Section 16.6 (OH<span class=\"fc\">−</span>, 130 °C).";
    function go(c) {
      each(ins.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-c") === c[0])); });
      row.innerHTML = "";
      row.appendChild(svgMol(S[c[3]].svg, 0.85, c[1])); row.appendChild(el("span", "arrowtxt", "+ OH<span class=\"fc\">−</span> →"));
      var subs = {}; subs[c[2]] = "NO₂";
      [0, 1, 2].forEach(function (f, i) {
        if (i) row.appendChild(el("span", "arrowtxt", "↔"));
        var on = [2, 4, 6][f] === c[2];
        row.appendChild(svgMol(dienyl16(f, subs, { A: "Cl", B: "OH", sign: -1, verdict: on ? "good" : null, label: "Meisenheimer complex, resonance form " + (i + 1) }), 0.95, on ? "<b>on the nitro carbon</b>" : ""));
      });
      if (c[4]) { row.appendChild(el("span", "arrowtxt", "− Cl<span class=\"fc\">−</span> →")); row.appendChild(svgMol(S[c[4]].svg, 0.85, S[c[4]].name)); }
      say.innerHTML = '<p class="out">' + (c[4] ? "The " + c[0] + "-nitro group is ortho or para to the attacked carbon, so one resonance form puts the negative charge on the carbon that carries –NO₂, and the nitro group can delocalize it onto its electronegative oxygens. The intermediate is stabilized, and chloride is then expelled: <b>" + S[c[4]].name + "</b> forms." : "In the meta isomer the negative charge lands on carbons 2, 4 and 6, never on carbon 3, which carries –NO₂. The nitro group can't help by resonance, the intermediate is not stabilized, and <b>no reaction</b> occurs: m-chloronitrobenzene is inert to OH<span class=\"fc\">−</span>.") + "</p>";
    }
    go(C[2]);
    return box;
  }

  // ---------- 2. benzyne: following a 14C label ----------
  function benzyneTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Benzyne: follow the labeled carbon (*)"));
    var row = el("div", "mols"), say = el("p", "out"), nav = el("div", "ins");
    var back = el("button", "btn ghost", "&larr; Back"), next = el("button", "btn", "Next step &rarr;"), lab = el("span", "lab");
    nav.appendChild(back); nav.appendChild(next); nav.appendChild(lab);
    box.appendChild(row); box.appendChild(say); box.appendChild(nav);
    function ringStar(subs, star, opt) { var m = {}; m[star] = "*"; opt = opt || {}; opt.mark = m; opt.markColor = "var(--bad,#c0392b)"; return ring16(subs, opt); }
    function benzyneSVG() {
      var W = 220, H = 190, cx = 110, cy = 98, P = C16pts(cx, cy, 42), s = "";
      for (var j = 0; j < 6; j++) { s += C16line(P[j], P[(j + 1) % 6]); if (j === 2 || j === 4) s += C16inner(P[j], P[(j + 1) % 6], cx, cy); }
      // triple bond C1–C2: one ordinary inner line (the p–p π bond) and one dashed line further in (the weak in-plane sp²–sp² bond)
      s += C16inner(P[0], P[1], cx, cy);
      var f = 0.5, a1 = [cx + (P[0][0] - cx) * f, cy + (P[0][1] - cy) * f], a2 = [cx + (P[1][0] - cx) * f, cy + (P[1][1] - cy) * f];
      s += C16line([a1[0] + (a2[0] - a1[0]) * 0.15, a1[1] + (a2[1] - a1[1]) * 0.15], [a1[0] + (a2[0] - a1[0]) * 0.85, a1[1] + (a2[1] - a1[1]) * 0.85], { dash: "3 3", color: "var(--accent)" });
      var p = P[0], dx = p[0] - cx, dy = p[1] - cy, L = Math.hypot(dx, dy);
      s += '<circle cx="' + (p[0] + dx / L * 17).toFixed(1) + '" cy="' + (p[1] + dy / L * 17).toFixed(1) + '" r="8.5" style="fill:var(--bad,#c0392b);opacity:.18"/><text x="' + (p[0] + dx / L * 17).toFixed(1) + '" y="' + (p[1] + dy / L * 17 + 4).toFixed(1) + '" text-anchor="middle" style="font:700 11px var(--font-ui);fill:var(--accent)">*</text>';
      return '<svg viewBox="0 0 ' + W + " " + H + '" style="width:' + W + 'px;max-width:100%;color:var(--ink)" role="img" aria-label="benzyne, with the labeled carbon at one end of the triple bond">' + s + "</svg>";
    }
    var STEPS = [
      { draw: function () { row.appendChild(svgMol(ringStar({ 1: "Br" }, 1), 1, "bromobenzene, ¹⁴C at C1")); row.appendChild(el("span", "arrowtxt", "KNH₂, NH₃ →")); },
        text: "Bromobenzene is labeled with radioactive ¹⁴C at C1, the carbon that carries Br. Potassium amide, a very strong base, in liquid ammonia turns it into aniline. Where does the label end up?" },
      { draw: function () { row.appendChild(svgMol(ringStar({ 1: "Br" }, 1), 1, "")); row.appendChild(el("span", "arrowtxt", "−HBr →")); row.appendChild(svgMol(benzyneSVG(), 1, "benzyne")); },
        text: "The base removes the H on C2 and bromide leaves from C1: an elimination of HBr. The product is <b>benzyne</b>, a ring with a triple bond. Its two triple-bond carbons are now equivalent." },
      { draw: function () { row.appendChild(svgMol(benzyneSVG(), 1, "benzyne")); },
        text: "Benzyne's triple bond is very distorted. Its carbons are sp²-hybridized, not sp; one π bond is the usual p–p overlap, but the other is a weak overlap of two sp² orbitals in the plane of the ring (dashed). That is why benzyne is too reactive to isolate." },
      { draw: function () { row.appendChild(svgMol(benzyneSVG(), 0.9, "")); row.appendChild(el("span", "arrowtxt", "NH₂<span class=\"fc\">−</span>, NH₃ →")); row.appendChild(svgMol(ringStar({ 1: "NH₂" }, 1), 0.9, "50%: label at C1")); row.appendChild(el("span", "arrowtxt", "+")); row.appendChild(svgMol(ringStar({ 1: "NH₂" }, 2), 0.9, "50%: label at C2")); },
        text: "Amide adds to either end of the triple bond with equal probability, then the anion picks up a proton from NH₃. Half of the aniline has the label at C1 and half at C2: just what the experiment found, and the evidence for a symmetrical intermediate." },
      { draw: function () { row.appendChild(svgMol(benzyneSVG(), 0.9, "benzyne")); row.appendChild(el("span", "arrowtxt", "+")); row.appendChild(svgMol(S.furan.svg, 0.9, "furan")); row.appendChild(el("span", "arrowtxt", "→")); row.appendChild(svgMol(S.adduct.svg, 0.9, "Diels–Alder adduct")); },
        text: "More evidence: with a conjugated diene such as furan present, benzyne is trapped in a Diels–Alder reaction. In water it adds water to give phenol, which is how the Dow process (chlorobenzene, NaOH, 340 °C, 170 atm) makes phenol." }
    ];
    var i = 0;
    function draw() { row.innerHTML = ""; STEPS[i].draw(); say.innerHTML = STEPS[i].text; back.disabled = i === 0; next.disabled = i === STEPS.length - 1; lab.textContent = "Step " + (i + 1) + " of " + STEPS.length; }
    back.addEventListener("click", function () { if (i > 0) { i--; draw(); } });
    next.addEventListener("click", function () { if (i < STEPS.length - 1) { i++; draw(); } });
    draw();
    return box;
  }

  // ---------- 3. side chains: KMnO4 and NBS ----------
  function sideTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Side-chain reactions: KMnO₄ oxidation and NBS bromination"));
    var ins = el("div", "ins"), ins2 = el("div", "ins"), row = el("div", "mols"), say = el("p", "out"), note = el("p", "simpl");
    var cur = { k: "propylbenzene", r: "nbs" };
    Object.keys(S.side).forEach(function (k) { var b = el("button", "chip", S.side[k].sub.name); b.setAttribute("data-k", k); b.addEventListener("click", function () { cur.k = k; go(); }); ins.appendChild(b); });
    [["ox", "KMnO₄, H₂O"], ["nbs", "NBS, (PhCO₂)₂, CCl₄"]].forEach(function (r) { var b = el("button", "chip", r[1]); b.setAttribute("data-r", r[0]); b.addEventListener("click", function () { cur.r = r[0]; go(); }); ins2.appendChild(b); });
    box.appendChild(ins); box.appendChild(ins2); box.appendChild(row); box.appendChild(say); box.appendChild(note);
    note.textContent = "Rules from Section 16.8; products drawn and formula-checked with RDKit. Industrially, p-xylene is oxidized with air and a Co(III) catalyst; about 118 million tons of terephthalic acid are made each year for polyester.";
    function go() {
      each(ins.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-k") === cur.k)); });
      each(ins2.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-r") === cur.r)); });
      var e = S.side[cur.k], p = e[cur.r];
      row.innerHTML = ""; row.appendChild(svgMol(e.sub.svg, 0.9, e.sub.name));
      row.appendChild(el("span", "arrowtxt", (cur.r === "ox" ? "KMnO₄, H₂O" : "NBS, (PhCO₂)₂") + " →"));
      if (!p) { row.appendChild(el("span", "arrowtxt", "✗ no reaction")); say.innerHTML = "tert-Butylbenzene has <b>no benzylic hydrogen</b> (the carbon next to the ring has three CH₃ groups and no H). Both reactions start by removing a benzylic H to make a benzylic radical, so neither happens."; return; }
      row.appendChild(svgMol(p.svg, 0.9, p.name));
      say.innerHTML = cur.r === "ox"
        ? "The ring itself is inert to KMnO₄, but any alkyl chain with at least one benzylic C–H is oxidized all the way to a <b>carboxyl group</b>, however long it is: the whole chain beyond the benzylic carbon is lost. The reaction starts at the benzylic C–H, through a benzylic radical."
        : "NBS brominates <b>only the benzylic carbon</b>, the one next to the ring. A benzylic radical forms first; it is stabilized by resonance with the ring, which spreads the unpaired electron onto the ortho and para carbons. The radical takes Br from Br₂ (made from NBS and HBr), and a Br• carries on the chain." + (cur.k === "propylbenzene" ? " (97% for propylbenzene in the textbook.)" : "");
    }
    go();
    return box;
  }

  // ---------- 4. reductions ----------
  function reduceTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Reductions: what does each catalyst reduce?"));
    var ins = el("div", "ins"), row = el("div", "mols"), say = el("p", "out"), note = el("p", "simpl");
    var R = [
      ["enone", "enone_h2", "H₂, Pd (1 atm, room temperature)", "Only the C=C bond is reduced. The aromatic ring and the ketone C=O are untouched: aromatic rings are inert to hydrogenation under conditions that reduce alkenes."],
      ["oxylene", "dmch", "H₂, Rh/C (or Pt, several hundred atm)", "A more powerful catalyst (or high pressure) does reduce the ring, giving a cyclohexane. The H atoms add to the face held on the catalyst, so the two methyls end up cis."],
      ["tbp", "tbch", "H₂, Rh/C", "The ring of a phenol is reduced to a cyclohexanol: 4-tert-butylphenol gives cis-4-tert-butylcyclohexanol."],
      ["propiophenone", "propylbenzene", "H₂, Pd/C", "A benzylic C=O (an aryl alkyl ketone) is reduced all the way to CH₂. Friedel–Crafts acylation followed by this reduction makes a primary alkylbenzene without the rearrangement that direct alkylation with 1-chloropropane would give."],
      ["mnap", "mea", "H₂, Pd/C", "Both groups are reduced: the aryl ketone becomes an ethyl group and the nitro group becomes an amino group. So this method can't be used when a nitro group must survive."],
      ["butanone", null, "H₂, Pd/C", "No reaction: only aryl alkyl ketones (with the C=O next to the ring) are reduced to CH₂ this way; dialkyl ketones are not (see Section 19.9 for a general method)."]
    ];
    R.forEach(function (r, i) { var b = el("button", "chip", S[r[0]].name); b.setAttribute("data-i", i); b.addEventListener("click", function () { go(i); }); ins.appendChild(b); });
    box.appendChild(ins); box.appendChild(row); box.appendChild(say); box.appendChild(note);
    note.textContent = "The textbook's examples from Section 16.9; structures drawn and formula-checked with RDKit.";
    function go(i) {
      each(ins.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(Number(b.getAttribute("data-i")) === i)); });
      var r = R[i]; row.innerHTML = "";
      row.appendChild(svgMol(S[r[0]].svg, 0.9, S[r[0]].name)); row.appendChild(el("span", "arrowtxt", r[2] + " →"));
      if (r[1]) row.appendChild(svgMol(S[r[1]].svg, 0.9, S[r[1]].name)); else row.appendChild(el("span", "arrowtxt", "✗ no reaction"));
      say.innerHTML = r[3];
    }
    go(0);
    return box;
  }

  // ---------- 5. synthesis planner ----------
  var TARGETS = [
    { t: "4-bromo-2-nitrotoluene", ring: ["CH3", "NO2", null, "Br", null, null], ex: true },
    { t: "4-chloro-2-propylbenzenesulfonic acid", ring: ["SO3H", "Pr", null, "Cl", null, null], ex: true },
    { t: "m-bromonitrobenzene", ring: ["NO2", null, "Br", null, null, null] },
    { t: "p-bromobenzoic acid", ring: ["CO2H", null, null, "Br", null, null] },
    { t: "m-bromobenzoic acid", ring: ["CO2H", null, "Br", null, null, null] },
    { t: "m-chloroaniline", ring: ["NH2", null, "Cl", null, null, null] }
  ];
  var RX = [
    { id: "Br", t: "Br₂, FeBr₃", add: "Br" }, { id: "Cl", t: "Cl₂, FeCl₃", add: "Cl" }, { id: "N", t: "HNO₃, H₂SO₄", add: "NO2" },
    { id: "S", t: "SO₃, H₂SO₄", add: "SO3H" }, { id: "Me", t: "CH₃Cl, AlCl₃", add: "CH3", fc: true }, { id: "Ac", t: "CH₃CH₂COCl, AlCl₃", add: "COEt", fc: true },
    { id: "H2", t: "H₂, Pd/C", red: true }, { id: "Mn", t: "KMnO₄, H₂O", ox: true }
  ];
  function synthTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Synthesis planner: make the target from benzene"));
    var tg = el("div", "ins"), rx = el("div", "ins"), now = el("div", "mols"), choose = el("div"), say = el("p", "out"), hist = el("ol", "synhist"), ctl = el("div", "ins"), note = el("p", "simpl");
    var undo = el("button", "btn ghost", "Undo"), reset = el("button", "btn ghost", "Start over");
    ctl.appendChild(undo); ctl.appendChild(reset);
    TARGETS.forEach(function (T, i) { var b = el("button", "chip", T.t); b.setAttribute("data-i", i); b.addEventListener("click", function () { target = i; start(); }); tg.appendChild(b); });
    RX.forEach(function (r) { var b = el("button", "btn ghost", r.t); b.addEventListener("click", function () { apply(r); }); rx.appendChild(b); });
    box.appendChild(el("p", "lab", "1. Pick a target:")); box.appendChild(tg); box.appendChild(now); box.appendChild(el("p", "lab", "2. Pick reagents, one step at a time:")); box.appendChild(rx);
    box.appendChild(choose); box.appendChild(say); box.appendChild(hist); box.appendChild(ctl); box.appendChild(note);
    note.textContent = "The planner applies the rules of Sections 16.2–16.5 and 16.8–16.9: directing effects (with the additivity rules), Friedel–Crafts limitations, H₂/Pd reducing an aryl ketone to CH₂ and a nitro group to NH₂, and KMnO₄ turning an alkyl group with a benzylic H into CO₂H. When a reaction gives isomers, you pick the one to carry on, as a chemist would after separating them. Real reactions can give more products than this model shows.";
    var target = 0, ring, steps, sepCount;
    function draw() {
      each(tg.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(Number(b.getAttribute("data-i")) === target)); });
      now.innerHTML = "";
      now.appendChild(svgMol(ringArr16(ring, { label: "current compound" }), 1, "<b>now</b>"));
      now.appendChild(el("span", "arrowtxt", "target:"));
      now.appendChild(svgMol(ringArr16(TARGETS[target].ring, { label: TARGETS[target].t }), 1, TARGETS[target].t));
      hist.innerHTML = steps.map(function (s) { return "<li>" + s + "</li>"; }).join("");
      undo.disabled = !steps.length;
      if (canon16(ring) === canon16(TARGETS[target].ring)) {
        say.innerHTML = "<b>Target reached in " + steps.length + " step" + (steps.length === 1 ? "" : "s") + ".</b> " + (sepCount ? "Your route needed " + sepCount + " isomer separation" + (sepCount > 1 ? "s" : "") + "." : "No isomer separations were needed.") + (TARGETS[target].ex ? " Compare your route with the worked example below." : "");
      }
    }
    var past = [];
    function start() { ring = [null, null, null, null, null, null]; steps = []; sepCount = 0; past = []; choose.innerHTML = ""; say.textContent = "Start: benzene."; draw(); }
    function commit(r, text, sep) { past.push({ ring: ring.slice(), steps: steps.slice(), sep: sepCount }); ring = r; steps.push(text); if (sep) sepCount++; choose.innerHTML = ""; draw(); }
    function apply(r) {
      choose.innerHTML = "";
      var has = ring.filter(Boolean);
      if (r.red) {
        var n = ring.map(function (g) { return g === "COEt" ? "Pr" : g === "NO2" ? "NH2" : g; });
        if (canon16(n) === canon16(ring)) { say.textContent = "Nothing on the ring is reduced by H₂/Pd under these conditions (an aromatic ring is not)."; return; }
        say.textContent = "H₂/Pd reduces " + [ring.indexOf("COEt") >= 0 ? "the aryl ketone to CH₂ (propanoyl → propyl)" : "", ring.indexOf("NO2") >= 0 ? "the nitro group to NH₂" : ""].filter(Boolean).join(" and ") + ".";
        commit(n, "H₂, Pd/C"); return;
      }
      if (r.ox) {
        var o = ring.map(function (g) { return g && GRP16[g].alkyl && GRP16[g].benzylicH ? "CO2H" : g; });
        if (canon16(o) === canon16(ring)) { say.textContent = "No alkyl group with a benzylic H: KMnO₄ does nothing."; return; }
        say.textContent = "KMnO₄ oxidizes each alkyl chain with a benzylic H to –CO₂H."; commit(o, "KMnO₄, H₂O"); return;
      }
      if (has.length >= 3) { say.textContent = "This planner stops at three groups. Undo a step or start over."; return; }
      if (r.fc) {
        var bad = has.filter(function (g) { return !GRP16[g].fc; });
        if (bad.length) { say.innerHTML = "<b>No reaction.</b> Friedel–Crafts reactions fail on a ring carrying " + GRP16[bad[0]].label + " (" + (bad[0] === "NH2" ? "a basic amino group" : "a strongly deactivating group") + ")."; return; }
      }
      var res = products16(ring, r.add);
      var why = !has.length ? "" : res.pred.rule === "one" ? GRP16[has[0]].label + " is " + (GRP16[has[0]].dir === "op" ? "an ortho/para" : "a meta") + " director." : res.pred.rule === "reinforce" ? "The groups reinforce each other." : res.pred.rule === "oppose" ? "The groups disagree; the stronger activator decides." : "";
      if (res.list.length === 1) { say.textContent = (why ? why + " " : "") + "One product."; commit(res.list[0].ring, r.t + (r.id === "Me" ? " (excess benzene, to limit polyalkylation)" : "")); return; }
      say.textContent = why + " A mixture forms; pick the isomer to carry forward (after separating it):";
      res.list.forEach(function (p) {
        var b = el("button", "opt pickiso"); b.innerHTML = '<span class="mol">' + ringArr16(p.ring, { w: 150, h: 132, R: 24 }) + "</span>";
        b.addEventListener("click", function () { say.textContent = "Isomer separated and kept."; commit(p.ring, r.t + " (isomers separated)", true); });
        choose.appendChild(b);
      });
    }
    undo.addEventListener("click", function () { var p = past.pop(); if (!p) return; ring = p.ring; steps = p.steps; sepCount = p.sep; choose.innerHTML = ""; say.textContent = "Step undone."; draw(); });
    reset.addEventListener("click", start);
    start();
    return box;
  }

  var TOOLS = { nas: nasTool, benzyne: benzyneTool, side: sideTool, reduce: reduceTool, synth: synthTool };

  // Worked examples 16.4 and 16.5: draw the rings at each step
  function wkRow(items) { return '<div class="mols">' + items.map(function (x) { return typeof x === "string" ? '<span class="arrowtxt">' + x + "</span>" : '<span class="mol">' + ringArr16(x[0], { w: 160, h: 140, R: 26 }) + '<span class="nm">' + x[1] + "</span></span>"; }).join("") + "</div>"; }
  if (L.worked && L.worked.ex164) {
    var A = L.worked.ex164.steps;
    A[0].html = wkRow([[["CH3", "NO2", null, "Br", null, null], "4-bromo-2-nitrotoluene"]]);
    A[2].html = wkRow([[["CH3", null, null, "Br", null, null], "p-bromotoluene"], "HNO₃, H₂SO₄ →", [["CH3", "NO2", null, "Br", null, null], "target, one product"]]);
    A[3].html = wkRow([[["CH3", null, null, null, null, null], "toluene"], "Br₂, FeBr₃ →", [["CH3", null, null, "Br", null, null], "p (separate from o)"], "or", [["Br", null, null, null, null, null], "bromobenzene"], "CH₃Cl, AlCl₃ →", [["CH3", null, null, "Br", null, null], "p (separate from o)"]]);
  }
  if (L.worked && L.worked.ex165) {
    var B = L.worked.ex165.steps;
    B[0].html = wkRow([[["SO3H", "Pr", null, "Cl", null, null], "4-chloro-2-propylbenzenesulfonic acid"]]);
    B[2].html = wkRow([[["Pr", null, "Cl", null, null, null], "m-chloropropylbenzene"], "SO₃, H₂SO₄ →", [["SO3H", "Pr", null, "Cl", null, null], "target (separate from its isomer)"]]);
    B[3].html = wkRow([[["COEt", null, null, null, null, null], "propiophenone"], "Cl₂, FeCl₃ →", [["COEt", null, "Cl", null, null, null], "m-chloropropiophenone"], "H₂, Pd/C →", [["Pr", null, "Cl", null, null, null], "m-chloropropylbenzene"]]);
  }

  // ---------------- practice problems for this page (new each time) ----------------
  function makeProblem(kind) {
    var P = { kind: kind };
    if (kind === "nas") {
      var Q = pick([["o-chloronitrobenzene", "ocnb", true], ["m-chloronitrobenzene", "mcnb", false], ["p-chloronitrobenzene", "pcnb", true], ["chlorobenzene", "chlorobenzene", false], ["2,4,6-trinitrochlorobenzene", "tncb", true]]);
      var opts = ["Yes, by addition–elimination (Meisenheimer complex)", "No: no electron-withdrawing group ortho or para to Cl"];
      P.q = "Does <b>" + Q[0] + "</b> react with aqueous OH⁻ by nucleophilic aromatic substitution (moderate conditions, not 340 °C)?";
      P.figure = S[Q[1]].svg; P.options = opts; P.a = Q[2] ? 0 : 1;
      P.why = [Q[2] ? "" : "A nitro group must be ortho or para to the leaving group to stabilize the anion.", Q[2] ? "There is a nitro group ortho or para to Cl, which stabilizes the anion intermediate by resonance." : ""];
      P.steps = Q[2] ? "Yes: a nitro group ortho/para to Cl stabilizes the Meisenheimer complex." : "No: nothing ortho/para to Cl can stabilize the anion.";
    } else if (kind === "side") {
      var ks = Object.keys(S.side), k = pick(ks), e = S.side[k], r = pick(["ox", "nbs"]), p = e[r];
      var right = p ? p.name : "no reaction";
      var pool = []; ks.forEach(function (x) { [S.side[x].ox, S.side[x].nbs].forEach(function (y) { if (y && pool.indexOf(y.name) < 0) pool.push(y.name); }); }); pool.push("no reaction");
      var opts2 = shuffle([right].concat(shuffle(pool.filter(function (x) { return x !== right; })).slice(0, 3)));
      P.q = "Product of <b>" + e.sub.name + "</b> with <b>" + (r === "ox" ? "KMnO₄, H₂O" : "NBS, (PhCO₂)₂, CCl₄") + "</b>?";
      P.figure = e.sub.svg; P.options = opts2; P.a = opts2.indexOf(right);
      P.why = opts2.map(function (x) { return x === right ? "" : r === "ox" ? "KMnO₄ turns any chain with a benzylic H into –CO₂H." : "NBS brominates only the benzylic carbon."; });
      P.steps = e.sub.name + " → " + right + ".";
    } else if (kind === "reduce") {
      var Q2 = pick([
        ["H₂ with Pd at 1 atm reduces 4-phenyl-3-buten-2-one to:", ["4-phenyl-2-butanone", "4-cyclohexyl-2-butanone", "4-phenyl-2-butanol", "propylbenzene"], 0, "Only the C=C is reduced."],
        ["To hydrogenate a benzene ring, you need:", ["Rh/C, or Pt with H₂ at several hundred atm", "Pd at 1 atm", "NBS", "KMnO₄"], 0, "Aromatic rings resist ordinary hydrogenation."],
        ["H₂/Pd-C converts propiophenone into:", ["propylbenzene", "1-phenyl-1-propanol", "propylcyclohexane", "no reaction"], 0, "Aryl alkyl ketones are reduced to CH₂."],
        ["H₂/Pd-C converts m-nitroacetophenone into:", ["m-ethylaniline", "m-ethylnitrobenzene", "m-aminoacetophenone", "no reaction"], 0, "Both the aryl ketone and the nitro group are reduced."],
        ["Why use acylation then reduction to make propylbenzene?", ["direct alkylation with 1-chloropropane would rearrange", "acylation is faster", "propylbenzene is unstable", "AlCl₃ reduces ketones"], 0, "The primary carbocation would rearrange to isopropyl."]
      ]);
      var idx = shuffle([0, 1, 2, 3]);
      P.q = Q2[0]; P.options = idx.map(function (i) { return Q2[1][i]; }); P.a = idx.indexOf(Q2[2]);
      P.why = idx.map(function (i) { return i === Q2[2] ? "" : Q2[3]; }); P.steps = Q2[3];
    } else if (kind === "order") {
      var Q3 = pick([
        ["m-bromonitrobenzene from benzene:", ["nitrate, then brominate", "brominate, then nitrate", "either order works equally well", "Friedel–Crafts, then nitrate"], 0, "–NO₂ is a meta director; –Br would direct o,p."],
        ["p-bromobenzoic acid from toluene:", ["brominate (keep the para isomer), then oxidize with KMnO₄", "oxidize with KMnO₄, then brominate", "nitrate, then brominate", "brominate, then reduce"], 0, "CH₃ directs o,p; CO₂H would direct meta."],
        ["m-bromobenzoic acid from toluene:", ["oxidize with KMnO₄, then brominate", "brominate, then oxidize", "nitrate, then oxidize", "Friedel–Crafts, then oxidize"], 0, "Make the meta director (CO₂H) first."],
        ["Why can't a Friedel–Crafts reaction be the last step in making 4-bromo-2-nitrotoluene?", ["Friedel–Crafts reactions fail on nitro-substituted rings", "the methyl group would rearrange", "bromine blocks the ring", "AlCl₃ reduces NO₂"], 0, "Strongly deactivated rings don't undergo Friedel–Crafts reactions."],
        ["m-chloroaniline from benzene:", ["nitrate, chlorinate, then reduce with H₂/Pd", "chlorinate, nitrate, then reduce", "reduce, nitrate, then chlorinate", "Friedel–Crafts, then chlorinate"], 0, "The nitro group directs meta; reduce it to NH₂ last."]
      ]);
      var idx3 = shuffle([0, 1, 2, 3]);
      P.q = "Best order of steps: " + Q3[0]; P.options = idx3.map(function (i) { return Q3[1][i]; }); P.a = idx3.indexOf(Q3[2]);
      P.why = idx3.map(function (i) { return i === Q3[2] ? "" : Q3[3]; }); P.steps = Q3[3];
    }
    return P;
  }
  window.__page = { makeProblem: makeProblem, predict16: predict16, products16: products16, canon16: canon16 };
