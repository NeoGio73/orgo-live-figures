  // ================= Chapter 17, Sections 17.9–17.11 =================
  function svgMol(svg, scale, name) {
    var w = el("span", "mol"); w.innerHTML = svg;
    var s = w.querySelector("svg");
    if (s && scale) { var vb = s.getAttribute("viewBox").split(/\s+/).map(Number); s.style.width = Math.round(vb[2] * scale) + "px"; s.style.height = Math.round(vb[3] * scale) + "px"; }
    if (name) w.appendChild(el("span", "nm", name));
    return w;
  }
  function subF(f) { return String(f).replace(/(\d+)/g, "<sub>$1</sub>"); }
  function stepper(title, STEPS) {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, title));
    var row = el("div", "mols"), say = el("p", "out"), nav = el("div", "ins");
    var back = el("button", "btn ghost", "&larr; Back"), next = el("button", "btn", "Next step &rarr;"), lab = el("span", "lab");
    nav.appendChild(back); nav.appendChild(next); nav.appendChild(lab);
    box.appendChild(row); box.appendChild(say); box.appendChild(nav);
    var i = 0;
    function draw() {
      row.innerHTML = "";
      STEPS[i].d.forEach(function (x) { if (typeof x === "string") row.appendChild(el("span", "arrowtxt", x)); else row.appendChild(svgMol(x[0].svg, 0.85, x[1] === undefined ? x[0].name : x[1])); });
      say.innerHTML = STEPS[i].t; back.disabled = i === 0; next.disabled = i === STEPS.length - 1; lab.textContent = "Step " + (i + 1) + " of " + STEPS.length;
    }
    back.addEventListener("click", function () { if (i > 0) { i--; draw(); } });
    next.addEventListener("click", function () { if (i < STEPS.length - 1) { i++; draw(); } });
    draw();
    return box;
  }

  // ---------- 1. the cumene process (Figure 17.11) ----------
  function cumeneTool() {
    var C = S.cumene;
    return stepper("Figure 17.11: phenol and acetone from cumene, step by step", [
      { d: [[C.cumene], "O₂, heat →", [C.hp]], t: "<b>Oxidation.</b> Cumene reacts with air at high temperature by benzylic oxidation, through a radical mechanism, to give cumene hydroperoxide." },
      { d: [[C.hp], "+ H₃O⁺ →", [C.hpH]], t: "<b>1. Protonation.</b> Acid protonates the terminal –OH oxygen of the hydroperoxide, making water a leaving group." },
      { d: [[C.hpH], "→", [C.oxo], "+ H₂O"], t: "<b>2. Rearrangement.</b> The phenyl group shifts from carbon to oxygen as water leaves, in one step. The product is a resonance-stabilized cation with the positive charge on oxygen (an oxocarbenium ion)." },
      { d: [[C.oxo], "+ H₂O →", [C.add]], t: "<b>3. Water adds</b> to the carbon of the C=O<span class=\"fc\">+</span> group." },
      { d: [[C.add], "→", [C.hemi], "+ H₃O⁺"], t: "<b>4. Proton loss</b> gives a <b>hemiacetal</b>: one –OR group and one –OH group on the same carbon." },
      { d: [[C.hemi], "+ H₃O⁺ →", [C.hemiH]], t: "<b>5. Breakdown.</b> The hemiacetal is protonated on the phenoxy oxygen." },
      { d: [[C.hemiH], "→", [C.phenol], "+", [C.acetoneH], "→", [C.acetone]], t: "Phenol leaves, giving protonated acetone, which loses H<span class=\"fc\">+</span>. Two valuable chemicals from one process, which is why it's so efficient." }
    ]);
  }

  // ---------- 2. phenols in use ----------
  var USES = [
    ["picric", "Made in large amounts in World War I as an explosive; that demand drove the first big industrial phenol synthesis."],
    ["pcp", "A widely used wood preservative, made by treating phenol with excess Cl₂."],
    ["d24", "A herbicide, made from 2,4-dichlorophenol."],
    ["hcp", "A hospital antiseptic, made from 2,4,5-trichlorophenol."],
    ["bht", "A food preservative, made by Friedel–Crafts alkylation of p-cresol with 2-methylpropene and acid."],
    ["bha", "A food preservative, made the same way from p-methoxyphenol."],
    ["resv", "Found in the skin of red grapes; studied for possible anticancer, antiarthritic and blood-sugar-lowering effects."],
    ["msal", "Oil of wintergreen: a flavoring agent and a phenol."]
  ];
  function usesTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Phenols at work"));
    var ins = el("div", "ins"), row = el("div", "mols"), say = el("p", "out"), note = el("p", "simpl");
    USES.forEach(function (u, i) { var b = el("button", "chip", S.uses[u[0]].name.split(" (")[0]); b.setAttribute("data-i", i); b.addEventListener("click", function () { go(i); }); ins.appendChild(b); });
    box.appendChild(ins); box.appendChild(row); box.appendChild(say); box.appendChild(note);
    note.textContent = "Examples and uses from Section 17.9 and the chapter opener; about 132 million tons of phenol are made each year, much of it for resins and adhesives. Structures drawn with RDKit.";
    function go(i) {
      each(ins.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(Number(b.getAttribute("data-i")) === i)); });
      var e = S.uses[USES[i][0]]; row.innerHTML = ""; row.appendChild(svgMol(e.svg, 1, e.name + ", " + subF(e.formula)));
      say.innerHTML = USES[i][1];
    }
    go(4);
    return box;
  }

  // ---------- 3. quinones and hydroquinones ----------
  function quinoneTool() {
    var Q = S.quin;
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Quinones ⇌ hydroquinones: a reversible redox pair"));
    var row = el("div", "mols"), say = el("p", "out"), ins = el("div", "ins"), note = el("p", "simpl");
    var state = "ox", sys = "simple";
    var b1 = el("button", "btn", "Reduce"), b2 = el("button", "chip", "benzoquinone"), b3 = el("button", "chip", "ubiquinone (coenzyme Q)");
    ins.appendChild(b1); ins.appendChild(b2); ins.appendChild(b3);
    box.appendChild(row); box.appendChild(say); box.appendChild(ins); box.appendChild(note);
    note.textContent = "Reagents from Section 17.10: Na₂Cr₂O₇ oxidizes phenol to benzoquinone (79%) and hydroquinone back to benzoquinone; NaBH₄ or SnCl₂ reduces quinones to hydroquinones. Real ubiquinones carry 1 to 10 isoprene units; n = 1 is drawn.";
    b1.addEventListener("click", function () { state = state === "ox" ? "red" : "ox"; draw(); });
    b2.addEventListener("click", function () { sys = "simple"; draw(); }); b3.addEventListener("click", function () { sys = "ubq"; draw(); });
    function draw() {
      b2.setAttribute("aria-pressed", String(sys === "simple")); b3.setAttribute("aria-pressed", String(sys === "ubq"));
      row.innerHTML = "";
      var ox = sys === "simple" ? Q.bq : Q.ubq, red = sys === "simple" ? Q.hq : Q.ubqh;
      var cur = state === "ox" ? ox : red;
      row.appendChild(svgMol(cur.svg, 1, cur.name + ", " + subF(cur.formula)));
      row.appendChild(el("span", "arrowtxt", state === "ox" ? "+ 2 H⁺ + 2 e⁻ → (SnCl₂ or NaBH₄)" : "− 2 H⁺ − 2 e⁻ → (Na₂Cr₂O₇)"));
      row.appendChild(svgMol((state === "ox" ? red : ox).svg, 0.75, (state === "ox" ? red : ox).name));
      b1.innerHTML = state === "ox" ? "Reduce it" : "Oxidize it";
      say.innerHTML = sys === "simple"
        ? (state === "ox" ? "<b>Benzoquinone</b>, a 2,5-cyclohexadiene-1,4-dione: phenols oxidize to quinones because they have no H on the –OH carbon to lose, as an alcohol would. Adding two electrons and two protons gives hydroquinone." : "<b>Hydroquinone</b>, a p-dihydroxybenzene. Removing two electrons and two protons gives the quinone back: the pair interconverts easily.")
        : (state === "ox" ? "<b>Ubiquinones</b> (coenzymes Q) are in the cells of every aerobic organism. In mitochondria they carry electrons from NADH toward O₂. Here ubiquinone accepts two electrons and two protons (from NADH, via enzymes)..." : "...and its reduced form passes them on, ending with O₂ reduced to water. NADH is oxidized to NAD⁺, energy is produced, and the ubiquinone itself comes out unchanged: an intermediary.");
    }
    draw();
    return box;
  }

  // ---------- 4. IR: hydrogen-bonded vs free O–H (schematic) ----------
  function irTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "The O–H stretch: broad or sharp?"));
    var ins = el("div", "ins"), plot = el("div", "mols"), say = el("p", "out"), note = el("p", "simpl");
    var cur = "cyclohexanol";
    [["cyclohexanol", "cyclohexanol (liquid film)"], ["free", "an alcohol in very dilute solution"], ["phenol", "phenol"]].forEach(function (c) { var b = el("button", "chip", c[1]); b.setAttribute("data-c", c[0]); b.addEventListener("click", function () { cur = c[0]; go(); }); ins.appendChild(b); });
    box.appendChild(ins); box.appendChild(plot); box.appendChild(say); box.appendChild(note);
    note.textContent = "Schematic spectra, not measured ones. Band positions from Section 17.11: O–H near 3300–3400 cm⁻¹ when hydrogen-bonded, sharp near 3600 cm⁻¹ when free; alcohol C–O near 1050 cm⁻¹; phenol's aromatic bands near 1500 and 1600 cm⁻¹ and ring bends at 690 and 760 cm⁻¹. The C–H bands and phenol's C–O band near 1230 cm⁻¹ are typical values. The computed spectrum of a single ethanol molecule is in the live figure below.";
    var B = {
      cyclohexanol: [[3350, 260, 0.85, "O–H, H-bonded"], [2930, 50, 0.9, "C–H"], [2850, 40, 0.7, ""], [1450, 30, 0.4, ""], [1070, 40, 0.85, "C–O"]],
      free: [[3600, 30, 0.55, "O–H, free"], [2950, 50, 0.85, "C–H"], [1450, 30, 0.35, ""], [1050, 40, 0.8, "C–O"]],
      phenol: [[3500, 300, 0.8, "O–H, H-bonded"], [3050, 40, 0.35, "=C–H"], [1600, 25, 0.6, "1600"], [1500, 25, 0.7, "1500"], [1230, 40, 0.7, "C–O"], [760, 20, 0.75, "760"], [690, 20, 0.75, "690"]]
    };
    function go() {
      each(ins.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-c") === cur)); });
      var W = 640, H = 200, L0 = 40, R0 = 620, X = function (n) { return L0 + (4000 - n) / (4000 - 500) * (R0 - L0); }, s = "", pts = [];
      for (var n = 4000; n >= 500; n -= 5) {
        var a = 0; B[cur].forEach(function (b) { a += b[2] * Math.exp(-Math.pow((n - b[0]) / (b[1] / 2), 2)); });
        pts.push([X(n), 20 + Math.min(a, 1) * (H - 50)]);
      }
      s += '<polyline fill="none" stroke="var(--accent)" stroke-width="1.8" points="' + pts.map(function (p) { return p[0].toFixed(1) + "," + p[1].toFixed(1); }).join(" ") + '"/>';
      B[cur].forEach(function (b) { if (b[3]) s += '<text x="' + X(b[0]) + '" y="' + (32 + b[2] * (H - 50)) + '" text-anchor="middle" style="font:11px var(--font-ui);fill:var(--ink)">' + b[3] + "</text>"; });
      for (var t = 4000; t >= 500; t -= 500) s += '<line x1="' + X(t) + '" y1="' + (H - 25) + '" x2="' + X(t) + '" y2="' + (H - 20) + '" stroke="currentColor"/><text x="' + X(t) + '" y="' + (H - 8) + '" text-anchor="middle" style="font:11px var(--font-num);fill:var(--muted)">' + t + "</text>";
      s += '<line x1="' + L0 + '" y1="' + (H - 25) + '" x2="' + R0 + '" y2="' + (H - 25) + '" stroke="currentColor" opacity=".5"/><text x="' + R0 + '" y="14" text-anchor="end" style="font:11px var(--font-ui);fill:var(--muted)">absorption ↓ (schematic) · wavenumber, cm⁻¹</text>';
      plot.innerHTML = '<svg viewBox="0 0 ' + W + " " + H + '" style="width:' + W + 'px;max-width:100%;color:var(--ink)" role="img" aria-label="Schematic IR spectrum">' + s + "</svg>";
      say.innerHTML = cur === "cyclohexanol" ? "In a liquid, alcohol molecules hydrogen-bond to each other, and each O–H vibrates at a slightly different frequency: the absorption is <b>broad</b>, centered near 3350 cm⁻¹ for cyclohexanol. The strong C–O stretch appears near 1050 cm⁻¹."
        : cur === "free" ? "Diluted far enough that molecules rarely meet, an alcohol's O–H is <b>unassociated</b>: a fairly <b>sharp</b> band near 3600 cm⁻¹. (A single molecule in a calculation behaves the same way: see the live figure.)"
        : "Phenol shows a characteristic broad O–H band near 3500 cm⁻¹, plus the aromatic ring bands near 1500 and 1600 cm⁻¹ and, for a monosubstituted ring, peaks at 690 and 760 cm⁻¹.";
    }
    go();
    return box;
  }

  // ---------- 5. 1H NMR of 1-propanol, with a D2O shake ----------
  function nmrTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "¹H NMR of 1-propanol: shake it with D₂O"));
    var plot = el("div", "mols"), ins = el("div", "ins"), say = el("p", "out"), note = el("p", "simpl");
    var d2o = false, b = el("button", "btn", "Add a drop of D₂O and shake");
    ins.appendChild(b); box.appendChild(plot); box.appendChild(ins); box.appendChild(say); box.appendChild(note);
    note.textContent = "Chemical shifts and splitting from Figure 17.14 (0.93 triplet, 1.56 sextet, 3.17 singlet, 3.58 triplet). The peaks are drawn schematically: Pascal's-triangle intensities with a uniform splitting, scaled to the number of H.";
    var SIG = [[3.58, 3, 2, "–CH₂O–, t"], [3.17, 1, 1, "–OH, s"], [1.56, 6, 2, "–CH₂–, sextet"], [0.93, 3, 3, "–CH₃, t"]];
    function pascal(n) { var r = [1]; for (var i = 1; i < n; i++) { var x = [1]; for (var j = 1; j < i; j++) x.push(r[j - 1] + r[j]); x.push(1); r = x; } return r; }
    function draw() {
      var W = 640, H = 232, L0 = 30, R0 = 620, X = function (d) { return R0 - (d - 0) / 4.5 * (R0 - L0); }, s = "";
      SIG.forEach(function (g) {
        if (d2o && g[1] === 1) return;
        var p = pascal(g[1]), tot = p.reduce(function (a, b) { return a + b; }, 0), x0 = X(g[0]);
        p.forEach(function (v, k) {
          var x = x0 + (k - (p.length - 1) / 2) * 4.2, h = v / tot * g[2] * 46;
          s += '<line x1="' + x.toFixed(1) + '" y1="' + (H - 30) + '" x2="' + x.toFixed(1) + '" y2="' + (H - 30 - h).toFixed(1) + '" stroke="var(--accent)" stroke-width="1.6"/>';
        });
        var ly = H - 40 - g[2] * 46 * Math.max.apply(null, p) / tot - 4 - (g[0] === 3.17 ? 34 : 0), anc = g[0] === 3.58 ? "end" : g[0] === 3.17 ? "start" : "middle";
        s += '<text x="' + x0 + '" y="' + ly + '" text-anchor="' + anc + '" style="font:11px var(--font-ui)">' + g[3] + " (" + g[2] + "H)</text>";
      });
      for (var t = 0; t <= 4.51; t += 0.5) s += '<line x1="' + X(t) + '" y1="' + (H - 30) + '" x2="' + X(t) + '" y2="' + (H - 25) + '" stroke="currentColor"/><text x="' + X(t) + '" y="' + (H - 12) + '" text-anchor="middle" style="font:11px var(--font-num);fill:var(--muted)">' + t.toFixed(1) + "</text>";
      s += '<line x1="' + L0 + '" y1="' + (H - 30) + '" x2="' + R0 + '" y2="' + (H - 30) + '" stroke="currentColor" opacity=".5"/><text x="' + ((L0 + R0) / 2) + '" y="' + (H - 1) + '" text-anchor="middle" style="font:11px var(--font-ui);fill:var(--muted)">chemical shift, δ (ppm)</text>';
      plot.innerHTML = '<svg viewBox="0 0 ' + W + " " + H + '" style="width:' + W + 'px;max-width:100%;color:var(--ink)" role="img" aria-label="Schematic 1H NMR spectrum of 1-propanol' + (d2o ? " after D2O exchange" : "") + '">' + s + "</svg>";
      b.textContent = d2o ? "Start over (no D₂O)" : "Add a drop of D₂O and shake";
      say.innerHTML = d2o ? "The –OH signal at 3.17 δ is <b>gone</b>: the O–H proton exchanged for deuterium (ROH + D₂O ⇌ ROD + HOD), and deuterium doesn't absorb in a ¹H spectrum. That's a quick way to find an alcohol's O–H peak."
        : "Protons on the oxygen-bearing carbon are deshielded by the electronegative oxygen: 3.58 δ (alcohols: 3.4–4.5 δ). They're split into a <b>triplet</b> by the neighboring –CH₂–, but <b>not</b> by the –OH proton: traces of acid make the O–H proton exchange so fast that the splitting is averaged away. So the –OH appears as a singlet.";
    }
    b.addEventListener("click", function () { d2o = !d2o; draw(); });
    draw();
    return box;
  }

  // ---------- 6. 13C shifts and the mass spectrum of 1-butanol ----------
  function msTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Mass spectrum of 1-butanol: tap a peak"));
    var plot = el("div", "mols"), row = el("div", "mols"), say = el("p", "out"), note = el("p", "simpl");
    box.appendChild(plot); box.appendChild(row); box.appendChild(say); box.appendChild(note);
    note.textContent = "Only the three peaks discussed in Section 17.11 are drawn (m/z 74, 56 and 31; 31 is the base peak). The molecular ion of a primary alcohol is weak. Heights are schematic.";
    var P = [[74, 0.08, "M", "The <b>molecular ion</b>, C₄H₁₀O<sup>•</sup><span class=\"fc\">+</span>, m/z 74: weak, because alcohols fragment easily."], [56, 0.55, "m56", "<b>Dehydration:</b> the molecular ion loses H₂O (18) to give an alkene radical cation, C₄H₈<sup>•</sup><span class=\"fc\">+</span>, at m/z 56. (The drawing shows the carbon skeleton as 1-butene; where the charge and the odd electron sit isn't drawn.)"], [31, 1, "m31", "<b>Alpha cleavage:</b> the C–C bond next to the oxygen-bearing carbon breaks, giving a propyl radical (lost, 43) and the resonance-stabilized cation CH₂=OH<span class=\"fc\">+</span> at m/z 31, the base peak."]];
    function draw(sel) {
      var W = 640, H = 170, L0 = 30, R0 = 620, X = function (m) { return L0 + (m - 10) / (80 - 10) * (R0 - L0); }, s = "";
      P.forEach(function (p, i) {
        var h = p[1] * (H - 50), on = sel === i;
        s += '<g class="pk" data-i="' + i + '" tabindex="0" role="button" aria-label="peak at m/z ' + p[0] + '" style="cursor:pointer"><rect x="' + (X(p[0]) - 7) + '" y="' + (H - 30 - h - 4) + '" width="14" height="' + (h + 4) + '" fill="transparent"/><line x1="' + X(p[0]) + '" y1="' + (H - 30) + '" x2="' + X(p[0]) + '" y2="' + (H - 30 - h) + '" stroke="' + (on ? "var(--accent)" : "currentColor") + '" stroke-width="' + (on ? 4 : 3) + '"/><text x="' + X(p[0]) + '" y="' + (H - 36 - h) + '" text-anchor="middle" style="font:' + (on ? 600 : 400) + ' 12px var(--font-num)">' + p[0] + "</text></g>";
      });
      for (var t = 10; t <= 80; t += 10) s += '<text x="' + X(t) + '" y="' + (H - 12) + '" text-anchor="middle" style="font:11px var(--font-num);fill:var(--muted)">' + t + "</text>";
      s += '<line x1="' + L0 + '" y1="' + (H - 30) + '" x2="' + R0 + '" y2="' + (H - 30) + '" stroke="currentColor" opacity=".5"/><text x="' + R0 + '" y="14" text-anchor="end" style="font:11px var(--font-ui);fill:var(--muted)">m/z</text>';
      plot.innerHTML = '<svg viewBox="0 0 ' + W + " " + H + '" style="width:' + W + 'px;max-width:100%;color:var(--ink)" role="img" aria-label="Schematic mass spectrum of 1-butanol">' + s + "</svg>";
      each(plot.querySelectorAll(".pk"), function (g) {
        var i = Number(g.getAttribute("data-i"));
        g.addEventListener("click", function () { draw(i); }); g.addEventListener("keydown", function (ev) { if (ev.key === "Enter" || ev.key === " ") { ev.preventDefault(); draw(i); } });
      });
      row.innerHTML = "";
      var key = P[sel][2];
      row.appendChild(svgMol(S.spec.butanol.svg, 0.9, "1-butanol, M = 74"));
      if (key !== "M") { row.appendChild(el("span", "arrowtxt", key === "m56" ? "− H₂O →" : "− •CH₂CH₂CH₃ →")); row.appendChild(svgMol(S.spec[key].svg, 0.9, key === "m56" ? "C<sub>4</sub>H<sub>8</sub><sup>•</sup><span class=\"fc\">+</span>, m/z 56 (dehydration)" : "CH<sub>2</sub>=OH<span class=\"fc\">+</span>, m/z 31 (alpha cleavage)")); }
      say.innerHTML = P[sel][3];
    }
    draw(2);
    return box;
  }

  var TOOLS = { cumene: cumeneTool, uses: usesTool, quinone: quinoneTool, ir: irTool, nmr: nmrTool, ms: msTool };

  // ---------------- practice problems (new each time) ----------------
  function makeProblem(kind) {
    var P = { kind: kind };
    var Q = {
      phenol: [
        ["The cumene process gives phenol and:", ["acetone", "acetic acid", "benzene", "propene"], 0, "Cumene hydroperoxide rearranges and breaks down to phenol and acetone."],
        ["The key rearrangement in the cumene process moves:", ["a phenyl group from carbon to oxygen", "a methyl group from carbon to oxygen", "a hydride to oxygen", "oxygen into the ring"], 0, "The phenyl group shifts as water leaves."],
        ["A hemiacetal has, on one carbon:", ["an –OR group and an –OH group", "two –OH groups", "two –OR groups", "a C=O and an –OH"], 0, "That's the intermediate in the cumene process."],
        ["BHT is made from p-cresol by:", ["Friedel–Crafts alkylation with 2-methylpropene", "oxidation", "the cumene process", "reduction"], 0, "Two tert-butyl groups are added to the ring."],
        ["Phenol is very reactive toward electrophilic substitution because –OH is:", ["strongly activating and ortho, para-directing", "deactivating and meta-directing", "deactivating but ortho, para-directing", "neither"], 0, "Section 16.4: its lone pairs donate into the ring."]
      ],
      quin: [
        ["Oxidizing phenol (Na₂Cr₂O₇) gives:", ["benzoquinone", "hydroquinone", "benzoic acid", "cyclohexanone"], 0, "Phenols oxidize to quinones (79%)."],
        ["Reducing benzoquinone (SnCl₂ or NaBH₄) gives:", ["hydroquinone", "phenol", "benzene", "cyclohexanol"], 0, "Quinone + 2 H⁺ + 2 e⁻ → hydroquinone."],
        ["Why don't phenols oxidize the way alcohols do (to C=O at the –OH carbon)?", ["the –OH carbon has no hydrogen to lose", "phenols are too acidic", "the ring is too stable to touch", "phenols have no lone pairs"], 0, "Instead they give quinones."],
        ["Ubiquinones function in:", ["electron transport in mitochondria", "protein synthesis", "DNA replication", "fat digestion"], 0, "They carry electrons from NADH toward O₂."]
      ],
      spec: [
        ["A broad IR band near 3350 cm⁻¹ in an alcohol means:", ["hydrogen-bonded O–H", "a free O–H", "a C–O stretch", "a C=O"], 0, "Hydrogen bonding broadens the O–H band."],
        ["Alcohol C–O stretches appear near:", ["1050 cm⁻¹", "1700 cm⁻¹", "2250 cm⁻¹", "3600 cm⁻¹"], 0, "Strong band near 1050 cm⁻¹."],
        ["Adding D₂O to an alcohol's NMR sample makes which peak disappear?", ["the O–H peak", "the –CH₂O– peak", "the CH₃ peak", "none"], 0, "The O–H proton exchanges for deuterium."],
        ["Why isn't an alcohol's –CH₂O– signal split by the O–H proton?", ["fast O–H proton exchange averages it away", "oxygen blocks coupling", "they are too far apart", "the O–H has no spin"], 0, "Acid traces catalyze rapid exchange."],
        ["The carbon bonded to –OH in cyclohexanol absorbs near:", ["69.5 δ", "25 δ", "128 δ", "200 δ"], 0, "Alcohol carbons fall at 50–80 δ."],
        ["The m/z 31 peak of 1-butanol comes from:", ["alpha cleavage (CH₂=OH⁺)", "loss of water", "the molecular ion", "a methyl cation"], 0, "C–C cleavage next to the oxygen-bearing carbon."],
        ["The m/z 56 peak of 1-butanol comes from:", ["loss of water (dehydration)", "alpha cleavage", "loss of a methyl", "the molecular ion"], 0, "74 − 18 = 56."]
      ]
    }[kind];
    var x = pick(Q), idx = shuffle([0, 1, 2, 3].slice(0, x[1].length));
    P.q = x[0]; P.options = idx.map(function (i) { return x[1][i]; }); P.a = idx.indexOf(x[2]);
    P.why = idx.map(function (i) { return i === x[2] ? "" : x[3]; }); P.steps = x[3];
    return P;
  }
  window.__page = { makeProblem: makeProblem };
