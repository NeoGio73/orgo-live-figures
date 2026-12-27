  // ================= Chapter 17, Sections 17.4–17.5 =================
  function svgMol(svg, scale, name) {
    var w = el("span", "mol"); w.innerHTML = svg;
    var s = w.querySelector("svg");
    if (s && scale) { var vb = s.getAttribute("viewBox").split(/\s+/).map(Number); s.style.width = Math.round(vb[2] * scale) + "px"; s.style.height = Math.round(vb[3] * scale) + "px"; }
    if (name) w.appendChild(el("span", "nm", name));
    return w;
  }
  var KIND = { "1°": "a primary (1°) alcohol", "2°": "a secondary (2°) alcohol", "3°": "a tertiary (3°) alcohol" };

  // ---------- 1. which reagent reduces what ----------
  function reduceTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "NaBH₄ or LiAlH₄: what gets reduced?"));
    var ins = el("div", "ins"), ins2 = el("div", "ins"), row = el("div", "mols"), say = el("p", "out"), note = el("p", "simpl");
    var cur = { k: "butanal", r: "nab" };
    Object.keys(S.red).forEach(function (k) { var b = el("button", "chip", S.red[k].sub.name + " (" + S.red[k].cls + ")"); b.setAttribute("data-k", k); b.addEventListener("click", function () { cur.k = k; go(); }); ins.appendChild(b); });
    [["nab", "1. NaBH₄, ethanol; 2. H₃O⁺"], ["lah", "1. LiAlH₄, ether; 2. H₃O⁺"]].forEach(function (r) { var b = el("button", "chip", r[1]); b.setAttribute("data-r", r[0]); b.addEventListener("click", function () { cur.r = r[0]; go(); }); ins2.appendChild(b); });
    box.appendChild(el("p", "lab", "Carbonyl compound:")); box.appendChild(ins); box.appendChild(el("p", "lab", "Reagent:")); box.appendChild(ins2); box.appendChild(row); box.appendChild(say); box.appendChild(note);
    note.textContent = "Examples, yields and rules from Section 17.4: NaBH₄ reduces aldehydes and ketones, esters only very slowly, and carboxylic acids not at all; LiAlH₄ reduces all four. Neither reduces an isolated C=C bond. Structures drawn and formula-checked with RDKit.";
    function go() {
      each(ins.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-k") === cur.k)); });
      each(ins2.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-r") === cur.r)); });
      var e = S.red[cur.k], works = cur.r === "lah" || e.cls === "aldehyde" || e.cls === "ketone";
      row.innerHTML = ""; row.appendChild(svgMol(e.sub.svg, 0.85, e.sub.name)); row.appendChild(el("span", "arrowtxt", (cur.r === "nab" ? "NaBH₄" : "LiAlH₄") + ", then H₃O⁺ →"));
      if (!works) { row.appendChild(el("span", "arrowtxt", e.cls === "ester" ? "✗ very slow" : "✗ no reaction")); }
      else row.appendChild(svgMol(e.prod.svg, 0.85, e.prod.name));
      var gain = e.cls === "ester" || e.cls === "acid" ? "two" : "one";
      say.innerHTML = !works ? (e.cls === "ester" ? "NaBH₄ reduces esters only very slowly. Use the more reactive LiAlH₄." : "NaBH₄ does not reduce carboxylic acids at all. Use LiAlH₄.")
        : "The " + e.cls + " is reduced to " + (e.cls === "ketone" ? "a <b>secondary</b>" : "a <b>primary</b>") + " alcohol: the former carbonyl carbon gains <b>" + gain + "</b> hydrogen" + (gain === "two" ? "s" : "") + "." +
          (cur.k === "enone" ? " Only the C=O is reduced; the C=C bond survives (94% with LiAlH₄)." : "") + (cur.k === "ester" ? " The alcohol part of the ester leaves as methanol." : "") + (cur.k === "acid" || cur.k === "ester" ? " The cis or trans C=C bond is untouched." : "");
    }
    go();
    return box;
  }

  // ---------- 2. how hydride reduction happens (stepper) ----------
  function hydrideTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "How a hydride reduction works, step by step"));
    var row = el("div", "mols"), say = el("p", "out"), nav = el("div", "ins");
    var back = el("button", "btn ghost", "&larr; Back"), next = el("button", "btn", "Next step &rarr;"), lab = el("span", "lab");
    nav.appendChild(back); nav.appendChild(next); nav.appendChild(lab);
    box.appendChild(row); box.appendChild(say); box.appendChild(nav);
    var A = S.red.butanal;
    var STEPS = [
      { d: [[A.sub.svg, "butanal"]], t: "The carbonyl carbon is positively polarized (δ+) and electrophilic; the oxygen is δ−. NaBH₄ and LiAlH₄ deliver a nucleophilic <b>hydride ion</b>, :H<span class=\"fc\">−</span>." },
      { d: [[A.sub.svg, "butanal"], "+ :H<span class=\"fc\">−</span> →", [S.red_int.butanal.svg, "an alkoxide ion"]], t: "Hydride adds to the carbonyl carbon and the C=O π electrons move onto oxygen, giving an <b>alkoxide ion</b> intermediate (charge circled)." },
      { d: [[S.red_int.butanal.svg, "alkoxide"], "+ H₃O⁺ →", [A.prod.svg, "1-butanol"]], t: "In a second step, acid (H₃O⁺) protonates the alkoxide to give the alcohol. Grignard reagents (Section 17.5) follow the same two steps with a carbanion, :R<span class=\"fc\">−</span>, in place of :H<span class=\"fc\">−</span>." },
      { d: [], t: "In cells, the hydride donor is the coenzyme <b>NADH</b> or <b>NADPH</b> (Figure 17.5): it transfers a hydride to the C=O, and an acid in the enzyme protonates the alkoxide. In fat biosynthesis, NADPH reduces acetoacetyl ACP to β-hydroxybutyryl ACP, transferring its pro-<i>R</i> hydrogen." }
    ];
    var i = 0;
    function draw() {
      row.innerHTML = "";
      STEPS[i].d.forEach(function (x) { if (typeof x === "string") row.appendChild(el("span", "arrowtxt", x)); else row.appendChild(svgMol(x[0], 0.95, x[1])); });
      say.innerHTML = STEPS[i].t; back.disabled = i === 0; next.disabled = i === STEPS.length - 1; lab.textContent = "Step " + (i + 1) + " of " + STEPS.length;
    }
    back.addEventListener("click", function () { if (i > 0) { i--; draw(); } });
    next.addEventListener("click", function () { if (i < STEPS.length - 1) { i++; draw(); } });
    draw();
    return box;
  }

  // ---------- 3. Grignard reactions: pick a reagent and a carbonyl compound ----------
  function grigTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Grignard reactions: pick the reagent and the carbonyl compound"));
    var ins = el("div", "ins"), ins2 = el("div", "ins"), row = el("div", "mols"), say = el("p", "out"), note = el("p", "simpl");
    var cur = { r: "Ph", c: "bzp" };
    Object.keys(S.rmg).forEach(function (k) { var b = el("button", "chip", S.rmg[k].name); b.setAttribute("data-r", k); b.addEventListener("click", function () { cur.r = k; go(); }); ins.appendChild(b); });
    Object.keys(S.carb).forEach(function (k) { var b = el("button", "chip", S.carb[k].name); b.setAttribute("data-c", k); b.addEventListener("click", function () { cur.c = k; go(); }); ins2.appendChild(b); });
    box.appendChild(el("p", "lab", "Grignard reagent:")); box.appendChild(ins); box.appendChild(el("p", "lab", "Carbonyl compound:")); box.appendChild(ins2); box.appendChild(row); box.appendChild(say); box.appendChild(note);
    note.textContent = "Each product was built by the rules of Section 17.5 and checked with RDKit: the atoms balance, and the new C–C bond joins the Grignard carbon to the former carbonyl carbon. All reactions in ether, then an H₃O⁺ workup.";
    function go() {
      each(ins.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-r") === cur.r)); });
      each(ins2.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-c") === cur.c)); });
      var g = S.grig[cur.r + "|" + cur.c], R = S.rmg[cur.r], C = S.carb[cur.c];
      row.innerHTML = "";
      row.appendChild(svgMol(C.svg, 0.85, C.name)); row.appendChild(el("span", "arrowtxt", "+ " + (g.type === "ester" ? "2 " : "") + R.name.replace(" bromide", " bromide") + ", ether; then H₃O⁺ →"));
      if (g.type === "acid") {
        row.appendChild(el("span", "arrowtxt", "a hydrocarbon + the magnesium salt of the acid"));
        say.innerHTML = "<b>No addition.</b> A carboxylic acid's –CO₂H hydrogen is acidic, and the strongly basic Grignard reagent simply removes it: you get the alkane or arene R–H and RCO₂<span class=\"fc\">−</span> <span class=\"fc\">+</span>MgBr. (A special base, <i>i</i>-Pr₂NMgCl·LiCl, can make acids give ketones instead.)";
        return;
      }
      var P = S.gprod[g.prod];
      row.appendChild(svgMol(P.svg, 0.85, P.pname || "product"));
      var what = cur.c === "form" ? "formaldehyde gives a <b>primary</b> alcohol" : C.name === "3-methylbutanal" ? "an aldehyde gives a <b>secondary</b> alcohol" : g.type === "ester" ? "an ester takes <b>two</b> equivalents and gives a <b>tertiary</b> alcohol with two identical groups (from the Grignard reagent); the ester's alcohol part leaves" : "a ketone gives a <b>tertiary</b> alcohol";
      say.innerHTML = "The carbanion-like carbon of the Grignard reagent adds to the carbonyl carbon, like hydride in a reduction, giving an alkoxide that H₃O⁺ protonates. Here " + what + ": <b>" + (P.pname || "the product") + "</b>." + (g.prod === "OC(c1ccccc1)(c1ccccc1)c1ccccc1" ? " (The classic teaching-lab Grignard synthesis.)" : "");
    }
    go();
    return box;
  }

  // ---------- 4. planning: which Grignard + carbonyl make a target? ----------
  function planTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Plan a Grignard synthesis: work backward from the target"));
    var ins = el("div", "ins"), row = el("div", "mols"), ask = el("div"), say = el("div"), note = el("p", "simpl");
    S.plan.forEach(function (t, i) { var b = el("button", "chip", t.name); b.setAttribute("data-i", i); b.addEventListener("click", function () { go(i); }); ins.appendChild(b); });
    box.appendChild(ins); box.appendChild(row); box.appendChild(ask); box.appendChild(say); box.appendChild(note);
    note.textContent = "Strategy from Worked Examples 17.3 and 17.4. Each route was found by breaking one bond from the alcohol carbon to a carbon group outside a ring (that group becomes the Grignard reagent, the rest becomes the carbonyl compound), plus the ester route when two groups are the same; every route was checked by atom count.";
    function go(i) {
      each(ins.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(Number(b.getAttribute("data-i")) === i)); });
      var t = S.plan[i];
      row.innerHTML = ""; row.appendChild(svgMol(t.svg, 1, t.name + ": " + KIND[t.kind]));
      ask.innerHTML = '<p class="out">First: how many different carbon groups are bonded to the alcohol carbon, and are any two the same? Then decide which of them could come from the Grignard reagent.</p>';
      var b = el("button", "btn ghost", "Show every route (" + t.routes.length + ")");
      b.addEventListener("click", function () { show(t); }); ask.appendChild(b); say.innerHTML = "";
    }
    function show(t) {
      say.innerHTML = "";
      t.routes.forEach(function (r, j) {
        var line = el("div", "mols");
        line.appendChild(el("span", "arrowtxt", "<b>" + (j + 1) + ".</b>"));
        line.appendChild(svgMol(r.csvg, 0.8, r.cname));
        line.appendChild(el("span", "arrowtxt", "+ " + (r.route === "ester" ? "2 " : "") + r.gname + ", ether; then H₃O⁺"));
        say.appendChild(line);
        say.appendChild(el("p", "simpl", r.route === "ester" ? "Ester route: the two identical groups both come from the Grignard reagent." : r.route === "formaldehyde" ? "Formaldehyde route: the only way to a primary alcohol with one more carbon." : r.route === "aldehyde" ? "Aldehyde route: one group from the Grignard reagent, the other from the aldehyde." : "Ketone route: one group from the Grignard reagent, two from the ketone."));
      });
    }
    go(0);
    return box;
  }

  // ---------- 5. Grignard limitations ----------
  var FG = [
    ["–OH (alcohol)", "p", "protonates it"], ["–NH₂ (amine)", "p", "protonates it"], ["–SH (thiol)", "p", "protonates it"], ["–CO₂H (carboxylic acid)", "p", "protonates it"],
    ["–CHO (aldehyde)", "a", "adds to it"], ["–COR (ketone)", "a", "adds to it"], ["–CO₂R (ester)", "a", "adds to it"], ["–CONR₂ (amide)", "a", "adds to it"],
    ["–C≡N (nitrile)", "a", "adds to it"], ["–NO₂ (nitro)", "a", "adds to it"], ["–SO₂R (sulfonyl)", "a", "adds to it"],
    ["–OCH₃ (ether)", "ok", ""], ["C=C (alkene)", "ok", ""], ["–Cl elsewhere on an aromatic ring", "ok", ""]
  ];
  function fgTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Can this bromide become a Grignard reagent?"));
    var ins = el("div", "ins"), say = el("p", "out"), note = el("p", "simpl");
    FG.forEach(function (f, i) { var b = el("button", "chip", "Br–R–" + f[0].replace(/^–/, "")); b.setAttribute("data-i", i); b.addEventListener("click", function () { go(i); }); ins.appendChild(b); });
    box.appendChild(el("p", "lab", "The halide also contains:")); box.appendChild(ins); box.appendChild(say); box.appendChild(note);
    note.innerHTML = "The functional groups listed in Section 17.5. The ether, alkene and aryl chloride are examples of groups a Grignard reagent tolerates (an aryl chloride reacts with Mg far more slowly than a bromide). The way around a problem –OH is to protect it first (Section 17.8).";
    function go(i) {
      each(ins.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(Number(b.getAttribute("data-i")) === i)); });
      var f = FG[i];
      say.innerHTML = f[1] === "ok" ? "<b>Yes.</b> A Grignard reagent can be made: " + f[0] + " does not react with it." :
        "<b>No.</b> The Grignard reagent " + f[2] + " as fast as it forms" + (f[1] === "p" ? ": the acidic hydrogen of " + f[0] + " protonates the C–Mg carbon, giving R–H." : ": " + f[0] + " is an electrophile, so the molecule would react with itself.") + (f[0].indexOf("alcohol") >= 0 ? " Solution: protect the –OH as a trimethylsilyl ether first (Section 17.8)." : "");
    }
    go(0);
    return box;
  }

  var TOOLS = { reduce: reduceTool, hydride: hydrideTool, grig: grigTool, plan: planTool, fg: fgTool };

  // worked examples: drawings
  function wk(items) { return '<div class="mols">' + items.map(function (x) { return typeof x === "string" ? '<span class="arrowtxt">' + x + "</span>" : '<span class="mol">' + x[0] + '<span class="nm">' + x[1] + "</span></span>"; }).join("") + "</div>"; }
  if (L.worked && L.worked.ex172) {
    var E = S.ex172, W2 = L.worked.ex172.steps;
    W2[0].html = wk([[E.a.svg, "(a) 4-methylhexan-2-ol"], [E.b.svg, "(b) trans-4-methylpent-2-en-1-ol"]]);
    W2[2].html = wk([[E.a_k.svg, "4-methylhexan-2-one"], "1. NaBH₄ or LiAlH₄; 2. H₃O⁺ →", [E.a.svg, "(a)"]]);
    W2[3].html = wk([[E.b_ald.svg, "aldehyde (NaBH₄ or LiAlH₄)"], [E.b_est.svg, "ester (LiAlH₄)"], [E.b_acid.svg, "acid (LiAlH₄)"], "→", [E.b.svg, "(b)"]]);
  }
  function planSvg(name) { return S.plan.filter(function (t) { return t.name === name; })[0]; }
  if (L.worked && L.worked.ex173) {
    var T3 = planSvg("2-phenyl-2-butanol"), W3 = L.worked.ex173.steps;
    W3[0].html = wk([[T3.svg, "2-phenyl-2-butanol"]]);
    W3[2].html = T3.routes.map(function (r) { return wk([[r.csvg, r.cname], "+ " + r.gname + " →", [T3.svg, ""]]); }).join("");
  }
  if (L.worked && L.worked.ex174) {
    var T4 = planSvg("2-methyl-2-pentanol"), W4 = L.worked.ex174.steps;
    W4[0].html = wk([[T4.svg, "2-methyl-2-pentanol"]]);
    W4[2].html = T4.routes.filter(function (r) { return r.route === "ketone"; }).map(function (r) { return wk([[r.csvg, r.cname], "+ " + r.gname + " →", [T4.svg, ""]]); }).join("");
    W4[3].html = T4.routes.filter(function (r) { return r.route === "ester"; }).map(function (r) { return wk([[r.csvg, r.cname], "+ 2 " + r.gname + " →", [T4.svg, ""]]); }).join("");
  }

  // ---------------- practice problems (new each time) ----------------
  function makeProblem(kind) {
    var P = { kind: kind };
    if (kind === "reduce") {
      var ks = Object.keys(S.red), k = pick(ks), e = S.red[k], r = pick(["NaBH₄", "LiAlH₄"]), works = r === "LiAlH₄" || e.cls === "aldehyde" || e.cls === "ketone";
      var right = works ? e.prod.name : e.cls === "ester" ? "very slow: no useful reaction" : "no reaction";
      var opts = shuffle([right].concat(shuffle([right === "very slow: no useful reaction" ? "an aldehyde" : "no reaction", right === "no reaction" ? "an aldehyde" : "very slow: no useful reaction", e.prod.name, ks.map(function (x) { return S.red[x].prod.name; }).filter(function (x) { return x !== e.prod.name; })[0]].filter(function (x) { return x !== right; })).slice(0, 3)));
      P.q = "What does <b>" + e.sub.name + "</b> give with <b>1. " + r + "; 2. H₃O⁺</b>?"; P.figure = e.sub.svg; P.options = opts; P.a = opts.indexOf(right);
      P.why = opts.map(function (o) { return o === right ? "" : "NaBH₄: aldehydes and ketones only (esters very slowly, acids not at all). LiAlH₄: all four."; });
      P.steps = e.sub.name + " (" + e.cls + ") + " + r + " → " + right + ".";
    } else if (kind === "gclass") {
      var keys = Object.keys(S.grig).filter(function (x) { return S.grig[x].type !== "acid"; }), key = pick(keys), g = S.grig[key], pr = S.gprod[g.prod];
      var rk = key.split("|")[0], ck = key.split("|")[1];
      var o2 = ["primary (1°)", "secondary (2°)", "tertiary (3°)"], r2 = { "1°": 0, "2°": 1, "3°": 2 }[pr.kind];
      P.q = (g.type === "ester" ? "Two equivalents of " : "") + "<b>" + S.rmg[rk].name + "</b> + <b>" + S.carb[ck].name + "</b>, then H₃O⁺, gives what kind of alcohol?"; P.figure = S.carb[ck].svg; P.options = o2; P.a = r2;
      P.why = o2.map(function (o, i) { return i === r2 ? "" : "Formaldehyde → 1°, other aldehydes → 2°, ketones and esters → 3°."; });
      P.steps = "Product: " + (pr.pname || "the alcohol") + ", " + KIND[pr.kind] + ".";
    } else if (kind === "gplan") {
      var t = pick(S.plan.filter(function (x) { return x.routes.length; })), good = pick(t.routes);
      var goodT = (good.route === "ester" ? "2 " : "") + good.gname + " + " + good.cname;
      var bad = [], all = [];
      S.plan.forEach(function (x) { x.routes.forEach(function (r) { all.push((r.route === "ester" ? "2 " : "") + r.gname + " + " + r.cname); }); });
      var mine = t.routes.map(function (r) { return (r.route === "ester" ? "2 " : "") + r.gname + " + " + r.cname; });
      bad = shuffle(all.filter(function (x) { return mine.indexOf(x) < 0; })).slice(0, 3);
      var o3 = shuffle([goodT].concat(bad));
      P.q = "Which reactants (then H₃O⁺) make <b>" + t.name + "</b>?"; P.figure = t.svg; P.options = o3; P.a = o3.indexOf(goodT);
      P.why = o3.map(function (o) { return o === goodT ? "" : "That pair makes a different alcohol. The Grignard group and the carbonyl's groups must add up to the three (or two) groups on the target's alcohol carbon."; });
      P.steps = t.name + " can be made " + t.routes.length + " way" + (t.routes.length > 1 ? "s" : "") + ": " + mine.join("; ") + ".";
    } else if (kind === "fg") {
      var f = pick(FG), o4 = ["Yes", "No"], r4 = f[1] === "ok" ? 0 : 1;
      P.q = "Can a Grignard reagent be made from a bromide that also contains <b>" + f[0] + "</b>?"; P.options = o4; P.a = r4;
      P.why = o4.map(function (o, i) { return i === r4 ? "" : f[1] === "ok" ? "This group doesn't react with R–MgBr." : "R–MgBr " + f[2] + "."; });
      P.steps = f[1] === "ok" ? "Yes: " + f[0] + " is compatible." : "No: the Grignard reagent " + f[2] + ".";
    }
    return P;
  }
  window.__page = { makeProblem: makeProblem };
