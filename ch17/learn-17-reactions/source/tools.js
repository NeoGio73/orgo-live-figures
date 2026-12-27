  // ================= Chapter 17, Sections 17.6–17.8 =================
  function svgMol(svg, scale, name) {
    var w = el("span", "mol"); w.innerHTML = svg;
    var s = w.querySelector("svg");
    if (s && scale) { var vb = s.getAttribute("viewBox").split(/\s+/).map(Number); s.style.width = Math.round(vb[2] * scale) + "px"; s.style.height = Math.round(vb[3] * scale) + "px"; }
    if (name) w.appendChild(el("span", "nm", name));
    return w;
  }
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
      STEPS[i].d.forEach(function (x) { if (typeof x === "string") row.appendChild(el("span", "arrowtxt", x)); else row.appendChild(svgMol(x[0].svg, x[2] || 0.9, x[1] === undefined ? x[0].name : x[1])); });
      say.innerHTML = STEPS[i].t; back.disabled = i === 0; next.disabled = i === STEPS.length - 1; lab.textContent = "Step " + (i + 1) + " of " + STEPS.length;
    }
    back.addEventListener("click", function () { if (i > 0) { i--; draw(); } });
    next.addEventListener("click", function () { if (i < STEPS.length - 1) { i++; draw(); } });
    draw();
    return box;
  }
  var FC = function (s) { return '<span class="fc">' + s + "</span>"; };

  // ---------- 1. alcohol → alkyl halide or tosylate: which reagent for which alcohol? ----------
  var HR = [["hx", "HCl or HBr, 0 °C"], ["socl2", "SOCl₂ (pyridine)"], ["pbr3", "PBr₃"], ["tscl", "p-TosCl, pyridine"]];
  var HA = [["prim", "1-butanol (1°)", "1°"], ["sec", "2-butanol (2°)", "2°"], ["tbu", "tert-butyl alcohol (3°)", "3°"]];
  function halideTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Turning –OH into a leaving group: which reagent for which alcohol?"));
    var ins = el("div", "ins"), ins2 = el("div", "ins"), row = el("div", "mols"), say = el("p", "out"), note = el("p", "simpl");
    var cur = { a: "tbu", r: "hx" };
    HA.forEach(function (a) { var b = el("button", "chip", a[1]); b.setAttribute("data-a", a[0]); b.addEventListener("click", function () { cur.a = a[0]; go(); }); ins.appendChild(b); });
    HR.forEach(function (r) { var b = el("button", "chip", r[1]); b.setAttribute("data-r", r[0]); b.addEventListener("click", function () { cur.r = r[0]; go(); }); ins2.appendChild(b); });
    box.appendChild(el("p", "lab", "Alcohol:")); box.appendChild(ins); box.appendChild(el("p", "lab", "Reagent:")); box.appendChild(ins2); box.appendChild(row); box.appendChild(say); box.appendChild(note);
    note.textContent = "Rules from Section 17.6. Tertiary alcohols react with HX by S_N1; primary and secondary alcohols are best converted with SOCl₂ or PBr₃ (S_N2) or into tosylates. –OH itself is too poor a leaving group (hydroxide) for an S_N2 reaction.".replace(/S_N/g, "S\u2099");
    function go() {
      each(ins.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-a") === cur.a)); });
      each(ins2.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-r") === cur.r)); });
      var H = S.hal, a = cur.a, r = cur.r, cls = HA.filter(function (x) { return x[0] === a; })[0][2];
      row.innerHTML = ""; row.appendChild(svgMol(H[a].svg, 0.9, H[a].name)); row.appendChild(el("span", "arrowtxt", HR.filter(function (x) { return x[0] === r; })[0][1] + " →"));
      var prod = null, t = "";
      if (r === "hx") {
        if (cls === "3°") { prod = H.tbucl; t = "<b>S<sub>N</sub>1.</b> Acid protonates the –OH, water leaves to give a stable tertiary carbocation, and halide ion adds. Fast even at 0 °C. (HBr gives 2-bromo-2-methylpropane the same way.)"; }
        else { t = "<b>Slow.</b> Primary and secondary alcohols are much more resistant to HX: their carbocations are much less stable. Heating a primary alcohol with HBr does work, but SOCl₂ or PBr₃ is milder and avoids rearrangements."; }
      } else if (r === "socl2" || r === "pbr3") {
        if (cls === "3°") t = "<b>Not the method of choice.</b> These reagents work by backside (S<sub>N</sub>2) attack, which is blocked at a tertiary carbon. Use HCl or HBr, which react by S<sub>N</sub>1.";
        else { prod = r === "socl2" ? H[a + "cl"] : H[a + "br"]; t = "<b>S<sub>N</sub>2.</b> The –OH is first converted into a good leaving group, a " + (r === "socl2" ? "chlorosulfite (–OSOCl)" : "dibromophosphite (–OPBr₂)") + ", which " + (r === "socl2" ? "chloride" : "bromide") + " ion then displaces from the back side. At a chirality center this <b>inverts</b> the configuration."; }
      } else {
        prod = H[a + "ts"]; t = "<b>A tosylate (ROTos).</b> Only the O–H bond breaks; the C–O bond stays intact, so the configuration of the carbon is <b>unchanged</b>. Tosylates behave like alkyl halides in S<sub>N</sub>1 and S<sub>N</sub>2 reactions." + (cls === "3°" ? " (A tertiary tosylate, like a tertiary halide, then reacts by S<sub>N</sub>1 or E1, not S<sub>N</sub>2.)" : "");
      }
      if (prod) row.appendChild(svgMol(prod.svg, 0.9, prod.name)); else row.appendChild(el("span", "arrowtxt", "✗"));
      say.innerHTML = t;
    }
    go();
    return box;
  }

  // ---------- 2. Figure 17.6: (R)-2-octanol two ways ----------
  function octTool() {
    var O = S.oct;
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Figure 17.6: same start, opposite products"));
    var ins = el("div", "ins"), row = el("div", "mols"), say = el("p", "out"), note = el("p", "simpl");
    [["hal", "via the bromide (PBr₃, then NaOEt)"], ["ts", "via the tosylate (TosCl, then NaOEt)"]].forEach(function (r) { var b = el("button", "chip", r[1]); b.setAttribute("data-r", r[0]); b.addEventListener("click", function () { go(r[0]); }); ins.appendChild(b); });
    box.appendChild(ins); box.appendChild(row); box.appendChild(say); box.appendChild(note);
    note.textContent = "R/S labels computed with RDKit's CIP labeler for each drawn structure and checked against the textbook's.";
    function go(k) {
      each(ins.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-r") === k)); });
      row.innerHTML = "";
      var seq = k === "hal" ? [[O.alc], "PBr₃ (S<sub>N</sub>2, inversion) →", [O.br], "CH₃CH₂O" + FC("−") + " Na" + FC("+") + " (S<sub>N</sub>2, inversion) →", [O.ether1]]
                            : [[O.alc], "p-TosCl, pyridine (retention) →", [O.ots], "CH₃CH₂O" + FC("−") + " Na" + FC("+") + " (S<sub>N</sub>2, inversion) →", [O.ether2]];
      seq.forEach(function (x) { if (typeof x === "string") row.appendChild(el("span", "arrowtxt", x)); else row.appendChild(svgMol(x[0].svg, 0.85, x[0].name)); });
      say.innerHTML = k === "hal" ? "<b>Two inversions = same configuration as the start.</b> Making the bromide with PBr₃ is an S<sub>N</sub>2 reaction (inversion: R → S), and the ethoxide substitution is another (S → R). The ether has the same stereochemistry as the starting alcohol."
        : "<b>One inversion = opposite configuration.</b> Making the tosylate breaks only the O–H bond, so the carbon keeps its configuration (R). Only the final S<sub>N</sub>2 step inverts it: the ether is S, opposite to the starting alcohol. That control is a main reason to use tosylates.";
    }
    go("hal");
    return box;
  }

  // ---------- 3. dehydration: which alkene? ----------
  function dehydTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Dehydration: predict the alkene"));
    var ins = el("div", "ins"), ins2 = el("div", "ins"), row = el("div", "mols"), say = el("p", "out"), note = el("p", "simpl");
    var cur = { i: 1, r: "acid" };
    S.deh.forEach(function (d, i) { var b = el("button", "chip", d.name + " (" + d.kind + ")"); b.setAttribute("data-i", i); b.addEventListener("click", function () { cur.i = i; go(); }); ins.appendChild(b); });
    [["acid", "H₃O⁺, THF, warm (E1)"], ["pocl3", "POCl₃, pyridine, 0 °C (E2)"]].forEach(function (r) { var b = el("button", "chip", r[1]); b.setAttribute("data-r", r[0]); b.addEventListener("click", function () { cur.r = r[0]; go(); }); ins2.appendChild(b); });
    box.appendChild(el("p", "lab", "Alcohol:")); box.appendChild(ins); box.appendChild(el("p", "lab", "Conditions:")); box.appendChild(ins2); box.appendChild(row); box.appendChild(say); box.appendChild(note);
    note.textContent = "Every alkene shown is one the alcohol can form by losing –OH and an H from a neighboring carbon, generated and drawn with RDKit; the major product is the one with the most carbons on the double bond (Zaitsev's rule). Conditions and yields from Section 17.6.";
    function go() {
      each(ins.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(Number(b.getAttribute("data-i")) === cur.i)); });
      each(ins2.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-r") === cur.r)); });
      var d = S.deh[cur.i];
      row.innerHTML = ""; row.appendChild(svgMol(d.svg, 0.9, d.name)); row.appendChild(el("span", "arrowtxt", (cur.r === "acid" ? "H₃O⁺" : "POCl₃, pyridine") + " →"));
      if (cur.r === "acid" && d.kind === "2°") { row.appendChild(el("span", "arrowtxt", "⚠ harsh conditions")); }
      d.products.forEach(function (p, j) { if (j) row.appendChild(el("span", "arrowtxt", "+")); row.appendChild(svgMol(p.svg, 0.9, p.name + "<br>" + (p.major ? "<b>major</b>" : "minor") + " (" + p.nsub + " C on C=C)")); });
      var yields = { "1-methylcyclohexanol|acid": " The textbook gives 91% (H₃O⁺, THF, 50 °C).", "1-methylcyclohexanol|pocl3": " The textbook gives 96% (0 °C).", "2-methyl-2-butanol|acid": " (25 °C in the textbook.)" };
      say.innerHTML = (cur.r === "acid" ? (d.kind === "3°" ? "<b>E1.</b> Acid protonates the –OH, water leaves to give a tertiary carbocation, and a neighboring C–H loses its proton." : "<b>E1, but only under severe conditions</b> (75% H₂SO₄, 100 °C) for a secondary alcohol; sensitive molecules don't survive. POCl₃ is the gentler choice.")
        : "<b>E2.</b> POCl₃ converts –OH into a dichlorophosphate (–OPOCl₂), a good leaving group; pyridine, the solvent, removes a neighboring H as the leaving group departs. Works for 2° and 3° alcohols at 0 °C, under basic conditions.") +
        (d.products.length > 1 ? " The more substituted alkene is the major product (Zaitsev's rule)." : "") + (yields[d.name + "|" + cur.r] || "");
    }
    go();
    return box;
  }

  // ---------- 4. E1 and E2 mechanisms (Figures 17.7 and 17.8) ----------
  function e1Tool() {
    var E = S.e1;
    return stepper("Figure 17.7: acid-catalyzed dehydration (E1), step by step", [
      { d: [[E.alc], "+ H₃O⁺ ⇌", [E.oxon]], t: "<b>Step 1.</b> Two electrons on the –OH oxygen grab a proton from acid: the protonated alcohol (an oxonium ion, charge circled). Water, not hydroxide, will now be the leaving group." },
      { d: [[E.oxon], "→", [E.cat], "+ H₂O"], t: "<b>Step 2.</b> The C–O bond breaks and water leaves, giving a <b>tertiary carbocation</b>. This slow, unimolecular step is why the reaction is E1, and why tertiary alcohols react fastest." },
      { d: [[E.cat], "+ H₂O →", [E.alk], "+ H₃O⁺"], t: "<b>Step 3.</b> Water removes a proton from a neighboring carbon; its C–H electrons form the C=C bond. H₃O⁺ is regenerated, so the acid is a catalyst. Removing the H from the ring CH₂ gives the more substituted alkene." }
    ]);
  }
  function e2Tool() {
    var E = S.e2;
    return stepper("Figure 17.8: dehydration with POCl₃ in pyridine (E2)", [
      { d: [[E.alc], "+ POCl₃ →", [E.dcp], "+ HCl"], t: "<b>Step 1.</b> The –OH oxygen attacks phosphorus and a chloride leaves: the alcohol becomes a <b>dichlorophosphate</b>, –OPOCl₂, a good leaving group (hydroxide is a poor one)." },
      { d: [[E.dcp], "+ pyridine →", [E.alk]], t: "<b>Step 2.</b> In one step, pyridine removes a neighboring H, the C=C bond forms, and the dichlorophosphate leaves: an <b>E2</b> elimination, under basic conditions at 0 °C." }
    ]);
  }

  // ---------- 5. oxidation ----------
  var OXR = [["dmp", "Dess–Martin periodinane, CH₂Cl₂"], ["cro3", "CrO₃, H₃O⁺, acetone"], ["dichrom", "Na₂Cr₂O₇, H₂O, CH₃CO₂H"]];
  function oxTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Oxidation: what does each alcohol give?"));
    var ins = el("div", "ins"), ins2 = el("div", "ins"), row = el("div", "mols"), say = el("p", "out"), note = el("p", "simpl");
    var cur = { k: "geraniol", r: "dmp" };
    Object.keys(S.ox).forEach(function (k) { var b = el("button", "chip", S.ox[k].sub.name + " (" + S.ox[k].cls + ")"); b.setAttribute("data-k", k); b.addEventListener("click", function () { cur.k = k; go(); }); ins.appendChild(b); });
    OXR.forEach(function (r) { var b = el("button", "chip", r[1]); b.setAttribute("data-r", r[0]); b.addEventListener("click", function () { cur.r = r[0]; go(); }); ins2.appendChild(b); });
    box.appendChild(el("p", "lab", "Alcohol:")); box.appendChild(ins); box.appendChild(el("p", "lab", "Oxidizing agent:")); box.appendChild(ins2); box.appendChild(row); box.appendChild(say); box.appendChild(note);
    note.textContent = "Rules and yields from Section 17.7: Dess–Martin periodinane stops at the aldehyde; chromium(VI) in aqueous acid takes a primary alcohol on to the carboxylic acid, through the aldehyde, which is further oxidized too fast to isolate; secondary alcohols give ketones with any of these reagents; tertiary alcohols don't react. Chromium reagents are rarely used today because of their toxicity.";
    function go() {
      each(ins.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-k") === cur.k)); });
      each(ins2.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-r") === cur.r)); });
      var e = S.ox[cur.k], p = e.cls === "1°" ? (cur.r === "dmp" ? e.ald : e.acid) : e.cls === "2°" ? e.ket : null;
      row.innerHTML = ""; row.appendChild(svgMol(e.sub.svg, 0.85, e.sub.name)); row.appendChild(el("span", "arrowtxt", OXR.filter(function (x) { return x[0] === cur.r; })[0][1] + " →"));
      if (p) row.appendChild(svgMol(p.svg, 0.85, p.name)); else row.appendChild(el("span", "arrowtxt", "✗ no reaction"));
      var Y = { "geraniol|dmp": " (84% in the textbook.)", "decanol|cro3": " (93% in the textbook.)", "tbch|dichrom": " (91% in the textbook.)" };
      say.innerHTML = (e.cls === "1°" ? (cur.r === "dmp" ? "A primary alcohol stops at the <b>aldehyde</b> with Dess–Martin periodinane; the C=C bonds of geraniol are untouched." : "In aqueous acid, chromium(VI) oxidizes a primary alcohol all the way to a <b>carboxylic acid</b>; the aldehyde formed first is oxidized further before it can be isolated.")
        : e.cls === "2°" ? "A secondary alcohol gives a <b>ketone</b>, whatever the reagent." : "A tertiary alcohol has <b>no hydrogen</b> on the carbon bearing –OH, so it can't lose the C–H needed to form a C=O: no reaction.") + (Y[cur.k + "|" + cur.r] || "") +
        (p ? " Each oxidation is E2-like: the alcohol first bonds to the reagent's iodine or chromium, then a base removes the C–H as the reduced metal or iodine leaves." : "");
    }
    go();
    return box;
  }

  // ---------- 6. protecting an alcohol (Figure 17.10) ----------
  function protTool() {
    var P = S.prot;
    return stepper("Figure 17.10: a TMS-protected alcohol in a Grignard reaction", [
      { d: [[P.start], "+ Mg →", "✗"], t: "<b>The problem.</b> 3-Bromo-1-propanol can't be turned into a Grignard reagent: its acidic –OH hydrogen would protonate the C–Mg carbon as soon as it formed." },
      { d: [[P.start], "+ (CH₃)₃SiCl, (CH₃CH₂)₃N →", [P.tms]], t: "<b>1. Protect.</b> Chlorotrimethylsilane and triethylamine turn the –OH into a trimethylsilyl (TMS) ether. The alkoxide attacks silicon in an S<sub>N</sub>2-like step; triethylamine removes the HCl." },
      { d: [[P.tmscl, "(CH₃)₃SiCl: Si–C bonds about 1.87 Å"], "vs.", [P.tbucl, "(CH₃)₃CCl: C–C bonds about 1.54 Å"]], t: "<b>Why S<sub>N</sub>2 at a tertiary center works here.</b> Silicon is a third-row atom: its bonds are longer, so its three methyl groups crowd the back side much less than in tert-butyl chloride. (Bond lengths: standard values.)" },
      { d: [[P.tms], "+ Mg, ether →", [P.grig]], t: "<b>2. Form the Grignard reagent.</b> The TMS ether has no acidic hydrogen and doesn't react with Grignard reagents, oxidizing agents or reducing agents." },
      { d: [[P.grig], "+", [P.ald], "→ then H₃O⁺ →", [P.add, "addition product"]], t: "<b>3. Do the reaction.</b> The Grignard reagent adds to acetaldehyde; workup gives a new secondary alcohol." },
      { d: [[P.add, "addition product"], "H₃O⁺ (or F" + FC("−") + ") →", [P.diol]], t: "<b>4. Deprotect.</b> Aqueous acid (or fluoride ion, often as tetrabutylammonium fluoride) removes the TMS group, giving back the alcohol: pentane-1,4-diol. TBS (tert-butyldimethylsilyl) ethers are used the same way." }
    ]);
  }

  var TOOLS = { halide: halideTool, oct: octTool, dehyd: dehydTool, e1: e1Tool, e2: e2Tool, ox: oxTool, prot: protTool };

  // ---------------- practice problems (new each time) ----------------
  function makeProblem(kind) {
    var P = { kind: kind };
    if (kind === "halide") {
      var Q = pick([
        ["Best way to turn 1-butanol into 1-bromobutane:", ["PBr₃", "HBr at 0 °C", "p-TosCl, pyridine", "POCl₃, pyridine"], 0, "Primary alcohols are converted by PBr₃ (S_N2)."],
        ["Best way to turn tert-butyl alcohol into 2-chloro-2-methylpropane:", ["HCl at 0 °C", "SOCl₂", "PBr₃", "p-TosCl, pyridine"], 0, "Tertiary alcohols react with HX by S_N1."],
        ["Best way to turn 2-butanol into 2-chlorobutane:", ["SOCl₂", "HCl at 0 °C", "POCl₃, pyridine", "CrO₃, H₃O⁺"], 0, "Secondary alcohols resist HX; SOCl₂ works by S_N2."],
        ["Making a tosylate from a chiral alcohol:", ["keeps the configuration of the carbon", "inverts the carbon", "racemizes the carbon", "removes the chirality center"], 0, "Only the O–H bond breaks."],
        ["Why can't an alcohol undergo S_N2 directly with Br⁻?", ["hydroxide is a poor leaving group", "bromide is a poor nucleophile", "alcohols are too acidic", "the C–O bond is too weak"], 0, "–OH must first be converted into a better leaving group."]
      ]);
      var idx = shuffle([0, 1, 2, 3]);
      P.q = Q[0].replace(/S_N/g, "S<sub>N</sub>"); P.options = idx.map(function (i) { return Q[1][i]; }); P.a = idx.indexOf(Q[2]);
      P.why = idx.map(function (i) { return i === Q[2] ? "" : Q[3].replace(/S_N/g, "SN"); }); P.steps = Q[3].replace(/S_N/g, "SN");
    } else if (kind === "stereo") {
      var Q2 = pick([
        ["(R)-2-Octanol + PBr₃ gives:", ["(S)-2-bromooctane", "(R)-2-bromooctane", "racemic 2-bromooctane", "2-octene"], 0, "PBr₃ reacts by S_N2: inversion."],
        ["(R)-2-Octanol → PBr₃ → NaOEt gives the ether with configuration:", ["R (two inversions)", "S", "racemic", "no stereochemistry"], 0, "Two S_N2 steps: R → S → R."],
        ["(R)-2-Octanol → p-TosCl → NaOEt gives the ether with configuration:", ["S (one inversion)", "R", "racemic", "no stereochemistry"], 0, "Tosylation keeps R; the S_N2 step inverts it to S."],
        ["(R)-2-Octanol + p-TosCl, pyridine gives a tosylate that is:", ["R (retention)", "S (inversion)", "racemic", "achiral"], 0, "The C–O bond is not broken."]
      ]);
      var idx2 = shuffle([0, 1, 2, 3]);
      P.q = Q2[0]; P.figure = S.oct.alc.svg; P.options = idx2.map(function (i) { return Q2[1][i]; }); P.a = idx2.indexOf(Q2[2]);
      P.why = idx2.map(function (i) { return i === Q2[2] ? "" : Q2[3].replace(/S_N/g, "SN"); }); P.steps = Q2[3].replace(/S_N/g, "SN");
    } else if (kind === "dehyd") {
      var d = pick(S.deh.filter(function (x) { return x.products.length > 1; })), right = d.products.filter(function (p) { return p.major; })[0].name;
      var pool = []; S.deh.forEach(function (x) { x.products.forEach(function (p) { if (pool.indexOf(p.name) < 0) pool.push(p.name); }); });
      var o3 = shuffle([right].concat(shuffle(pool.filter(function (x) { return x !== right; })).slice(0, 3)));
      P.q = "Major product of dehydrating <b>" + d.name + "</b> with H₃O⁺?"; P.figure = d.svg; P.options = o3; P.a = o3.indexOf(right);
      P.why = o3.map(function (o) { return o === right ? "" : "Zaitsev's rule: the alkene with more carbons on the C=C is major (and the product must come from this alcohol)."; });
      P.steps = d.name + " → " + right + " (major, Zaitsev).";
    } else if (kind === "oxid") {
      var ks = Object.keys(S.ox), k = pick(ks), e = S.ox[k], r = pick(OXR), p = e.cls === "1°" ? (r[0] === "dmp" ? e.ald : e.acid) : e.cls === "2°" ? e.ket : null;
      var right4 = p ? p.name : "no reaction", pool4 = ["no reaction"];
      ks.forEach(function (x) { ["ald", "acid", "ket"].forEach(function (y) { if (S.ox[x][y] && pool4.indexOf(S.ox[x][y].name) < 0) pool4.push(S.ox[x][y].name); }); });
      var o4 = shuffle([right4].concat(shuffle(pool4.filter(function (x) { return x !== right4; })).slice(0, 3)));
      P.q = "<b>" + e.sub.name + "</b> + <b>" + r[1] + "</b> gives:"; P.figure = e.sub.svg; P.options = o4; P.a = o4.indexOf(right4);
      P.why = o4.map(function (o) { return o === right4 ? "" : "1° → aldehyde (Dess–Martin) or acid (Cr(VI), aqueous acid); 2° → ketone; 3° → no reaction."; });
      P.steps = e.sub.name + " (" + e.cls + ") → " + right4 + ".";
    }
    return P;
  }
  window.__page = { makeProblem: makeProblem };
