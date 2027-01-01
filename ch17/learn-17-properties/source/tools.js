  // ================= Chapter 17, Sections 17.1–17.3 =================
  function svgMol(svg, scale, name) {
    var w = el("span", "mol"); w.innerHTML = svg;
    var s = w.querySelector("svg");
    if (s && scale) { var vb = s.getAttribute("viewBox").split(/\s+/).map(Number); s.style.width = Math.round(vb[2] * scale) + "px"; s.style.height = Math.round(vb[3] * scale) + "px"; }
    if (name) w.appendChild(el("span", "nm", name));
    return w;
  }
  function sup(x) { return String(x).replace(/−/g, "⁻"); }
  function fmtK(pKa) {   // Ka = 10^-pKa, as "1.3 × 10<sup>−16</sup> M"
    var e = Math.floor(-pKa), m = Math.pow(10, -pKa - e);
    if (m >= 9.995) { m /= 10; e += 1; }
    return m.toFixed(1) + " × 10<sup>" + String(e).replace("-", "−") + "</sup> M";
  }
  var KIND = { "1°": "primary (1°)", "2°": "secondary (2°)", "3°": "tertiary (3°)", "phenol": "a phenol", "methanol": "methanol" };

  // ---------- 1. naming and classifying ----------
  function namesTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Classify and name: primary, secondary, tertiary, or phenol?"));
    var ins = el("div", "ins"), row = el("div", "mols"), ask = el("div", "ins"), say = el("p", "out"), note = el("p", "simpl");
    S.names.forEach(function (e, i) { var b = el("button", "chip", e.common || e.old); b.setAttribute("data-i", i); b.addEventListener("click", function () { go(i); }); ins.appendChild(b); });
    box.appendChild(ins); box.appendChild(row); box.appendChild(el("p", "lab", "What kind of alcohol is it? (For two or more –OH groups, pick the kind of the first one you see.)")); box.appendChild(ask); box.appendChild(say); box.appendChild(note);
    note.textContent = "The shaded carbon is the one bonded to –OH. Its classification counts the carbons attached to it; an –OH on an aromatic ring makes a phenol. Names from Section 17.1: the older style puts the locant before the parent (2-methyl-2-pentanol), the newer IUPAC style just before the suffix (2-methylpentan-2-ol).";
    var cur = 0;
    function go(i) {
      cur = i; var e = S.names[i];
      each(ins.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(Number(b.getAttribute("data-i")) === i)); });
      row.innerHTML = ""; row.appendChild(svgMol(e.svg, 1, ""));
      ask.innerHTML = ""; say.innerHTML = "";
      ["1°", "2°", "3°", "phenol"].forEach(function (k) {
        var b = el("button", "btn ghost", KIND[k]);
        b.addEventListener("click", function () {
          var ok = e.kinds.indexOf(k) >= 0;
          var mix = e.kinds.filter(function (x, j) { return e.kinds.indexOf(x) === j; });
          say.innerHTML = (ok ? "<b>Yes.</b> " : "<b>Not quite.</b> ") + "Each –OH here is " + mix.map(function (x) { return KIND[x]; }).join(" or ") + "." +
            "<br>Name: <b>" + e.old + "</b>" + (e.new !== e.old ? " (newer IUPAC: <b>" + e.new + "</b>)" : "") + (e.common ? "; common name <b>" + e.common + "</b>" : "") + ". Formula " + e.formula.replace(/(\d)/g, "<sub>$1</sub>") + ".";
        });
        ask.appendChild(b);
      });
    }
    go(0);
    return box;
  }

  // ---------- 2. hydrogen bonding and boiling points ----------
  function bpTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Same size, very different boiling points"));
    var D = [["1-propanol", "CH₃CH₂CH₂OH", 60, 97, "hydrogen bonds"], ["chloroethane", "CH₃CH₂Cl", 65, 12.5, "dipole–dipole only"], ["butane", "CH₃CH₂CH₂CH₃", 58, -0.5, "dispersion only"]];
    var W = 640, H = 190, x0 = 170, sc = 2.4, s = "";
    s += '<line x1="' + (x0 + 30) + '" y1="20" x2="' + (x0 + 30) + '" y2="' + (H - 30) + '" stroke="currentColor" opacity=".4"/>';
    D.forEach(function (d, i) {
      var y = 26 + i * 48, w = d[3] * sc;
      s += '<text x="' + (x0 + 20) + '" y="' + (y + 16) + '" text-anchor="end" style="font:600 13px var(--font-ui)">' + d[0] + '</text><text x="' + (x0 + 20) + '" y="' + (y + 32) + '" text-anchor="end" style="font:12px var(--font-ui);fill:var(--muted)">' + d[1] + ", " + d[2] + " g/mol</text>";
      s += '<rect x="' + (w < 0 ? x0 + 30 + w : x0 + 30) + '" y="' + (y + 4) + '" width="' + Math.max(Math.abs(w), 2) + '" height="24" rx="3" style="fill:' + (i === 0 ? "var(--accent)" : "var(--muted)") + ';opacity:' + (i === 0 ? 0.9 : 0.45) + '"/>';
      s += '<text x="' + (x0 + 36 + Math.max(w, 0)) + '" y="' + (y + 21) + '" style="font:13px var(--font-ui)">' + (d[3] < 0 ? "−" : "") + Math.abs(d[3]) + " °C, " + d[4] + "</text>";
    });
    s += '<text x="' + (x0 + 30) + '" y="' + (H - 10) + '" text-anchor="middle" style="font:11px var(--font-ui);fill:var(--muted)">0 °C</text>';
    var fig = el("div", "mols"); fig.innerHTML = '<svg viewBox="0 0 ' + W + " " + H + '" style="width:' + W + 'px;max-width:100%;color:var(--ink)" role="img" aria-label="Boiling points: 1-propanol 97 °C, chloroethane 12.5 °C, butane −0.5 °C">' + s + "</svg>";
    box.appendChild(fig);
    box.appendChild(el("p", "out", "All three have nearly the same molar mass, yet 1-propanol boils about 85 °C higher than chloroethane and almost 100 °C higher than butane. To boil, a molecule has to break free of its neighbors; in an alcohol that means breaking <b>hydrogen bonds</b> between the δ+ –OH hydrogen of one molecule and a lone pair on the oxygen of another."));
    var b = el("button", "btn ghost", "Show methanol's charge map in the 3D figure");
    b.addEventListener("click", function () { showInFigure("MeOH", "p2"); });
    box.appendChild(b);
    box.appendChild(el("p", "simpl", "Boiling points and molar masses from Section 17.2."));
    return box;
  }

  // ---------- 3. Table 17.1 as a pKa scale ----------
  function pkaTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Table 17.1 on a pKa scale: pick two to compare"));
    var A = S.acids.slice().concat([{ key: "pHBA", pKa: S.extra.pHBA.pKa, acid: S.extra.pHBA, extra: true }, { key: "pf", pKa: S.extra.pfTBuOH.pKa, acid: S.extra.pfTBuOH, extra: true }]);
    A.sort(function (a, b) { return b.pKa - a.pKa; });
    var sel = ["EtOH", "TFE"], scale = el("div", "mols"), row = el("div", "mols"), say = el("p", "out"), note = el("p", "simpl");
    box.appendChild(scale); box.appendChild(row); box.appendChild(say); box.appendChild(note);
    note.innerHTML = "p<i>K</i><sub>a</sub> values from Table 17.1 (and, marked *, two more from the text of Section 17.2). A smaller p<i>K</i><sub>a</sub> means a stronger acid; each unit is a factor of 10 in <i>K</i><sub>a</sub>. Tap a compound to select it (the last two you tap are compared).";
    function draw() {
      var W = 640, H = 150, L0 = 30, R0 = 610, lo = 4, hi = 19, X = function (p) { return R0 - (p - lo) / (hi - lo) * (R0 - L0); }, s = "";
      s += '<line x1="' + L0 + '" y1="70" x2="' + R0 + '" y2="70" stroke="currentColor" stroke-width="1.5"/>';
      for (var p = 5; p <= 18; p++) s += '<line x1="' + X(p) + '" y1="66" x2="' + X(p) + '" y2="74" stroke="currentColor"/><text x="' + X(p) + '" y="88" text-anchor="middle" style="font:11px var(--font-num);fill:var(--muted)">' + p + "</text>";
      s += '<text x="' + L0 + '" y="108" style="font:12px var(--font-ui);fill:var(--muted)">← weaker acid</text><text x="' + R0 + '" y="108" text-anchor="end" style="font:12px var(--font-ui);fill:var(--muted)">stronger acid →</text><text x="' + ((L0 + R0) / 2) + '" y="108" text-anchor="middle" style="font:12px var(--font-ui);fill:var(--muted)">pKa</text>';
      var used = [];
      A.forEach(function (a, i) {
        var x = X(a.pKa), lvl = 0; while (used.some(function (u) { return u[1] === lvl && Math.abs(u[0] - x) < 52; })) lvl++; used.push([x, lvl]);
        var y = lvl % 2 ? 128 - (lvl - 1) * 0 + 6 : 58 - lvl * 9, on = sel.indexOf(a.key) >= 0, above = !(lvl % 2);
        var ty = above ? 52 - Math.floor(lvl / 2) * 14 : 124 + Math.floor(lvl / 2) * 14;
        s += '<g class="pk" data-k="' + a.key + '" tabindex="0" role="button" aria-label="' + a.acid.name + ", pKa " + a.pKa + '" style="cursor:pointer">';
        s += '<circle cx="' + x + '" cy="70" r="' + (on ? 6 : 4.5) + '" style="fill:' + (on ? "var(--accent)" : "var(--muted)") + '"/>';
        s += '<line x1="' + x + '" y1="' + (above ? 64 : 76) + '" x2="' + x + '" y2="' + (above ? ty + 4 : ty - 11) + '" stroke="currentColor" opacity=".25"/>';
        s += '<text x="' + x + '" y="' + ty + '" text-anchor="middle" style="font:' + (on ? 600 : 400) + " 11.5px var(--font-ui);fill:" + (on ? "var(--accent)" : "var(--ink)") + '">' + shortName(a) + (a.extra ? "*" : "") + "</text></g>";
      });
      scale.innerHTML = '<svg viewBox="0 0 ' + W + " " + (H + 12) + '" style="width:' + W + 'px;max-width:100%;color:var(--ink)">' + s + "</svg>";
      each(scale.querySelectorAll(".pk"), function (g) {
        function hit() { var k = g.getAttribute("data-k"); if (sel[1] === k) return; sel = [sel[1], k]; draw(); }
        g.addEventListener("click", hit); g.addEventListener("keydown", function (ev) { if (ev.key === "Enter" || ev.key === " ") { ev.preventDefault(); hit(); } });
      });
      var a = A.filter(function (x) { return x.key === sel[0]; })[0], b = A.filter(function (x) { return x.key === sel[1]; })[0];
      row.innerHTML = "";
      [a, b].forEach(function (x, i) {
        if (i) row.appendChild(el("span", "arrowtxt", "vs."));
        row.appendChild(svgMol(x.acid.svg, 0.9, x.acid.name + "<br>p<i>K</i><sub>a</sub> " + x.pKa + ", <i>K</i><sub>a</sub> = " + fmtK(x.pKa)));
      });
      var s1 = a.pKa < b.pKa ? a : b, w1 = a.pKa < b.pKa ? b : a, f = Math.pow(10, Math.abs(a.pKa - b.pKa));
      say.innerHTML = a.key === b.key ? "Pick a second compound." : "<b>" + s1.acid.name + "</b> is the stronger acid, by about <b>" + (f >= 100 ? Math.round(f / Math.pow(10, Math.floor(Math.log10(f)) - 1)) * Math.pow(10, Math.floor(Math.log10(f)) - 1) : f.toFixed(f < 10 ? 1 : 0)).toLocaleString("en-US") + " times</b> in <i>K</i><sub>a</sub> (10 raised to the difference in p<i>K</i><sub>a</sub>, " + Math.abs(a.pKa - b.pKa).toFixed(2) + ")." + why(s1, w1);
    }
    function shortName(a) { return { tBuOH: "t-BuOH", EtOH: "EtOH", H2O: "H₂O", MeOH: "MeOH", TFE: "CF₃CH₂OH", pNH2: "p-NH₂", MeSH: "CH₃SH", pMe: "p-CH₃", PhOH: "phenol", pCl: "p-Cl", pNO2: "p-NO₂", pHBA: "p-CHO", pf: "(CF₃)₃COH" }[a.key] || a.acid.name; }
    function why(s1, w1) {
      var ph = function (k) { return ["pNH2", "pMe", "PhOH", "pCl", "pNO2", "pHBA"].indexOf(k) >= 0; }, al = function (k) { return ["tBuOH", "EtOH", "MeOH", "TFE", "pf", "H2O"].indexOf(k) >= 0; };
      if (ph(s1.key) && al(w1.key)) return " A phenoxide ion is stabilized by resonance: its negative charge spreads onto the ring.";
      if (s1.key === "MeSH") return " Thiols are more acidic than alcohols: the larger sulfur atom holds the negative charge of the thiolate over a bigger volume.";
      if ((s1.key === "TFE" || s1.key === "pf") && al(w1.key)) return " The electronegative fluorines pull electron density away inductively and stabilize the alkoxide.";
      if (s1.key === "MeOH" && w1.key === "tBuOH" || s1.key === "EtOH" && w1.key === "tBuOH") return " The small methoxide or ethoxide ion is easily solvated by water; the bulky tert-butoxide ion is not, so it is less stable.";
      if (ph(s1.key) && ph(w1.key)) return " Electron-withdrawing groups (–NO₂, –CHO, –Cl) stabilize the phenoxide and make the phenol more acidic; electron-donating groups (–CH₃, –NH₂) do the reverse.";
      return "";
    }
    draw();
    return box;
  }

  // ---------- 4. which bases deprotonate an alcohol or phenol? ----------
  var BASES = [
    ["NaHCO₃", "HCO₃⁻", "H₂CO₃", 6.37], ["Et₃N", "Et₃N", "Et₃NH⁺", 10.75], ["NaOH", "OH⁻", "H₂O", 15.74],
    ["NaH", "H⁻", "H₂", 35], ["NaNH₂", "NH₂⁻", "NH₃", 35], ["CH₃MgBr", "CH₃⁻ (as CH₃MgBr)", "CH₄", 60]
  ];
  function baseTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Which bases can deprotonate it?"));
    var ins = el("div", "ins"), ins2 = el("div", "ins"), say = el("div"), note = el("p", "simpl");
    var AC = [["EtOH", "ethanol"], ["tBuOH", "tert-butyl alcohol"], ["TFE", "2,2,2-trifluoroethanol"], ["PhOH", "phenol"], ["pNO2", "p-nitrophenol"]];
    var cur = { a: "EtOH", b: 2 };
    AC.forEach(function (a) { var b = el("button", "chip", a[1]); b.setAttribute("data-a", a[0]); b.addEventListener("click", function () { cur.a = a[0]; go(); }); ins.appendChild(b); });
    BASES.forEach(function (x, i) { var b = el("button", "chip", x[0]); b.setAttribute("data-b", i); b.addEventListener("click", function () { cur.b = i; go(); }); ins2.appendChild(b); });
    box.appendChild(el("p", "lab", "Acid:")); box.appendChild(ins); box.appendChild(el("p", "lab", "Base:")); box.appendChild(ins2); box.appendChild(say); box.appendChild(note);
    note.innerHTML = "An acid–base reaction favors the side with the weaker acid. K for ROH + B⁻ ⇌ RO⁻ + HB is 10 raised to [p<i>K</i><sub>a</sub>(HB) − p<i>K</i><sub>a</sub>(ROH)]. Alcohol and phenol values from Table 17.1; p<i>K</i><sub>a</sub> of H₂CO₃ (6.37) and Et₃NH⁺ (10.75) are standard values, and those of H₂ (about 35), NH₃ (35, Chapter 9) and CH₄ (about 60, Table 9.1) are approximate.";
    function go() {
      each(ins.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-a") === cur.a)); });
      each(ins2.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(Number(b.getAttribute("data-b")) === cur.b)); });
      var A = S.acids.filter(function (x) { return x.key === cur.a; })[0], B = BASES[cur.b], d = B[3] - A.pKa, K = Math.pow(10, d);
      var verdict = d > 2 ? "goes essentially to completion" : d > -2 ? "reaches an equilibrium with both sides present (only partly)" : "barely happens";
      var Kt = d >= 3 ? "about 10<sup>" + Math.round(d) + "</sup>" : d <= -3 ? "about 10<sup>−" + Math.round(-d) + "</sup>" : K.toPrecision(2);
      say.innerHTML = '<p class="out"><b>' + A.acid.name + "</b> (p<i>K</i><sub>a</sub> " + A.pKa + ") + <b>" + B[1] + "</b> → " + A.base.name + " + " + B[2] + " (p<i>K</i><sub>a</sub> " + (B[3] >= 35 ? "≈ " : "") + B[3] + ")<br>K = 10<sup>(" + B[3] + " − " + A.pKa + ")</sup> = " + Kt + ": the reaction <b>" + verdict + "</b>." +
        (cur.b === 2 && cur.a === "EtOH" ? " This is the textbook's point that alcohols react with NaOH \"only to a limited extent.\"" : "") +
        (cur.b === 2 && (cur.a === "PhOH" || cur.a === "pNO2") ? " So phenols dissolve in dilute aqueous NaOH and can be separated from neutral compounds by extraction, then recovered by adding acid." : "") +
        (cur.b === 0 && cur.a === "PhOH" ? " Bicarbonate is too weak a base for phenol (but strong enough for carboxylic acids, Chapter 20)." : "") + "</p>";
    }
    go();
    return box;
  }

  // ---------- 5. phenoxide resonance and substituent effects ----------
  function phenolTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Why phenols are acidic: follow the negative charge"));
    var ins = el("div", "ins"), row = el("div", "mols"), say = el("p", "out"), fig = el("div", "ins"), note = el("p", "simpl");
    var C = [["methoxide", "methoxide (from methanol, pKa 15.54)", "MeO"], ["phenoxide", "phenoxide (from phenol, pKa 9.89)", "PhO"], ["pnp", "p-nitrophenoxide (from p-nitrophenol, pKa 7.15)", "pNO2"]];
    C.forEach(function (c) { var b = el("button", "chip", c[1]); b.setAttribute("data-c", c[0]); b.addEventListener("click", function () { go(c); }); ins.appendChild(b); });
    box.appendChild(ins); box.appendChild(row); box.appendChild(say); box.appendChild(fig); box.appendChild(note);
    note.textContent = "Resonance forms drawn with RDKit; formal charges are circled. The 3D figure shows the same anions with their computed charge maps.";
    function go(c) {
      each(ins.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-c") === c[0])); });
      row.innerHTML = "";
      S.res[c[0]].forEach(function (e, i) { if (i) row.appendChild(el("span", "arrowtxt", "↔")); row.appendChild(svgMol(e.svg, 0.95, "")); });
      say.innerHTML = c[0] === "methoxide" ? "Methoxide has <b>no</b> other resonance forms: its negative charge stays on oxygen. That concentrated charge makes it a stronger base, and methanol a weaker acid (p<i>K</i><sub>a</sub> 15.54)."
        : c[0] === "phenoxide" ? "Phenoxide has <b>four</b> resonance forms: the negative charge can sit on oxygen or on the ortho and para carbons of the ring. Spreading the charge stabilizes the anion, so phenol is about a million times more acidic than an alcohol (p<i>K</i><sub>a</sub> 9.89)."
        : "In p-nitrophenoxide the charge can also move all the way onto the <b>oxygens of the nitro group</b> (last form). That extra delocalization is why p-nitrophenol (p<i>K</i><sub>a</sub> 7.15) is about 550 times more acidic than phenol. A meta nitro group can't take part in this resonance.";
      fig.innerHTML = "";
      var b = el("button", "btn ghost", "Show this anion's charge map in the 3D figure");
      b.addEventListener("click", function () { showInFigure(c[2], "p4"); });
      fig.appendChild(b);
    }
    go(C[1]);
    return box;
  }

  // ---------- 6. alcohols at the center (Figure 17.4) and the Section 17.3 review ----------
  var HUB = [
    ["alkene", "Alkene", "hydration: hydroboration–oxidation (non-Markovnikov, syn) or oxymercuration–demercuration (Markovnikov); OsO₄ gives a cis-1,2-diol (Sections 8.4–8.5, 8.7)", "dehydration: H₃O⁺ for 3° alcohols (E1), POCl₃ in pyridine for 2° and 3° (E2) (Section 17.6)"],
    ["halide", "Alkyl halide", "S<sub>N</sub>2 with OH⁻ (Chapter 11)", "HX for 3° (S<sub>N</sub>1); SOCl₂ or PBr₃ for 1° and 2° (S<sub>N</sub>2) (Section 17.6)"],
    ["aldehyde", "Aldehyde", "reduction (NaBH₄ or LiAlH₄) gives a 1° alcohol; Grignard addition gives a 2° alcohol (Sections 17.4–17.5)", "oxidation of a 1° alcohol (Dess–Martin periodinane) (Section 17.7)"],
    ["ketone", "Ketone", "reduction gives a 2° alcohol; Grignard addition gives a 3° alcohol (Sections 17.4–17.5)", "oxidation of a 2° alcohol (Section 17.7)"],
    ["acid", "Carboxylic acid", "reduction with LiAlH₄ gives a 1° alcohol (Section 17.4)", "oxidation of a 1° alcohol with CrO₃ in aqueous acid (Section 17.7)"],
    ["ester", "Ester", "LiAlH₄ gives 1° alcohols; two Grignard additions give a 3° alcohol (Sections 17.4–17.5)", "alcohol + carboxylic acid (acid catalyst) or acid chloride (Section 17.6)"],
    ["ether", "Ether", "acidic cleavage (Chapter 18)", "Williamson synthesis from an alkoxide (Chapter 18)"],
    ["epoxide", "Epoxide", "acid-catalyzed hydrolysis gives a trans-1,2-diol (Section 8.7)", "(from alkenes with a peroxyacid, Section 8.7)"]
  ];
  function hubTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Alcohols at the center: what can you make them from, and turn them into?"));
    var W = 600, H = 330, cx = 300, cy = 165, R = 128, s = "";
    s += '<g><circle cx="' + cx + '" cy="' + cy + '" r="44" style="fill:var(--accent);opacity:.12"/><text x="' + cx + '" y="' + (cy - 2) + '" text-anchor="middle" style="font:600 15px var(--font-ui)">alcohol</text><text x="' + cx + '" y="' + (cy + 16) + '" text-anchor="middle" style="font:13px var(--font-ui)">R–OH</text></g>';
    HUB.forEach(function (h, i) {
      var t = -Math.PI / 2 + i * 2 * Math.PI / HUB.length, x = cx + R * Math.cos(t) * 1.5, y = cy + R * Math.sin(t);
      var x1 = cx + 50 * Math.cos(t) * 1.3, y1 = cy + 50 * Math.sin(t), x2 = x - 40 * Math.cos(t), y2 = y - 22 * Math.sin(t);
      s += '<line x1="' + x1.toFixed(1) + '" y1="' + y1.toFixed(1) + '" x2="' + x2.toFixed(1) + '" y2="' + y2.toFixed(1) + '" stroke="currentColor" opacity=".35" stroke-width="1.5"/>';
      s += '<g class="hub" data-i="' + i + '" tabindex="0" role="button" aria-label="' + h[1] + '" style="cursor:pointer"><rect x="' + (x - 62) + '" y="' + (y - 16) + '" width="124" height="32" rx="16" style="fill:var(--panel);stroke:var(--accent)"/><text x="' + x + '" y="' + (y + 5) + '" text-anchor="middle" style="font:500 13px var(--font-ui)">' + h[1] + "</text></g>";
    });
    var fig = el("div", "mols"); fig.innerHTML = '<svg viewBox="0 0 ' + W + " " + H + '" style="width:' + W + 'px;max-width:100%;color:var(--ink)" role="img" aria-label="Alcohols at the center of a ring of compound classes; tap one">' + s + "</svg>";
    var say = el("div"), prep = el("div");
    box.appendChild(fig); box.appendChild(say); box.appendChild(prep);
    function go(i) {
      var h = HUB[i];
      each(fig.querySelectorAll(".hub rect"), function (r, j) { r.style.fill = j === i ? "var(--accent)" : "var(--panel)"; r.style.fillOpacity = j === i ? 0.18 : 1; });
      say.innerHTML = '<p class="out"><b>' + h[1] + " → alcohol:</b> " + h[2] + "<br><b>Alcohol → " + h[1].toLowerCase() + ":</b> " + h[3] + "</p>";
      prep.innerHTML = "";
      if (h[0] === "alkene") {
        var r1 = el("div", "mols"), P = S.prep;
        r1.appendChild(svgMol(P.alkene.svg, 0.85, P.alkene.name));
        [["1. BH₃, THF; 2. H₂O₂, OH⁻", P.hb, "84%"], ["1. Hg(OAc)₂, H₂O; 2. NaBH₄", P.om, "90%"], ["1. OsO₄, pyridine; 2. NaHSO₃, H₂O", P.cisdiol, ""], ["1. RCO₃H, CH₂Cl₂; 2. H₃O⁺", P.transdiol, ""]].forEach(function (x) {
          var c = el("span", "mol"); c.style.textAlign = "center";
          c.appendChild(el("span", "arrowtxt", x[0] + " →")); c.appendChild(svgMol(x[1].svg, 0.85, x[1].name + (x[2] ? " (" + x[2] + ")" : ""))); r1.appendChild(c);
        });
        prep.appendChild(r1);
        prep.appendChild(el("p", "simpl", "The four alcohol syntheses reviewed in Section 17.3, all from 1-methylcyclohexene: hydroboration (syn, non-Markovnikov: the trans product), oxymercuration (Markovnikov), OsO₄ (syn: a cis diol) and epoxide hydrolysis (anti: a trans diol). Yields from the textbook."));
      }
    }
    each(fig.querySelectorAll(".hub"), function (g) {
      var i = Number(g.getAttribute("data-i"));
      g.addEventListener("click", function () { go(i); }); g.addEventListener("keydown", function (ev) { if (ev.key === "Enter" || ev.key === " ") { ev.preventDefault(); go(i); } });
    });
    go(0);
    return box;
  }

  var TOOLS = { names: namesTool, bp: bpTool, pka: pkaTool, base: baseTool, phenol: phenolTool, hub: hubTool };

  // Worked Example 17.1: draw p-hydroxybenzaldehyde
  if (L.worked && L.worked.ex171) {
    L.worked.ex171.steps[0].html = '<div class="mols"><span class="mol">' + S.extra.pHBA.svg + '<span class="nm">p-hydroxybenzaldehyde</span></span><span class="arrowtxt">vs.</span><span class="mol">' + S.acids.filter(function (a) { return a.key === "PhOH"; })[0].acid.svg + '<span class="nm">phenol</span></span></div>';
  }

  // ---------------- practice problems (new each time) ----------------
  function makeProblem(kind) {
    var P = { kind: kind };
    if (kind === "classify") {
      var pool = S.names.filter(function (e) { return e.kinds.every(function (k) { return k === e.kinds[0]; }); }), e = pick(pool), k = e.kinds[0];
      var opts = ["primary (1°)", "secondary (2°)", "tertiary (3°)", "a phenol"], right = KIND[k];
      P.q = "Classify <b>" + (e.common || e.old) + "</b>:"; P.figure = e.svg; P.options = opts; P.a = opts.indexOf(right);
      P.why = opts.map(function (o) { return o === right ? "" : "Count the carbons bonded to the carbon that carries –OH (an –OH on a ring carbon of benzene makes a phenol)."; });
      P.steps = (e.common || e.old) + " is " + right + ".";
    } else if (kind === "name") {
      var pool2 = S.names.filter(function (e) { return e.old !== e.new; }), e2 = pick(pool2);
      var wrong = shuffle(pool2.filter(function (x) { return x !== e2; })).slice(0, 3).map(function (x) { return x.new; });
      var o2 = shuffle([e2.new].concat(wrong));
      P.q = "The newer IUPAC name of <b>" + e2.old + "</b> is:"; P.figure = e2.svg; P.options = o2; P.a = o2.indexOf(e2.new);
      P.why = o2.map(function (o) { return o === e2.new ? "" : "That is a different compound. Compare it with the name's parts: the parent, the locants and any stereo prefix must all match."; });
      P.steps = e2.old + " = " + e2.new + ".";
    } else if (kind === "acid") {
      var A = S.acids.concat([{ key: "pHBA", pKa: 7.9, acid: S.extra.pHBA }]), x = pick(A), y = pick(A.filter(function (z) { return Math.abs(z.pKa - x.pKa) > 0.4; }));
      var o3 = [x.acid.name, y.acid.name], right3 = x.pKa < y.pKa ? x.acid.name : y.acid.name;
      P.q = "Which is the stronger acid?"; P.options = o3; P.a = o3.indexOf(right3);
      P.why = o3.map(function (o) { return o === right3 ? "" : "Compare pKa values: " + x.acid.name + " " + x.pKa + ", " + y.acid.name + " " + y.pKa + "; smaller pKa is stronger."; });
      P.steps = x.acid.name + " pKa " + x.pKa + "; " + y.acid.name + " pKa " + y.pKa + " → " + right3 + " is stronger by a factor of about " + Math.round(Math.pow(10, Math.abs(x.pKa - y.pKa))).toLocaleString("en-US") + ".";
    } else if (kind === "base") {
      var AC = S.acids.filter(function (a) { return ["EtOH", "tBuOH", "PhOH", "pNO2", "TFE"].indexOf(a.key) >= 0; }), a = pick(AC), B = pick(BASES), d = B[3] - a.pKa;
      var o4 = ["Yes, essentially completely", "Only partly (an equilibrium)", "No, hardly at all"], r4 = d > 2 ? 0 : d > -3 ? 1 : 2;   // within 3 pKa units counts as a partial reaction, as the book says of NaOH and alcohols
      P.q = "Does <b>" + B[0] + "</b> deprotonate <b>" + a.acid.name + "</b> (pKa " + a.pKa + ")? The conjugate acid " + B[2] + " has pKa " + (B[3] >= 35 ? "≈ " : "") + B[3] + "."; P.options = o4; P.a = r4;
      P.why = o4.map(function (o, i) { return i === r4 ? "" : "K = 10^(" + B[3] + " − " + a.pKa + "); the side with the weaker acid is favored."; });
      P.steps = "K = 10^(" + B[3] + " − " + a.pKa + ") = 10^" + d.toFixed(2) + ".";
    }
    return P;
  }
  window.__page = { makeProblem: makeProblem };
