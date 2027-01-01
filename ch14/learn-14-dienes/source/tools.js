  var H_ = 6.62e-34, C_ = 3.00e8, NA_ = 6.02e23, R_ = 8.314, KB_ = 1.381e-23, KCAL = 4.184;
  var CH = JSON.parse(document.getElementById("charges").textContent);

  // ================= heats of hydrogenation (Table 14.1) =================
  var HYD = [
    { k: "butene1", name: "1-Butene", dh: -126, kind: "mono" },
    { k: null, name: "2-Methylpropene", dh: -119, kind: "di" },
    { k: "pentadiene14", name: "1,4-Pentadiene", dh: -253, kind: "diene", exp: [-126, -126], expl: "two monosubstituted C=C" },
    { k: "butadiene", name: "1,3-Butadiene", dh: -236, kind: "diene", exp: [-126, -126], expl: "two monosubstituted C=C" },
    { k: "isoprene", name: "2-Methyl-1,3-butadiene", dh: -229, kind: "diene", exp: [-126, -119], expl: "one monosubstituted and one disubstituted C=C" },
    { k: "allene", name: "Allene (Problem 14-1)", dh: -298, kind: "diene", exp: [-126, -126], expl: "two monosubstituted C=C" }
  ];
  function kcal(x) { return (x / KCAL).toFixed(1); }
  function hydrogTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Heats of hydrogenation: which dienes are extra stable?"));
    var chips = el("div", "ins"), pic = el("div"), out = el("div"), note = el("p", "simpl"), mols = el("div", "mols");
    box.appendChild(chips); box.appendChild(pic); box.appendChild(mols); box.appendChild(out); box.appendChild(note);
    var on = 3;
    HYD.forEach(function (r, i) { if (r.kind !== "diene") return; var b = el("button", "chip", r.name); b.addEventListener("click", function () { on = i; go(); }); b.setAttribute("data-i", i); chips.appendChild(b); });
    function go() {
      each(chips.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(Number(b.getAttribute("data-i")) === on)); });
      var W = 640, L0 = 190, R0 = 20, X = function (v) { return L0 + (-v) / 380 * (W - L0 - R0); }, s = "", rowH = 32, top = 16;
      HYD.forEach(function (r, i) {
        var y = top + i * rowH, hot = i === on;
        s += '<text class="bandlab" x="' + (L0 - 8) + '" y="' + (y + 15) + '" text-anchor="end"' + (hot ? ' style="font-weight:600;fill:var(--ink)"' : "") + ">" + r.name + "</text>";
        s += '<rect x="' + L0 + '" y="' + (y + 4) + '" width="' + (X(r.dh) - L0) + '" height="15" rx="3" style="fill:var(--accent);opacity:' + (hot ? 1 : 0.45) + '"></rect>';
        s += '<text class="sub" x="' + (X(r.dh) + 5) + '" y="' + (y + 16) + '">' + String(r.dh).replace("-", "−") + " kJ/mol</text>";
        if (hot && r.exp) { var e = r.exp[0] + r.exp[1]; s += '<line x1="' + X(e) + '" x2="' + X(e) + '" y1="' + (y + 1) + '" y2="' + (y + 23) + '" style="stroke:#c0392b;stroke-width:2;stroke-dasharray:4 3"/><text class="sub" x="' + X(e) + '" y="' + (y - 1) + '" text-anchor="middle" style="fill:#c0392b">expected ' + String(e).replace("-", "−") + "</text>"; }
      });
      var y0 = top + HYD.length * rowH + 22;
      s += '<line class="ax" x1="' + L0 + '" x2="' + (W - R0) + '" y1="' + y0 + '" y2="' + y0 + '"/>';
      for (var t = 0; t <= 350; t += 50) s += '<line class="ax" x1="' + X(-t) + '" x2="' + X(-t) + '" y1="' + y0 + '" y2="' + (y0 + 4) + '"/><text x="' + X(-t) + '" y="' + (y0 + 16) + '" text-anchor="middle">' + (t ? "−" + t : 0) + "</text>";
      s += '<text class="ttl" x="' + ((W + L0) / 2) + '" y="' + (y0 + 31) + '" text-anchor="middle">heat released on hydrogenation, ΔH°hydrog (kJ/mol)</text>';
      pic.innerHTML = '<svg class="ir" viewBox="0 0 ' + W + " " + (y0 + 38) + '" role="img" aria-label="Heats of hydrogenation, Table 14.1">' + s + "</svg>";
      var r = HYD[on], e = r.exp[0] + r.exp[1], d = r.dh - e;
      mols.innerHTML = ""; if (r.k) mols.appendChild(mol(r.k, null, 0.9));
      var M = function (x) { return String(x).replace("-", "−"); };
      out.innerHTML = '<p class="out"><b>Expected</b> for ' + r.expl + ": (" + M(r.exp[0]) + " kJ/mol) + (" + M(r.exp[1]) + " kJ/mol) = <b>" + M(e) + " kJ/mol</b>.</p>" +
        '<p class="out"><b>Observed:</b> ' + M(r.dh) + " kJ/mol. Difference: (" + M(r.dh) + " kJ/mol) − (" + M(e) + " kJ/mol) = <b>" + (d > 0 ? "+" : "") + M(d) + " kJ/mol</b>, so " + r.name.replace(/ \(.*/, "").toLowerCase() +
        (Math.abs(d) <= 2 ? " is about as stable as expected: its double bonds do not interact." : d > 0 ? " releases less heat than expected: it is <b>" + d + " kJ/mol more stable</b>." : " releases more heat than expected: it is <b>" + (-d) + " kJ/mol less stable</b>.") + "</p>" +
        (Math.abs(d) > 2 ? '<p class="out">In kcal/mol:</p>' + wrapDim(dimHTML([{ top: [String(Math.abs(d)), ["kJ"]], bot: ["1", ["mol"]] }, { top: ["1", ["kcal"]], bot: ["4.184", ["kJ"]] }], kcal(Math.abs(d)) + " kcal/mol")) : "");
      note.textContent = "Values from Table 14.1 and Problem 14-1 of the textbook. A less negative ΔH°hydrog means the compound held less energy to begin with, so it is more stable. The expected values add the heats for the matching simple alkenes (1-butene, −126 kJ/mol; 2-methylpropene, −119 kJ/mol).";
    }
    go();
    return box;
  }

  // ================= Hückel molecular orbitals =================
  var HKVIEW = { 2: "ethylene", 4: "butadiene", 6: "hexatriene", 8: "octatetraene" };
  function huckel(n) {
    var mos = [];
    for (var k = 1; k <= n; k++) {
      var x = 2 * Math.cos(k * Math.PI / (n + 1)), c = [], nrm = 0;
      for (var j = 1; j <= n; j++) { var v = Math.sin(j * k * Math.PI / (n + 1)); c.push(v); nrm += v * v; }
      c = c.map(function (v) { return Math.abs(v) < 1e-9 ? 0 : v / Math.sqrt(nrm); });
      mos.push({ k: k, x: x, c: c, nodes: k - 1 });
    }
    return mos;
  }
  function huckelTool(v, partId) {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Build the π molecular orbitals"));
    var ins = el("div", "ins"), sel = el("select"), go3d = el("button", "goto", "See the computed orbitals in 3D");
    [[2, 2, "ethylene (2 C, 2 π e⁻)"], [3, 2, "allyl cation (3 C, 2 π e⁻)"], [3, 3, "allyl radical (3 C, 3 π e⁻)"], [4, 4, "1,3-butadiene (4 C, 4 π e⁻)"], [6, 6, "1,3,5-hexatriene (6 C, 6 π e⁻)"], [8, 8, "1,3,5,7-octatetraene (8 C, 8 π e⁻)"]].forEach(function (o) {
      var e = el("option", null, o[2]); e.value = o[0] + "," + o[1]; sel.appendChild(e);
    });
    sel.value = "4,4"; sel.setAttribute("aria-label", "π system");
    ins.appendChild(sel); ins.appendChild(go3d); box.appendChild(ins);
    var pic = el("div"), say = el("div"), note = el("p", "simpl");
    box.appendChild(pic); box.appendChild(say); box.appendChild(note);
    function draw() {
      var p = sel.value.split(",").map(Number), n = p[0], ne = p[1], mos = huckel(n).slice().reverse();
      var W = 640, rowH = n > 4 ? 46 : 60, top = 14, H = top + n * rowH + 10, x0 = 230, dx = Math.min(48, 330 / (n - 1 || 1)), s = "";
      var Ey = function (x) { return 0; };
      mos.forEach(function (m, r) {
        var y = top + r * rowH + rowH / 2, filled = 2 * (n - m.k) >= 0 ? 0 : 0, occ = Math.max(0, Math.min(2, ne - 2 * (m.k - 1)));
        // energy label and electrons
        s += '<text class="sub" x="8" y="' + (y + 4) + '">ψ' + sub(m.k) + (m.x < -1e-9 ? "*" : "") + "</text>";
        s += '<text class="sub" x="44" y="' + (y + 4) + '">' + (Math.abs(m.x) < 1e-9 ? "α" : "α " + (m.x > 0 ? "+ " : "− ") + Math.abs(m.x).toFixed(2) + "β") + "</text>";
        s += '<line x1="120" x2="170" y1="' + y + '" y2="' + y + '" style="stroke:var(--ink);stroke-width:2"/>';
        for (var e = 0; e < occ; e++) { var ex = 135 + e * 18; s += '<text x="' + ex + '" y="' + (y - 3) + '" style="font-size:17px;fill:var(--accent)" text-anchor="middle">' + (e ? "↓" : "↑") + "</text>"; }
        s += '<text class="sub" x="182" y="' + (y + 4) + '">' + m.nodes + (m.nodes === 1 ? " node" : " nodes") + "</text>";
        // lobes
        for (var j = 0; j < n; j++) {
          var cx = x0 + 30 + j * dx, a = m.c[j], rr = Math.abs(a) * (rowH * 0.62);
          if (j) s += '<line x1="' + (cx - dx) + '" x2="' + cx + '" y1="' + y + '" y2="' + y + '" style="stroke:var(--muted);stroke-width:1.5"/>';
          if (rr > 0.5) {
            var up = a > 0 ? "#1a8c99" : "#d64089", dn = a > 0 ? "#d64089" : "#1a8c99";
            s += '<ellipse cx="' + cx + '" cy="' + (y - rr * 0.55) + '" rx="' + (rr * 0.42) + '" ry="' + (rr * 0.55) + '" style="fill:' + up + ';opacity:.85"/>';
            s += '<ellipse cx="' + cx + '" cy="' + (y + rr * 0.55) + '" rx="' + (rr * 0.42) + '" ry="' + (rr * 0.55) + '" style="fill:' + dn + ';opacity:.85"/>';
          }
          s += '<circle cx="' + cx + '" cy="' + y + '" r="3" style="fill:var(--ink)"/>';
          if (Math.abs(m.c[j]) < 1e-3) s += '<line x1="' + cx + '" x2="' + cx + '" y1="' + (y - rowH / 2 + 3) + '" y2="' + (y + rowH / 2 - 3) + '" style="stroke:var(--muted);stroke-dasharray:3 3"/>';   // a node through an atom
          else if (j && Math.abs(m.c[j - 1]) >= 1e-3 && m.c[j] * m.c[j - 1] < 0) s += '<line x1="' + (cx - dx / 2) + '" x2="' + (cx - dx / 2) + '" y1="' + (y - rowH / 2 + 3) + '" y2="' + (y + rowH / 2 - 3) + '" style="stroke:var(--muted);stroke-dasharray:3 3"/>';
        }
      });
      pic.innerHTML = '<svg class="ir" viewBox="0 0 ' + W + " " + H + '" role="img" aria-label="Hückel π molecular orbitals">' + s + "</svg>";
      var homo = Math.ceil(ne / 2), m0 = huckel(n);
      say.innerHTML = '<p class="out">' + n + " p orbitals give <b>" + n + " π MOs</b>. The " + ne + " π electrons fill " + (ne % 2 ? "the lowest orbitals, with one unpaired electron in ψ" + sub(homo) : "ψ" + sub(1) + (homo > 1 ? " to ψ" + sub(homo) : "")) +
        ". Highest filled orbital: ψ" + sub(homo) + (m0[homo - 1].x < -1e-9 ? "*" : "") + "; lowest empty orbital: ψ" + sub(homo + 1) + (m0[homo] && m0[homo].x < -1e-9 ? "*" : "") + ". " +
        (n === 4 ? "In ψ₁ the lobes on C2 and C3 have the same color: a bonding interaction across the middle bond, the source of its partial double-bond character." : "") + "</p>";
      go3d.style.display = HKVIEW[n] ? "" : "none";
      note.innerHTML = "Simple Hückel model: each carbon's p orbital is a dumbbell, colored by the sign of its coefficient; dashed lines mark nodes. Energies are in Hückel units (α is a carbon p orbital's energy; β is negative, so α + β lies <i>below</i> α). The ordering by number of nodes matches the textbook's ψ₁ to ψ₄* for 1,3-butadiene.";
    }
    sel.addEventListener("change", draw);
    go3d.addEventListener("click", function () { var n = Number(sel.value.split(",")[0]); showInFigure(HKVIEW[n], partId); });
    draw();
    return box;
  }
  function sub(n) { return String(n).replace(/\d/g, function (c) { return String.fromCharCode(0x2080 + Number(c)); }); }

  // ================= drawings with circled formal charges =================
  // zigzag chain: atoms [x,y]; bonds [i,j,order]; labels {i: text}; charges {i: "+"|"−"}
  function sketch(atoms, bonds, labels, charges, w, h, hl) {
    var s = "";
    bonds.forEach(function (b) {
      var p = atoms[b[0]], q = atoms[b[1]], dx = q[0] - p[0], dy = q[1] - p[1], L = Math.hypot(dx, dy), nx = -dy / L * 5, ny = dx / L * 5;
      var sh = function (a, t) { return a + (labels[b[0]] && t === 0 ? 0 : 0); };
      var a0 = labels[b[0]] ? 0.28 : 0, a1 = labels[b[1]] ? 0.28 : 0;
      var x1 = p[0] + dx * a0, y1 = p[1] + dy * a0, x2 = q[0] - dx * a1, y2 = q[1] - dy * a1;
      s += '<line x1="' + x1 + '" y1="' + y1 + '" x2="' + x2 + '" y2="' + y2 + '" style="stroke:currentColor;stroke-width:2"/>';
      if (b[2] === 2) s += '<line x1="' + (x1 + nx + dx * 0.12) + '" y1="' + (y1 + ny + dy * 0.12) + '" x2="' + (x2 + nx - dx * 0.12) + '" y2="' + (y2 + ny - dy * 0.12) + '" style="stroke:currentColor;stroke-width:2"/>';
    });
    Object.keys(labels).forEach(function (i) { var p = atoms[i]; s += '<text x="' + p[0] + '" y="' + (p[1] + 5) + '" text-anchor="middle" style="font:600 15px var(--font-ui);fill:currentColor">' + labels[i] + "</text>"; });
    Object.keys(charges).forEach(function (i) {
      var p = atoms[i], cx = p[0] + (labels[i] ? 14 : 0), cy = p[1] - 15, col = hl && hl[i] ? hl[i] : "currentColor";
      s += '<circle cx="' + cx + '" cy="' + cy + '" r="7.5" style="fill:none;stroke:' + col + ';stroke-width:1.5"/>';
      s += '<line x1="' + (cx - 4) + '" x2="' + (cx + 4) + '" y1="' + cy + '" y2="' + cy + '" style="stroke:' + col + ';stroke-width:1.6"/>';
      if (charges[i] === "+") s += '<line x1="' + cx + '" x2="' + cx + '" y1="' + (cy - 4) + '" y2="' + (cy + 4) + '" style="stroke:' + col + ';stroke-width:1.6"/>';
    });
    return '<svg viewBox="0 0 ' + w + " " + h + '" width="' + w + '" height="' + h + '" role="img" style="color:var(--ink);width:' + w + 'px;height:' + h + 'px">' + s + "</svg>";
  }
  var CHAIN = [[40, 44], [76, 24], [112, 44], [148, 24]];   // C1 to C4 of 1,3-butadiene, left to right

  // ================= allylic carbocation =================
  var ADD = {
    HBr: { e: "HBr", t: "0 °C", p: [71, 29], k: ["br12", "br14"], nu: "Br" },
    Br2: { e: "Br₂", t: "20 °C", p: [55, 45], k: ["dibr12", "dibr14"], nu: "Br" }
  };
  function allylTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "1,3-Butadiene + an electrophile: why two products?"));
    var chips = el("div", "ins"), on = "HBr";
    Object.keys(ADD).forEach(function (k) { var b = el("button", "chip", "1,3-butadiene + " + ADD[k].e); b.setAttribute("data-k", k); b.addEventListener("click", function () { on = k; go(); }); chips.appendChild(b); });
    box.appendChild(chips);
    var flow = el("div", "mols"), bars = el("div"), comp = el("div"), note = el("p", "simpl");
    box.appendChild(flow); box.appendChild(bars); box.appendChild(comp); box.appendChild(note);
    function go() {
      each(chips.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-k") === on)); });
      var A = ADD[on], E = on === "HBr" ? "H" : "Br";
      var pre = on === "Br2" ? [[6, 24]] : [], off = pre.length, lab = {}, at = pre.concat(CHAIN);
      if (off) lab[0] = "Br";
      var bA = [[off, off + 1, 1], [off + 1, off + 2, 1], [off + 2, off + 3, 2]], bB = [[off, off + 1, 1], [off + 1, off + 2, 2], [off + 2, off + 3, 1]];
      if (off) { bA.unshift([0, 1, 1]); bB.unshift([0, 1, 1]); }
      var qA = {}, qB = {}, hA = {}, hB = {};
      qA[off + 1] = "+"; hA[off + 1] = "#d64089"; qB[off + 3] = "+"; hB[off + 3] = "#1a8c99";
      var formA = sketch(at, bA, lab, qA, 166, 62, hA), formB = sketch(at, bB, lab, qB, 166, 62, hB);
      flow.innerHTML = "";
      flow.appendChild(mol("butadiene", null, 0.8));
      flow.appendChild(el("span", "arrow", "+ " + A.e + " →"));
      var res = el("span", "mol"); res.innerHTML = '<span style="display:flex;align-items:center;gap:6px;flex-wrap:wrap;justify-content:center">' + formA + '<span class="arrow">⟷</span>' + formB + '</span>';
      res.appendChild(el("span", "nm", "allylic carbocation: two resonance forms (" + (on === "Br2" ? "Br" : "H") + " added to C1)"));
      flow.appendChild(res);
      var pr = el("div", "mols");
      A.k.forEach(function (k, i) { pr.appendChild(mol(k, (i ? "1,4 addition, " : "1,2 addition, ") + A.p[i] + " %", 0.9)); });
      bars.innerHTML = ""; bars.appendChild(pr);
      bars.appendChild(el("p", "out", "Br<sup>–</sup> bonds to the carbon marked " + '<b style="color:#d64089">+</b> in the left form to give the <b>1,2 adduct</b> (' + A.p[0] + " % at " + A.t + "), or to the carbon marked " + '<b style="color:#1a8c99">+</b> in the right form to give the <b>1,4 adduct</b> (' + A.p[1] + " %)."));
      var f = function (x) { return (x >= 0 ? "+" : "−") + Math.abs(x).toFixed(2); };
      comp.innerHTML = '<p class="out"><b>Computed charges</b> on the cation from HBr (1-methylallyl cation, B3LYP/6-31G*, IAO charges). On the carbon atoms themselves, C2 carries <b style="color:#d64089">' + f(CH.atom_c2) + '</b> and C4 <b style="color:#1a8c99">' + f(CH.atom_c4) + '</b>: the inner carbon, where Br⁻ bonds to give the 1,2 product, is the more positive one, as the textbook\'s electrostatic potential map shows. Counting each carbon\'s hydrogens too, the +1 charge is spread out: ' + f(CH.c3) + " on CH (C2), " + f(CH.c1) + " on CH₂ (C4), " + f(CH.middle) + " on the middle CH and " + f(CH.methyl) + " on the CH₃ beside C2, so the C2 end of the cation holds more of it overall (" + f(CH.c3 + CH.methyl) + ").</p>";
      note.textContent = "Percentages from Sections 14.2 and 14.3 of the textbook (HBr at 0 °C; Br₂ at 20 °C). The charges were computed for this page. Atomic charges depend on how a method divides electrons among atoms; IAO charges are one standard choice.";
    }
    go();
    return box;
  }

  // ================= kinetic versus thermodynamic control =================
  // Energies (kJ/mol) relative to the allylic cation + Br−. From the book: 71 : 29 at 0 °C (kinetic) and 15 : 85 at 40 °C (equilibrium).
  var DDGTS = R_ * 273.15 * Math.log(71 / 29) / 1000, DG0 = -R_ * 313.15 * Math.log(85 / 15) / 1000;
  var G = { tsB: 10.0, tsC: 10.0 + DDGTS, B: -84.8, C: -84.8 + DG0 };   // absolute heights assumed
  function eyring(dg, T) { return KB_ * T / H_ * Math.exp(-dg * 1000 / (R_ * T)); }
  function mixture(Tc, t) {
    var T = Tc + 273.15, kB = eyring(G.tsB, T), kC = eyring(G.tsC, T);
    var fB0 = kB / (kB + kC);
    var kBout = eyring(G.tsB - G.B, T), kCout = eyring(G.tsC - G.C, T);
    var kBC = kBout * kC / (kB + kC), kCB = kCout * kB / (kB + kC), kr = kBC + kCB, fBeq = kCB / kr;
    return { fB: fBeq + (fB0 - fBeq) * Math.exp(-kr * t), fB0: fB0, fBeq: fBeq, tau: 1 / kr };
  }
  function fmtTime(t) { return t < 60 ? t.toFixed(0) + " s" : t < 3600 ? (t / 60).toFixed(t < 600 ? 1 : 0) + " min" : t < 86400 ? (t / 3600).toFixed(t < 36000 ? 1 : 0) + " h" : (t / 86400).toFixed(t < 864000 ? 1 : 0) + " days"; }
  function controlTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Kinetic or thermodynamic control? Run the reaction"));
    var ins = el("div", "ins"), tS = el("input"), tO = el("span", "out"), ins2 = el("div", "ins"), tm = el("input"), tmO = el("span", "out");
    tS.type = "range"; tS.min = -20; tS.max = 60; tS.step = 1; tS.value = 0; tS.setAttribute("aria-label", "Temperature in degrees Celsius");
    tm.type = "range"; tm.min = 0; tm.max = 6; tm.step = 0.05; tm.value = 1; tm.setAttribute("aria-label", "Reaction time, logarithmic");
    ins.appendChild(el("span", "lab", "Temperature:")); ins.appendChild(tS); ins.appendChild(tO);
    ins2.appendChild(el("span", "lab", "Time after mixing:")); ins2.appendChild(tm); ins2.appendChild(tmO);
    var pre = el("div", "ins");
    [["0 °C, 10 s", 0, 1], ["40 °C, 1 day", 40, 4.94], ["40 °C for 2 h", 40, 3.86]].forEach(function (p) { var b = el("button", "chip", p[0]); b.addEventListener("click", function () { tS.value = p[1]; tm.value = p[2]; go(); }); pre.appendChild(b); });
    box.appendChild(ins); box.appendChild(ins2); box.appendChild(pre);
    var pic = el("div"), out = el("div"), calc = el("div"), note = el("p", "simpl");
    box.appendChild(pic); box.appendChild(out); box.appendChild(calc); box.appendChild(note);
    function diagram() {
      var W = 640, H = 230, X = function (x) { return 40 + x * 560; }, Y = function (g) { return 30 + (40 - g) / 150 * 180; }, s = "";
      var pts = [[0, 20, "1,3-butadiene + HBr"], [0.18, 32], [0.36, 0, "allylic cation + Br⁻"]];
      function hump(xa, ga, xt, gt, xb, gb) { return "M" + X(xa) + "," + Y(ga) + " C" + X((xa + xt) / 2) + "," + Y(ga) + " " + X((xa + xt) / 2) + "," + Y(gt) + " " + X(xt) + "," + Y(gt) + " C" + X((xt + xb) / 2) + "," + Y(gt) + " " + X((xt + xb) / 2) + "," + Y(gb) + " " + X(xb) + "," + Y(gb); }
      s += '<path d="' + hump(0, 20, 0.18, 32, 0.36, 0) + '" style="fill:none;stroke:var(--muted);stroke-width:2"/>';
      s += '<path d="' + hump(0.36, 0, 0.55, G.tsB, 0.78, G.B) + '" style="fill:none;stroke:#d64089;stroke-width:2.5"/>';
      s += '<path d="' + hump(0.36, 0, 0.62, G.tsC, 0.98, G.C) + '" style="fill:none;stroke:#1a8c99;stroke-width:2.5"/>';
      s += '<text class="sub" x="' + X(0) + '" y="' + (Y(32) - 10) + '">butadiene + HBr</text>';
      s += '<text class="sub" x="' + X(0.36) + '" y="' + (Y(0) + 18) + '" text-anchor="middle">allylic cation + Br⁻</text>';
      s += '<text class="sub" x="' + (X(0.78) - 8) + '" y="' + (Y(G.B) + 4) + '" text-anchor="end" style="fill:#d64089">1,2 adduct</text>';
      s += '<text class="sub" x="' + X(0.98) + '" y="' + (Y(G.C) + 20) + '" text-anchor="end" style="fill:#1a8c99">1,4 adduct (more stable)</text>';
      s += '<text class="sub" x="' + X(0.555) + '" y="' + (Y(G.tsC) - 8) + '" text-anchor="middle">lower barrier → 1,2 forms faster</text>';
      s += '<line class="ax" x1="30" x2="30" y1="20" y2="' + (H - 12) + '"/><text class="ttl" x="20" y="' + (H / 2) + '" text-anchor="middle" transform="rotate(-90 20 ' + (H / 2) + ')">free energy</text>';
      return '<svg class="ir" viewBox="0 0 ' + W + " " + H + '" role="img" aria-label="Energy diagram for HBr addition to 1,3-butadiene">' + s + "</svg>";
    }
    function go() {
      var Tc = Number(tS.value), t = Math.pow(10, Number(tm.value)), m = mixture(Tc, t);
      tO.textContent = Tc + " °C"; tmO.textContent = fmtTime(t);
      var b = Math.round(m.fB * 100), c = 100 - b;
      out.innerHTML = '<div class="ratio"><span style="width:' + b + '%;background:#d64089">' + (b > 8 ? "1,2: " + b + " %" : "") + '</span><span style="width:' + c + '%;background:#1a8c99">' + (c > 8 ? "1,4: " + c + " %" : "") + "</span></div>" +
        '<p class="out">' + (Math.abs(m.fB - m.fB0) < 0.02 ? "<b>Kinetic control.</b> The products have not had time to interconvert, so the ratio reflects how fast each forms." : Math.abs(m.fB - m.fBeq) < 0.02 ? "<b>Thermodynamic control.</b> The products have equilibrated, so the ratio reflects how stable each is." : "<b>In between.</b> The 1,2 adduct is slowly converting to the more stable 1,4 adduct.") +
        " At " + Tc + " °C the mixture takes about " + fmtTime(m.tau) + " to move most of the way to equilibrium.</p>";
      calc.innerHTML = '<p class="out"><b>From the textbook\'s ratios.</b> The 15 : 85 equilibrium at 40 °C (313.15 K) gives K = 85/15 = 5.67 and the free-energy difference between the products:</p>' +
        wrapDim(dimHTML([{ top: ["−8.314", ["J"]], bot: ["1", ["mol", "K"]] }, { top: ["313.15", ["K"]] }, { top: ["ln 5.67", []] }, { top: ["1", ["kJ"]], bot: ["1000", ["J"]] }], DG0.toFixed(2).replace("-", "−") + " kJ/mol")) +
        '<p class="out">The 71 : 29 kinetic ratio at 0 °C (273.15 K) gives the difference between the two barriers:</p>' +
        wrapDim(dimHTML([{ top: ["8.314", ["J"]], bot: ["1", ["mol", "K"]] }, { top: ["273.15", ["K"]] }, { top: ["ln (71/29)", []] }, { top: ["1", ["kJ"]], bot: ["1000", ["J"]] }], DDGTS.toFixed(2) + " kJ/mol"));
    }
    pic.innerHTML = diagram();
    note.textContent = "Simulation: rates from the Eyring equation. Only the 71 : 29 (0 °C) and 15 : 85 (40 °C) ratios come from the textbook; they fix the two energy differences above. The absolute barrier heights (about 95 kJ/mol to re-ionize the 1,2 adduct) are assumed so that the 0 °C mixture changes over days and the 40 °C mixture over about an hour, and the product energy difference is taken as independent of temperature. The diagram is drawn to scale only for the parts near the products. Computed check (B3LYP/def2-TZVP//B3LYP/6-31G*, single molecules in the gas phase, 25 °C): the 1,4 adduct, (E)-1-bromo-2-butene, is 9.4 kJ/mol lower in free energy than the 1,2 adduct, 3-bromo-1-butene; the textbook's 15 : 85 ratio corresponds to 4.5 kJ/mol. Same direction: the 1,4 adduct is the more stable product.";
    tS.addEventListener("input", go); tm.addEventListener("input", go);
    go();
    return box;
  }

  var TOOLS = { hydrog: hydrogTool, huckel: huckelTool, allyl: allylTool, control: controlTool, worked: worked };

  // ---------------- practice problems for this page (new each time) ----------------
  // [diene, reagent, 1,2 adduct, 1,4 adduct, wrong, wrong]
  var ADDQ = [["1,3-butadiene", "HBr", "3-bromo-1-butene", "1-bromo-2-butene", "4-bromo-1-butene", "2-bromobutane"],
              ["1,3-butadiene", "Br₂", "3,4-dibromo-1-butene", "1,4-dibromo-2-butene", "2,3-dibromo-1-butene", "1,2,3,4-tetrabromobutane"],
              ["1,3-butadiene", "HCl", "3-chloro-1-butene", "1-chloro-2-butene", "4-chloro-1-butene", "2-chlorobutane"],
              ["1,3-butadiene", "Cl₂", "3,4-dichloro-1-butene", "1,4-dichloro-2-butene", "2,3-dichloro-1-butene", "1,2,3,4-tetrachlorobutane"]];
  function makeProblem(kind) {
    var P = { kind: kind };
    function mn(x) { return String(x).replace("-", "−"); }
    if (kind === "hydrog") {
      if (rnd(2)) {
        var r = pick(HYD.filter(function (x) { return x.kind === "diene"; })), e = r.exp[0] + r.exp[1], d = r.dh - e;
        var cand = shuffle([d, -d, r.dh, e].filter(function (x, i, a) { return a.indexOf(x) === i; }));
        P.q = r.name.replace(/ \(.*/, "") + " has ΔH°hydrog = " + mn(r.dh) + " kJ/mol. Two isolated double bonds of the same kind would give " + mn(e) + " kJ/mol. By how much does it differ in stability from that expectation?";
        P.options = cand.map(function (x) { return x === r.dh || x === e ? Math.abs(x) + " kJ/mol" : Math.abs(x) + " kJ/mol " + (x > 0 ? "more stable" : "less stable"); });
        P.a = cand.indexOf(d);
        if (d === 0 || Math.abs(d) < 2) return makeProblem(kind);
        P.why = cand.map(function (x) { return x === d ? "" : "Subtract: observed − expected = " + mn(r.dh) + " − (" + mn(e) + ") = " + mn(d) + " kJ/mol. Less heat released means more stable."; });
        P.steps = mn(r.dh) + " − (" + mn(e) + ") = " + (d > 0 ? "+" : "") + mn(d) + " kJ/mol: " + (d > 0 ? "it releases less heat, so it is " + d + " kJ/mol more stable." : "it releases more heat, so it is " + (-d) + " kJ/mol less stable.");
      } else {
        var o = shuffle(["conjugated diene > nonconjugated diene > allene", "allene > nonconjugated diene > conjugated diene", "nonconjugated diene > conjugated diene > allene", "conjugated diene > allene > nonconjugated diene"]);
        P.q = "Problem 14-1: ΔH°hydrog is −236 kJ/mol for 1,3-butadiene, −253 kJ/mol for 1,4-pentadiene and −298 kJ/mol for allene. Rank them from most to least stable.";
        P.options = o; P.a = o.indexOf("conjugated diene > nonconjugated diene > allene");
        P.why = o.map(function (x, i) { return i === P.a ? "" : "The least heat released means the most stable: −236 kJ/mol is the smallest release, −298 kJ/mol the largest."; });
        P.steps = "Least heat released = most stable: 1,3-butadiene (−236) > 1,4-pentadiene (−253) > allene (−298).";
      }
    } else if (kind === "nodes") {
      var n = pick([2, 3, 4, 6, 8]), k = 1 + rnd(n), names = { 2: "ethylene", 3: "the allyl system", 4: "1,3-butadiene", 6: "1,3,5-hexatriene", 8: "1,3,5,7-octatetraene" };
      if (rnd(2)) {
        var c2 = shuffle([k - 1, k, k + 1, n - k].filter(function (x, i, a) { return x >= 0 && a.indexOf(x) === i; }));
        P.q = "How many nodes does ψ" + sub(k) + " of " + names[n] + " have?";
        P.options = c2.map(String); P.a = c2.indexOf(k - 1);
        P.why = c2.map(function (x) { return x === k - 1 ? "" : "Count up: ψ₁ has 0 nodes, and each next orbital adds one."; });
        P.steps = "ψ" + sub(k) + " has " + (k - 1) + " node" + (k === 2 ? "" : "s") + ": ψ₁ has none and each orbital up adds one.";
      } else {
        var nn = pick([2, 4, 6, 8]), homo = nn / 2, c3 = shuffle([homo, homo + 1, nn, 1].filter(function (x, i, a) { return a.indexOf(x) === i; }));
        P.q = "In " + names[nn] + " (" + nn + " π electrons), which π orbital is the highest one that holds electrons?";
        P.options = c3.map(function (x) { return "ψ" + sub(x) + (x > homo ? "*" : ""); }); P.a = c3.indexOf(homo);
        P.why = c3.map(function (x) { return x === homo ? "" : nn + " electrons fill " + homo + " orbitals, two each, starting from ψ₁."; });
        P.steps = nn + " π electrons fill ψ₁ to ψ" + sub(homo) + ", two per orbital, so ψ" + sub(homo) + " is the highest filled orbital.";
      }
    } else if (kind === "adduct") {
      var a = pick(ADDQ), want = rnd(2), opts = shuffle(a.slice(2));
      P.q = "One equivalent of " + a[1] + " adds to " + a[0] + ". Which is the <b>" + (want ? "1,4" : "1,2") + " adduct</b>?";
      P.options = opts; P.a = opts.indexOf(a[want ? 3 : 2]);
      P.why = opts.map(function (x) { return x === a[want ? 3 : 2] ? "" : x === a[want ? 2 : 3] ? "That is the " + (want ? "1,2" : "1,4") + " adduct." : (/chloro/.test(x) && /Br/.test(a[1])) ? "The reagent adds Br, not Cl." : (/dibromo/.test(x) && /^HBr/.test(a[1])) ? "That has two Br atoms: Br₂ would give it, not HBr." : "The atoms are in the wrong places: for 1,2 the two parts go to C1 and C2 and C3=C4 stays; for 1,4 they go to C1 and C4 and the C=C moves to C2–C3."; });
      P.steps = (want ? "1,4: the two parts add to C1 and C4 and the double bond moves to C2–C3: " : "1,2: the two parts add to C1 and C2 and the C3=C4 bond stays: ") + a[want ? 3 : 2] + ".";
    } else if (kind === "control") {
      var Q = pick([
        ["HBr adds to 1,3-butadiene at 0 °C. The major product is the:", ["1,2 adduct, because it forms faster", "1,4 adduct, because it is more stable", "1,4 adduct, because it forms faster", "1,2 adduct, because it is more stable"], 0, "At 0 °C the products do not interconvert, so the faster-forming 1,2 adduct wins (71 : 29)."],
        ["HBr adds to 1,3-butadiene at 40 °C. The major product is the:", ["1,4 adduct, because the products equilibrate and it is more stable", "1,2 adduct, because it forms faster", "1,2 adduct, because it is more stable", "1,4 adduct, because it forms faster"], 0, "At 40 °C the additions are reversible, so the more stable 1,4 adduct builds up (15 : 85)."],
        ["Under kinetic control, the product ratio depends on:", ["the relative rates of formation", "the relative stabilities of the products", "the solvent only", "the amount of HBr only"], 0, "Irreversible steps: whatever forms faster stays."],
        ["Under thermodynamic control, the product ratio depends on:", ["the relative stabilities of the products", "the relative rates of formation", "the order of mixing", "the size of the flask"], 0, "Reversible steps: the mixture reaches equilibrium."],
        ["The 0 °C mixture (71 : 29) is warmed to 40 °C with HBr present. The ratio:", ["slowly changes to 15 : 85", "stays 71 : 29", "changes to 100 : 0", "changes to 50 : 50"], 0, "The 1,2 adduct re-ionizes and ends up as the more stable 1,4 adduct."]
      ]);
      var idx = shuffle([0, 1, 2, 3]);
      P.q = Q[0]; P.options = idx.map(function (i) { return Q[1][i]; }); P.a = idx.indexOf(Q[2]);
      P.why = idx.map(function (i) { return i === Q[2] ? "" : Q[3]; }); P.steps = Q[3];
    }
    return P;
  }
  window.__page = { makeProblem: makeProblem, huckel: huckel, mixture: mixture, DG0: DG0, DDGTS: DDGTS, CH: CH };
