  var UV = JSON.parse(document.getElementById("uvdata").textContent);
  function sub(n) { return String(n).replace(/\d/g, function (c) { return String.fromCharCode(0x2080 + Number(c)); }); }
  function svgMol(svg, scale, name) {
    var w = el("span", "mol"); w.innerHTML = svg;
    var s = w.querySelector("svg");
    if (s && scale) { var vb = s.getAttribute("viewBox").split(/\s+/).map(Number); s.style.width = Math.round(vb[2] * scale) + "px"; s.style.height = Math.round(vb[3] * scale) + "px"; }
    if (name) w.appendChild(el("span", "nm", name));
    return w;
  }
  function minus(x) { return String(x).replace(/^-/, "−"); }

  // ================= photon energy across the UV =================
  function eUV(nm) { return H_ * C_ / (nm * 1e-9) * NA_ / 1000; }
  function uvSteps(nm) {
    return wrapDim(dimHTML([
      { top: ["6.62 × 10⁻³⁴", ["J", "s"]], bot: ["1", ["photon"]] },
      { top: ["3.00 × 10⁸", ["m"]], bot: ["1", ["s"]] },
      { top: ["1", []], bot: [String(nm), ["nm"]] },
      { top: ["1", ["nm"]], bot: ["10⁻⁹", ["m"]] },
      { top: ["6.02 × 10²³", ["photon"]], bot: ["1", ["mol"]] },
      { top: ["1", ["kJ"]], bot: ["1000", ["J"]] }], sci(eUV(nm)) + " kJ/mol"));
  }
  function uvenergyTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "How much energy does a UV photon carry? (Problem 14-13)"));
    var ins = el("div", "ins"), sl = el("input"), so = el("span", "out");
    sl.type = "range"; sl.min = 150; sl.max = 800; sl.step = 1; sl.value = 217; sl.setAttribute("aria-label", "Wavelength in nanometers");
    ins.appendChild(el("span", "lab", "Wavelength:")); ins.appendChild(sl); ins.appendChild(so);
    var pre = el("div", "ins");
    [["200 nm", 200], ["1,3-butadiene, 217 nm", 217], ["400 nm", 400], ["β-carotene, 455 nm", 455]].forEach(function (p) { var b = el("button", "chip", p[0]); b.addEventListener("click", function () { sl.value = p[1]; go(); }); pre.appendChild(b); });
    box.appendChild(ins); box.appendChild(pre);
    var bar = el("div"), calc = el("div"), cmp = el("div"), note = el("p", "simpl");
    box.appendChild(bar); box.appendChild(calc); box.appendChild(cmp); box.appendChild(note);
    function go() {
      var nm = Number(sl.value), W = 640, X = function (v) { return 20 + (v - 150) / 650 * (W - 40); }, s = "";
      s += '<rect x="' + X(150) + '" y="10" width="' + (X(200) - X(150)) + '" height="26" style="fill:var(--muted);opacity:.25"/>';
      s += '<rect x="' + X(200) + '" y="10" width="' + (X(400) - X(200)) + '" height="26" style="fill:#7d5ba6;opacity:.35"/>';
      for (var v = 400; v < 800; v += 4) s += '<rect x="' + X(v) + '" y="10" width="' + (X(v + 4) - X(v) + 0.6) + '" height="26" style="fill:' + wlColor(v) + '"/>';
      s += '<text class="sub" x="' + X(175) + '" y="52" text-anchor="middle">vacuum UV</text><text class="sub" x="' + X(300) + '" y="52" text-anchor="middle">UV window, 200–400 nm</text><text class="sub" x="' + X(600) + '" y="52" text-anchor="middle">visible, about 400–800 nm</text>';
      s += '<line x1="' + X(nm) + '" x2="' + X(nm) + '" y1="4" y2="40" style="stroke:var(--ink);stroke-width:3"/>';
      bar.innerHTML = '<svg class="ir" viewBox="0 0 ' + W + ' 60" role="img" aria-label="UV and visible regions">' + s + "</svg>";
      so.textContent = nm + " nm";
      calc.innerHTML = '<p class="out">E = hc/λ for one photon, times Avogadro\'s number for a mole of photons (constants as in Section 12.5):</p>' + uvSteps(nm);
      cmp.innerHTML = '<p class="out">Across the UV window, ' + sci(eUV(400)) + " to " + sci(eUV(200)) + " kJ/mol: about ten times the energy of an IR photon at 4000 cm⁻¹ (" + sci(H_ * C_ * 4000 * 100 * NA_ / 1000) + " kJ/mol) and millions of times that of a radio photon at 400 MHz used in NMR (" + sci(H_ * 400e6 * NA_ / 1000) + " kJ/mol). Enough to move an electron to a higher orbital, which is what UV absorption does.</p>";
    }
    note.textContent = "Constants h = 6.62 × 10⁻³⁴ J·s, c = 3.00 × 10⁸ m/s and Nₐ = 6.02 × 10²³ /mol, as in Section 12.5 of the textbook. Region limits from Sections 14.7 and 14.9.";
    sl.addEventListener("input", go);
    go();
    return box;
  }
  // approximate colour of a wavelength (for drawing the spectrum only)
  function wlRGB(w) {
    var r = 0, g = 0, b = 0;
    if (w >= 380 && w < 440) { r = -(w - 440) / 60; b = 1; } else if (w < 490) { g = (w - 440) / 50; b = 1; } else if (w < 510) { g = 1; b = -(w - 510) / 20; }
    else if (w < 580) { r = (w - 510) / 70; g = 1; } else if (w < 645) { r = 1; g = -(w - 645) / 65; } else if (w <= 780) { r = 1; }
    var f = w < 420 ? 0.3 + 0.7 * (w - 380) / 40 : w > 700 ? 0.3 + 0.7 * (780 - w) / 80 : 1;
    if (w < 380 || w > 780) f = 0;
    return [r * f, g * f, b * f];
  }
  function wlColor(w) { var c = wlRGB(w); return "rgb(" + c.map(function (x) { return Math.round(255 * Math.pow(Math.max(0, x), 0.8)); }).join(",") + ")"; }

  // ================= Beer–Lambert: concentration from absorbance =================
  var BEER = [{ n: "β-carotene (Section 14.7)", A: 0.37, e: 138000, l: 1.0, lam: 455 }, { n: "vitamin A (Problem 14-14)", A: 0.735, e: 50100, l: 1.00, lam: 325 }, { n: "a conjugated diene", A: 0.85, e: 20000, l: 1.0, lam: 217 }];
  function beerSteps(A, e, l) {
    var c = A / (e * l);
    return { c: c, html: wrapDim(dimHTML([{ top: [String(A), []] }, { top: ["1", ["mol", "cm"]], bot: [e.toLocaleString("en-US"), ["L"]] }, { top: ["1", []], bot: [String(l), ["cm"]] }], sci(c) + " mol/L")) };
  }
  function beerTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Molar absorptivity: find a concentration"));
    var pre = el("div", "ins"), ins = el("div", "ins"), iA = el("input"), iE = el("input"), iL = el("input");
    [iA, iE, iL].forEach(function (x) { x.type = "text"; x.size = 8; });
    iA.setAttribute("aria-label", "Absorbance"); iE.setAttribute("aria-label", "Molar absorptivity"); iL.setAttribute("aria-label", "Path length in cm");
    ins.appendChild(el("span", "lab", "A =")); ins.appendChild(iA); ins.appendChild(el("span", "lab", "ε =")); ins.appendChild(iE); ins.appendChild(el("span", "lab", "L/(mol·cm), l =")); ins.appendChild(iL); ins.appendChild(el("span", "lab", "cm"));
    BEER.forEach(function (p) { var b = el("button", "chip", p.n); b.addEventListener("click", function () { iA.value = p.A; iE.value = p.e; iL.value = p.l; cur = p; go(); }); pre.appendChild(b); });
    box.appendChild(pre); box.appendChild(ins);
    var pic = el("div"), out = el("div"), note = el("p", "simpl"), cur = BEER[1];
    box.appendChild(pic); box.appendChild(out); box.appendChild(note);
    function go() {
      var A = parseNum(iA.value), e = parseNum(iE.value), l = parseNum(iL.value);
      if (!(A > 0 && e > 0 && l > 0)) { out.innerHTML = '<p class="out">Enter positive numbers for A, ε and l.</p>'; return; }
      var r = beerSteps(A, e, l);
      out.innerHTML = '<p class="out">ε = A/(c × l), so c = A/(ε × l):</p>' + r.html;
      // sketch spectrum: one broad band at the compound's lambda max, scaled to A
      var lam = cur.lam, W = 640, H = 200, X = function (v) { return 40 + (v - 200) / 400 * (W - 60); }, Y = function (a) { return H - 36 - a / 1.0 * (H - 60); }, s = "", pts = [];
      for (var v = 200; v <= 600; v += 2) { var a = A * Math.exp(-Math.pow((v - lam) / (lam < 300 ? 14 : 40), 2) / 2); pts.push(X(v).toFixed(1) + "," + Y(Math.min(1.05, a)).toFixed(1)); }
      s += '<path class="trace" d="M' + pts.join(" L") + '"/>';
      s += '<line class="ax" x1="40" x2="' + (W - 20) + '" y1="' + Y(0) + '" y2="' + Y(0) + '"/><line class="ax" x1="40" x2="40" y1="14" y2="' + Y(0) + '"/>';
      for (var t = 200; t <= 600; t += 50) s += '<text x="' + X(t) + '" y="' + (Y(0) + 15) + '" text-anchor="middle">' + t + "</text>";
      [0, 0.5, 1].forEach(function (a) { s += '<text x="34" y="' + (Y(a) + 4) + '" text-anchor="end">' + a + "</text>"; });
      s += '<text class="sub" x="' + X(lam) + '" y="' + (Y(Math.min(1.05, A)) - 8) + '" text-anchor="middle">λmax = ' + lam + " nm</text>";
      s += '<text class="ttl" x="' + (W / 2) + '" y="' + (H - 4) + '" text-anchor="middle">wavelength (nm)</text><text class="ttl" x="14" y="' + (H / 2 - 20) + '" text-anchor="middle" transform="rotate(-90 14 ' + (H / 2 - 20) + ')">absorbance</text>';
      pic.innerHTML = '<svg class="ir" viewBox="0 0 ' + W + " " + H + '" role="img" aria-label="Sketch of a UV spectrum">' + s + "</svg>";
    }
    [iA, iE, iL].forEach(function (x) { x.addEventListener("input", go); });
    note.textContent = "Values from the textbook: β-carotene, ε = 138,000 and A = 0.37 in a 1.0 cm cell; vitamin A, λmax = 325 nm, ε = 50,100 and A = 0.735 in a 1.00 cm cell (Problem 14-14); conjugated dienes have ε of 10,000 to 25,000. The band is a sketch with the absorbance you entered at λmax; UV peaks point up, with the baseline at the bottom.";
    iA.value = cur.A; iE.value = cur.e; iL.value = cur.l;
    go();
    return box;
  }

  // ================= conjugation and lambda max =================
  var POLY = [["ethylene", 1, null], ["butadiene", 2, 217], ["hexatriene", 3, 258], ["octatetraene", 4, 290]];
  function conjTool(v, partId) {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "More C=C in a row, longer λmax"));
    var pic = el("div"), gaps = el("div"), tab = el("div", "mols"), note = el("p", "simpl");
    box.appendChild(pic); box.appendChild(gaps); box.appendChild(tab); box.appendChild(note);
    var W = 640, H = 230, X = function (n) { return 70 + (n - 1) / 3 * (W - 140); }, Y = function (nm) { return 20 + (320 - nm) / 170 * (H - 60); }, s = "";
    [150, 200, 250, 300].forEach(function (t) { s += '<line class="grid" x1="60" x2="' + (W - 30) + '" y1="' + Y(t) + '" y2="' + Y(t) + '"/><text x="54" y="' + (Y(t) + 4) + '" text-anchor="end">' + t + "</text>"; });
    s += '<rect x="60" y="' + Y(320) + '" width="' + (W - 90) + '" height="' + (Y(200) - Y(320)) + '" style="fill:#7d5ba6;opacity:.08"/><text class="sub" x="' + (W - 34) + '" y="' + (Y(200) - 6) + '" text-anchor="end">UV window starts at 200 nm</text>';
    var book = POLY.filter(function (p) { return p[2]; }), comp = POLY.filter(function (p) { return UV[p[0]]; });
    s += '<path d="M' + book.map(function (p) { return X(p[1]) + "," + Y(p[2]); }).join(" L") + '" style="fill:none;stroke:var(--accent);stroke-width:2.5"/>';
    book.forEach(function (p) { s += '<circle cx="' + X(p[1]) + '" cy="' + Y(p[2]) + '" r="6" style="fill:var(--accent)"/><text class="sub" x="' + (X(p[1]) + 10) + '" y="' + (Y(p[2]) + 16) + '" style="fill:var(--accent)">' + p[2] + " nm</text>"; });
    if (comp.length) {
      s += '<path d="M' + comp.map(function (p) { return X(p[1]) + "," + Y(UV[p[0]].nm); }).join(" L") + '" style="fill:none;stroke:#d64089;stroke-width:2;stroke-dasharray:5 4"/>';
      comp.forEach(function (p) { s += '<rect x="' + (X(p[1]) - 5) + '" y="' + (Y(UV[p[0]].nm) - 5) + '" width="10" height="10" style="fill:#d64089"/><text class="sub" x="' + (X(p[1]) - 10) + '" y="' + (Y(UV[p[0]].nm) - 8) + '" text-anchor="end" style="fill:#d64089">' + Math.round(UV[p[0]].nm) + "</text>"; });
    }
    POLY.forEach(function (p) { s += '<text x="' + X(p[1]) + '" y="' + (H - 22) + '" text-anchor="middle">' + p[1] + "</text>"; });
    s += '<text class="ttl" x="' + (W / 2) + '" y="' + (H - 4) + '" text-anchor="middle">number of conjugated C=C bonds</text><text class="ttl" x="16" y="' + (H / 2 - 10) + '" text-anchor="middle" transform="rotate(-90 16 ' + (H / 2 - 10) + ')">λmax (nm)</text>';
    pic.innerHTML = '<svg class="ir" viewBox="0 0 ' + W + " " + H + '" role="img" aria-label="Lambda max versus number of conjugated double bonds">' + s + '</svg><p class="figcap"><b style="color:var(--accent)">●</b> textbook values &nbsp; <b style="color:#d64089">■</b> computed for this page (TD-DFT)</p>';
    // HOMO-LUMO ladder from the computed orbital energies
    if (comp.length) {
      var G = 640, GH = 230, gx = function (i) { return 90 + i * 150; }, gy = function (e) { return 14 + (2 - e) / 12 * (GH - 40); }, t = "";
      comp.forEach(function (p, i) {
        var d = UV[p[0]];
        d.pi.forEach(function (e, j) { var occ = j < d.nocc; t += '<line x1="' + (gx(i) - 26) + '" x2="' + (gx(i) + 26) + '" y1="' + gy(e) + '" y2="' + gy(e) + '" style="stroke:' + (occ ? "var(--ink)" : "var(--muted)") + ';stroke-width:2"/>' + (occ ? '<text x="' + gx(i) + '" y="' + (gy(e) - 3) + '" text-anchor="middle" style="font-size:12px;fill:var(--accent)">↑↓</text>' : ""); });
        var h = d.pi[d.nocc - 1], l = d.pi[d.nocc];
        t += '<line x1="' + (gx(i) + 36) + '" x2="' + (gx(i) + 36) + '" y1="' + gy(h) + '" y2="' + gy(l) + '" style="stroke:#d64089;stroke-width:2;marker-end:url(#arr)"/><text class="sub" x="' + (gx(i) + 42) + '" y="' + ((gy(h) + gy(l)) / 2 + 4) + '" style="fill:#d64089">' + d.gap.toFixed(1) + " eV</text>";
        t += '<text class="sub" x="' + gx(i) + '" y="' + (GH - 6) + '" text-anchor="middle">' + d.name.replace("1,3,5,7-", "").replace("1,3,5-", "").replace("1,3-", "") + "</text>";
      });
      t += '<text class="ttl" x="14" y="' + (GH / 2) + '" text-anchor="middle" transform="rotate(-90 14 ' + (GH / 2) + ')">orbital energy</text>';
      gaps.innerHTML = '<svg class="ir" viewBox="0 0 ' + G + " " + GH + '" role="img" aria-label="Computed π orbital energies"><defs><marker id="arr" markerWidth="8" markerHeight="8" refX="4" refY="4" orient="auto"><path d="M0,0 L8,4 L0,8 z" style="fill:#d64089"/></marker></defs>' + t + '</svg><p class="figcap">Computed π orbital energies (B3LYP/6-31G*). Filled orbitals carry ↑↓; the arrow is the HOMO → LUMO gap, which shrinks as the chain grows.</p>';
    }
    Object.keys(S.table).forEach(function (k) { var m = S.table[k]; tab.appendChild(svgMol(m.svg, 0.8, m.name + ": <b>" + m.lmax + " nm</b>")); });
    var go3 = el("button", "goto", "See these orbitals in 3D"); go3.addEventListener("click", function () { showInFigure("octatetraene", partId); }); box.appendChild(go3);
    note.textContent = "Textbook λmax values from Sections 14.7–14.8 and Table 14.2 (shown under the structures). Computed values: TD-DFT (TD-B3LYP/6-31+G*) for single molecules in the gas phase, the strongest π → π* absorption; the textbook gives no value for ethylene, whose absorption lies below 200 nm, outside the usual window. The computed values follow the textbook's trend but drift long as the chain grows (311 nm against 290 nm for octatetraene), a known tendency of this method for long conjugated chains.";
    return box;
  }

  // ================= colour =================
  function perceived(lam, width) {
    var r = 0, g = 0, b = 0, n = 0;
    for (var w = 380; w <= 780; w += 2) { var c = wlRGB(w), a = Math.exp(-Math.pow((w - lam) / width, 2) / 2); r += c[0] * (1 - 0.95 * a); g += c[1] * (1 - 0.95 * a); b += c[2] * (1 - 0.95 * a); n++; }
    var m = Math.max(r, g, b);
    return "rgb(" + [r, g, b].map(function (x) { return Math.round(255 * Math.pow(x / m, 0.9)); }).join(",") + ")";
  }
  function colorTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Absorb some colors, see the rest"));
    var ins = el("div", "ins"), sl = el("input"), so = el("span", "out");
    sl.type = "range"; sl.min = 380; sl.max = 720; sl.step = 1; sl.value = 455; sl.setAttribute("aria-label", "Wavelength absorbed, nm");
    ins.appendChild(el("span", "lab", "λmax absorbed:")); ins.appendChild(sl); ins.appendChild(so);
    var pre = el("div", "ins");
    [["β-carotene, 455 nm", 455], ["absorbs green, 530 nm", 530], ["absorbs orange-red, 620 nm", 620]].forEach(function (p) { var b = el("button", "chip", p[0]); b.addEventListener("click", function () { sl.value = p[1]; go(); }); pre.appendChild(b); });
    box.appendChild(ins); box.appendChild(pre);
    var pic = el("div"), say = el("p", "out"), note = el("p", "simpl");
    box.appendChild(pic); box.appendChild(say); box.appendChild(note);
    function go() {
      var lam = Number(sl.value), W = 640, X = function (v) { return 30 + (v - 380) / 400 * (W - 60); }, s = "";
      for (var v = 380; v < 780; v += 2) { var a = Math.exp(-Math.pow((v - lam) / 30, 2) / 2); s += '<rect x="' + X(v) + '" y="10" width="' + (X(v + 2) - X(v) + 0.6) + '" height="30" style="fill:' + wlColor(v) + '"/><rect x="' + X(v) + '" y="10" width="' + (X(v + 2) - X(v) + 0.6) + '" height="30" style="fill:#000;opacity:' + (0.9 * a).toFixed(2) + '"/>'; }
      for (var t = 400; t <= 750; t += 50) s += '<text x="' + X(t) + '" y="56" text-anchor="middle">' + t + "</text>";
      s += '<text class="ttl" x="' + (W / 2) + '" y="72" text-anchor="middle">wavelength (nm): white light with the absorbed band darkened</text>';
      s += '<rect x="' + (W / 2 - 60) + '" y="84" width="120" height="60" rx="10" style="fill:' + perceived(lam, 30) + ';stroke:var(--line)"/><text class="sub" x="' + (W / 2) + '" y="160" text-anchor="middle">what reaches your eye</text>';
      pic.innerHTML = '<svg class="ir" viewBox="0 0 ' + W + ' 168" role="img" aria-label="Visible spectrum with an absorbed band">' + s + "</svg>";
      so.textContent = lam + " nm";
      say.innerHTML = lam === 455 ? "<b>β-Carotene:</b> 11 conjugated C=C, λmax = 455 nm. It removes the blue (about 400–500 nm); the rest of white light looks yellow-orange." : "A compound absorbing around " + lam + " nm removes that part of white light; the swatch shows the mixture of everything else.";
    }
    note.textContent = "The swatch is computed by adding up all visible wavelengths except the absorbed band (an approximate color, not a measured one). β-Carotene's 455 nm and its 400–500 nm absorption are from Section 14.9.";
    sl.addEventListener("input", go);
    go();
    return box;
  }

  // ================= vision =================
  function visionTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "11-cis-Retinal and the flip that lets you see"));
    var row = el("div", "mols"), btn = el("button", "btn", "Shine light"), say = el("p", "out"), calc = el("div"), note = el("p", "simpl"), on = "11-cis";
    box.appendChild(row); box.appendChild(btn); box.appendChild(say); box.appendChild(calc); box.appendChild(note);
    function draw() {
      row.innerHTML = "";
      var r = S.retinal[on];
      row.appendChild(svgMol(r.svg, 0.95, "<b>" + r.name + "</b> (" + SUB(r.formula) + "): C11=C12 is " + (r.geo["C11=C12"] === "Z" ? "cis (Z)" : "trans (E)")));
      btn.textContent = on === "11-cis" ? "Shine light" : "Reset (the eye recycles it in several steps)";
      say.innerHTML = on === "11-cis" ? "In rod cells, 11-<i>cis</i>-retinal is bound to the protein opsin as <b>rhodopsin</b>. The C11=C12 bond (highlighted) is cis, putting a bend in the chain." : "Light has flipped C11=C12 to trans: the chain straightens, the protein changes shape (metarhodopsin II), and a nerve impulse travels along the optic nerve to the brain. Metarhodopsin II is then cleaved to all-<i>trans</i>-retinal.";
    }
    btn.addEventListener("click", function () { on = on === "11-cis" ? "all-trans" : "11-cis"; draw(); });
    var s1100 = 1100 * 365.25 * 24 * 3600;
    calc.innerHTML = '<p class="out"><b>How much does light speed it up?</b> Without light the cis–trans flip takes about 1100 years:</p>' +
      wrapDim(dimHTML([{ top: ["1100", ["yr"]] }, { top: ["365.25", ["d"]], bot: ["1", ["yr"]] }, { top: ["24", ["h"]], bot: ["1", ["d"]] }, { top: ["3600", ["s"]], bot: ["1", ["h"]] }], sci(s1100) + " s")) +
      '<p class="out">With light it takes 2 × 10⁻¹³ s, so light makes it faster by a factor of</p>' +
      wrapDim(dimHTML([{ top: [sci(s1100), ["s"]], bot: ["2 × 10⁻¹³", ["s"]] }], sci(s1100 / 2e-13)));
    note.innerHTML = "Retinal structures drawn with RDKit; the geometry of each double bond was checked by computer (CIP rules). Times from Section 14.9. <b>A correction:</b> the textbook says the retina has about 3 million rod cells and 100 million cone cells. Measurements of human retinas find the reverse: about 92 million rods and 4.6 million cones (Curcio et al., <i>J. Comp. Neurol.</i> 1990, 292, 497).";
    draw();
    return box;
  }
  function SUB(f) { return String(f).replace(/(\d+)/g, function (d) { return d.split("").map(function (c) { return String.fromCharCode(0x2080 + Number(c)); }).join(""); }); }

  var TOOLS = { uvenergy: uvenergyTool, beer: beerTool, conj: conjTool, color: colorTool, vision: visionTool };

  // ---------------- practice problems for this page (new each time) ----------------
  function makeProblem(kind) {
    var P = { kind: kind };
    if (kind === "uvenergy") {
      var nm = pick([200, 217, 250, 258, 290, 300, 350, 400]), E = eUV(nm);
      var cand = [E, E * 1000, E / 1000, eUV(nm) * 10], o = shuffle(cand.map(function (x, i) { return [x, i]; }));
      P.q = "What is the energy of one mole of photons of " + nm + " nm UV light?";
      P.options = o.map(function (x) { return sci(x[0]) + " kJ/mol"; }); P.a = o.findIndex(function (x) { return x[1] === 0; });
      var why = ["", "That's in J/mol, not kJ/mol: divide by 1000.", "Check the nm → m conversion: 1 nm = 10⁻⁹ m.", "Check the powers of ten in the conversion."];
      P.why = o.map(function (x) { return why[x[1]]; });
      P.steps = "E = (6.62 × 10⁻³⁴ J·s)(3.00 × 10⁸ m/s)/(" + nm + " × 10⁻⁹ m) × 6.02 × 10²³ /mol = " + sci(E) + " kJ/mol.";
    } else if (kind === "beer") {
      var A = pick([0.25, 0.42, 0.61, 0.735, 0.88]), e = pick([10000, 15000, 20000, 25000, 50100, 138000]), l = pick([1.00, 1.00, 0.50, 2.00]), c = A / (e * l);
      var cand2 = [c, A * e * l, e / (A * l), A / e], o2 = shuffle(cand2.map(function (x, i) { return [x, i]; }));
      P.q = "A compound with ε = " + e.toLocaleString("en-US") + " L/(mol·cm) shows A = " + A + " in a " + l.toFixed(2) + " cm cell. What is its concentration?";
      P.options = o2.map(function (x) { return sci(x[0]) + " mol/L"; }); P.a = o2.findIndex(function (x) { return x[1] === 0; });
      if (new Set(P.options).size < 4) return makeProblem(kind);
      var w2 = ["", "That multiplies instead of dividing: c = A/(ε × l).", "That's upside down: c = A/(ε × l).", "Don't forget the path length l."];
      P.why = o2.map(function (x) { return w2[x[1]]; });
      P.steps = "c = A/(ε × l) = " + A + " / (" + e.toLocaleString("en-US") + " L/(mol·cm) × " + l.toFixed(2) + " cm) = " + sci(c) + " mol/L.";
    } else if (kind === "conj") {
      if (rnd(2)) {
        var keys = Object.keys(S.window), yes = keys.filter(function (k) { return S.window[k].conj; }), no = keys.filter(function (k) { return !S.window[k].conj; });
        var right = pick(no), wr = shuffle(yes).slice(0, 3), set = shuffle([right].concat(wr));
        P.q = "Which compound would <b>not</b> show a UV absorption between 200 and 400 nm?";
        P.options = set.map(function (k) { return S.window[k].name; }); P.a = set.indexOf(right);
        P.why = set.map(function (k) { return k === right ? "" : S.window[k].name + " has a conjugated π system (or an aromatic ring), so it absorbs in that window."; });
        P.steps = S.window[right].name + " has no conjugated π system, so its absorption lies below 200 nm.";
      } else {
        var t = Object.keys(S.table), a = pick(t), b = pick(t.filter(function (k) { return S.table[k].lmax !== S.table[a].lmax; })), hi = S.table[a].lmax > S.table[b].lmax ? a : b;
        var set2 = shuffle([a, b]);
        P.q = "Which absorbs at the longer wavelength?";
        P.options = set2.map(function (k) { return S.table[k].name; }); P.a = set2.indexOf(hi);
        P.why = set2.map(function (k) { return k === hi ? "" : S.table[k].name + " absorbs at " + S.table[k].lmax + " nm, the shorter of the two."; });
        P.steps = S.table[a].name + ": " + S.table[a].lmax + " nm; " + S.table[b].name + ": " + S.table[b].lmax + " nm (Table 14.2).";
      }
    } else if (kind === "color") {
      var Q = pick([
        ["β-Carotene absorbs light of 400–500 nm. What color does it appear?", ["yellow-orange", "blue", "colorless", "violet"], 0, "We see white light with the blue removed."],
        ["Why is cholesterol colorless?", ["It has no extended conjugation, so it absorbs no visible light", "It absorbs all visible light", "It has 11 conjugated double bonds", "It is a protein"], 0, "Only extended conjugation pushes absorption into the visible."],
        ["Which change happens when light strikes rhodopsin?", ["the C11=C12 bond of retinal goes from cis to trans", "retinal is oxidized to an acid", "opsin is hydrolyzed first", "the C=O of retinal is reduced"], 0, "Light isomerizes 11-cis-retinal; the shape change triggers the nerve signal."],
        ["The visible region spans about:", ["400–800 nm", "200–400 nm", "800–1200 nm", "100–200 nm"], 0, "It lies just beyond the UV."],
        ["Dietary β-carotene is converted in the body to:", ["vitamin A, then retinal", "cholesterol", "opsin", "rhodopsin directly"], 0, "Liver enzymes make vitamin A, which is oxidized to retinal."]
      ]);
      var idx = shuffle([0, 1, 2, 3]);
      P.q = Q[0]; P.options = idx.map(function (i) { return Q[1][i]; }); P.a = idx.indexOf(Q[2]);
      P.why = idx.map(function (i) { return i === Q[2] ? "" : Q[3]; }); P.steps = Q[3];
    }
    return P;
  }
  window.__page = { makeProblem: makeProblem, eUV: eUV, beerSteps: beerSteps, UV: UV };
