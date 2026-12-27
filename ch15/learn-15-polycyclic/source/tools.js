  function sub(n) { return String(n).replace(/\d/g, function (c) { return String.fromCharCode(0x2080 + Number(c)); }); }
  function SUB(f) { return String(f).replace(/(\d+)/g, function (d) { return sub(d); }); }
  function svgMol(svg, scale, name) {
    var w = el("span", "mol"); w.innerHTML = svg;
    var s = w.querySelector("svg");
    if (s && scale) { var vb = s.getAttribute("viewBox").split(/\s+/).map(Number); s.style.width = Math.round(vb[2] * scale) + "px"; s.style.height = Math.round(vb[3] * scale) + "px"; }
    if (name) w.appendChild(el("span", "nm", name));
    return w;
  }
  function chipRow(list, cur, on) {
    var row = el("div", "ins");
    list.forEach(function (it) { var b = el("button", "chip", it[1]); b.setAttribute("data-k", it[0]); b.addEventListener("click", function () { on(it[0]); }); row.appendChild(b); });
    row.sync = function (k) { each(row.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-k") === k)); }); };
    return row;
  }

  // ================= polycyclic aromatics =================
  function pahTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Fused benzene rings"));
    var cur = "naphthalene", row = el("div", "mols"), say = el("p", "out"), res = el("div"), note = el("p", "simpl");
    var chips = chipRow(Object.keys(S.pah).map(function (k) { return [k, k]; }), cur, function (k) { cur = k; go(); });
    box.appendChild(chips); box.appendChild(row); box.appendChild(say); box.appendChild(res); box.appendChild(note);
    function go() {
      chips.sync(cur); var P = S.pah[cur];
      row.innerHTML = ""; row.appendChild(svgMol(P.svg, 1.6, cur + " · " + SUB(P.formula)));
      say.innerHTML = "<b>" + cur + "</b> (" + SUB(P.formula) + "): " + P.note;
      res.innerHTML = "";
      if (cur === "naphthalene") {
        res.appendChild(el("p", "out", "<b>Its three resonance forms</b> (every way to place five C=C so that each carbon is in exactly one). None alone is the real molecule; the 10 π electrons are spread over both rings:"));
        var r = el("div", "mols"); r.style.alignItems = "center";
        S.res.forEach(function (svg, i) { if (i) r.appendChild(el("span", "lab", "↔")); r.appendChild(svgMol(svg, 1.35)); });
        res.appendChild(r);
        res.appendChild(el("div", null, wrapDim(dimHTML([{ top: ["250", ["kJ"]], bot: ["1", ["mol"]] }, { top: ["1", ["kcal"]], bot: ["4.184", ["kJ"]] }], "59.8 kcal/mol, about 60 kcal/mol"))));
        var hb = el("p", "out", "Benzene's stabilization is about 150 kJ/mol, so naphthalene's 250 kJ/mol is less than two benzene rings' worth (2 × 150 kJ/mol = 300 kJ/mol).");
        res.appendChild(hb);
      } else if (cur === "azulene") {
        res.appendChild(el("p", "out", "Problem 15-11: is azulene aromatic? Count its π electrons around the outside of the two rings, and draw a second resonance form by moving the double bonds."));
      }
    }
    note.innerHTML = "Facts from Section 15.6 of the textbook. Structures drawn with RDKit; naphthalene's resonance forms were enumerated by RDKit rather than drawn by hand. The 4<i>n</i> + 2 rule strictly applies only to single rings, so it isn't used to judge the larger fused systems.";
    go();
    return box;
  }

  // ================= fused heterocycles =================
  function fusedNTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Count the π electrons from each nitrogen"));
    var cur = "purine", show = false, row = el("div", "mols"), say = el("div"), bio = el("div", "mols"), btn = el("button", "btn ghost", ""), note = el("p", "simpl");
    var chips = chipRow(Object.keys(S.het).map(function (k) { return [k, k]; }), cur, function (k) { cur = k; show = false; go(); });
    btn.addEventListener("click", function () { show = !show; go(); });
    var b2 = el("div", "ins"); b2.appendChild(btn);
    box.appendChild(chips); box.appendChild(row); box.appendChild(b2); box.appendChild(say); box.appendChild(bio); box.appendChild(note);
    var BIO = { quinoline: ["quinine"], indole: ["tryptophan"], purine: ["adenine", "guanine"], isoquinoline: [] };
    function go() {
      chips.sync(cur); var H = S.het[cur];
      row.innerHTML = ""; row.appendChild(svgMol(show ? H.svgN : H.svg, 1.6, cur + " · " + SUB(H.formula) + " · nitrogens shaded"));
      btn.textContent = show ? "Hide the counts" : "Show each N's π electrons";
      var nC = H.pi - H.N.reduce(function (a, n) { return a + n.pi; }, 0);
      var py = H.N.filter(function (n) { return n.pi === 1; }).length, pr = H.N.length - py;
      say.innerHTML = show ? '<p class="out">' + (py ? py + " pyridine-like N (in a C=N double bond): " + py + " × 1 = " + py + " π electron" + (py > 1 ? "s" : "") + ". " : "") + (pr ? pr + " pyrrole-like N–H (lone pair in the p orbital): " + pr + " × 2 = " + 2 * pr + " π electrons. " : "") +
        nC + " carbons in the rings: " + nC + " × 1 = " + nC + ". <b>Total: " + H.pi + " π electrons</b> over the fused ring system." + (cur === "purine" ? " (Problem 15-12.)" : "") + "</p>" :
        '<p class="out">For each shaded N, ask: is it in a ring double bond (pyridine-like, 1 π electron) or bonded to H with no double bond (pyrrole-like, 2 π electrons)? Then show the counts to check.</p>';
      bio.innerHTML = "";
      BIO[cur].forEach(function (k) { var B = S.bio[k]; bio.appendChild(svgMol(B.svg, 1.25, "<b>" + k + "</b>, " + B.role + " (" + B.ring + " ring shaded)")); });
    }
    note.innerHTML = "Facts from Section 15.6 of the textbook. Each nitrogen's contribution was counted from a Kekulé structure with RDKit, and the ring in each biomolecule was found by a substructure search.";
    go();
    return box;
  }

  // ================= IR: substitution pattern =================
  var OOP = { mono: { name: "monosubstituted", ex: "toluene", bands: [[690, 710], [730, 770]] }, ortho: { name: "ortho-disubstituted", ex: "o-xylene", bands: [[735, 770]] },
    meta: { name: "meta-disubstituted", ex: "m-xylene", bands: [[690, 710], [810, 850]] }, para: { name: "para-disubstituted", ex: "p-xylene", bands: [[810, 840]] } };
  var AIR = null; try { AIR = JSON.parse(document.getElementById("arom_ir").textContent); } catch (e) { AIR = null; }
  var AIRKEY = { mono: "toluene", ortho: "oxylene", meta: "mxylene", para: "pxylene" };
  function irSVG(pat, W) {
    W = W || 660; var Hh = 226, L0 = 40, R0 = W - 16, T0 = 22, B0 = 170, x = function (nu) { return L0 + (4000 - nu) / 3400 * (R0 - L0); };
    var pts = [], comp = AIR && AIR[AIRKEY[pat]];
    if (comp) {   // computed spectrum: each computed band (B3LYP/6-31G*, scaled) spread into a 10 cm-1 wide line
      var Imax = 0, F = comp.freq, I = comp.intensity;
      var spec = function (nu) { var a = 0; for (var k = 0; k < F.length; k++) a += I[k] / (1 + Math.pow((nu - F[k]) / 5, 2)); return a; };
      for (var n0 = 4000; n0 >= 600; n0 -= 2) Imax = Math.max(Imax, spec(n0));
      for (var nu0 = 4000; nu0 >= 600; nu0 -= 2) pts.push(x(nu0).toFixed(1) + "," + (T0 + (B0 - T0) * Math.min(0.97, 0.95 * spec(nu0) / Imax)).toFixed(1));
    } else {
      var bands = [[3030, 0.22, 18], [2925, 0.45, 26], [2870, 0.3, 18], [1600, 0.45, 9], [1500, 0.6, 9], [1460, 0.35, 9], [1940, 0.08, 14], [1860, 0.07, 14], [1790, 0.06, 14], [1730, 0.05, 14]];
      OOP[pat].bands.forEach(function (b) { bands.push([(b[0] + b[1]) / 2, 0.85, 7]); });
      for (var nu = 4000; nu >= 600; nu -= 4) {
        var a = 0; bands.forEach(function (b) { a += b[1] * Math.exp(-0.5 * Math.pow((nu - b[0]) / b[2], 2)); });
        pts.push(x(nu).toFixed(1) + "," + (T0 + (B0 - T0) * Math.min(0.95, a)).toFixed(1));
      }
    }
    var s = '<rect x="' + x(900) + '" y="' + T0 + '" width="' + (x(690) - x(900)) + '" height="' + (B0 - T0) + '" style="fill:var(--accent);opacity:.08"/>';
    OOP[pat].bands.forEach(function (b) { s += '<rect x="' + x(b[1]) + '" y="' + T0 + '" width="' + (x(b[0]) - x(b[1])) + '" height="' + (B0 - T0) + '" style="fill:#c0392b;opacity:.15"/>'; });
    s += '<polyline points="' + pts.join(" ") + '" style="fill:none;stroke:currentColor;stroke-width:1.6"/>';
    s += '<line class="ax" x1="' + L0 + '" x2="' + R0 + '" y1="' + (B0 + 8) + '" y2="' + (B0 + 8) + '"/>';
    [4000, 3500, 3000, 2500, 2000, 1500, 1000].forEach(function (t) { s += '<text x="' + x(t) + '" y="' + (B0 + 22) + '" text-anchor="middle">' + t + "</text>"; });
    s += '<text class="ttl" x="' + ((L0 + R0) / 2) + '" y="' + (B0 + 40) + '" text-anchor="middle">wavenumber (cm⁻¹); dips are absorptions</text>';
    var lab = [[3045, "Ar–H 3030", "end"], [2905, "CH₃ C–H", "start"], [1900, "overtones", "end"], [1612, "1600", "end"], [1488, "1500", "start"], [795, "690–900", "middle"]];
    if (comp) lab = lab.filter(function (l) { return l[1] !== "overtones"; });
    lab.forEach(function (l) { s += '<text class="sub" x="' + x(l[0]) + '" y="' + (T0 - 3) + '" text-anchor="' + l[2] + '">' + l[1] + "</text>"; });
    return '<svg class="ir" viewBox="0 0 ' + W + " " + Hh + '" role="img" aria-label="Schematic IR spectrum of ' + OOP[pat].ex + '">' + s + "</svg>";
  }
  function irpatternTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Read the substitution pattern from the IR spectrum"));
    var cur = "para", pic = el("div"), tab = el("div"), say = el("p", "out"), note = el("p", "simpl");
    var chips = chipRow(Object.keys(OOP).map(function (k) { return [k, OOP[k].name + " (" + OOP[k].ex + ")"]; }), cur, function (k) { cur = k; go(); });
    box.appendChild(chips); box.appendChild(pic); box.appendChild(say); box.appendChild(tab); box.appendChild(note);
    function go() {
      chips.sync(cur); pic.innerHTML = irSVG(cur);
      var o = OOP[cur];
      var comp = AIR && AIR[AIRKEY[cur]], strong = "";
      if (comp) {
        var ks = []; comp.freq.forEach(function (f, k) { if (f >= 650 && f <= 950) ks.push(k); });
        var imax = Math.max.apply(null, comp.intensity);
        ks = ks.filter(function (k) { return comp.intensity[k] > 0.15 * Math.max.apply(null, ks.map(function (j) { return comp.intensity[j]; })); });
        strong = " Computed strong bands in this region: " + ks.map(function (k) { return Math.round(comp.freq[k]) + " cm⁻¹"; }).join(", ") + ".";
      }
      say.innerHTML = "<b>" + o.ex + "</b> (" + o.name + "): textbook out-of-plane C–H bending " + (o.bands.length > 1 ? "bands" : "band") + " at " + o.bands.map(function (b) { return b[0] + "–" + b[1] + " cm⁻¹"; }).join(" and ") + " (red)." + strong + " The 3030, 1500 and 1600 cm⁻¹ bands only say \"aromatic ring\"; the 690–900 cm⁻¹ region (shaded) tells the pattern.";
      tab.innerHTML = '<table class="nums"><tr><th>Pattern</th><th>Out-of-plane bands (cm⁻¹)</th></tr>' + Object.keys(OOP).map(function (k) { return "<tr" + (k === cur ? ' style="font-weight:600"' : "") + "><td>" + OOP[k].name + "</td><td>" + OOP[k].bands.map(function (b) { return b[0] + "–" + b[1]; }).join(" and ") + "</td></tr>"; }).join("") + "</table>";
    }
    note.innerHTML = AIR ? "<b>Computed</b> spectra (B3LYP/6-31G*, wavenumbers scaled by 0.9614, for one molecule in the gas phase), the same calculation as the Chapter 12 vibrations figure; the red bands are the textbook's ranges from Section 15.7. The computed out-of-plane bands come out about 2–50 cm⁻¹ below those ranges (the single scale factor is fitted to higher-wavenumber bands and undercorrects these low ones), but the pattern is mostly reproduced: mono and meta show a band near 680–690 cm⁻¹ beside a stronger, higher one (the lower band is weak in m-xylene), ortho and para show one band, and ortho's is lowest and para's highest. Weak overtone bands (1660–2000 cm⁻¹) don't appear in a calculation like this one, which finds only the fundamental vibrations. The methyl C–H bands near 2900 cm⁻¹ come from the CH₃ groups." :
      "A <b>schematic</b> spectrum drawn from the band positions in Section 15.7 (each out-of-plane band placed at the middle of its range), not a measured spectrum. The methyl C–H bands near 2900 cm⁻¹ come from the CH₃ groups of the examples.";
    go();
    return box;
  }

  // ================= UV bands =================
  function uvbandTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Benzene's UV bands and their energies"));
    var ins = el("div", "ins"), sl = el("input"), lab = el("span", "lab"), pic = el("div"), out = el("div"), note = el("p", "simpl");
    sl.type = "range"; sl.min = 180; sl.max = 300; sl.step = 1; sl.value = 255; sl.setAttribute("aria-label", "Wavelength in nm");
    ins.appendChild(el("span", "lab", "Wavelength")); ins.appendChild(sl); ins.appendChild(lab);
    var marks = el("div", "ins");
    [[184, "184 nm"], [202, "202 nm"], [255, "255 nm"]].forEach(function (m) { var b = el("button", "chip", "benzene " + m[1]); b.addEventListener("click", function () { sl.value = m[0]; go(); }); marks.appendChild(b); });
    box.appendChild(marks); box.appendChild(ins); box.appendChild(pic); box.appendChild(out); box.appendChild(note);
    function go() {
      var l = Number(sl.value); lab.textContent = l + " nm";
      var W = 640, H = 170, L0 = 40, R0 = W - 16, T0 = 14, B0 = 128, x = function (v) { return L0 + (v - 180) / 120 * (R0 - L0); }, y = function (v) { return B0 - (B0 - T0) * v; };
      var pts = [], bands = [[184, 1.0, 5], [202, 0.55, 6], [249, 0.06, 2], [255, 0.075, 2], [261, 0.06, 2], [243, 0.04, 2], [267, 0.03, 2]];
      for (var v = 180; v <= 300; v += 0.5) { var a = 0; bands.forEach(function (b) { a += b[1] * Math.exp(-0.5 * Math.pow((v - b[0]) / b[2], 2)); }); pts.push(x(v).toFixed(1) + "," + y(Math.min(1, a)).toFixed(1)); }
      var s = '<rect x="' + x(255) + '" y="' + T0 + '" width="' + (x(275) - x(255)) + '" height="' + (B0 - T0) + '" style="fill:var(--accent);opacity:.1"/>';
      s += '<polyline points="' + pts.join(" ") + '" style="fill:none;stroke:currentColor;stroke-width:1.6"/>';
      s += '<line x1="' + x(l) + '" x2="' + x(l) + '" y1="' + T0 + '" y2="' + B0 + '" style="stroke:#c0392b;stroke-width:1.5;stroke-dasharray:4 3"/>';
      s += '<line class="ax" x1="' + L0 + '" x2="' + R0 + '" y1="' + (B0 + 4) + '" y2="' + (B0 + 4) + '"/>';
      for (var t = 180; t <= 300; t += 20) s += '<text x="' + x(t) + '" y="' + (B0 + 18) + '" text-anchor="middle">' + t + "</text>";
      s += '<text class="ttl" x="' + ((L0 + R0) / 2) + '" y="' + (B0 + 34) + '" text-anchor="middle">wavelength (nm); shaded: the weaker band region, 255–275 nm</text>';
      s += '<text class="sub" x="' + (x(255) + 4) + '" y="' + (y(0.12) - 4) + '">fine structure ×10</text>';
      pic.innerHTML = '<svg class="ir" viewBox="0 0 ' + W + " " + H + '" role="img" aria-label="Schematic UV spectrum of benzene">' + s + "</svg>";
      var E = H_ * C_ / (l * 1e-9) * NA_ / 1000;
      out.innerHTML = '<p class="out">Energy of 1 mol of photons at ' + l + " nm:</p>" +
        wrapDim(dimHTML([{ top: ["6.62 × 10⁻³⁴", ["J", "s"]] }, { top: ["3.00 × 10⁸", ["m"]], bot: ["1", ["s"]] }, { top: ["1", []], bot: [l + " × 10⁻⁹", ["m"]] }, { top: ["6.02 × 10²³", []], bot: ["1", ["mol"]] }, { top: ["1", ["kJ"]], bot: ["1000", ["J"]] }], Math.round(E) + " kJ/mol"));
    }
    sl.addEventListener("input", go);
    note.innerHTML = "A <b>schematic</b> spectrum from the band positions in Section 15.7 (benzene: 184, 202 and 255 nm; aromatic compounds generally: a strong band near 205 nm and a weaker one at 255–275 nm). Peak heights are illustrative, and the weak band is drawn 10 times taller than its real size so that it shows.";
    go();
    return box;
  }

  // ================= ring current =================
  function ringcurrentTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "The ring current: why aromatic H's are far downfield"));
    var cur = "benzene", pic = el("div"), scale = el("div"), say = el("p", "out"), note = el("p", "simpl");
    var chips = chipRow([["benzene", "benzene"], ["cot", "cyclooctatetraene"], ["annulene", "[18]annulene"]], cur, function (k) { cur = k; go(); });
    box.appendChild(chips); box.appendChild(pic); box.appendChild(scale); box.appendChild(say); box.appendChild(note);
    function ringPic() {
      var W = 640, H = 236, cx = 250, cy = 124, s = "";
      s += '<defs><marker id="rcarr" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" style="fill:currentColor"/></marker><marker id="rcarr2" viewBox="0 0 10 10" refX="8" refY="5" markerWidth="6" markerHeight="6" orient="auto-start-reverse"><path d="M0,0 L10,5 L0,10 z" style="fill:var(--accent)"/></marker></defs>';
      s += '<line x1="40" x2="40" y1="200" y2="30" style="stroke:currentColor;stroke-width:2.5" marker-end="url(#rcarr)"/><text class="sub" x="48" y="40">applied field B₀</text>';
      if (cur === "cot") {
        // tub shape: no ring current
        s += '<polyline points="130,120 165,150 205,128 255,128 295,150 330,120" style="fill:none;stroke:currentColor;stroke-width:2.5"/><polyline points="130,120 165,100 205,124" style="fill:none;stroke:currentColor;stroke-width:1.5;stroke-dasharray:4 3"/><polyline points="255,124 295,100 330,120" style="fill:none;stroke:currentColor;stroke-width:1.5;stroke-dasharray:4 3"/>';
        s += '<text class="sub" x="230" y="190" text-anchor="middle">tub-shaped: no cyclic π system, so no ring current</text>';
      } else {
        var rx = cur === "annulene" ? 135 : 95, ry = 26;
        // induced field loops: down through the middle of the ring, back up outside it
        var aL = (rx + 34) / 2;
        [-1, 1].forEach(function (sg) {
          var lc = cx + sg * aL;
          s += '<ellipse cx="' + lc + '" cy="' + cy + '" rx="' + aL + '" ry="78" style="fill:none;stroke:var(--accent);stroke-width:1.4;stroke-dasharray:5 3"/>';
          s += '<line x1="' + (lc + sg * aL) + '" x2="' + (lc + sg * aL) + '" y1="' + (cy + 18) + '" y2="' + (cy - 16) + '" style="stroke:var(--accent);stroke-width:2.2" marker-end="url(#rcarr2)"/>';
        });
        s += '<line x1="' + cx + '" x2="' + cx + '" y1="' + (cy - 34) + '" y2="' + (cy + 16) + '" style="stroke:var(--accent);stroke-width:2.2" marker-end="url(#rcarr2)"/>';
        s += '<ellipse cx="' + cx + '" cy="' + cy + '" rx="' + rx + '" ry="' + ry + '" style="fill:none;stroke:currentColor;stroke-width:3"/>';
        s += '<path d="M ' + (cx - 30) + " " + (cy + ry + 1) + " L " + (cx + 30) + " " + (cy + ry + 1) + '" style="stroke:currentColor;stroke-width:2" marker-end="url(#rcarr)"/><text class="sub" x="' + (cx - 14) + '" y="' + (cy + ry + 18) + '" text-anchor="end">circulating π electrons</text>';
        s += '<circle cx="' + (cx + rx + 14) + '" cy="' + cy + '" r="7" style="fill:#c0392b;opacity:.8"/><text class="sub" x="' + (cx + rx + 26) + '" y="' + (cy + 4) + '">H outside: field adds, deshielded</text>';
        if (cur === "annulene") s += '<circle cx="' + (cx + 40) + '" cy="' + (cy - 4) + '" r="7" style="fill:#1e8449;opacity:.85"/><text class="sub" x="' + (cx + 14) + '" y="' + (cy + ry + 18) + '" style="fill:#1e8449">H inside: field opposes, shielded</text>';
        s += '<text class="sub" x="' + (cx + 8) + '" y="' + (cy - 82) + '" text-anchor="start">induced field (dashed)</text>';
      }
      return '<svg class="ir" viewBox="0 0 ' + W + " " + H + '" role="img" aria-label="Ring current in a magnetic field">' + s + "</svg>";
    }
    function deltaScale() {
      var W = 640, H = 112, L0 = 24, R0 = W - 16, x = function (d) { return L0 + (10 - d) / 14 * (R0 - L0); }, s = "";
      [[6.5, 8.0, "aryl H", "var(--accent)"], [4.5, 6.5, "vinylic H", "var(--muted)"], [2.3, 3.0, "benzylic H", "#1e8449"]].forEach(function (r, i) {
        s += '<rect x="' + x(r[1]) + '" y="' + (14 + i * 0) + '" width="' + (x(r[0]) - x(r[1])) + '" height="22" rx="3" style="fill:' + r[3] + ';opacity:.22"/><text class="sub" x="' + ((x(r[0]) + x(r[1])) / 2) + '" y="' + 30 + '" text-anchor="middle">' + r[2] + "</text>";
      });
      var M = cur === "benzene" ? [[7.37, "benzene 7.37"]] : cur === "cot" ? [[5.78, "COT 5.78"], [7.37, "benzene 7.37"]] : [[9.3, "outside H 9.3 (12 H)"], [-3.0, "inside H −3.0 (6 H)"]];
      M.forEach(function (m, i) { var xx = x(m[0]), an = xx < 150 ? "start" : xx > W - 150 ? "end" : "middle"; s += '<line x1="' + xx + '" x2="' + xx + '" y1="40" y2="70" style="stroke:' + (i && cur === "cot" ? "var(--muted)" : "#c0392b") + ';stroke-width:2.5"/><text class="sub" x="' + (an === "start" ? xx - 6 : an === "end" ? xx + 6 : xx) + '" y="54" text-anchor="' + an + '" dx="' + (an === "start" ? 12 : an === "end" ? -12 : 0) + '">' + m[1] + "</text>"; });
      s += '<line class="ax" x1="' + L0 + '" x2="' + R0 + '" y1="70" y2="70"/>';
      for (var t = 10; t >= -4; t -= 2) s += '<text x="' + x(t) + '" y="102" text-anchor="middle">' + String(t).replace("-", "−") + "</text>";
      return '<svg class="ir" viewBox="0 0 ' + W + " " + H + '" role="img" aria-label="Chemical shift scale, δ">' + s + "</svg>";
    }
    var TXT = {
      benzene: "<b>Benzene, 7.37 δ.</b> The applied field makes the π electrons circulate around the ring. Their small induced field opposes B₀ inside the ring but adds to it outside, where the hydrogens are, so the H's feel a stronger field: deshielded, downfield.",
      cot: "<b>Cyclooctatetraene, 5.78 δ.</b> Not aromatic: no ring current, so its H's absorb in the ordinary vinylic range, like an alkene. A ring current is a test of aromaticity.",
      annulene: "<b>[18]annulene</b>, an aromatic 18 π-electron ring big enough to have hydrogens inside it: the 12 outside H's are deshielded (9.3 δ) and the 6 inside H's, where the induced field opposes B₀, are strongly shielded (−3.0 δ), upfield even of TMS."
    };
    function go() { chips.sync(cur); pic.innerHTML = ringPic(); scale.innerHTML = deltaScale(); say.innerHTML = TXT[cur]; }
    note.innerHTML = "Shifts and ranges from Section 15.7 of the textbook. The drawing is a sketch of the induced field, not to scale.";
    go();
    return box;
  }

  // ================= p-bromotoluene 1H spectrum =================
  function pbtTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "¹H NMR of p-bromotoluene"));
    var row = el("div", "mols"), pic = el("div"), zoom = el("div"), say = el("p", "out"), c13 = el("div"), note = el("p", "simpl"), sel = 0;
    var PK = [{ d: 7.37, n: 2, mult: "d", col: "#e0864f", who: "the 2 ring H's next to Br" }, { d: 7.04, n: 2, mult: "d", col: "#4f93d6", who: "the 2 ring H's next to CH₃" }, { d: 2.26, n: 3, mult: "s", col: "#3fa45b", who: "the 3 benzylic CH₃ H's" }];
    var MHZ = 300, J = 8.0;
    row.appendChild(svgMol(S.pbt.svg, 1, "p-bromotoluene · " + SUB(S.pbt.formula) + " · colors match the peaks"));
    box.appendChild(row); box.appendChild(pic); box.appendChild(zoom); box.appendChild(say); box.appendChild(c13); box.appendChild(note);
    function lines(p) { if (p.mult === "s") return [[p.d, 1]]; var h = J / MHZ / 2; return [[p.d + h, 0.5], [p.d - h, 0.5]]; }
    function spec(lo, hi, W, H, big) {
      var L0 = 24, R0 = W - 16, T0 = 12, B0 = H - 34, x = function (d) { return L0 + (hi - d) / (hi - lo) * (R0 - L0); }, s = "", w = (hi - lo) / (big ? 600 : 260);
      PK.forEach(function (p, i) {
        var pts = [], L = lines(p);
        for (var d = Math.max(lo, p.d - 0.2); d <= Math.min(hi, p.d + 0.2); d += w / 4) {
          var a = 0; L.forEach(function (l) { a += l[1] * p.n / 3 / (1 + Math.pow((d - l[0]) / (big ? 0.0025 : w), 2)); });
          pts.push(x(d).toFixed(1) + "," + (B0 - (B0 - T0) * Math.min(1, a)).toFixed(1));
        }
        if (pts.length) s += '<polyline points="' + pts.join(" ") + '" style="fill:none;stroke:' + p.col + ";stroke-width:" + (i === sel ? 2.6 : 1.6) + '"/>';
        if (!big && p.d >= lo && p.d <= hi) s += '<rect class="hit" data-i="' + i + '" x="' + (x(p.d) - 14) + '" y="' + T0 + '" width="28" height="' + (B0 - T0) + '" style="fill:transparent;cursor:pointer"/><text class="sub" x="' + x(p.d) + '" y="' + (T0 + 8) + '" text-anchor="' + (p.d > 7.2 ? "end" : p.d > 6 ? "start" : "middle") + '" style="fill:' + p.col + '">' + p.n + " H</text>";
      });
      s += '<line class="ax" x1="' + L0 + '" x2="' + R0 + '" y1="' + (B0 + 2) + '" y2="' + (B0 + 2) + '"/>';
      var step = big ? 0.1 : 1;
      for (var t = Math.ceil(lo / step) * step; t <= hi + 1e-9; t += step) s += '<text x="' + x(t) + '" y="' + (B0 + 16) + '" text-anchor="middle">' + (big ? t.toFixed(1) : t) + "</text>";
      s += '<text class="ttl" x="' + ((L0 + R0) / 2) + '" y="' + (H - 2) + '" text-anchor="middle">δ (ppm)' + (big ? ", expanded: each doublet's two lines are 8 Hz apart" : "") + "</text>";
      return '<svg class="ir" viewBox="0 0 ' + W + " " + H + '" role="img" aria-label="Simulated 1H NMR spectrum of p-bromotoluene' + (big ? ", aromatic region expanded" : "") + '">' + s + "</svg>";
    }
    function go() {
      pic.innerHTML = spec(0, 8.5, 640, 170, false);
      zoom.innerHTML = spec(6.9, 7.5, 640, 140, true);
      each(pic.querySelectorAll(".hit"), function (h) { h.addEventListener("click", function () { sel = Number(h.getAttribute("data-i")); go(); }); });
      var p = PK[sel];
      say.innerHTML = '<b style="color:' + p.col + '">' + p.d + " δ, " + (p.mult === "d" ? "doublet" : "singlet") + ", " + p.n + " H:</b> " + p.who + "." +
        (p.mult === "d" ? " Each ring H has one neighboring ring H that isn't equivalent to it, so its peak is split into a doublet." : " No H's on the neighboring carbon: a singlet, in the benzylic range (2.3–3.0 δ).") +
        " Peak areas: 2 : 2 : 3. Click a peak.";
      var W = 640, H = 70, x = function (d) { return 24 + (220 - d) / 220 * (W - 40); };
      c13.innerHTML = '<p class="out"><b>¹³C NMR:</b> aromatic carbons absorb at 110–140 δ, the same region as alkene carbons, so a ¹³C peak there alone doesn\'t prove an aromatic ring.</p><svg class="ir" viewBox="0 0 ' + W + " " + H + '" role="img" aria-label="13C shift range of aromatic carbons"><rect x="' + x(140) + '" y="8" width="' + (x(110) - x(140)) + '" height="22" rx="3" style="fill:var(--accent);opacity:.25"/><text class="sub" x="' + x(125) + '" y="24" text-anchor="middle">aromatic C</text><line class="ax" x1="24" x2="' + (W - 16) + '" y1="36" y2="36"/>' +
        [220, 180, 140, 100, 60, 20].map(function (t) { return '<text x="' + x(t) + '" y="52" text-anchor="middle">' + t + "</text>"; }).join("") + '<text class="ttl" x="' + (W / 2) + '" y="67" text-anchor="middle">¹³C δ (ppm)</text></svg>';
    }
    note.innerHTML = "Simulated from the shifts and 2 : 2 : 3 areas given in Section 15.7 (7.37, 7.04 and 2.26 δ). The 300 MHz field and the 8 Hz coupling constant are assumed for the drawing; the assignment of the two doublets (H next to Br further downfield) is the usual one, not stated in the text.";
    go();
    return box;
  }
  var TOOLS = { pah: pahTool, fusedN: fusedNTool, irpattern: irpatternTool, uvband: uvbandTool, ringcurrent: ringcurrentTool, pbt: pbtTool };

  // ---------------- practice problems for this page (new each time) ----------------
  function makeProblem(kind) {
    var P = { kind: kind };
    function setOpts(list, ans, why, steps) { var idx = shuffle(list.map(function (x, i) { return i; })); P.options = idx.map(function (i) { return list[i]; }); P.a = idx.indexOf(ans); P.why = idx.map(function (i) { return i === ans ? "" : why; }); P.steps = steps; }
    if (kind === "oop") {
      var k = pick(Object.keys(OOP)), o = OOP[k], v = o.bands.map(function (b) { return b[0] + 5 * Math.floor(Math.random() * ((b[1] - b[0]) / 5 + 1)); });
      P.q = "An aromatic compound shows IR bands at 3030, 1500 and 1600 cm⁻¹ and strong bands at " + v.join(" and ") + " cm⁻¹ (and no others between 690 and 900 cm⁻¹). What is its substitution pattern?";
      var L = ["monosubstituted", "ortho-disubstituted", "meta-disubstituted", "para-disubstituted"];
      setOpts(L, ["mono", "ortho", "meta", "para"].indexOf(k), "Compare with the table: mono 690–710 + 730–770; ortho 735–770; meta 690–710 + 810–850; para 810–840 cm⁻¹.", o.name + ": " + o.bands.map(function (b) { return b[0] + "–" + b[1]; }).join(" and ") + " cm⁻¹.");
    } else if (kind === "shift") {
      var R = pick([["aromatic (aryl) H", 6.6, 7.9], ["vinylic H", 4.7, 6.3], ["benzylic H", 2.35, 2.95]]), d = (R[1] + Math.random() * (R[2] - R[1])).toFixed(2);
      P.q = "A ¹H NMR peak at " + d + " δ most likely belongs to:";
      var L2 = ["aromatic (aryl) H", "vinylic H", "benzylic H", "inside H of [18]annulene"];
      setOpts(L2, L2.indexOf(R[0]), "Aryl 6.5–8.0 δ; vinylic 4.5–6.5 δ; benzylic 2.3–3.0 δ; inside H of [18]annulene −3.0 δ.", R[0] + ": " + { "aromatic (aryl) H": "6.5–8.0 δ", "vinylic H": "4.5–6.5 δ", "benzylic H": "2.3–3.0 δ" }[R[0]] + ".");
    } else if (kind === "fusedN") {
      var hk = pick(Object.keys(S.het)), H = S.het[hk];
      if (Math.random() < 0.5) {
        P.q = "How many π electrons does the fused ring system of " + hk + " hold?";
        P.figure = H.svg;
        setOpts(["10", "8", "12", "14"], 0, "Count 1 per ring carbon, 1 per pyridine-like N, 2 per pyrrole-like N–H.", "Total " + H.pi + " π electrons.");
      } else {
        var py = H.N.filter(function (n) { return n.pi === 1; }).length;
        P.q = "How many of the ring nitrogens of " + hk + " are pyridine-like (1 π electron each)?";
        P.figure = H.svg;
        var nums = ["0", "1", "2", "3", "4"].slice(0, Math.max(3, H.N.length + 1));
        setOpts(nums, py, "A pyridine-like N is in a ring double bond; a pyrrole-like N carries an H and gives its lone pair.", hk + ": " + H.N.map(function (n) { return n.kind + " (" + n.pi + ")"; }).join(", ") + ".");
      }
    } else if (kind === "pah") {
      var Q = pick([
        ["Naphthalene's aromatic stabilization is about:", ["250 kJ/mol", "150 kJ/mol", "354 kJ/mol", "25 kJ/mol"], "About 250 kJ/mol (60 kcal/mol)."],
        ["Naphthalene heated with Br₂ and Fe gives:", ["1-bromonaphthalene + HBr", "a dibromide addition product", "2-bromonaphthalene only", "no reaction"], "Substitution at C1 (75 %), like benzene."],
        ["Which compound in tobacco smoke is a polycyclic aromatic carcinogen?", ["benzo[a]pyrene", "naphthalene", "azulene", "indole"], "Section 15.6."],
        ["Which amino acid contains an indole ring?", ["tryptophan", "histidine", "phenylalanine", "tyrosine"], "Section 15.6."],
        ["Adenine and guanine are built on which ring system?", ["purine", "pyrimidine", "quinoline", "indole"], "Cytosine, thymine and uracil are pyrimidines."],
        ["Why do aromatic H's absorb downfield (6.5–8.0 δ)?", ["the ring current adds to the applied field outside the ring", "they are acidic", "the ring current opposes the field outside the ring", "they are next to a heteroatom"], "Outside the ring, the induced field adds to B₀."],
        ["Aromatic carbons absorb in the ¹³C spectrum at:", ["110–140 δ", "0–50 δ", "170–220 δ", "50–90 δ"], "This overlaps the alkene range."]
      ]);
      P.q = Q[0]; setOpts(Q[1], 0, Q[2], Q[2]);
    }
    return P;
  }
  window.__page = { makeProblem: makeProblem, OOP: OOP };
