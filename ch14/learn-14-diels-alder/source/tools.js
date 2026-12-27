  function svgMol(svg, scale) {
    var w = el("span", "mol"); w.innerHTML = svg;
    var s = w.querySelector("svg");
    if (s && scale) { var vb = s.getAttribute("viewBox").split(/\s+/).map(Number); s.setAttribute("width", Math.round(vb[2] * scale)); s.setAttribute("height", Math.round(vb[3] * scale)); s.style.width = Math.round(vb[2] * scale) + "px"; s.style.height = Math.round(vb[3] * scale) + "px"; }
    return w;
  }
  function sub(n) { return String(n).replace(/\d/g, function (c) { return String.fromCharCode(0x2080 + Number(c)); }); }

  // ================= bonds made and broken =================
  // ring positions: diene C1..C4 across the top, dienophile C5, C6 below (C6 bonds to C1, C5 to C4)
  var RP = { 1: [120, 150], 2: [160, 80], 3: [240, 80], 4: [280, 150], 5: [240, 220], 6: [160, 220] };
  var STAGES = [
    { name: "Reactants", note: "Three π bonds will break (red): C1=C2 and C3=C4 of the diene, and C5=C6 of the dienophile. The diene must be s-cis so C1 and C4 face the dienophile.",
      bonds: [[1, 2, 2, "brk"], [2, 3, 1], [3, 4, 2, "brk"], [5, 6, 2, "brk"]], sp: { 1: 2, 2: 2, 3: 2, 4: 2, 5: 2, 6: 2 }, gap: true },
    { name: "Transition state", note: "One step: in a cyclic, six-membered transition state the old π bonds weaken (dashed) while C1–C6 and C4–C5 form at the same time. The electrons move around the ring, which is why the reaction is called pericyclic.",
      bonds: [[1, 2, 1.5], [2, 3, 1.5], [3, 4, 1.5], [5, 6, 1.5], [1, 6, 0.5], [4, 5, 0.5]], sp: {} },
    { name: "Product", note: "Two new σ bonds (teal) join C1 to C6 and C4 to C5; a new π bond (teal) joins C2 and C3. C1, C4, C5 and C6 are now sp³; C2 and C3 stay sp². The product, 3-cyclohexenyl methyl ketone, forms in 96 % yield.",
      bonds: [[1, 2, 1], [2, 3, 2, "new"], [3, 4, 1], [5, 6, 1], [1, 6, 1, "new"], [4, 5, 1, "new"]], sp: { 1: 3, 2: 2, 3: 2, 4: 3, 5: 3, 6: 3 } }
  ];
  function bondsTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "1,3-Butadiene + 3-buten-2-one: follow the bonds"));
    var chips = el("div", "ins"), pic = el("div"), say = el("p", "out"), note = el("p", "simpl");
    box.appendChild(chips); box.appendChild(pic); box.appendChild(say); box.appendChild(note);
    var on = 0;
    STAGES.forEach(function (st, i) { var b = el("button", "chip", (i + 1) + ". " + st.name); b.addEventListener("click", function () { on = i; draw(); }); chips.appendChild(b); });
    function draw() {
      each(chips.querySelectorAll(".chip"), function (b, i) { b.setAttribute("aria-pressed", String(i === on)); });
      var st = STAGES[on], s = "", pos = JSON.parse(JSON.stringify(RP));
      if (st.gap) { pos[5][1] += 34; pos[6][1] += 34; }
      st.bonds.forEach(function (b) {
        var p = pos[b[0]], q = pos[b[1]], dx = q[0] - p[0], dy = q[1] - p[1], L = Math.hypot(dx, dy), nx = -dy / L * 6, ny = dx / L * 6;
        var c = b[3] === "brk" ? "#c0392b" : b[3] === "new" ? "#1a8c99" : "currentColor";
        var dash = b[2] === 0.5 ? "5 5" : "";
        s += '<line x1="' + p[0] + '" y1="' + p[1] + '" x2="' + q[0] + '" y2="' + q[1] + '" style="stroke:' + (b[2] === 0.5 ? "#1a8c99" : c === "#c0392b" ? "currentColor" : c) + ';stroke-width:' + (b[2] === 0.5 ? 2 : 2.5) + (dash ? ";stroke-dasharray:" + dash : "") + '"/>';
        if (b[2] >= 1.5) {
          // second line drawn toward the ring centre
          var cx = 200, cy = 150 + (st.gap ? 17 : 0), mx = (p[0] + q[0]) / 2, my = (p[1] + q[1]) / 2, sgn = ((cx - mx) * nx + (cy - my) * ny) > 0 ? 1 : -1;
          s += '<line x1="' + (p[0] + sgn * nx + dx * 0.14) + '" y1="' + (p[1] + sgn * ny + dy * 0.14) + '" x2="' + (q[0] + sgn * nx - dx * 0.14) + '" y2="' + (q[1] + sgn * ny - dy * 0.14) + '" style="stroke:' + c + ';stroke-width:2.5' + (b[2] === 1.5 ? ";stroke-dasharray:5 4" : "") + '"/>';
        }
      });
      Object.keys(pos).forEach(function (k) {
        var p = pos[k], dx = p[0] - 200, dy = p[1] - 150, L = Math.hypot(dx, dy);
        s += '<text x="' + (p[0] + dx / L * 22) + '" y="' + (p[1] + dy / L * 20 + 5) + '" text-anchor="middle" style="font:600 13px var(--font-ui);fill:var(--muted)">C' + k + "</text>";
        if (st.sp[k]) s += '<text x="' + (p[0] + dx / L * 22) + '" y="' + (p[1] + dy / L * 20 + (dy < 0 ? -12 : 20)) + '" text-anchor="middle" style="font:500 12px var(--font-ui);fill:' + (st.sp[k] === 3 ? "#1a8c99" : "var(--muted)") + '">sp' + (st.sp[k] === 3 ? "³" : "²") + "</text>";
      });
      // the acetyl group on C5
      var c5 = pos[5];
      s += '<line x1="' + c5[0] + '" y1="' + c5[1] + '" x2="' + (c5[0] + 50) + '" y2="' + (c5[1] + 22) + '" style="stroke:currentColor;stroke-width:2.5"/><text x="' + (c5[0] + 56) + '" y="' + (c5[1] + 30) + '" style="font:600 15px var(--font-ui);fill:currentColor">COCH₃</text>';
      pic.innerHTML = '<svg viewBox="0 0 400 ' + (st.gap ? 300 : 270) + '" style="width:400px;max-width:100%;color:var(--ink)" role="img" aria-label="Diels–Alder reaction, ' + st.name + '">' + s + "</svg>";
      say.innerHTML = "<b>" + st.name + ".</b> " + st.note;
    }
    note.textContent = "Bond bookkeeping for the textbook's example (Section 14.4). Count: 3 π bonds break; 2 σ bonds and 1 π bond form. The reactant drawing shows the diene in its s-cis conformation, the shape it must take to react.";
    draw();
    return box;
  }

  // ================= product builder =================
  function builderTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Diels–Alder product builder"));
    var ins = el("div", "ins"), dSel = el("select"), pSel = el("select");
    Object.keys(S.dienes).forEach(function (k) { var o = el("option", null, S.dienes[k].name); o.value = k; dSel.appendChild(o); });
    Object.keys(S.dienophiles).forEach(function (k) { var o = el("option", null, S.dienophiles[k].name); o.value = k; pSel.appendChild(o); });
    dSel.setAttribute("aria-label", "Diene"); pSel.setAttribute("aria-label", "Dienophile");
    ins.appendChild(el("span", "lab", "Diene")); ins.appendChild(dSel); ins.appendChild(el("span", "lab", "+ dienophile")); ins.appendChild(pSel);
    box.appendChild(ins);
    var row = el("div", "mols"), say = el("div"), note = el("p", "simpl");
    box.appendChild(row); box.appendChild(say); box.appendChild(note);
    function go() {
      var d = S.dienes[dSel.value], p = S.dienophiles[pSel.value], pr = S.pairs[dSel.value + "+" + pSel.value];
      row.innerHTML = "";
      var a = svgMol(d.svg, 0.9); a.appendChild(el("span", "nm", d.name)); row.appendChild(a);
      row.appendChild(el("span", "arrow", "+"));
      var b = svgMol(p.svg, 0.9); b.appendChild(el("span", "nm", p.name)); row.appendChild(b);
      row.appendChild(el("span", "arrow", "→"));
      if (pr.skip) {
        row.appendChild(el("span", "nm", "—"));
        say.innerHTML = '<p class="out">Both partners are unsymmetrical, so they could join in two orientations. Which one wins is not covered in Sections 14.4–14.6, so the builder leaves this pair out. Pick a symmetrical diene or dienophile.</p>';
      } else {
        var c = svgMol(pr.svg, 1.0); c.appendChild(el("span", "nm", "product, " + SUB(pr.formula))); row.appendChild(c);
        var bits = [];
        if (!p.good) bits.push("<b>Slow:</b> " + p.name + " has no electron-withdrawing group next to its C=C, so it is a poor dienophile (the textbook calls ethylene sluggish). The product is shown, but the reaction is slow.");
        else bits.push("<b>Good dienophile:</b> its " + (/C#C/.test(p.smiles.replace("C#N", "")) ? "C≡C" : "C=C") + " is next to an electron-withdrawing " + (/nitrile/.test(p.name) ? "C≡N" : "C=O") + " group.");
        if (/cis/.test(pr.note) && p.ct === "cis") bits.push("<b>Stereospecific:</b> the dienophile's groups were cis, so they are cis on the ring.");
        if (/trans/.test(pr.note)) bits.push("<b>Stereospecific:</b> the dienophile's groups were trans, so they are trans on the ring.");
        if (/endo/.test(pr.note)) bits.push("<b>Endo:</b> the electron-withdrawing group is on the same side as the new C=C bridge" + (/cyclohexadiene/.test(S.dienes[dSel.value].name) ? "." : " (syn to the larger bridge)."));
        if (/racemic/.test(pr.note)) bits.push("The product forms as a racemic mixture" + (/drawn/.test(pr.note) ? "; one enantiomer is drawn." : "; its stereocenter is left undrawn."));
        if (/C#C/.test(S.dienophiles[pSel.value].smiles.replace("C#N", ""))) bits.push("<b>Alkyne dienophile:</b> the ring keeps a second C=C, giving a 1,4-cyclohexadiene ring.");
        say.innerHTML = '<p class="out">' + bits.join(" ") + "</p>";
      }
      note.textContent = "Products were generated and checked with RDKit: the diene's C1 and C4 (teal) bond to the dienophile's two carbons (pink). Stereochemistry was chosen by building every stereoisomer in 3D and keeping the one the textbook's rules predict (cis stays cis, trans stays trans, endo for cyclic dienes).";
    }
    dSel.addEventListener("change", go); pSel.addEventListener("change", go);
    go();
    return box;
  }
  function SUB(f) { return String(f).replace(/(\d+)/g, function (d) { return d.split("").map(function (c) { return String.fromCharCode(0x2080 + Number(c)); }).join(""); }); }

  // ================= small 3D ball-and-stick viewer (SVG, drag to rotate) =================
  var ECOL = { C: "#4a4f57", H: "#e8e8e8", O: "#d6372e", N: "#3d63d6", Cl: "#3aa655" }, ERAD = { C: 0.36, H: 0.22, O: 0.34, N: 0.34, Cl: 0.42 };
  function ball3d(atoms, bonds, opt) {
    opt = opt || {};
    var wrap = el("div", "b3d"), W = opt.w || 300, H = opt.h || 240, rx = opt.rx != null ? opt.rx : -0.4, ry = opt.ry != null ? opt.ry : 0.5, scale = opt.scale || 34;
    wrap.style.cssText = "width:" + W + "px;max-width:100%;touch-action:none;cursor:grab";
    function render() {
      var cx = Math.cos(rx), sx = Math.sin(rx), cy = Math.cos(ry), sy = Math.sin(ry);
      var P = atoms.map(function (a) { var x = a[1], y = a[2], z = a[3]; var x1 = x * cy + z * sy, z1 = -x * sy + z * cy; var y1 = y * cx - z1 * sx, z2 = y * cx * 0 + y * sx + z1 * cx; return [W / 2 + x1 * scale, H / 2 - y1 * scale, z2]; });
      var items = [];
      bonds.forEach(function (b) { var p = P[b[0]], q = P[b[1]]; items.push({ z: (p[2] + q[2]) / 2 - 0.01, s: '<line x1="' + p[0].toFixed(1) + '" y1="' + p[1].toFixed(1) + '" x2="' + q[0].toFixed(1) + '" y2="' + q[1].toFixed(1) + '" style="stroke:#8a929c;stroke-width:' + (b[2] >= 2 ? 6 : 4) + ';stroke-linecap:round"/>' + (b[2] >= 2 ? '<line x1="' + p[0].toFixed(1) + '" y1="' + p[1].toFixed(1) + '" x2="' + q[0].toFixed(1) + '" y2="' + q[1].toFixed(1) + '" style="stroke:var(--panel);stroke-width:1.5"/>' : "") }); });
      atoms.forEach(function (a, i) { var p = P[i], r = (ERAD[a[0]] || 0.3) * scale * (1 + p[2] * 0.04); var hl = opt.hl && opt.hl[i]; items.push({ z: p[2], s: '<circle cx="' + p[0].toFixed(1) + '" cy="' + p[1].toFixed(1) + '" r="' + r.toFixed(1) + '" style="fill:' + (hl || ECOL[a[0]] || "#999") + ';stroke:rgba(0,0,0,.35);stroke-width:1"/>' }); });
      items.sort(function (a, b) { return a.z - b.z; });
      wrap.innerHTML = '<svg viewBox="0 0 ' + W + " " + H + '" style="width:100%;height:auto" role="img" aria-label="' + (opt.label || "3D model") + '">' + items.map(function (x) { return x.s; }).join("") + "</svg>";
    }
    var drag = null;
    wrap.addEventListener("pointerdown", function (e) { drag = { x: e.clientX, y: e.clientY, rx: rx, ry: ry }; wrap.setPointerCapture(e.pointerId); });
    wrap.addEventListener("pointermove", function (e) { if (!drag) return; ry = drag.ry + (e.clientX - drag.x) / 90; rx = drag.rx + (e.clientY - drag.y) / 90; render(); });
    wrap.addEventListener("pointerup", function () { drag = null; });
    wrap.setView = function (a, b) { rx = a; ry = b; render(); };
    render();
    return wrap;
  }

  // ================= s-cis and s-trans =================
  function scisTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Turn the diene: s-cis versus s-trans"));
    var ins = el("div", "ins"), sel = el("select"), sl = el("input"), so = el("span", "out");
    Object.keys(S.scan).forEach(function (k) { var o = el("option", null, S.scan[k].name); o.value = k; sel.appendChild(o); });
    sl.type = "range"; sl.min = 0; sl.max = 18; sl.step = 1; sl.value = 18; sl.setAttribute("aria-label", "C1–C2–C3–C4 dihedral angle");
    sel.setAttribute("aria-label", "Diene");
    ins.appendChild(sel); ins.appendChild(el("span", "lab", "C1–C2–C3–C4 angle:")); ins.appendChild(sl); ins.appendChild(so);
    box.appendChild(ins);
    var grid = el("div", "mols"), view = el("div"), plot = el("div"), say = el("p", "out"), note = el("p", "simpl");
    grid.appendChild(view); grid.appendChild(plot);
    box.appendChild(grid); box.appendChild(say); box.appendChild(note);
    var viewer = null;
    function go() {
      var sc = S.scan[sel.value], r = sc.rows[Number(sl.value)], ids = sc.ids;
      so.textContent = r.deg + "°";
      var at = r.xyz.map(function (a) { return a; }), c = [0, 0, 0];
      ids.forEach(function (i) { c[0] += at[i][1] / 4; c[1] += at[i][2] / 4; c[2] += at[i][3] / 4; });
      at = at.map(function (a) { return [a[0], a[1] - c[0], a[2] - c[1], a[3] - c[2]]; });
      // orient: C2-C3 bond along x, C1 in the xy plane
      var v = function (i) { return [at[i][1], at[i][2], at[i][3]]; }, sub3 = function (a, b) { return [a[0] - b[0], a[1] - b[1], a[2] - b[2]]; };
      var ex = sub3(v(ids[2]), v(ids[1])), nx = Math.hypot.apply(null, ex); ex = ex.map(function (x) { return x / nx; });
      var t = sub3(v(ids[0]), v(ids[1])), d = t[0] * ex[0] + t[1] * ex[1] + t[2] * ex[2], ey = [t[0] - d * ex[0], t[1] - d * ex[1], t[2] - d * ex[2]], ny = Math.hypot.apply(null, ey); ey = ey.map(function (x) { return x / ny; });
      var ez = [ex[1] * ey[2] - ex[2] * ey[1], ex[2] * ey[0] - ex[0] * ey[2], ex[0] * ey[1] - ex[1] * ey[0]];
      at = at.map(function (a) { var p = [a[1], a[2], a[3]]; return [a[0], p[0] * ex[0] + p[1] * ex[1] + p[2] * ex[2], -(p[0] * ey[0] + p[1] * ey[1] + p[2] * ey[2]), p[0] * ez[0] + p[1] * ez[1] + p[2] * ez[2]]; });
      var hl = {}; hl[ids[0]] = "#1a8c99"; hl[ids[3]] = "#1a8c99";
      view.innerHTML = ""; view.appendChild(ball3d(at, sc.bonds, { w: 300, h: 220, rx: -0.35, ry: 0, scale: 40, hl: hl, label: sc.name + " at " + r.deg + " degrees" }));
      view.appendChild(el("span", "nm", "C1 and C4 in teal; drag to rotate"));
      // energy plot
      var W = 300, Hh = 200, X = function (g) { return 40 + g / 180 * (W - 54); }, Emax = 45, Y = function (e) { return 14 + (1 - e / Emax) * (Hh - 50); }, s = "";
      Object.keys(S.scan).forEach(function (k) {
        var rows = S.scan[k].rows, hot = k === sel.value;
        s += '<path d="M' + rows.map(function (q) { return X(q.deg).toFixed(1) + "," + Y(q.kJ).toFixed(1); }).join(" L") + '" style="fill:none;stroke:' + (hot ? "var(--accent)" : "var(--muted)") + ";stroke-width:" + (hot ? 2.5 : 1.2) + ";opacity:" + (hot ? 1 : 0.5) + '"/>';
      });
      s += '<circle cx="' + X(r.deg) + '" cy="' + Y(r.kJ) + '" r="5" style="fill:#d64089"/>';
      s += '<line class="ax" x1="40" x2="' + (W - 14) + '" y1="' + Y(0) + '" y2="' + Y(0) + '"/><line class="ax" x1="40" x2="40" y1="10" y2="' + Y(0) + '"/>';
      [0, 90, 180].forEach(function (g) { s += '<text x="' + X(g) + '" y="' + (Y(0) + 15) + '" text-anchor="middle">' + g + "°</text>"; });
      [0, 20, 40].forEach(function (e) { s += '<text x="34" y="' + (Y(e) + 4) + '" text-anchor="end">' + e + "</text>"; });
      s += '<text x="' + X(0) + '" y="' + (Y(0) + 30) + '" text-anchor="middle" class="sub">s-cis</text><text x="' + X(180) + '" y="' + (Y(0) + 30) + '" text-anchor="end" class="sub">s-trans</text>';
      s += '<text class="ttl" x="12" y="' + (Hh / 2 - 20) + '" text-anchor="middle" transform="rotate(-90 12 ' + (Hh / 2 - 20) + ')">kJ/mol</text>';
      plot.innerHTML = '<svg class="ir" viewBox="0 0 ' + W + " " + Hh + '" style="width:300px;max-width:100%" role="img" aria-label="Energy versus dihedral angle">' + s + "</svg>";
      var rows = S.scan[sel.value].rows, top = rows.reduce(function (x, y) { return y.kJ > x.kJ ? y : x; });
      say.innerHTML = "<b>C1···C4 distance: " + (r.d14 * 100).toFixed(0) + " pm</b> (" + r.d14.toFixed(2) + " Å). Energy above the s-trans form: <b>" + r.kJ.toFixed(1) + " kJ/mol</b>. " +
        (r.deg <= 40 ? "Near s-cis: the ends of the diene face the same way, close enough to bond to a dienophile together." : r.deg >= 140 ? "Near s-trans: the ends point away from each other and cannot both reach a dienophile." : "In between: the p orbitals of C2 and C3 are twisted out of line, so conjugation is lost. On this curve the top of the barrier is at " + top.deg + "°, " + top.kJ.toFixed(1) + " kJ/mol.") +
        (sel.value === "zz" ? " In (2Z,4Z)-2,4-hexadiene the two inside methyl groups run into each other near s-cis, so its s-cis form is higher than butadiene's: " + rows[0].kJ.toFixed(1) + " against " + S.scan.butadiene.rows[0].kJ.toFixed(1) + " kJ/mol on these curves." : "");
      note.textContent = "Computed for this page with the MMFF force field (RDKit): the dihedral was held at each value while the rest of the molecule relaxed. Force-field energies are estimates, good for comparing these dienes with each other. The gray curves are the other dienes.";
    }
    sel.addEventListener("change", go); sl.addEventListener("input", go);
    go();
    return box;
  }

  // ================= endo and exo =================
  function endoTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Cyclopentadiene + maleic anhydride: endo or exo?"));
    var row = el("div", "mols"), say = el("p", "out"), note = el("p", "simpl");
    ["endo", "exo"].forEach(function (k) {
      var e = S.endoexo[k], hl = {};
      e.atoms.forEach(function (a, i) { if (a[0] === "O") hl[i] = "#d6372e"; });
      var cell = el("span", "mol");
      cell.appendChild(ball3d(e.atoms, e.bonds, { w: 280, h: 230, rx: 0.15, ry: 0.45, scale: 38, label: k + " adduct, CH₂ bridge at the top" }));
      cell.appendChild(el("span", "nm", "<b>" + (k === "endo" ? "Endo (forms)" : "Exo (does not form)") + "</b><br>CH₂ bridge at the top. Anhydride C=O carbons are " + e.d_CO_to_CC.toFixed(2) + " Å from the C=C, " + e.d_CO_to_CH2.toFixed(2) + " Å from the CH₂ bridge"));
      cell.appendChild(svgMol(e.svg, 0.8));
      row.appendChild(cell);
    });
    box.appendChild(row); box.appendChild(say); box.appendChild(note);
    say.innerHTML = "In the <b>endo</b> adduct the anhydride ring sits on the same side as the two-carbon C=C bridge, tucked under it (it was under the diene's π bonds as the bonds formed). In the <b>exo</b> adduct it points toward the one-carbon CH₂ bridge. Drag each model to compare them.";
    note.textContent = "Both adducts were built and relaxed in 3D with RDKit (ETKDG + MMFF). Endo or exo was decided from the geometry: which bridge the anhydride's carbonyl carbons are nearer to. The textbook reports that only the endo adduct forms.";
    return box;
  }

  // ================= polymers =================
  function polymerTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Three repeat units of a diene polymer"));
    var chips = el("div", "ins"), pic = el("div", "mols"), say = el("p", "out"), note = el("p", "simpl"), on = "rubber";
    Object.keys(S.polymers).forEach(function (k) { var b = el("button", "chip", S.polymers[k].name.replace(/ \(.*| Problem.*/, "").replace(/,$/, "")); b.setAttribute("data-k", k); b.addEventListener("click", function () { on = k; go(); }); chips.appendChild(b); });
    box.appendChild(chips); box.appendChild(pic); box.appendChild(say); box.appendChild(note);
    var INFO = { pbd_z: "1,4 polymerization of 1,3-butadiene, every double bond cis.", pbd_e: "The same monomer, every double bond trans.",
      rubber: "Natural rubber: isoprene units joined 1,4, every double bond Z. Kinks from the cis double bonds keep the chains from packing, so it is soft and stretchy.",
      gutta: "Gutta-percha: the E isomer. Straighter chains pack better, so it is harder and more brittle (root-canal fillings, some golf-ball covers).",
      neoprene: "Neoprene: chloroprene units, Z double bonds (Cl outranks the chain CH₂, so Z here means the chain runs trans across each double bond). Weather-resistant hoses and gloves.",
      phenyl: "Problem 14-11: 2-phenyl-1,3-butadiene adds 1,4 like isoprene, so each repeat unit carries a phenyl group on its double bond (Z or E not specified)." };
    function go() {
      each(chips.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-k") === on)); });
      var p = S.polymers[on]; pic.innerHTML = ""; var m = svgMol(p.svg, 0.85); m.appendChild(el("span", "nm", p.name + " (monomer: " + p.monomer + ")")); pic.appendChild(m);
      say.innerHTML = INFO[on] + " Each repeat unit keeps one C=C; the chain ends are capped with H for the drawing.";
    }
    note.textContent = "Segments drawn with RDKit; the Z or E label of every double bond was checked by computer (CIP rules).";
    go();
    return box;
  }

  var TOOLS = { bonds: bondsTool, builder: builderTool, scis: scisTool, endo: endoTool, polymer: polymerTool };

  // ---------------- practice problems for this page (new each time) ----------------
  var GOODQ = [["propenal (H₂C=CH–CHO)", true], ["propenenitrile (H₂C=CH–C≡N)", true], ["maleic anhydride", true], ["benzoquinone", true], ["ethyl propenoate (H₂C=CH–CO₂CH₂CH₃)", true], ["H₂C=CH–COCl (Problem 14-8a)", true],
    ["ethylene", false], ["cyclohexene", false], ["2-methylpropene", false], ["H₂C=CH–CH₂CH₂–CO₂CH₃ (Problem 14-8b: the ester is two carbons away)", false]];
  function makeProblem(kind) {
    var P = { kind: kind };
    if (kind === "product") {
      var keys = Object.keys(S.pairs).filter(function (k) { return !S.pairs[k].skip && S.dienophiles[k.split("+")[1]].good; }), k = pick(keys), pr = S.pairs[k];
      var dn = S.dienes[k.split("+")[0]].name, pn = S.dienophiles[k.split("+")[1]].name;
      var wrong = shuffle(keys.filter(function (x) { return S.pairs[x].smiles !== pr.smiles; })).filter(function (x, i, arr) { return arr.findIndex(function (y) { return S.pairs[y].smiles === S.pairs[x].smiles; }) === i; }).slice(0, 2);
      var set = shuffle([k].concat(wrong));
      P.q = "Which is the Diels–Alder product of " + dn + " and " + pn + "?";
      P.options = set.map(function (x) { return '<span class="mol">' + S.pairs[x].svg + "</span>"; });
      P.a = set.indexOf(k);
      P.why = set.map(function (x) { return x === k ? "" : "That product comes from different starting materials: " + S.dienes[x.split("+")[0]].name + " + " + S.dienophiles[x.split("+")[1]].name + "."; });
      P.steps = "Join C1 and C4 of " + dn + " to the two carbons of the dienophile's C=C; the diene's C2=C3 becomes the ring's double bond." + (/cis|trans/.test(pr.note) ? " The dienophile's " + (pr.note.indexOf("trans") >= 0 ? "trans" : "cis") + " relationship is kept." : "") + (/endo/.test(pr.note) ? " Endo rule: the electron-withdrawing group ends up syn to the C=C bridge." : "");
    } else if (kind === "dienophile") {
      var g = pick(GOODQ.filter(function (x) { return x[1]; })), b = shuffle(GOODQ.filter(function (x) { return !x[1]; })).slice(0, 3), set2 = shuffle([g].concat(b));
      if (rnd(2)) {
        P.q = "Which of these is the best dienophile?";
        P.options = set2.map(function (x) { return x[0]; }); P.a = set2.indexOf(g);
        P.why = set2.map(function (x) { return x === g ? "" : "It has no electron-withdrawing group directly attached to its C=C."; });
        P.steps = g[0] + " has an electron-withdrawing C=O or C≡N group right next to its C=C.";
      } else {
        var bb = pick(GOODQ.filter(function (x) { return !x[1]; })), gg = shuffle(GOODQ.filter(function (x) { return x[1]; })).slice(0, 3), set3 = shuffle([bb].concat(gg));
        P.q = "Which of these is the <b>poorest</b> dienophile?";
        P.options = set3.map(function (x) { return x[0]; }); P.a = set3.indexOf(bb);
        P.why = set3.map(function (x) { return x === bb ? "" : "It has an electron-withdrawing group next to its C=C, so it is a good dienophile."; });
        P.steps = bb[0] + " has no electron-withdrawing group directly on its C=C.";
      }
    } else if (kind === "scis") {
      var Q = pick([
        ["Which diene cannot do Diels–Alder reactions?", ["(2Z,4Z)-2,4-hexadiene", "1,3-butadiene", "1,3-cyclopentadiene", "(2E,4E)-2,4-hexadiene"], 0, "Its methyl groups clash in the s-cis form, so it stays s-trans."],
        ["Which diene is the most reactive?", ["1,3-cyclopentadiene, locked s-cis", "(2Z,4Z)-2,4-hexadiene", "1,4-pentadiene", "a bicyclic diene locked s-trans"], 0, "Locked s-cis, it is always ready; it even dimerizes at 25 °C."],
        ["Why must the diene be s-cis?", ["So C1 and C4 are close enough to bond to the dienophile together", "So it is more stable", "So its double bonds are conjugated", "So it can lose H⁺"], 0, "Only in the s-cis form are the ends near each other; s-trans is actually the more stable form."],
        ["1,4-Pentadiene and an alkene, heated:", ["no Diels–Alder reaction: the diene is not conjugated", "a cyclohexene", "a cyclopentene", "an endo bicyclic product"], 0, "Only conjugated dienes do Diels–Alder reactions."]
      ]);
      var idx = shuffle([0, 1, 2, 3]);
      P.q = Q[0]; P.options = idx.map(function (i) { return Q[1][i]; }); P.a = idx.indexOf(Q[2]);
      P.why = idx.map(function (i) { return i === Q[2] ? "" : Q[3]; }); P.steps = Q[3];
    } else if (kind === "polymer") {
      var Q2 = pick([
        ["Natural rubber is:", ["Z-polyisoprene", "E-polyisoprene", "polychloroprene", "polyethylene"], 0, "Rubber from Hevea brasiliensis is polyisoprene with Z double bonds."],
        ["Gutta-percha is:", ["E-polyisoprene, harder and more brittle than rubber", "Z-polyisoprene", "vulcanized rubber", "polybutadiene"], 0, "It is the naturally occurring E isomer of rubber."],
        ["Neoprene is made from:", ["chloroprene (2-chloro-1,3-butadiene)", "isoprene", "1,3-butadiene", "styrene"], 0, "Chloroprene polymerizes to neoprene."],
        ["Vulcanization hardens rubber by:", ["sulfur cross-links between chains", "removing all double bonds", "adding chlorine", "making the chains shorter"], 0, "Heating with sulfur forms C–S cross-links."],
        ["Heavily vulcanized rubber (ebonite) is used for:", ["bowling balls", "rubber bands", "latex gloves", "chewing gum"], 0, "More cross-links make a harder material; lightly vulcanized rubber goes into tires."],
        ["In a 1,4 diene polymer, a double bond occurs:", ["every four carbons along the chain", "on every carbon", "only at the chain ends", "nowhere"], 0, "Each monomer adds 1,4 and keeps one C=C."]
      ]);
      var id2 = shuffle([0, 1, 2, 3]);
      P.q = Q2[0]; P.options = id2.map(function (i) { return Q2[1][i]; }); P.a = id2.indexOf(Q2[2]);
      P.why = id2.map(function (i) { return i === Q2[2] ? "" : Q2[3]; }); P.steps = Q2[3];
    }
    return P;
  }
  window.__page = { makeProblem: makeProblem, S: S };
