  // ================= shared by the Chapter 16 pages (ch16/common16.js) =================
  // Ring drawings: position 1 at the top, numbered clockwise. Formal charges are drawn
  // inside a small circle.
  function C16pts(cx, cy, R) { var P = []; for (var i = 0; i < 6; i++) { var a = -Math.PI / 2 + i * Math.PI / 3; P.push([cx + R * Math.cos(a), cy + R * Math.sin(a)]); } return P; }
  function C16line(p, q, extra) { return '<line x1="' + p[0].toFixed(1) + '" y1="' + p[1].toFixed(1) + '" x2="' + q[0].toFixed(1) + '" y2="' + q[1].toFixed(1) + '" style="stroke:' + ((extra && extra.color) || "currentColor") + ";stroke-width:2" + ((extra && extra.dash) ? ";stroke-dasharray:" + extra.dash : "") + '"/>'; }
  function C16inner(p, q, cx, cy, extra) {
    var f = 0.76, m1 = [cx + (p[0] - cx) * f, cy + (p[1] - cy) * f], m2 = [cx + (q[0] - cx) * f, cy + (q[1] - cy) * f];
    var sh = function (u, v, t) { return [u[0] + (v[0] - u[0]) * t, u[1] + (v[1] - u[1]) * t]; };
    return C16line(sh(m1, m2, 0.12), sh(m1, m2, 0.88), extra);
  }
  function C16charge(x, y, sign, color) {
    return '<circle cx="' + x.toFixed(1) + '" cy="' + y.toFixed(1) + '" r="7.5" style="fill:var(--panel,#fff);stroke:' + (color || "currentColor") + ';stroke-width:1.3"/>' +
      '<text x="' + x.toFixed(1) + '" y="' + (y + 4.2).toFixed(1) + '" text-anchor="middle" style="font:700 12px var(--font-ui);fill:' + (color || "currentColor") + '">' + (sign > 0 ? "+" : "−") + "</text>";
  }
  function C16sub(P, cx, cy, i, label, hl) {
    var p = P[i], dx = p[0] - cx, dy = p[1] - cy, L = Math.hypot(dx, dy), e = [p[0] + dx / L * 18, p[1] + dy / L * 18];
    var tx = p[0] + dx / L * 32, ty = p[1] + dy / L * 27 + 5;
    return C16line(p, e) + '<text x="' + tx.toFixed(1) + '" y="' + ty.toFixed(1) + '" text-anchor="' + (Math.abs(dx) < 5 ? "middle" : dx > 0 ? "start" : "end") + '" style="font:600 14px var(--font-ui);fill:' + (hl ? "var(--accent)" : "currentColor") + '">' + label + "</text>";
  }
  // what a screen reader announces for a ring drawn without its own label: its groups and their carbons
  function ring16Label(subs) {
    var ks = Object.keys(subs || {}).sort(function (a, b) { return a - b; });
    if (!ks.length) return "benzene ring";
    return "benzene ring with " + ks.map(function (k) { return String(subs[k]).replace(/<[^>]+>/g, "").replace(/"/g, "") + " on carbon " + k; }).join(", ");
  }
  // A benzene ring (Kekulé form) with groups {pos: label}; opt.mark = {pos: "text"} small marks inside.
  function ring16(subs, opt) {
    opt = opt || {};
    var R = opt.R || 32, W = opt.w || 200, H = opt.h || 176, cx = opt.cx || W / 2, cy = opt.cy || H / 2, s = "", P = C16pts(cx, cy, R);
    for (var j = 0; j < 6; j++) { s += C16line(P[j], P[(j + 1) % 6]); if (j % 2 === 0) s += C16inner(P[j], P[(j + 1) % 6], cx, cy); }
    Object.keys(subs || {}).forEach(function (k) { s += C16sub(P, cx, cy, Number(k) - 1, subs[k], opt.hl && opt.hl[k]); });
    Object.keys(opt.mark || {}).forEach(function (k) {
      var inward = subs && subs[k] != null, p = P[Number(k) - 1], dx = p[0] - cx, dy = p[1] - cy, L = Math.hypot(dx, dy), x = p[0] + dx / L * (inward ? -13 : 17), y = p[1] + dy / L * (inward ? -13 : 17);
      s += '<circle cx="' + x.toFixed(1) + '" cy="' + y.toFixed(1) + '" r="8.5" style="fill:' + (opt.markColor || "var(--accent)") + ';opacity:.18"/><text x="' + x.toFixed(1) + '" y="' + (y + 4).toFixed(1) + '" text-anchor="middle" style="font:700 11px var(--font-ui);fill:var(--accent)">' + opt.mark[k] + "</text>";
    });
    if (opt.numbers) P.forEach(function (p, i) { s += '<text x="' + (cx + (p[0] - cx) * 0.55).toFixed(1) + '" y="' + (cy + (p[1] - cy) * 0.55 + 4).toFixed(1) + '" text-anchor="middle" style="font:500 11px var(--font-ui);fill:var(--muted)">' + (i + 1) + "</text>"; });
    return '<svg viewBox="0 0 ' + W + " " + H + '" style="width:' + W + 'px;max-width:100%;color:var(--ink)" role="img" aria-label="' + (opt.label || ring16Label(subs)) + '">' + s + "</svg>";
  }
  // A cyclohexadienyl ion: ring carbon 1 is sp3 and carries top-left label A and top-right label B
  // (e.g. "H" and "Br"). form 0, 1, 2 puts the charge on carbon 2, 4 or 6. sign +1 (arenium ion,
  // electrophilic substitution) or −1 (Meisenheimer complex, nucleophilic substitution).
  // subs = {pos: label} for groups on carbons 2–6; hot = true colors the charge red when it sits
  // on a carbon that carries a group listed in opt.good / opt.bad.
  function dienyl16(form, subs, opt) {
    opt = opt || {};
    var R = opt.R || 32, W = opt.w || 186, H = opt.h || 186, cx = W / 2, cy = opt.cy || H / 2 + 12, s = "", P = C16pts(cx, cy, R);
    var plus = [1, 3, 5][form], dbl = [[2, 4], [1, 4], [1, 3]][form];   // index of charged carbon; double bonds start at these indices
    for (var j = 0; j < 6; j++) {
      s += C16line(P[j], P[(j + 1) % 6]);
      if (dbl.indexOf(j) >= 0) s += C16inner(P[j], P[(j + 1) % 6], cx, cy);
    }
    var t = P[0], a = [t[0] - 15, t[1] - 22], b = [t[0] + 15, t[1] - 22];
    s += C16line(t, a) + C16line(t, b);
    s += '<text x="' + (a[0] - 3).toFixed(1) + '" y="' + (a[1] - 3).toFixed(1) + '" text-anchor="end" style="font:600 13px var(--font-ui);fill:currentColor">' + (opt.A || "H") + "</text>";
    s += '<text x="' + (b[0] + 3).toFixed(1) + '" y="' + (b[1] - 3).toFixed(1) + '" text-anchor="start" style="font:600 13px var(--font-ui);fill:' + (opt.Bcolor || "currentColor") + '">' + (opt.B || "E") + "</text>";
    Object.keys(subs || {}).forEach(function (k) { s += C16sub(P, cx, cy, Number(k) - 1, subs[k]); });
    var pc = P[plus], dx = pc[0] - cx, dy = pc[1] - cy, L = Math.hypot(dx, dy);
    var onSub = subs && subs[plus + 1], col = onSub && opt.verdict ? (opt.verdict === "good" ? "var(--good,#1a7f4b)" : "var(--bad,#c0392b)") : null;
    var inX = cx + dx * 0.52, inY = cy + dy * 0.52;
    s += C16charge(inX, inY, opt.sign || 1, col);
    return '<svg viewBox="0 0 ' + W + " " + H + '" style="width:' + W + 'px;max-width:100%;color:var(--ink)" role="img" aria-label="' + (opt.label || ((opt.sign || 1) > 0 ? "arenium ion resonance form" : "Meisenheimer complex resonance form")) + '">' + s + "</svg>";
  }

  // ================= directing effects (Section 16.4–16.5) =================
  // dir: "op" or "m"; act: strength used when two groups oppose (higher wins);
  // fc: false if a Friedel–Crafts reaction fails with this group on the ring.
  var GRP16 = {
    NH2: { label: "NH₂", name: "amino", dir: "op", act: 6, fc: false, cls: "o,p-directing activator (strong)" },
    OH: { label: "OH", name: "hydroxyl", dir: "op", act: 6, fc: true, cls: "o,p-directing activator (strong)" },
    OCH3: { label: "OCH₃", name: "methoxyl", dir: "op", act: 5, fc: true, cls: "o,p-directing activator (strong)" },
    NHCOCH3: { label: "NHCOCH₃", name: "amido", dir: "op", act: 4, fc: true, cls: "o,p-directing activator (moderate)" },
    CH3: { label: "CH₃", name: "methyl", dir: "op", act: 2, fc: true, alkyl: true, benzylicH: true, cls: "o,p-directing activator (weak)" },
    Pr: { label: "CH₂CH₂CH₃", name: "propyl", dir: "op", act: 2, fc: true, alkyl: true, benzylicH: true, cls: "o,p-directing activator (weak)" },
    tBu: { label: "C(CH₃)₃", name: "tert-butyl", dir: "op", act: 2, fc: true, alkyl: true, benzylicH: false, cls: "o,p-directing activator (weak)" },
    F: { label: "F", name: "fluoro", dir: "op", act: 1, fc: true, cls: "o,p-directing deactivator (weak)" },
    Cl: { label: "Cl", name: "chloro", dir: "op", act: 1, fc: true, cls: "o,p-directing deactivator (weak)" },
    Br: { label: "Br", name: "bromo", dir: "op", act: 1, fc: true, cls: "o,p-directing deactivator (weak)" },
    I: { label: "I", name: "iodo", dir: "op", act: 1, fc: true, cls: "o,p-directing deactivator (weak)" },
    CHO: { label: "CHO", name: "formyl", dir: "m", act: 0, fc: false, cls: "meta-directing deactivator" },
    COCH3: { label: "COCH₃", name: "acetyl", dir: "m", act: 0, fc: false, cls: "meta-directing deactivator" },
    COEt: { label: "COCH₂CH₃", name: "propanoyl", dir: "m", act: 0, fc: false, cls: "meta-directing deactivator" },
    CO2H: { label: "CO₂H", name: "carboxyl", dir: "m", act: 0, fc: false, cls: "meta-directing deactivator" },
    CO2CH3: { label: "CO₂CH₃", name: "ester", dir: "m", act: 0, fc: false, cls: "meta-directing deactivator" },
    CN: { label: "CN", name: "cyano", dir: "m", act: 0, fc: false, cls: "meta-directing deactivator" },
    SO3H: { label: "SO₃H", name: "sulfonic acid", dir: "m", act: 0, fc: false, cls: "meta-directing deactivator" },
    NO2: { label: "NO₂", name: "nitro", dir: "m", act: 0, fc: false, cls: "meta-directing deactivator (strong)" }
  };
  function rel16(i, j) { var d = Math.abs(i - j) % 6; d = Math.min(d, 6 - d); return d === 1 ? "o" : d === 2 ? "m" : d === 3 ? "p" : "same"; }
  // ring: array of 6 group keys or null (index 0 = carbon 1). Returns, for each open carbon,
  // which groups send a new substituent there, and the predicted site(s) with the rule used.
  function predict16(ring) {
    var groups = [], open = [];
    ring.forEach(function (g, i) { if (g) groups.push(i); else open.push(i); });
    var info = open.map(function (i) {
      var by = groups.filter(function (j) { var r = rel16(i, j), G = GRP16[ring[j]]; return G.dir === "op" ? r === "o" || r === "p" : r === "m"; });
      var flanked = groups.filter(function (j) { return rel16(i, j) === "o"; }).length >= 2;
      return { pos: i, by: by, flanked: flanked };
    });
    if (!groups.length) return { sites: open.slice(0, 1), rule: "benzene", info: info };
    if (groups.length === 1) {
      var g = ring[groups[0]], G = GRP16[g];
      var sites = info.filter(function (x) { return x.by.length; }).map(function (x) { return x.pos; });
      return { sites: sites, rule: "one", info: info };
    }
    var best = Math.max.apply(null, groups.map(function (j) { return GRP16[ring[j]].act; }));
    var all = info.filter(function (x) { return x.by.length === groups.length && !x.flanked; });
    var hind = info.filter(function (x) { return x.by.length === groups.length && x.flanked; });
    if (all.length) return { sites: all.map(function (x) { return x.pos; }), rule: "reinforce", hindered: hind.map(function (x) { return x.pos; }), info: info };
    var leaders = groups.filter(function (j) { return GRP16[ring[j]].act === best; });
    var lead = info.filter(function (x) { return !x.flanked && x.by.some(function (j) { return leaders.indexOf(j) >= 0; }); });
    var top = lead.length ? Math.max.apply(null, lead.map(function (x) { return x.by.length; })) : 0;
    lead = lead.filter(function (x) { return x.by.length === top; });
    return { sites: lead.map(function (x) { return x.pos; }), rule: best > 0 ? "oppose" : "deactivated", leader: leaders, info: info,
      hindered: info.filter(function (x) { return x.flanked && x.by.length; }).map(function (x) { return x.pos; }) };
  }
  // Canonical key of a substitution pattern, the same for all 12 rotations/reflections of the ring.
  function canon16(ring) {
    var best = null;
    for (var r = 0; r < 6; r++) for (var f = 0; f < 2; f++) {
      var k = []; for (var i = 0; i < 6; i++) { var j = f ? (r - i + 12) % 6 : (r + i) % 6; k.push(ring[j] || "-"); }
      var s = k.join(","); if (best === null || s < best) best = s;
    }
    return best;
  }
  // The distinct products of adding group g at each predicted site.
  function products16(ring, g) {
    var p = predict16(ring), seen = {}, out = [];
    p.sites.forEach(function (i) { var r = ring.slice(); r[i] = g; var k = canon16(r); if (!seen[k]) { seen[k] = 1; out.push({ ring: r, at: i }); } });
    return { pred: p, list: out };
  }
  // Draw a ring array with ring16, rotated so the first group (lowest index) is at the top.
  function ringArr16(ring, opt) {
    var subs = {}; ring.forEach(function (g, i) { if (g) subs[i + 1] = GRP16[g] ? GRP16[g].label : g; });
    return ring16(subs, opt);
  }
  function fcSpan(s) { return s.replace(/\(\+\)/g, '<span class="fc">+</span>').replace(/\(−\)/g, '<span class="fc">−</span>'); }
  // The extra resonance form of an ortho or para arenium ion in which a lone-pair donor Y
  // shares the charge: Y on carbon yPos (2 or 4) is double-bonded to the ring and carries the (+).
  function dienylExo16(yPos, label, opt) {
    opt = opt || {};
    var R = 32, W = opt.w || 186, H = opt.h || 186, cx = W / 2, cy = H / 2 + 12, s = "", P = C16pts(cx, cy, R);
    var dbl = yPos === 4 ? [1, 4] : [2, 4];
    for (var j = 0; j < 6; j++) { s += C16line(P[j], P[(j + 1) % 6]); if (dbl.indexOf(j) >= 0) s += C16inner(P[j], P[(j + 1) % 6], cx, cy); }
    var t = P[0], a = [t[0] - 15, t[1] - 22], b = [t[0] + 15, t[1] - 22];
    s += C16line(t, a) + C16line(t, b);
    s += '<text x="' + (a[0] - 3).toFixed(1) + '" y="' + (a[1] - 3).toFixed(1) + '" text-anchor="end" style="font:600 13px var(--font-ui);fill:currentColor">' + (opt.A || "H") + "</text>";
    s += '<text x="' + (b[0] + 3).toFixed(1) + '" y="' + (b[1] - 3).toFixed(1) + '" text-anchor="start" style="font:600 13px var(--font-ui);fill:currentColor">' + (opt.B || "E") + "</text>";
    var i = yPos - 1, p = P[i], dx = p[0] - cx, dy = p[1] - cy, L = Math.hypot(dx, dy), ux = dx / L, uy = dy / L, nx = -uy * 3, ny = ux * 3;
    var e = [p[0] + ux * 18, p[1] + uy * 18];
    s += C16line([p[0] + nx, p[1] + ny], [e[0] + nx, e[1] + ny]) + C16line([p[0] - nx, p[1] - ny], [e[0] - nx, e[1] - ny]);
    var tx = p[0] + ux * 32, ty = p[1] + uy * 27 + 5, anchor = Math.abs(dx) < 5 ? "middle" : dx > 0 ? "start" : "end";
    s += '<text x="' + tx.toFixed(1) + '" y="' + ty.toFixed(1) + '" text-anchor="' + anchor + '" style="font:600 14px var(--font-ui);fill:var(--good,#1a7f4b)">' + label + "</text>";
    var w = label.replace(/<[^>]+>/g, "").length * 8.4, cxp = anchor === "middle" ? tx + w / 2 + 9 : anchor === "start" ? tx + w + 9 : tx + 9, cyp = ty - 12;
    s += C16charge(cxp, cyp, 1, "var(--good,#1a7f4b)");
    return '<svg viewBox="0 0 ' + W + " " + H + '" style="width:' + W + 'px;max-width:100%;color:var(--ink)" role="img" aria-label="resonance form with the charge on the substituent">' + s + "</svg>";
  }
  // ================= Chapter 16, Sections 16.1–16.3 =================
  function svgMol(svg, scale, name) {
    var w = el("span", "mol"); w.innerHTML = svg;
    var s = w.querySelector("svg");
    if (s && scale) { var vb = s.getAttribute("viewBox").split(/\s+/).map(Number); s.style.width = Math.round(vb[2] * scale) + "px"; s.style.height = Math.round(vb[3] * scale) + "px"; }
    if (name) w.appendChild(el("span", "nm", name));
    return w;
  }
  function plusArrow(t) { return el("span", "arrowtxt", t || "→"); }

  // ---------- 1. the bromination mechanism, step by step ----------
  function easTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "The two steps of electrophilic bromination"));
    var row = el("div", "mols"), say = el("p", "out"), nav = el("div", "ins");
    var back = el("button", "btn ghost", "&larr; Back"), next = el("button", "btn", "Next step &rarr;"), lab = el("span", "lab");
    nav.appendChild(back); nav.appendChild(next); nav.appendChild(lab);
    box.appendChild(row); box.appendChild(say); box.appendChild(nav);
    var STEPS = [
      { draw: function () {
          row.appendChild(svgMol(S.benzene.svg, 0.9, "benzene"));
          row.appendChild(el("span", "arrowtxt", "+"));
          row.appendChild(el("span", "mol", '<span class="formula">Br–Br + FeBr₃</span><span class="nm">bromine + catalyst</span>'));
        },
        text: "Benzene's π electrons are not attracted enough to Br₂ alone: bromine reacts instantly with most alkenes but not with benzene at room temperature. A Lewis acid catalyst, FeBr₃, is needed." },
      { draw: function () {
          row.appendChild(el("span", "mol", '<span class="formula">Br<sup>δ+</sup>–Br–FeBr₃<sup>δ−</sup></span><span class="nm">polarized Br₂, reacts as if it were Br<span class="fc">+</span></span>'));
        },
        text: "FeBr₃ accepts electrons from one bromine, polarizing the Br–Br bond. The far bromine becomes strongly electrophilic and reacts as if it were Br" + fcSpan("(+)") + ", with FeBr₄" + fcSpan("(−)") + " left behind." },
      { draw: function () {
          [0, 1, 2].forEach(function (f, i) {
            if (i) row.appendChild(el("span", "arrowtxt", "↔"));
            row.appendChild(svgMol(dienyl16(f, {}, { A: "H", B: "Br", label: "arenium ion, resonance form " + (i + 1) }), 0.95, "form " + (i + 1)));
          });
        },
        text: "<b>Step 1 (slow).</b> The ring's π electrons attack the electrophile, forming a C–Br bond. The product is a nonaromatic carbocation, doubly allylic, with three resonance forms: the positive charge is shared by the carbons ortho and para to the new sp³ carbon. This step costs the ring its aromatic stabilization, about 150 kJ/mol, so it is the slow, rate-limiting step." },
      { draw: function () {
          row.appendChild(svgMol(dienyl16(1, {}, { A: "H", B: "Br", Bcolor: "currentColor" }), 0.95, "carbocation"));
          row.appendChild(el("span", "arrowtxt", "+ FeBr₄<span class=\"fc\">−</span> →"));
          row.appendChild(svgMol(S.bromobenzene.svg, 0.9, "bromobenzene"));
          row.appendChild(el("span", "arrowtxt", "+ HBr + FeBr₃"));
        },
        text: "<b>Step 2 (fast).</b> A base (here FeBr₄" + fcSpan("(−)") + ") removes the H" + fcSpan("(+)") + " from the carbon that carries the bromine, as in the second step of an E1 reaction. The two electrons of that C–H bond rebuild the aromatic ring. The catalyst is regenerated." },
      { draw: function () {
          row.appendChild(svgMol(S.benzene.svg, 0.9, "benzene"));
          row.appendChild(el("span", "arrowtxt", "Br₂, FeBr₃ →"));
          row.appendChild(svgMol(S.bromobenzene.svg, 0.9, "bromobenzene"));
          row.appendChild(el("span", "arrowtxt", "+ HBr"));
        },
        text: "<b>Net result:</b> substitution, not addition. An H" + fcSpan("(+)") + " on the ring is replaced by Br" + fcSpan("(+)") + ", and the aromatic ring survives. Every electrophilic aromatic substitution in this chapter follows these same two steps; only the electrophile changes." }
    ];
    var i = 0;
    function draw() { row.innerHTML = ""; STEPS[i].draw(); say.innerHTML = STEPS[i].text; back.disabled = i === 0; next.disabled = i === STEPS.length - 1; lab.textContent = "Step " + (i + 1) + " of " + STEPS.length; }
    back.addEventListener("click", function () { if (i > 0) { i--; draw(); } });
    next.addEventListener("click", function () { if (i < STEPS.length - 1) { i++; draw(); } });
    draw();
    return box;
  }

  // ---------- 2. energy diagrams (schematic) ----------
  function profileTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Energy diagrams: why benzene is slow, and why it substitutes"));
    var ins = el("div", "ins"), pic = el("div"), say = el("p", "out"), note = el("p", "simpl");
    var VIEWS = [["alk", "Alkene vs. benzene (step 1)"], ["sub", "Substitution vs. addition"]];
    VIEWS.forEach(function (v) { var b = el("button", "chip", v[1]); b.setAttribute("data-v", v[0]); b.addEventListener("click", function () { go(v[0]); }); ins.appendChild(b); });
    box.appendChild(ins); box.appendChild(pic); box.appendChild(say); box.appendChild(note);
    note.textContent = "Schematic diagrams in the style of the textbook's Figures 16.2 and 16.4: the heights show order, not measured values. The 150 kJ/mol aromatic stabilization is the textbook's number.";
    function curve(pts, color, dash) {
      var d = "M" + pts[0][0] + "," + pts[0][1];
      for (var k = 1; k < pts.length; k++) { var a = pts[k - 1], b = pts[k], m = (a[0] + b[0]) / 2; d += " C" + m + "," + a[1] + " " + m + "," + b[1] + " " + b[0] + "," + b[1]; }
      return '<path d="' + d + '" style="fill:none;stroke:' + color + ';stroke-width:2.6' + (dash ? ";stroke-dasharray:6 5" : "") + '"/>';
    }
    function txt(x, y, t, c, anchor) { return '<text x="' + x + '" y="' + y + '" text-anchor="' + (anchor || "middle") + '" style="font:500 13px var(--font-ui);fill:' + (c || "currentColor") + '">' + t + "</text>"; }
    function go(v) {
      each(ins.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-v") === v)); });
      var s = '<line x1="40" y1="20" x2="40" y2="280" style="stroke:var(--muted)"/><text x="18" y="150" transform="rotate(-90 18 150)" text-anchor="middle" style="font:500 12px var(--font-ui);fill:var(--muted)">energy</text>';
      s += '<line x1="40" y1="280" x2="660" y2="280" style="stroke:var(--muted)"/>' + txt(330, 300, "reaction progress", "var(--muted)");
      if (v === "alk") {
        s += curve([[60, 240], [190, 110], [300, 175]], "var(--bad,#c0392b)") + txt(308, 190, "carbocation from benzene", "var(--bad,#c0392b)", "start");
        s += curve([[60, 170], [190, 70], [300, 130]], "var(--accent)", true) + txt(308, 126, "carbocation from an alkene", "var(--accent)", "start");
        s += txt(64, 258, "benzene + E⁺", "var(--bad,#c0392b)", "start") + txt(64, 162, "alkene + E⁺", "var(--accent)", "start");
        s += '<line x1="190" y1="110" x2="520" y2="110" style="stroke:var(--muted);stroke-dasharray:2 3"/><line x1="60" y1="240" x2="520" y2="240" style="stroke:var(--muted);stroke-dasharray:2 3"/><line x1="190" y1="70" x2="600" y2="70" style="stroke:var(--muted);stroke-dasharray:2 3"/><line x1="60" y1="170" x2="600" y2="170" style="stroke:var(--muted);stroke-dasharray:2 3"/>';
        s += '<line x1="520" y1="110" x2="520" y2="240" style="stroke:var(--bad,#c0392b);stroke-width:2"/><line x1="600" y1="70" x2="600" y2="170" style="stroke:var(--accent);stroke-width:2"/>';
        s += txt(514, 180, "ΔG‡ benzene", "var(--bad,#c0392b)", "end") + txt(606, 124, "ΔG‡", "var(--accent)", "start") + txt(606, 140, "alkene", "var(--accent)", "start");
        say.innerHTML = "Both start with an electrophile adding to a π bond. Benzene starts lower, because of its aromatic stabilization, and its carbocation is less stable than an alkene's, so its activation energy is larger: benzene reacts more slowly, and needs a catalyst.";
      } else {
        s += curve([[60, 200], [170, 70], [270, 130], [360, 105], [470, 230]], "var(--accent)") + txt(470, 250, "substitution product (aromatic) + HBr", "var(--accent)");
        s += curve([[270, 130], [380, 85], [500, 175]], "var(--bad,#c0392b)", true) + txt(560, 170, "addition product", "var(--bad,#c0392b)") + txt(560, 186, "(not aromatic)", "var(--bad,#c0392b)");
        s += txt(60, 216, "benzene + Br₂", "currentColor", "start") + txt(270, 150, "carbocation", "currentColor");
        s += '<line x1="60" y1="200" x2="600" y2="200" style="stroke:var(--muted);stroke-dasharray:2 3"/>';
        say.innerHTML = "From the carbocation, two paths are possible. Adding Br" + fcSpan("(−)") + " (as an alkene would) gives a product that has lost the aromatic stabilization: higher in energy than the start, so the overall addition is endergonic. Losing H" + fcSpan("(+)") + " instead rebuilds the aromatic ring: the substitution is exergonic. Benzene therefore substitutes.";
      }
      pic.innerHTML = '<svg viewBox="0 0 680 310" style="width:680px;max-width:100%;color:var(--ink)" role="img" aria-label="schematic energy diagram">' + s + "</svg>";
    }
    go("alk");
    return box;
  }

  // ---------- 3. the family of electrophilic substitutions ----------
  function reagentsTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Other electrophilic aromatic substitutions: pick a reaction"));
    var ins = el("div", "ins"), row = el("div", "mols"), say = el("div"), note = el("p", "simpl");
    var R = [
      { id: "F", t: "Fluorination", reag: "F-TEDA-BF₄ (Selectfluor), TfOH", el: "a source of “F(+)”: F bonded to a positive N", prod: "fluorobenzene", note: "F₂ itself is too reactive and gives poor yields. Toluene gives o- and p-fluorotoluene, 3 : 1, 82% combined. More than 20% of pharmaceuticals contain fluorine, including sitagliptin (Januvia), fluoxetine (Prozac) and atorvastatin (Lipitor)." },
      { id: "Cl", t: "Chlorination", reag: "Cl₂, FeCl₃", el: "Cl(+), from Cl₂ polarized by FeCl₃", prod: "chlorobenzene", note: "86% yield from benzene. Used in the synthesis of many drugs, such as loratadine (Claritin)." },
      { id: "Br", t: "Bromination", reag: "Br₂, FeBr₃", el: "Br(+), from Br₂ polarized by FeBr₃", prod: "bromobenzene", note: "The model reaction of Section 16.1." },
      { id: "I", t: "Iodination", reag: "I₂ with H₂O₂ or CuCl₂", el: "I(+), made by oxidizing I₂", prod: "iodobenzene", note: "I₂ itself is unreactive. 65% yield of iodobenzene. In the thyroid gland, thyroid peroxidase iodinates tyrosine (the electrophile is probably HIO, made from I(−) by H₂O₂) on the way to the hormone thyroxine." },
      { id: "N", t: "Nitration", reag: "HNO₃, H₂SO₄", el: "the nitronium ion, NO₂(+), from HNO₃ by protonation and loss of water", prod: "nitrobenzene", note: "Not found in nature, but very useful: reducing ArNO₂ with Fe, Sn or SnCl₂ gives the arylamine ArNH₂ (aniline, 95%), a key step in making dyes and drugs." },
      { id: "S", t: "Sulfonation", reag: "SO₃, H₂SO₄ (fuming sulfuric acid)", el: "HSO₃(+) or neutral SO₃, depending on conditions", prod: "sulfonic", note: "Reversible: favored in strong acid, reversed (desulfonation) in hot, dilute aqueous acid. The sulfa drugs, such as sulfanilamide, are made with a sulfonation as the key step." },
      { id: "OH", t: "Hydroxylation (biological)", reag: "O₂, FADH₂, the enzyme p-hydroxyphenylacetate-3-hydroxylase", el: "an “OH(+)” equivalent, from protonated FAD hydroperoxide (RO–OH + H(+) → ROH + OH(+))", prod: "dhpa", from: "hpa", note: "Rare in the laboratory, common in living things. Drawn here as the acids; in the cell they are carboxylate anions." }
    ];
    R.forEach(function (r) { var b = el("button", "chip", r.t); b.setAttribute("data-r", r.id); b.addEventListener("click", function () { go(r); }); ins.appendChild(b); });
    box.appendChild(ins); box.appendChild(row); box.appendChild(say); box.appendChild(note);
    note.textContent = "Reactions, yields and electrophiles from Section 16.2 of the textbook; structures drawn with RDKit. All follow the two steps of Section 16.1.";
    function go(r) {
      each(ins.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-r") === r.id)); });
      row.innerHTML = "";
      var start = S[r.from || "benzene"], end = S[r.prod];
      row.appendChild(svgMol(start.svg, 0.9, start.name));
      row.appendChild(el("span", "arrowtxt", r.reag + " →"));
      row.appendChild(svgMol(end.svg, 0.9, end.name));
      say.innerHTML = '<p class="out"><b>Electrophile:</b> ' + fcSpan(r.el) + '.</p><p class="out">' + fcSpan(r.note) + "</p>";
    }
    go(R[1]);
    return box;
  }

  // ---------- 4. Friedel–Crafts checker ----------
  function fcTool() {
    var F = S.fc, box = el("div", "tool");
    box.appendChild(el("h3", null, "Friedel–Crafts checker: will it work, and what forms?"));
    var ins = el("div", "ins"), ss = el("select"), rs = el("select");
    Object.keys(F.substrates).forEach(function (k) { var o = el("option", null, F.substrates[k].name); o.value = k; ss.appendChild(o); });
    Object.keys(F.reagents).forEach(function (k) { var o = el("option", null, F.reagents[k].name); o.value = k; rs.appendChild(o); });
    ss.setAttribute("aria-label", "Aromatic compound"); rs.setAttribute("aria-label", "Reagent");
    ins.appendChild(el("span", "lab", "Ring")); ins.appendChild(ss); ins.appendChild(el("span", "lab", "+")); ins.appendChild(rs); ins.appendChild(el("span", "lab", "with AlCl₃"));
    var row = el("div", "mols"), say = el("div"), note = el("p", "simpl");
    box.appendChild(ins); box.appendChild(row); box.appendChild(say); box.appendChild(note);
    note.textContent = "Outcomes follow the limitations in Section 16.3; products drawn and formula-checked with RDKit. On toluene, anisole and chlorobenzene the new group goes ortho and para; the para product is drawn.";
    var WHY = {
      aryl: "No reaction. Aryl halides can't be used: an aryl carbocation is too high in energy to form under Friedel–Crafts conditions.",
      vinyl: "No reaction. Vinylic halides can't be used: a vinylic carbocation is too high in energy to form.",
      ewg: "No reaction. The ring carries a strongly electron-withdrawing group, which deactivates it too much for a Friedel–Crafts reaction (the ring must be at least as reactive as a halobenzene).",
      amine: "No reaction. A basic amino group reacts with the Lewis acid AlCl₃ (it is protonated or complexed), which turns it into a strongly deactivating group."
    };
    function go() {
      var e = F.table[ss.value + "|" + rs.value], sub = F.substrates[ss.value], rea = F.reagents[rs.value];
      row.innerHTML = ""; row.appendChild(svgMol(sub.svg, 0.85, sub.name)); row.appendChild(el("span", "arrowtxt", "+")); row.appendChild(svgMol(rea.svg, 0.85, rea.name)); row.appendChild(el("span", "arrowtxt", "AlCl₃ →"));
      if (e.out === "none") { row.appendChild(el("span", "arrowtxt", "✗")); say.innerHTML = '<p class="out">' + WHY[e.why] + "</p>"; return; }
      row.appendChild(svgMol(e.main.svg, 0.85, (e.kind === "hydride" && ss.value === "benzene") ? "major, about 2 parts (benzene, 0 °C)" : e.kind === "hydride" ? "major" : ""));
      if (e.minor) { row.appendChild(el("span", "arrowtxt", "+")); row.appendChild(svgMol(e.minor.svg, 0.85, ss.value === "benzene" ? "minor, about 1 part" : "minor")); }
      var t = {
        alkyl: "Alkylation. AlCl₃ helps the alkyl chloride ionize to a carbocation, R" + fcSpan("(+)") + ", which the ring attacks; loss of H" + fcSpan("(+)") + " completes the reaction. Because the product (an alkylbenzene) is more reactive than the starting ring, some polyalkylation is likely unless the aromatic compound is used in large excess.",
        poly: "Alkylation with polyalkylation. Once one alkyl group is on the ring, the ring is more reactive, so a second substitution is easy." + (e.poly ? " With 1 equivalent of 2-chloro-2-methylpropane, the main product is actually p-di-tert-butylbenzene; a high yield of tert-butylbenzene needs a large excess of benzene." : ""),
        hydride: "Rearrangement. The primary butyl cation rearranges by a hydride shift (H:" + fcSpan("(−)") + " moves from C2 to C1) to the more stable secondary cation, so the rearranged sec-butyl product wins, about 2 : 1 at 0 °C.",
        methyl: "Rearrangement. The primary carbocation from 1-chloro-2,2-dimethylpropane rearranges by a methyl shift to a tertiary carbocation, so the product has a (1,1-dimethylpropyl) group.",
        acyl: "Acylation. The electrophile is an acyl cation, R–C≡O" + fcSpan("(+)") + ", stabilized by the oxygen's lone pair, so it never rearranges. The product, a ketone, is less reactive than the starting ring, so acylation stops after one substitution."
      }[e.kind];
      say.innerHTML = '<p class="out">' + t + (e.ortho ? " On this ring the new group goes ortho and para (Section 16.4); the para product is drawn." : "") + "</p>";
    }
    ss.addEventListener("change", go); rs.addEventListener("change", go);
    ss.value = "benzene"; rs.value = "nBuCl"; go();
    return box;
  }

  var TOOLS = { eas: easTool, profile: profileTool, reagents: reagentsTool, fc: fcTool };

  // Worked example 16.1 (carbocation rearrangement): structures
  if (L.worked && L.worked.ex161) {
    var WS = L.worked.ex161.steps;
    WS[0].html = '<div class="mols">' + '<span class="mol">' + S.benzene.svg + '<span class="nm">benzene</span></span><span class="arrowtxt">+</span><span class="mol">' + S.ex_rx.svg + '<span class="nm">2-chloro-3-methylbutane</span></span><span class="arrowtxt">AlCl₃ → ?</span></div>';
    WS[2].html = '<div class="mols"><span class="mol"><span class="formula">(CH₃)₂CH–CH<span class="fc">+</span>–CH₃</span><span class="nm">secondary cation</span></span><span class="arrowtxt">hydride shift →</span><span class="mol"><span class="formula">(CH₃)₂C<span class="fc">+</span>–CH₂CH₃</span><span class="nm">tertiary cation</span></span></div>';
    WS[3].html = '<div class="mols"><span class="mol">' + S.tamyl.svg + '<span class="nm">(1,1-dimethylpropyl)benzene</span></span></div>';
  }

  // ---------------- practice problems for this page (new each time) ----------------
  function makeProblem(kind) {
    var P = { kind: kind };
    if (kind === "electrophile") {
      var Q = pick([
        ["Br₂, FeBr₃", "Br(+)"], ["Cl₂, FeCl₃", "Cl(+)"], ["HNO₃, H₂SO₄", "NO₂(+) (nitronium ion)"], ["SO₃, H₂SO₄", "HSO₃(+) or SO₃"],
        ["I₂ with H₂O₂ or CuCl₂", "I(+)"], ["CH₃CH₂Cl, AlCl₃", "CH₃CH₂(+) (a carbocation)"], ["CH₃COCl, AlCl₃", "CH₃C≡O(+) (an acyl cation)"]
      ]);
      var all = ["Br(+)", "Cl(+)", "NO₂(+) (nitronium ion)", "HSO₃(+) or SO₃", "I(+)", "CH₃CH₂(+) (a carbocation)", "CH₃C≡O(+) (an acyl cation)"];
      var opts = shuffle([Q[1]].concat(shuffle(all.filter(function (x) { return x !== Q[1]; })).slice(0, 3)));
      P.q = "Benzene reacts with <b>" + Q[0] + "</b>. What is the reactive electrophile?";
      P.options = opts.map(fcSpan); P.a = opts.indexOf(Q[1]);
      P.why = opts.map(function (x) { return x === Q[1] ? "" : "Each reagent combination makes one electrophile; match the reagent to it (Section 16.2–16.3)."; });
      P.steps = fcSpan(Q[0] + " → " + Q[1] + ".");
    } else if (kind === "fc") {
      var F = S.fc, keys = Object.keys(F.table), key = pick(keys), e = F.table[key], sp = key.split("|");
      var sub = F.substrates[sp[0]], rea = F.reagents[sp[1]];
      var right = e.out === "none" ? "No reaction" : e.kind === "hydride" || e.kind === "methyl" ? "Reaction, with a rearranged alkyl group" : e.kind === "acyl" ? "Reaction, one acyl group added" : "Reaction, alkyl group added (polyalkylation possible)";
      var opts2 = ["No reaction", "Reaction, with a rearranged alkyl group", "Reaction, one acyl group added", "Reaction, alkyl group added (polyalkylation possible)"];
      P.q = "Friedel–Crafts: <b>" + sub.name + "</b> + <b>" + rea.name + "</b> with AlCl₃. What happens?";
      P.options = opts2; P.a = opts2.indexOf(right);
      P.why = opts2.map(function (x) { return x === right ? "" : "Check the limitations: aryl and vinylic halides fail; strongly deactivated rings and amino-substituted rings fail; primary alkyl halides often rearrange; acylation never rearranges."; });
      P.steps = right + ".";
    } else if (kind === "steps") {
      var Q2 = pick([
        ["In electrophilic aromatic substitution, which step is slow (rate-limiting)?", ["attack of the ring on the electrophile, forming the carbocation", "loss of H⁺ from the carbocation", "formation of FeBr₄⁻", "addition of Br⁻ to the carbocation"], 0, "Forming the carbocation costs the ring its aromaticity, so it is the slow step."],
        ["Why does benzene substitute instead of adding Br₂?", ["substitution keeps the aromatic ring, so it is exergonic; addition would be endergonic", "benzene has no π electrons", "addition is faster but reversible", "FeBr₃ blocks addition"], 0, "Addition would lose about 150 kJ/mol of aromatic stabilization."],
        ["How many resonance forms does the carbocation intermediate of benzene bromination have?", ["3", "2", "1", "6"], 0, "The charge is shared by the two ortho carbons and the para carbon."],
        ["Why does Friedel–Crafts acylation stop after one substitution?", ["the ketone product is less reactive than the starting ring", "the acyl cation rearranges", "AlCl₃ is used up", "the ring loses its aromaticity"], 0, "The C=O group deactivates the ring."],
        ["Which reaction is readily reversible?", ["sulfonation", "nitration", "bromination", "Friedel–Crafts acylation"], 0, "Desulfonation happens in hot, dilute aqueous acid."],
        ["Which is the best way to make propylbenzene from benzene without rearrangement?", ["acylation with propanoyl chloride, then hydrogenation of the ketone", "alkylation with 1-chloropropane", "alkylation with 2-chloropropane", "nitration, then reduction"], 0, "1-Chloropropane would rearrange to give isopropylbenzene; acylation never rearranges (the reduction is in Section 16.9)."]
      ]);
      var idx = shuffle([0, 1, 2, 3]);
      P.q = Q2[0]; P.options = idx.map(function (i) { return Q2[1][i]; }); P.a = idx.indexOf(Q2[2]);
      P.why = idx.map(function (i) { return i === Q2[2] ? "" : Q2[3]; }); P.steps = Q2[3];
    }
    return P;
  }
  window.__page = { makeProblem: makeProblem, predict16: predict16, products16: products16, canon16: canon16, dienyl16: dienyl16 };
