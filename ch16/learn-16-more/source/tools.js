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
