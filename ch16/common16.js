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
