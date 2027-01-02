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
  // ================= Chapter 16, Sections 16.4–16.5 =================
  function svgMol(svg, scale, name) {
    var w = el("span", "mol"); w.innerHTML = svg;
    var s = w.querySelector("svg");
    if (s && scale) { var vb = s.getAttribute("viewBox").split(/\s+/).map(Number); s.style.width = Math.round(vb[2] * scale) + "px"; s.style.height = Math.round(vb[3] * scale) + "px"; }
    if (name) w.appendChild(el("span", "nm", name));
    return w;
  }
  var CLS = { m: "meta-directing deactivator", opd: "ortho- and para-directing deactivator", opa: "ortho- and para-directing activator" };
  var RATES = [["NO2", "nitrobenzene", 6e-8], ["Cl", "chlorobenzene", 0.033], ["H", "benzene", 1], ["OH", "phenol", 1000]];

  // ---------- 1. Table 16.1 and the relative rates ----------
  function t162Tool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Table 16.1: where does nitration go, and how fast?"));
    var ins = el("div", "ins"), row = el("div", "mols"), bars = el("div"), say = el("p", "out"), note = el("p", "simpl");
    S.t162.forEach(function (r) { var b = el("button", "chip", r.label); b.setAttribute("data-k", r.key); b.addEventListener("click", function () { go(r); }); ins.appendChild(b); });
    box.appendChild(ins); box.appendChild(row); box.appendChild(bars); box.appendChild(say);
    var rate = el("div"); box.appendChild(el("h3", null, "Relative rates of nitration (benzene = 1), log scale")); box.appendChild(rate); box.appendChild(note);
    note.textContent = "Isomer percentages from Table 16.1 and relative rates from the textbook's figure in Section 16.4 (nitration with HNO₃/H₂SO₄ at 25 °C).";
    // rates, log scale
    var s = "", X = function (v) { return 150 + (Math.log10(v) + 8) / 11.5 * 470; };
    [-8, -6, -4, -2, 0, 2].forEach(function (e) { s += '<line x1="' + X(Math.pow(10, e)) + '" y1="8" x2="' + X(Math.pow(10, e)) + '" y2="150" style="stroke:var(--line)"/><text x="' + X(Math.pow(10, e)) + '" y="166" text-anchor="middle" style="font:500 11px var(--font-ui);fill:var(--muted)">10' + (e < 0 ? "⁻" : "") + String(Math.abs(e)).split("").map(function (c) { return "⁰¹²³⁴⁵⁶⁷⁸⁹"[c]; }).join("") + "</text>"; });
    RATES.forEach(function (r, i) {
      var y = 16 + i * 34, col = r[2] < 1 ? "var(--bad,#c0392b)" : r[2] > 1 ? "var(--good,#1a7f4b)" : "var(--muted)";
      s += '<text x="140" y="' + (y + 15) + '" text-anchor="end" style="font:500 13px var(--font-ui);fill:currentColor">' + r[1] + "</text>";
      s += '<rect x="150" y="' + y + '" width="' + Math.max(2, X(r[2]) - 150) + '" height="20" rx="3" style="fill:' + col + ';opacity:.75"/>';
      s += '<text x="' + (X(r[2]) + 6) + '" y="' + (y + 15) + '" style="font:500 12px var(--font-num);fill:currentColor">' + (r[2] < 0.001 ? "6 × 10⁻⁸" : r[2]) + "</text>";
    });
    rate.innerHTML = '<svg viewBox="0 0 680 172" style="width:680px;max-width:100%;color:var(--ink)" role="img" aria-label="relative rates of nitration: nitrobenzene 6 times 10 to the minus 8, chlorobenzene 0.033, benzene 1, phenol 1000">' + s + "</svg>";
    function go(r) {
      each(ins.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-k") === r.key)); });
      row.innerHTML = "";
      if (r.svg) row.appendChild(svgMol(r.svg, 0.85, "C₆H₅" + r.label.slice(1)));
      else row.appendChild(el("span", "mol", '<span class="formula">C₆H₅–N(CH₃)₃<span class="fc">+</span></span><span class="nm">trimethylanilinium ion</span>'));
      var b = "";
      [["ortho", r.o], ["meta", r.m], ["para", r.p]].forEach(function (x, i) {
        var y = 10 + i * 30;
        b += '<text x="60" y="' + (y + 15) + '" text-anchor="end" style="font:500 13px var(--font-ui);fill:currentColor">' + x[0] + "</text>";
        b += '<rect x="70" y="' + y + '" width="' + (x[1] * 5) + '" height="20" rx="3" style="fill:var(--accent);opacity:' + (x[1] >= 50 ? ".9" : ".45") + '"/>';
        b += '<text x="' + (76 + x[1] * 5) + '" y="' + (y + 15) + '" style="font:500 12px var(--font-num);fill:currentColor">' + x[1] + " %</text>";
      });
      bars.innerHTML = '<svg viewBox="0 0 640 100" style="width:640px;max-width:100%;color:var(--ink)" role="img" aria-label="' + r.label + ': ' + r.o + '% ortho, ' + r.m + '% meta, ' + r.p + '% para">' + b + "</svg>";
      say.innerHTML = "<b>" + fcSpan(r.label.replace("⁺", "(+)")) + "</b> is a <b>" + CLS[r.cls] + "</b>: " + r.o + "% ortho, " + r.m + "% meta, " + r.p + "% para." +
        (r.cls === "m" ? " Mostly meta, and the ring reacts more slowly than benzene." : r.cls === "opd" ? " Ortho and para, but the ring reacts more slowly than benzene: halogens are the unusual group." : " Ortho and para, and the ring reacts faster than benzene.");
    }
    go(S.t162.filter(function (r) { return r.key === "CH3"; })[0]);
    return box;
  }

  // ---------- 2. Table 16.2: inductive and resonance effects ----------
  function effectsTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Table 16.2: inductive and resonance effects, and what they add up to"));
    var ins = el("div", "ins"), card = el("div"), note = el("p", "simpl");
    var E = [
      { k: "CH3", t: "–CH₃ (alkyl)", ind: "weak donating", res: "none", react: "activating", orient: "ortho, para", why: "Alkyl groups donate electrons inductively (by hyperconjugation), the same effect that stabilizes alkenes and carbocations.", ring: { 1: "CH₃" }, arrowsIn: true },
      { k: "OH", t: "–OH, –NH₂, –OR", ind: "weak withdrawing", res: "strong donating", react: "activating", orient: "ortho, para", why: "The electronegative O or N pulls electrons through the σ bond, but its lone pair pushes much more electron density into the ring through the π system. Resonance wins: activator.", ring: { 1: "OH" }, lone: true },
      { k: "Cl", t: "–F, –Cl, –Br, –I", ind: "strong withdrawing", res: "weak donating", react: "deactivating", orient: "ortho, para", why: "The halogen pulls strongly through the σ bond, and its lone pair donates only weakly. Induction wins on reactivity (deactivator), but the lone pair still decides the orientation (ortho, para).", ring: { 1: "Cl" }, lone: true },
      { k: "C=O", t: "–CHO, –COR, –CO₂R, –CO₂H", ind: "strong withdrawing", res: "strong withdrawing", react: "deactivating", orient: "meta", why: "Groups of the form –Y=Z, with Z more electronegative than Y, pull π electrons out of the ring and onto Z, leaving positive charge in the ring.", ring: { 1: "CHO" } },
      { k: "NO2", t: "–NO₂, –CN", ind: "strong withdrawing", res: "strong withdrawing", react: "deactivating", orient: "meta", why: "Both effects pull electrons out of the ring: the strongest deactivators.", ring: { 1: "NO₂" } }
    ];
    E.forEach(function (x) { var b = el("button", "chip", x.t); b.setAttribute("data-k", x.k); b.addEventListener("click", function () { go(x); }); ins.appendChild(b); });
    box.appendChild(ins); box.appendChild(card); box.appendChild(note);
    note.textContent = "Entries from Table 16.2 of the textbook. Inductive effects act through σ bonds (electronegativity); resonance effects act through π bonds (overlap of a p orbital on the group with the ring's p orbitals).";
    function go(x) {
      each(ins.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-k") === x.k)); });
      var good = x.react === "activating";
      card.innerHTML = '<div class="effgrid"><div class="mols">' + '<span class="mol">' + ring16(x.ring, { label: x.t }) + "</span></div>" +
        '<table class="efftab"><tr><th>Inductive effect (σ)</th><td>' + x.ind + "</td></tr><tr><th>Resonance effect (π)</th><td>" + x.res + "</td></tr>" +
        '<tr><th>Reactivity</th><td class="' + (good ? "good" : "bad") + '">' + x.react + "</td></tr><tr><th>Orientation</th><td><b>" + x.orient + "</b></td></tr></table></div>" +
        '<p class="out">' + x.why + "</p>";
    }
    go(E[0]);
    return box;
  }

  // ---------- 3. the arenium-ion explorer ----------
  var AR = [
    { k: "CH3", lab: "CH₃", kind: "alkyl" }, { k: "OH", lab: "OH", kind: "lp" }, { k: "Cl", lab: "Cl", kind: "lp" },
    { k: "Br", lab: "Br", kind: "lp" }, { k: "CHO", lab: "CHO", kind: "wd" }, { k: "CN", lab: "CN", kind: "wd" },
    { k: "COOH", lab: "CO₂H", kind: "wd" }, { k: "NO2", lab: "NO₂", kind: "wd" }
  ];
  var SITEPOS = { o: 2, m: 3, p: 4 };   // the substituent's ring position when the electrophile is on carbon 1
  function aremTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Arenium-ion explorer: draw the intermediate for ortho, meta or para attack"));
    var ins = el("div", "ins"), ins2 = el("div", "ins"), row = el("div", "mols"), say = el("div"), comp = el("div"), note = el("p", "simpl");
    var cur = { y: AR[0], site: "p" };
    AR.forEach(function (a) { var b = el("button", "chip", "–" + a.lab); b.setAttribute("data-y", a.k); b.addEventListener("click", function () { cur.y = a; go(); }); ins.appendChild(b); });
    [["o", "ortho attack"], ["m", "meta attack"], ["p", "para attack"]].forEach(function (s) { var b = el("button", "chip", s[1]); b.setAttribute("data-s", s[0]); b.addEventListener("click", function () { cur.site = s[0]; go(); }); ins2.appendChild(b); });
    box.appendChild(ins); box.appendChild(ins2); box.appendChild(row); box.appendChild(say); box.appendChild(comp); box.appendChild(note);
    note.innerHTML = "The electrophile E has bonded to carbon 1 (top). Each resonance form puts the positive charge on carbon 2, 4 or 6. A charge circled in green is stabilized by the group on that carbon; one circled in red is destabilized. Computed energies: B3LYP/6-31G* protonation energies in water (IEF-PCM) (H<span class=\"fc\">+</span> as the electrophile) relative to benzene; see the live figure.";
    function go() {
      each(ins.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-y") === cur.y.k)); });
      each(ins2.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-s") === cur.site)); });
      var y = cur.y, pos = SITEPOS[cur.site], subs = {}; subs[pos] = y.lab;
      var verdict = y.kind === "wd" ? "bad" : "good";
      row.innerHTML = "";
      [0, 1, 2].forEach(function (f, i) {
        if (i) row.appendChild(el("span", "arrowtxt", "↔"));
        var onY = [2, 4, 6][f] === pos;
        row.appendChild(svgMol(dienyl16(f, subs, { verdict: onY ? verdict : null, label: "resonance form " + (i + 1) }), 0.95, onY ? (verdict === "good" ? "<b>favorable</b>" : "<b>unfavorable</b>") : ""));
      });
      var hit = cur.site !== "m";
      if (hit && y.kind === "lp") { row.appendChild(el("span", "arrowtxt", "↔")); row.appendChild(svgMol(dienylExo16(pos, y.lab), 0.95, "<b>4th form: lone-pair donation</b>")); }
      var t;
      if (!hit) t = "Meta attack: the positive charge lands on carbons 2, 4 and 6, never on the carbon that carries –" + y.lab + " (carbon 3). The group can neither help nor hurt directly: three ordinary secondary-carbocation forms.";
      else if (y.kind === "alkyl") t = "In one form the charge sits on the carbon that carries –CH₃, a <b>tertiary</b> carbocation, stabilized by the methyl group's electron-donating inductive effect. Ortho and para intermediates are lower in energy than meta: ortho/para director.";
      else if (y.kind === "lp") t = "In one form the charge sits on the carbon that carries –" + y.lab + ", and the lone pair on " + (y.k === "OH" ? "oxygen" : y.k) + " can then share it, giving a <b>fourth resonance form</b> in which every atom has an octet. That extra stabilization exists only for ortho and para attack: ortho/para director." + (y.k !== "OH" ? " (For a halogen the donation is weak, so the ring is still deactivated overall.)" : "");
      else t = "In one form the charge sits on the carbon that carries –" + y.lab + ", right next to its positively polarized (δ+) atom: two positive centers side by side, an <b>unfavorable</b> form. Meta attack avoids this, so meta wins: meta director.";
      say.innerHTML = '<p class="out">' + t + "</p>";
      comp.innerHTML = "";
      var C = S.computed && S.computed.groups && S.computed.groups[y.k];
      if (C) {
        var vals = ["o", "m", "p"].map(function (s) { return [s, C.dE[s]]; });
        var min = Math.min.apply(null, vals.map(function (v) { return v[1]; }));
        var h = '<p class="out"><b>Computed</b> (energy to protonate that site in water, relative to benzene; negative = easier than benzene): ' + vals.map(function (v) {
          var txt = { o: "ortho", m: "meta", p: "para" }[v[0]] + " " + (v[1] > 0 ? "+" : v[1] < 0 ? "−" : "") + Math.abs(v[1]) + " kJ/mol";
          return v[1] === min ? "<b>" + txt + "</b>" : txt;
        }).join(", ") + ". Lowest: <b>" + vals.filter(function (v) { return v[1] === min; }).map(function (v) { return { o: "ortho", m: "meta", p: "para" }[v[0]]; }).join("</b> and <b>") + "</b>" + (vals.filter(function (v) { return v[1] === min; }).length > 1 ? " (a tie)" : "") + ".</p>";
        if (y.kind !== "alkyl" && y.kind !== "lp" && C.dE.o - C.dE.m <= 6) h += '<p class="out">Ortho is close to meta here, and para is the hardest. Table 16.1 also shows a real amount of ortho product but very little para: these groups are sometimes called ortho, meta directors with a preference for meta (P. R. Rablen, <i>J. Org. Chem.</i> 2025).</p>';
        comp.innerHTML = h;
        var go3 = el("button", "goto", "Show this ion in the 3D figure");
        go3.addEventListener("click", function () { showInFigure(y.k + ":" + cur.site, "p3"); });
        comp.appendChild(go3);
      }
    }
    go();
    return box;
  }

  // ---------- 4. additivity of effects (Section 16.5) ----------
  var ADD = [
    { t: "p-nitrotoluene + Br₂", ring: ["CH3", null, null, "NO2", null, null], E: "Br", book: "2-bromo-4-nitrotoluene (single product)" },
    { t: "p-methylphenol + Br₂", ring: ["OH", null, null, "CH3", null, null], E: "Br", book: "mainly 2-bromo-4-methylphenol" },
    { t: "m-chlorotoluene + Cl₂", ring: ["CH3", null, "Cl", null, null, null], E: "Cl", book: "3,4-dichlorotoluene and 2,5-dichlorotoluene; not between the groups" },
    { t: "o-nitrotoluene + Cl₂", ring: ["CH3", "NO2", null, null, null, null], E: "Cl", book: "2-chloro-6-nitrotoluene and 4-chloro-2-nitrotoluene" },
    { t: "p-methylbenzoic acid + Br₂", ring: ["CO2H", null, null, "CH3", null, null], E: "Br", book: "3-bromo-4-methylbenzoic acid" }
  ];
  var ADDG = ["CH3", "OH", "NH2", "OCH3", "Cl", "Br", "NO2", "CO2H", "CHO", "CN"];
  function additiveTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Predict the product: two groups already on the ring"));
    var ins = el("div", "ins"), ins2 = el("div", "ins"), row = el("div", "mols"), say = el("div"), note = el("p", "simpl");
    ADD.forEach(function (a, i) { var b = el("button", "chip", a.t); b.setAttribute("data-i", i); b.addEventListener("click", function () { show(a.ring, a.E, a); mark(i); }); ins.appendChild(b); });
    var ga = el("select"), gb = el("select"), rl = el("select"), btn = el("button", "btn ghost", "Predict");
    ADDG.forEach(function (g) { [ga, gb].forEach(function (s) { var o = el("option", null, GRP16[g].label); o.value = g; s.appendChild(o); }); });
    [["2", "ortho (1,2)"], ["3", "meta (1,3)"], ["4", "para (1,4)"]].forEach(function (r) { var o = el("option", null, r[1]); o.value = r[0]; rl.appendChild(o); });
    ga.value = "OCH3"; gb.value = "NO2"; rl.value = "4";
    ga.setAttribute("aria-label", "First group"); gb.setAttribute("aria-label", "Second group"); rl.setAttribute("aria-label", "Relationship");
    ins2.appendChild(el("span", "lab", "Or build one:")); ins2.appendChild(ga); ins2.appendChild(el("span", "lab", "and")); ins2.appendChild(gb); ins2.appendChild(rl); ins2.appendChild(btn);
    btn.addEventListener("click", function () { var r = [ga.value, null, null, null, null, null]; r[Number(rl.value) - 1] = gb.value; mark(-1); show(r, "Br", null); });
    box.appendChild(ins); box.appendChild(ins2); box.appendChild(row); box.appendChild(say); box.appendChild(note);
    note.textContent = "Rules from Section 16.5: (1) reinforcing groups give one site; (2) when they oppose, the stronger activator wins (strength order NH₂, OH > OCH₃ > NHCOCH₃ > alkyl > halogen > meta directors); (3) almost no substitution between two groups that are meta to each other. Mixtures are common; steric effects beyond rule 3 are not modeled.";
    function mark(i) { each(ins.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(Number(b.getAttribute("data-i")) === i)); }); }
    function show(ring, E, a) {
      var P = predict16(ring), m = {}, hl = {};
      P.info.forEach(function (x) { if (x.by.length) m[x.pos + 1] = x.flanked ? "✗" : x.by.length === 2 ? "2" : "1"; });
      P.sites.forEach(function (i) { m[i + 1] = "★"; });
      row.innerHTML = "";
      row.appendChild(svgMol(ringArr16(ring, { mark: m, label: "starting ring with predicted sites" }), 1, "★ predicted · 1 or 2 = groups pointing there · ✗ too hindered"));
      var res = products16(ring, E);
      res.list.forEach(function (p) { row.appendChild(el("span", "arrowtxt", "→")); row.appendChild(svgMol(ringArr16(p.ring, { hl: (function () { var h = {}; h[p.at + 1] = 1; return h; })() }), 1, "product")); });
      var names = ring.map(function (g, i) { return g ? GRP16[g].label + " (C" + (i + 1) + ", " + (GRP16[g].dir === "op" ? "o,p" : "m") + " director)" : null; }).filter(Boolean).join(" and ");
      var t = { reinforce: "<b>Rule 1:</b> the groups reinforce each other: every predicted site is directed by both.", oppose: "<b>Rule 2:</b> the groups oppose each other, so the stronger activator decides.", deactivated: "Both groups are meta-directing deactivators; the ring is very unreactive, and substitution goes meta to both if it happens at all." }[P.rule] || "";
      if (P.hindered && P.hindered.length) t += " <b>Rule 3:</b> the site between two meta groups (✗) is too hindered.";
      say.innerHTML = '<p class="out">' + names + ". " + t + (a ? " Textbook: <b>" + a.book + "</b>." : "") + (res.list.length > 1 ? " Two products form and must be separated." : "") + "</p>";
    }
    show(ADD[0].ring, ADD[0].E, ADD[0]); mark(0);
    return box;
  }

  var TOOLS = { t162: t162Tool, effects: effectsTool, arenium: aremTool, additive: additiveTool };

  // Worked examples 16.2 and 16.3: structures
  if (L.worked && L.worked.ex162) {
    var W2 = L.worked.ex162.steps;
    W2[0].html = '<div class="mols"><span class="mol">' + S.toluene.svg + '<span class="nm">toluene</span></span><span class="arrowtxt">SO₃, H₂SO₄ → ?</span></div>';
    W2[2].html = '<div class="mols"><span class="mol">' + S.otsa.svg + '<span class="nm">o-toluenesulfonic acid</span></span><span class="arrowtxt">+</span><span class="mol">' + S.ptsa.svg + '<span class="nm">p-toluenesulfonic acid</span></span></div>';
  }
  if (L.worked && L.worked.ex163) {
    var W3 = L.worked.ex163.steps;
    W3[0].html = '<div class="mols"><span class="mol">' + S.pmba.svg + '<span class="nm">p-methylbenzoic acid</span></span><span class="arrowtxt">Br₂, FeBr₃ → ?</span></div>';
    W3[2].html = '<div class="mols"><span class="mol">' + ringArr16(["CO2H", null, null, "CH3", null, null], { mark: { 3: "★", 5: "★" } }) + '<span class="nm">both groups point to ★</span></span></div>';
    W3[3].html = '<div class="mols"><span class="mol">' + S.bmba.svg + '<span class="nm">3-bromo-4-methylbenzoic acid</span></span></div>';
  }

  // ---------------- practice problems for this page (new each time) ----------------
  function makeProblem(kind) {
    var P = { kind: kind };
    if (kind === "direct") {
      var r = pick(S.t162.filter(function (x) { return x.key !== "NMe3"; }));
      var right = r.cls === "m" ? "mainly meta" : "ortho and para";
      var opts = ["ortho and para", "mainly meta", "equally at all positions"];
      P.q = "Where does nitration of C₆H₅" + r.label.slice(1) + " go?";
      if (r.svg) P.figure = r.svg;
      P.options = opts; P.a = opts.indexOf(right);
      P.why = opts.map(function (x) { return x === right ? "" : "Table 16.1: " + r.o + "% ortho, " + r.m + "% meta, " + r.p + "% para."; });
      P.steps = r.label + " is a " + CLS[r.cls] + ": " + r.o + "% o, " + r.m + "% m, " + r.p + "% p.";
    } else if (kind === "class") {
      var r2 = pick(S.t162);
      var o2 = [CLS.opa, CLS.opd, CLS.m];
      P.q = "Classify the substituent <b>" + fcSpan(r2.label.replace("⁺", "(+)")) + "</b> in electrophilic aromatic substitution.";
      P.options = o2; P.a = o2.indexOf(CLS[r2.cls]);
      P.why = o2.map(function (x) { return x === CLS[r2.cls] ? "" : "Remember: all activators are o,p directors; halogens are o,p-directing deactivators; all other deactivators are meta directors (Figure 16.12)."; });
      P.steps = r2.label + ": " + CLS[r2.cls] + ".";
    } else if (kind === "additive") {
      var a = pick(ADD), res = products16(a.ring, a.E);
      var correct = res.list.map(function (p) { return p.ring; });
      var wrong = [];
      for (var i = 0; i < 6; i++) if (!a.ring[i]) { var rr = a.ring.slice(); rr[i] = a.E; var k = canon16(rr); if (!correct.some(function (c) { return canon16(c) === k; }) && !wrong.some(function (w) { return canon16(w) === k; })) wrong.push(rr); }
      var right2 = correct[0], choices = shuffle([right2].concat(shuffle(wrong).slice(0, 2)));
      P.q = "Major product of <b>" + a.t + "</b> (catalyst present)" + (correct.length > 1 ? " (one of the major products)" : "") + "?";
      P.figure = ringArr16(a.ring, { label: "starting compound" });
      P.options = choices.map(function (c) { return '<span class="mol">' + ringArr16(c, { w: 150, h: 132, R: 24 }) + "</span>"; });
      P.a = choices.indexOf(right2);
      P.why = choices.map(function (c) { return c === right2 ? "" : "Mark the positions each group directs to; use the stronger activator if they disagree, and avoid the spot between two meta-related groups."; });
      P.steps = "Textbook: " + a.book + ".";
    } else if (kind === "rate") {
      var Q = pick([
        ["Which reacts fastest in nitration?", ["phenol", "benzene", "chlorobenzene", "nitrobenzene"], 0, "Relative rates: phenol 1000, benzene 1, chlorobenzene 0.033, nitrobenzene 6 × 10⁻⁸."],
        ["Which reacts slowest in nitration?", ["nitrobenzene", "chlorobenzene", "benzene", "toluene"], 0, "–NO₂ is the strongest deactivator here (6 × 10⁻⁸ relative to benzene)."],
        ["Halogens are deactivating but ortho/para directing because:", ["induction (withdrawing) controls reactivity, while the lone pair's resonance donation controls orientation", "they are too large", "they withdraw by resonance", "they donate by induction"], 0, "Strong inductive withdrawal, weak resonance donation felt only at o and p."],
        ["Why is –CHO a meta director?", ["ortho and para attack put the positive charge next to the δ+ carbonyl carbon", "it donates electrons by resonance", "it is too bulky for ortho", "meta attack gives a tertiary carbocation"], 0, "Two positive centers side by side make the o and p intermediates unfavorable."],
        ["Why is –OH an activator, even though oxygen is electronegative?", ["its lone-pair resonance donation outweighs its inductive withdrawal", "it is an alkyl group", "it withdraws by resonance", "it has no inductive effect"], 0, "Resonance donation wins for OH, OR and NH₂."],
        ["Are there any meta-directing activators?", ["no", "yes, alkyl groups", "yes, halogens", "yes, –NO₂"], 0, "All activators are ortho/para directors."]
      ]);
      var idx = shuffle([0, 1, 2, 3]);
      P.q = Q[0]; P.options = idx.map(function (i) { return Q[1][i]; }); P.a = idx.indexOf(Q[2]);
      P.why = idx.map(function (i) { return i === Q[2] ? "" : Q[3]; }); P.steps = Q[3];
    }
    return P;
  }
  window.__page = { makeProblem: makeProblem, predict16: predict16, products16: products16, canon16: canon16 };
