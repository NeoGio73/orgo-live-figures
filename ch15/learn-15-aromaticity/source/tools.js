  function sub(n) { return String(n).replace(/\d/g, function (c) { return String.fromCharCode(0x2080 + Number(c)); }); }
  function SUB(f) { return String(f).replace(/(\d+)/g, function (d) { return sub(d); }).replace(/([+-])$/, function (c) { return c === "+" ? "⁺" : "⁻"; }).replace(/₂⁻$/, "²⁻"); }
  function formulaOf(sp) { var f = sp.formula; return f === "C8H8-2" ? "C₈H₈²⁻" : SUB(f); }
  var VCOL = { aromatic: "#1e8449", antiaromatic: "#c0392b", nonaromatic: "var(--muted)", notaromatic: "var(--muted)", radical: "var(--muted)" };
  var VWORD = { aromatic: "aromatic", antiaromatic: "antiaromatic", nonaromatic: "nonaromatic", notaromatic: "not aromatic", radical: "a radical, not aromatic" };
  function verdictHTML(v) { return '<b style="color:' + VCOL[v] + '">' + VWORD[v] + "</b>"; }

  // ================= ring drawing (atom 0 at the top, numbered clockwise) =================
  // opt: R, w, h, highlight (atom index), counts (bool), click (bool), plain (lone pairs all one color), label
  function ringDraw(sp, opt) {
    opt = opt || {};
    var n = sp.n, R = opt.R || 44, W = opt.w || 220, H = opt.h || 200, cx = W / 2, cy = H / 2 + 2, s = "";
    var P = [], ang = [];
    for (var i = 0; i < n; i++) { var a = -Math.PI / 2 + i * 2 * Math.PI / n; ang.push(a); P.push([cx + R * Math.cos(a), cy + R * Math.sin(a)]); }
    var lab = sp.atoms.map(function (t) { return t.el !== "C"; });
    function f1(v) { return v.toFixed(1); }
    function line(p, q, st) { return '<line x1="' + f1(p[0]) + '" y1="' + f1(p[1]) + '" x2="' + f1(q[0]) + '" y2="' + f1(q[1]) + '" style="' + (st || "stroke:currentColor;stroke-width:2") + '"/>'; }
    function lerp(u, v, t) { return [u[0] + (v[0] - u[0]) * t, u[1] + (v[1] - u[1]) * t]; }
    function at(i, d, off) { var a = ang[i] + (off || 0); return [P[i][0] + d * Math.cos(a), P[i][1] + d * Math.sin(a)]; }
    for (var j = 0; j < n; j++) {
      var k = (j + 1) % n, p = P[j], q = P[k], cut = 9 / Math.hypot(q[0] - p[0], q[1] - p[1]);
      var p2 = lab[j] ? lerp(p, q, cut) : p, q2 = lab[k] ? lerp(p, q, 1 - cut) : q;
      s += line(p2, q2);
      if (sp.doubles.indexOf(j) >= 0) {
        var fct = (R - 6.5) / R, m1 = [cx + (p[0] - cx) * fct, cy + (p[1] - cy) * fct], m2 = [cx + (q[0] - cx) * fct, cy + (q[1] - cy) * fct];
        s += line(lerp(m1, m2, lab[j] ? 0.2 : 0.13), lerp(m1, m2, lab[k] ? 0.8 : 0.87));
      }
    }
    var pc = opt.plain ? "currentColor" : "var(--accent)", ic = opt.plain ? "currentColor" : "#8a8a8a";
    function pair(i, d, off, col) {
      var c = at(i, d, off), a = ang[i] + (off || 0), tx = -Math.sin(a) * 3.6, ty = Math.cos(a) * 3.6;
      return '<circle cx="' + f1(c[0] + tx) + '" cy="' + f1(c[1] + ty) + '" r="2.3" style="fill:' + col + '"/><circle cx="' + f1(c[0] - tx) + '" cy="' + f1(c[1] - ty) + '" r="2.3" style="fill:' + col + '"/>';
    }
    function hyd(i, off) { var e0 = at(i, lab[i] ? 9 : 2, off), e1 = at(i, 17, off), t = at(i, 24, off); return line(e0, e1) + '<text x="' + f1(t[0]) + '" y="' + f1(t[1] + 4.5) + '" text-anchor="middle" style="font:600 13px var(--font-ui);fill:currentColor">H</text>'; }
    function charge(i, off, sign) { var c = at(i, 17, off); return '<circle cx="' + f1(c[0]) + '" cy="' + f1(c[1]) + '" r="6.5" style="fill:none;stroke:currentColor;stroke-width:1.2"/><text x="' + f1(c[0]) + '" y="' + f1(c[1] + 3.6) + '" text-anchor="middle" style="font:700 11px var(--font-ui);fill:currentColor">' + (sign > 0 ? "+" : "−") + "</text>"; }
    sp.atoms.forEach(function (t, i) {
      var D = 0.62;
      if (t.el !== "C") s += '<text x="' + f1(P[i][0]) + '" y="' + f1(P[i][1] + 5) + '" text-anchor="middle" style="font:600 15px var(--font-ui);fill:currentColor">' + t.el + "</text>";
      if (t.kind === "sp3") { s += hyd(i, -0.5) + hyd(i, 0.5); }
      else if (t.kind === "carbanion") { s += hyd(i, 0) + pair(i, 18, 1.05, pc) + charge(i, -1.05, -1); }
      else if (t.kind === "carbocation") { s += hyd(i, 0) + charge(i, 1.0, 1); }
      else if (t.kind === "radical") { s += hyd(i, 0); var c = at(i, 14, 1.0); s += '<circle cx="' + f1(c[0]) + '" cy="' + f1(c[1]) + '" r="2" style="fill:' + pc + '"/>'; }
      else if (t.el !== "C") {
        if (t.h) { s += hyd(i, 0); if (t.plp) s += pair(i, 21, 1.0, pc); }
        else if (t.plp && t.ilp) { s += pair(i, 21, 0.72, pc) + pair(i, 21, -0.72, ic); }
        else if (t.ilp) { s += pair(i, 20, 0, ic); }
      }
      if (opt.counts) {
        var cc = [cx + (P[i][0] - cx) * D, cy + (P[i][1] - cy) * D];
        s += '<text x="' + f1(cc[0]) + '" y="' + f1(cc[1] + 4.5) + '" text-anchor="middle" style="font:700 13px var(--font-ui);fill:' + (t.pi == null ? "var(--muted)" : "var(--accent)") + '">' + (t.pi == null ? "–" : t.pi) + "</text>";
      }
      if (opt.highlight === i) s += '<circle cx="' + f1(P[i][0]) + '" cy="' + f1(P[i][1]) + '" r="12" style="fill:none;stroke:var(--accent);stroke-width:2.2;stroke-dasharray:3 2"/>';
      if (opt.click) s += '<circle class="hit" data-i="' + i + '" cx="' + f1(P[i][0]) + '" cy="' + f1(P[i][1]) + '" r="17" style="fill:transparent;cursor:pointer"/>';
    });
    return '<svg viewBox="0 0 ' + W + " " + H + '" width="' + W + '" height="' + H + '" role="img" aria-label="' + (opt.label || sp.name) + '">' + s + "</svg>";
  }
  function legendHTML() {
    return '<p class="simpl"><span style="color:var(--accent);font-weight:700">●●</span> lone pair in a p orbital (part of the π system) &nbsp; <span style="color:#8a8a8a;font-weight:700">●●</span> lone pair in the ring plane (not part of the π system) &nbsp; charges are circled</p>';
  }
  function card(sp, opt, caption) { var c = el("span", "mol"); c.innerHTML = ringDraw(sp, opt); if (caption) c.appendChild(el("span", "nm", caption)); return c; }

  // resonance forms of a ring ion with one charged carbon (cyclopentadienyl anion, cycloheptatrienyl cation)
  function resonanceForms(sp) {
    var n = sp.n, ci = -1;
    sp.atoms.forEach(function (t, i) { if (t.kind === "carbanion" || t.kind === "carbocation") ci = i; });
    if (ci < 0) return [];
    var forms = [];
    for (var k = 0; k < n; k++) {
      var d = []; for (var b = 1; b < n - 1; b += 2) d.push((k + b) % n);
      forms.push({ n: n, name: sp.name, doubles: d, atoms: sp.atoms.map(function (t, i) { return i === k ? sp.atoms[ci] : { el: "C", h: 1, q: 0, rad: 0, pi: 1, plp: 0, ilp: 0, kind: "double" }; }) });
    }
    return forms;
  }
  function resonanceRow(sp) {
    var row = el("div", "mols"), F = resonanceForms(sp);
    row.style.alignItems = "center";
    F.forEach(function (f, i) {
      if (i) row.appendChild(el("span", "lab", "↔"));
      var c = el("span", "mol"); c.innerHTML = ringDraw(f, { R: 24, w: 112, h: 112, label: sp.name + ", resonance form " + (i + 1) }); row.appendChild(c);
    });
    return row;
  }

  // ================= Hückel ring orbitals (Frost circle) =================
  var RINGNAME = { "3,2": "cyclopropenyl cation", "3,3": "cyclopropenyl radical", "3,4": "cyclopropenyl anion", "4,4": "cyclobutadiene", "4,6": "cyclobutadiene dianion",
    "5,4": "cyclopentadienyl cation", "5,5": "cyclopentadienyl radical", "5,6": "cyclopentadienyl anion", "6,6": "benzene", "7,6": "cycloheptatrienyl cation",
    "7,7": "cycloheptatrienyl radical", "7,8": "cycloheptatrienyl anion", "8,8": "cyclooctatetraene (if it were flat)", "8,10": "cyclooctatetraene dianion" };
  var COMPUTED = { "4,4": ["cyclobutadiene", "cyclobutadiene"], "5,6": ["cpanion", "the cyclopentadienyl anion"], "6,6": ["benzene", "benzene"], "7,6": ["tropylium", "the cycloheptatrienyl cation"] };
  function ringFormula(n, e) {
    var q = n - e, f = "C" + sub(n) + "H" + sub(n);
    if (!q) return f;
    var sup = Math.abs(q) === 1 ? "" : ({ 2: "²", 3: "³", 4: "⁴" }[Math.abs(q)] || String(Math.abs(q)));
    return f + sup + (q > 0 ? "⁺" : "⁻");
  }
  function huckelLevels(n, e) {
    var lv = []; for (var k = 0; k < n; k++) lv.push({ k: k, x: 2 * Math.cos(2 * Math.PI * k / n), occ: 0 });
    lv.sort(function (a, b) { return b.x - a.x; });
    var groups = [];
    lv.forEach(function (l) { var g = groups.length && Math.abs(groups[groups.length - 1][0].x - l.x) < 1e-6 ? groups[groups.length - 1] : null; if (g) g.push(l); else groups.push([l]); });
    var left = e;
    groups.forEach(function (g) {
      var first = Math.min(left, g.length); for (var i = 0; i < first; i++) g[i].occ = 1; left -= first;
      var second = Math.min(left, g.length); for (var j = 0; j < second; j++) g[j].occ = 2; left -= second;
    });
    var unpaired = lv.filter(function (l) { return l.occ === 1; }).length;
    var anti = lv.some(function (l) { return l.occ && l.x < -1e-6; });
    return { levels: lv, groups: groups, unpaired: unpaired, antiOcc: anti };
  }
  function huckelVerdict(n, e, H) {
    if (e === 0) return { v: "nonaromatic", t: "No π electrons in the ring." };
    if (e % 2) return { v: "radical", t: e + " is an odd number, so one electron is left unpaired: a radical, highly reactive." };
    if (!H.unpaired && e % 4 === 2) return { v: "aromatic", t: e + " = 4n + 2 with n = " + (e - 2) / 4 + ": every occupied level is completely filled (a closed shell). If the ring is planar, the species is aromatic." };
    if (!H.unpaired) return { v: "antiaromatic", t: e + " = 4n with n = " + e / 4 + ": every level is full here, antibonding ones included, so the ring gains nothing from its π system. A planar ring like this is antiaromatic." };
    return { v: "antiaromatic", t: e + " = 4n with n = " + e / 4 + ": the last two electrons go one each into a pair of equal-energy orbitals and stay unpaired. A planar ring like this is antiaromatic." };
  }
  function ringmoTool(v, partId) {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Why 4n + 2? Fill a ring's π orbitals"));
    var pre = el("div", "ins"), ins = el("div", "ins");
    var PRE = [[3, 2], [4, 4], [5, 4], [5, 5], [5, 6], [6, 6], [7, 6], [8, 8], [8, 10]];
    PRE.forEach(function (p) { var b = el("button", "chip", SUBNAME(p)); b.setAttribute("data-p", p.join(",")); b.addEventListener("click", function () { n = p[0]; e = p[1]; sz.value = n; go(); }); pre.appendChild(b); });
    function SUBNAME(p) { return ringFormula(p[0], p[1]); }
    var sz = el("input"); sz.type = "range"; sz.min = 3; sz.max = 8; sz.step = 1; sz.setAttribute("aria-label", "Ring size");
    var eMinus = el("button", "btn ghost", "− electron"), ePlus = el("button", "btn ghost", "+ electron"), szLab = el("span", "lab"), eLab = el("span", "lab");
    ins.appendChild(el("span", "lab", "Ring size")); ins.appendChild(sz); ins.appendChild(szLab); ins.appendChild(eMinus); ins.appendChild(eLab); ins.appendChild(ePlus);
    box.appendChild(pre); box.appendChild(ins);
    var pic = el("div"), out = el("div"), act = el("div", "ins"), note = el("p", "simpl");
    box.appendChild(pic); box.appendChild(out); box.appendChild(act); box.appendChild(note);
    var n = 6, e = 6; sz.value = n;
    sz.addEventListener("input", function () { n = Number(sz.value); e = Math.min(e, 2 * n); go(); });
    eMinus.addEventListener("click", function () { if (e > 0) { e--; go(); } });
    ePlus.addEventListener("click", function () { if (e < 2 * n) { e++; go(); } });
    function go() {
      each(pre.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-p") === n + "," + e)); });
      szLab.textContent = n + " p orbitals"; eLab.textContent = e + " π electrons";
      var H = huckelLevels(n, e), V = huckelVerdict(n, e, H);
      // Frost circle: polygon with one vertex at the bottom; each vertex height is one orbital energy
      var W = 640, Hh = 250, cx = 120, cy = 125, r = 88, s = "";
      s += '<circle cx="' + cx + '" cy="' + cy + '" r="' + r + '" style="fill:none;stroke:var(--muted);stroke-dasharray:3 3"/>';
      var V2 = []; for (var k = 0; k < n; k++) { var a = Math.PI / 2 + 2 * Math.PI * k / n; V2.push([cx + r * Math.cos(a), cy + r * Math.sin(a)]); }
      s += '<polygon points="' + V2.map(function (p) { return p[0].toFixed(1) + "," + p[1].toFixed(1); }).join(" ") + '" style="fill:none;stroke:currentColor;stroke-width:2"/>';
      s += '<line x1="20" x2="' + (W - 20) + '" y1="' + cy + '" y2="' + cy + '" style="stroke:var(--muted);stroke-dasharray:5 4"/><text class="sub" x="' + (W - 20) + '" y="' + (cy + 18) + '" text-anchor="end">nonbonding</text>';
      s += '<text class="sub" x="' + (W - 20) + '" y="' + (Hh - 8) + '" text-anchor="end">↓ bonding (lower energy)</text><text class="sub" x="' + (W - 20) + '" y="16" text-anchor="end">↑ antibonding (higher energy)</text>';
      var x0 = 270;
      H.groups.forEach(function (g) {
        var y = cy + r * g[0].x / 2;
        g.forEach(function (l, j) {
          var xa = x0 + j * 70, xb = xa + 54;
          s += '<line x1="' + (cx + 6) + '" x2="' + (xa - 6) + '" y1="' + y.toFixed(1) + '" y2="' + y.toFixed(1) + '" style="stroke:var(--muted);stroke-width:.6;stroke-dasharray:1 3"/>';
          s += '<line x1="' + xa + '" x2="' + xb + '" y1="' + y.toFixed(1) + '" y2="' + y.toFixed(1) + '" style="stroke:currentColor;stroke-width:2.4"/>';
          var arr = function (xm, up) { return '<text x="' + xm + '" y="' + (y + 5).toFixed(1) + '" text-anchor="middle" style="font:700 17px var(--font-ui);fill:var(--accent)">' + (up ? "↑" : "↓") + "</text>"; };
          if (l.occ >= 1) s += arr(xa + 20, true);
          if (l.occ === 2) s += arr(xa + 34, false);
        });
        // label beside the pair; above the dashed line when the pair is nonbonding, so the two never collide
        if (g.length === 2) s += '<text class="sub" x="' + (x0 + 140) + '" y="' + (Math.abs(y - cy) < 1 ? y - 7 : y + 4).toFixed(1) + '">degenerate pair</text>';
      });
      pic.innerHTML = '<svg class="ir" viewBox="0 0 ' + W + " " + Hh + '" role="img" aria-label="π orbital energies of a ' + n + '-membered ring with ' + e + ' π electrons">' + s + "</svg>";
      var nm = RINGNAME[n + "," + e];
      out.innerHTML = '<p class="out"><b>' + ringFormula(n, e) + (nm ? " (" + nm + ")" : "") + ":</b> " + n + " p orbitals give " + n + " π molecular orbitals. With " + e + " π electrons: " + verdictHTML(V.v) + ". " + V.t +
        (H.antiOcc ? " Some electrons sit in antibonding orbitals, so such an ion would be very high in energy." : "") +
        (n === 8 && e === 8 ? " Real cyclooctatetraene avoids this by folding into a tub, which makes it nonaromatic." : "") + "</p>";
      act.innerHTML = "";
      var c = COMPUTED[n + "," + e];
      if (c) { var b = el("button", "goto", "See the computed π orbitals of " + c[1]); b.addEventListener("click", function () { showInFigure(c[0], partId); }); act.appendChild(b); }
    }
    note.innerHTML = "The dashed line is the energy of an isolated p orbital (nonbonding). Orbital energies from the simple Hückel model, E = α + 2β cos(2πk/<i>n</i>) for <i>k</i> = 0 … <i>n</i> − 1: inscribe the ring, one corner down, in a circle (a Frost circle) and each corner's height is one orbital's energy. Electrons fill the lowest levels first, one per orbital in a degenerate pair before pairing (Hund's rule). Problem 15-8 asks for this diagram for C₅H₅⁺, C₅H₅· and C₅H₅⁻.";
    go();
    return box;
  }

  // ================= aromatic ions =================
  function ionsTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Make an ion, then count its π electrons"));
    var par = el("div", "ins"), acts = el("div", "ins"), row = el("div", "mols"), out = el("div"), res = el("div"), note = el("p", "simpl");
    var PAR = { cpd: { name: "1,3-cyclopentadiene", acts: [["Remove H⁺", "cpanion"], ["Remove H·", "cpradical"], ["Remove H⁻", "cpcation"]] },
      cht: { name: "1,3,5-cycloheptatriene", acts: [["Remove H⁺", "chtanion"], ["Remove H·", "chtradical"], ["Remove H⁻", "tropylium"]] },
      cot: { name: "cyclooctatetraene", acts: [["Add 2 e⁻ (from 2 K)", "cot2"]] } };
    var cur = "cpd", prod = "cpanion";
    Object.keys(PAR).forEach(function (k) { var b = el("button", "chip", PAR[k].name); b.setAttribute("data-k", k); b.addEventListener("click", function () { cur = k; prod = PAR[k].acts[0][1]; go(); }); par.appendChild(b); });
    box.appendChild(el("p", "simpl", "Start from:")); box.appendChild(par); box.appendChild(acts); box.appendChild(row); box.appendChild(out); box.appendChild(res); box.appendChild(note);
    function go() {
      each(par.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-k") === cur)); });
      acts.innerHTML = "";
      PAR[cur].acts.forEach(function (a) { var b = el("button", "chip", a[0]); b.setAttribute("aria-pressed", String(a[1] === prod)); b.addEventListener("click", function () { prod = a[1]; go(); }); acts.appendChild(b); });
      var A = S[cur], B = S[prod];
      row.innerHTML = ""; row.style.alignItems = "center";
      row.appendChild(card(A, { counts: true }, A.name + " · " + formulaOf(A)));
      row.appendChild(el("span", "lab", "→"));
      row.appendChild(card(B, { counts: true }, B.name + " · " + formulaOf(B)));
      var sum = B.atoms.map(function (t) { return t.pi; }).join(" + ");
      out.innerHTML = '<p class="out"><b>' + A.name + ":</b> " + A.note + "</p>" +
        '<p class="out"><b>' + B.name + ":</b> " + sum + " = <b>" + B.pi + " π electrons</b>: " + verdictHTML(B.verdict) + ". " + B.note + "</p>";
      res.innerHTML = "";
      if (B.verdict === "aromatic" && resonanceForms(B).length) {
        res.appendChild(el("p", "out", "<b>Its " + B.n + " resonance forms</b> put the charge on every carbon in turn, so the charge is shared equally around the ring" + (prod === "cpanion" ? " (Problem 15-6)" : "") + ":"));
        res.appendChild(resonanceRow(B));
      }
      if (prod === "cpanion") res.appendChild(el("p", "out", "pK<sub>a</sub> of cyclopentadiene = 16, comparable to water: NaOH is a strong enough base to remove the H⁺."));
    }
    note.innerHTML = "Numbers inside the rings are each atom's π electrons (– for an sp³ carbon with no p orbital). Facts from Section 15.4 of the textbook; π counts and formulas checked with RDKit.";
    go();
    return box;
  }

  // ================= heterocycle π-electron counter =================
  function atomStory(sp, i) {
    var t = sp.atoms[i], el2 = { N: "nitrogen", O: "oxygen", S: "sulfur", C: "carbon" }[t.el];
    if (t.el === "C") return "<b>Carbon " + (i + 1) + ":</b> sp², in a ring double bond. Its p orbital holds <b>1 π electron</b>.";
    if (t.kind === "double") return "<b>Pyridine-like " + el2 + ":</b> sp², in a C=N double bond. Its p orbital holds <b>1 π electron</b>. Its lone pair is in an sp² orbital in the ring plane, pointing away from the ring, so it is <i>not</i> part of the π system (this is the pair that makes " + sp.name + " a base).";
    if (t.el === "N") return "<b>Pyrrole-like nitrogen:</b> sp², bonded to H, not in a double bond. Its lone pair sits in the p orbital, perpendicular to the ring: <b>2 π electrons</b>.";
    return "<b>" + el2.charAt(0).toUpperCase() + el2.slice(1) + ":</b> sp². One lone pair is in the p orbital, perpendicular to the ring: <b>2 π electrons</b>. The other lone pair lies in the ring plane and is not part of the π system.";
  }
  function heteroTool(v, partId) {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Heterocycles: what does each atom give to the π system?"));
    var chips = el("div", "ins"), row = el("div", "mols"), say = el("div"), btns = el("div", "ins"), note = el("p", "simpl");
    var KEYS = ["pyridine", "pyrimidine", "pyrrole", "imidazole", "furan", "thiophene"], cur = "pyridine", sel = 0, all = false;
    KEYS.forEach(function (k) { var b = el("button", "chip", S[k].name); b.setAttribute("data-k", k); b.addEventListener("click", function () { cur = k; sel = 0; all = false; go(); }); chips.appendChild(b); });
    var cnt = el("button", "btn ghost", "Count every atom"), fig = el("button", "goto", "");
    cnt.addEventListener("click", function () { all = !all; go(); });
    btns.appendChild(cnt); btns.appendChild(fig);
    box.appendChild(chips); box.appendChild(row); box.appendChild(say); box.appendChild(btns); box.appendChild(el("div", null, legendHTML())); box.appendChild(note);
    function go() {
      var sp = S[cur];
      each(chips.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-k") === cur)); });
      row.innerHTML = ""; var c = card(sp, { R: 58, w: 280, h: 250, highlight: sel, counts: all, click: true }, sp.name + " · " + formulaOf(sp) + " · click an atom"); row.appendChild(c);
      each(c.querySelectorAll(".hit"), function (h) { h.addEventListener("click", function () { sel = Number(h.getAttribute("data-i")); go(); }); });
      var sum = sp.atoms.map(function (t) { return t.pi; }).join(" + ");
      say.innerHTML = '<p class="out">' + atomStory(sp, sel) + "</p>" + (all ? '<p class="out"><b>Total:</b> ' + sum + " = <b>" + sp.pi + " π electrons</b> (4n + 2, n = 1) in a planar, fully conjugated ring: " + verdictHTML(sp.verdict) + ". " + sp.note + "</p>" : "");
      cnt.textContent = all ? "Hide the counts" : "Count every atom";
      var fv = { pyridine: "pyridine", pyrrole: "pyrrole" }[cur];
      fig.style.display = fv ? "" : "none";
      if (fv) { fig.textContent = "See the computed π orbitals of " + sp.name + (fv === "pyridine" ? " and its in-plane lone pair" : ""); fig.onclick = function () { showInFigure(fv === "pyridine" ? "pyridine-lp" : fv, partId); }; }
    }
    note.innerHTML = "Facts from Section 15.5 and Worked Example 15.1 of the textbook. Each atom's contribution was counted from the structure and checked with RDKit.";
    go();
    return box;
  }
  var TOOLS = { ringmo: ringmoTool, ions: ionsTool, hetero: heteroTool };

  // Worked Example 15.1: draw thiophene at each step
  if (L.worked && L.worked.ex151) {
    var TS = S.thiophene;
    L.worked.ex151.steps.forEach(function (st, i) {
      var o = { R: 52, w: 260, h: 230, plain: i < 2, highlight: i === 2 ? 0 : undefined, counts: i >= 3 };
      st.html = '<div class="mols"><span class="mol">' + ringDraw(TS, o) + '<span class="nm">thiophene, C₄H₄S</span></span></div>' + (i >= 2 ? legendHTML() : "");
    });
  }

  // ---------------- practice problems for this page (new each time) ----------------
  function makeProblem(kind) {
    var P = { kind: kind };
    function opts3(list, ans, why, steps) { var idx = shuffle(list.map(function (x, i) { return i; })); P.options = idx.map(function (i) { return list[i]; }); P.a = idx.indexOf(ans); P.why = idx.map(function (i) { return i === ans ? "" : why; }); P.steps = steps; }
    if (kind === "aromatic") {
      var keys = Object.keys(S).filter(function (k) { return ["aromatic", "antiaromatic", "nonaromatic"].indexOf(S[k].verdict) >= 0; }), k = pick(keys), sp = S[k];
      P.q = "Is " + sp.name + " aromatic, antiaromatic or nonaromatic?";
      P.figure = ringDraw(sp, { plain: true });
      var L3 = ["aromatic", "antiaromatic", "nonaromatic"];
      opts3(L3, L3.indexOf(sp.verdict), "Check all four: cyclic, planar, a p orbital on every ring atom, and 4n + 2 π electrons. " + sp.note, sp.note);
    } else if (kind === "count") {
      var k2 = pick(Object.keys(S)), sp2 = S[k2], a = sp2.pi, cand = shuffle([a - 2, a - 1, a + 1, a + 2, 4, 6, 8, 10].filter(function (x, i, arr) { return x > 0 && x !== a && arr.indexOf(x) === i; })).slice(0, 3);
      var list = [a].concat(cand).map(String);
      P.q = "How many π electrons are in the ring of " + (/ion|radical|cation|anion/.test(sp2.name) ? "the " : "") + sp2.name + "?";
      P.figure = ringDraw(sp2, { plain: true });
      opts3(list, 0, "Count each ring atom: 1 per atom in a double bond, 2 for a carbanion or a pyrrole-like N, O or S, 0 for a carbocation.", sp2.atoms.map(function (t) { return t.pi == null ? "0 (sp³)" : t.pi; }).join(" + ") + " = " + a + ". " + sp2.note);
    } else if (kind === "ion") {
      var par = pick([["cpd", "cpanion", "cpradical", "cpcation"], ["cht", "chtanion", "chtradical", "tropylium"]]), A = S[par[0]];
      var names = [S[par[1]].name + " (remove H⁺)", S[par[2]].name + " (remove H·)", S[par[3]].name + " (remove H⁻)"];
      var ans = [1, 2, 3].filter(function (j) { return S[par[j]].verdict === "aromatic"; })[0] - 1;
      P.q = "Which species made from " + A.name + " is aromatic?";
      P.figure = ringDraw(A, { plain: true });
      opts3(names, ans, "Count π electrons after the change: the one with 6 (4n + 2) is aromatic.", [1, 2, 3].map(function (j) { return S[par[j]].name + ": " + S[par[j]].pi; }).join("; ") + " π electrons. " + S[par[ans + 1]].note);
    } else if (kind === "hetero") {
      var hk = pick(["pyridine", "pyrimidine", "pyrrole", "imidazole", "furan", "thiophene"]), hs = S[hk];
      var hetero = hs.atoms.map(function (t, i) { return t.el !== "C" ? i : -1; }).filter(function (i) { return i >= 0; });
      var carb = hs.atoms.map(function (t, i) { return t.el === "C" ? i : -1; }).filter(function (i) { return i >= 0; });
      var ai = Math.random() < 0.75 ? pick(hetero) : pick(carb), t = hs.atoms[ai];
      P.q = "How many π electrons does the circled atom of " + hs.name + " contribute?";
      P.figure = ringDraw(hs, { plain: true, highlight: ai, R: 52, w: 260, h: 230 });
      opts3(["0", "1", "2"], t.pi, "Is the atom in a ring double bond (1)? If not, is its lone pair in the p orbital (2)?", atomStory(hs, ai).replace(/<[^>]+>/g, ""));
    }
    return P;
  }
  window.__page = { makeProblem: makeProblem, ringDraw: ringDraw, huckelLevels: huckelLevels, huckelVerdict: huckelVerdict };
