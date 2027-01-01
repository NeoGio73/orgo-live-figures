  function sub(n) { return String(n).replace(/\d/g, function (c) { return String.fromCharCode(0x2080 + Number(c)); }); }
  function minus(x) { return String(x).replace(/^-/, "−"); }
  function svgMol(svg, scale, name) {
    var w = el("span", "mol"); w.innerHTML = svg;
    var s = w.querySelector("svg");
    if (s && scale) { var vb = s.getAttribute("viewBox").split(/\s+/).map(Number); s.style.width = Math.round(vb[2] * scale) + "px"; s.style.height = Math.round(vb[3] * scale) + "px"; }
    if (name) w.appendChild(el("span", "nm", name));
    return w;
  }

  // ================= benzene ring drawing (ring position 1 at the top, numbered clockwise) =================
  // mode: "A" or "B" (Kekulé forms), "hybrid" (dashed inner ring), "plain"
  function ringSVG(subs, opt) {
    opt = opt || {};
    var R = opt.R || 34, cx = opt.cx || 110, cy = opt.cy || 92, W = opt.w || 220, H = opt.h || 184, s = "", mode = opt.mode || "A";
    var P = []; for (var i = 0; i < 6; i++) { var a = -Math.PI / 2 + i * Math.PI / 3; P.push([cx + R * Math.cos(a), cy + R * Math.sin(a)]); }
    for (var j = 0; j < 6; j++) {
      var p = P[j], q = P[(j + 1) % 6];
      s += '<line x1="' + p[0].toFixed(1) + '" y1="' + p[1].toFixed(1) + '" x2="' + q[0].toFixed(1) + '" y2="' + q[1].toFixed(1) + '" style="stroke:currentColor;stroke-width:2"/>';
      var dbl = mode === "A" ? j % 2 === 0 : mode === "B" ? j % 2 === 1 : mode === "hybrid";
      if (dbl) {
        var f = 0.78, m1 = [cx + (p[0] - cx) * f, cy + (p[1] - cy) * f], m2 = [cx + (q[0] - cx) * f, cy + (q[1] - cy) * f];
        var sh = function (u, v, t) { return [u[0] + (v[0] - u[0]) * t, u[1] + (v[1] - u[1]) * t]; };
        var a1 = sh(m1, m2, 0.12), a2 = sh(m1, m2, 0.88);
        s += '<line x1="' + a1[0].toFixed(1) + '" y1="' + a1[1].toFixed(1) + '" x2="' + a2[0].toFixed(1) + '" y2="' + a2[1].toFixed(1) + '" style="stroke:' + (mode === "hybrid" ? "var(--accent)" : "currentColor") + ";stroke-width:2" + (mode === "hybrid" ? ";stroke-dasharray:4 3" : "") + '"/>';
      }
    }
    Object.keys(subs || {}).forEach(function (k) {
      var i = Number(k) - 1, p = P[i], dx = p[0] - cx, dy = p[1] - cy, L = Math.hypot(dx, dy), e = [p[0] + dx / L * 20, p[1] + dy / L * 20];
      s += '<line x1="' + p[0].toFixed(1) + '" y1="' + p[1].toFixed(1) + '" x2="' + e[0].toFixed(1) + '" y2="' + e[1].toFixed(1) + '" style="stroke:currentColor;stroke-width:2"/>';
      var tx = p[0] + dx / L * 36, ty = p[1] + dy / L * 30 + 5;
      s += '<text x="' + tx.toFixed(1) + '" y="' + ty.toFixed(1) + '" text-anchor="' + (Math.abs(dx) < 5 ? "middle" : dx > 0 ? "start" : "end") + '" style="font:600 14px var(--font-ui);fill:currentColor">' + subs[k] + "</text>";
    });
    if (opt.numbers) P.forEach(function (p, i) { s += '<text x="' + (cx + (p[0] - cx) * 0.55).toFixed(1) + '" y="' + (cy + (p[1] - cy) * 0.55 + 4).toFixed(1) + '" text-anchor="middle" style="font:500 11px var(--font-ui);fill:var(--muted)">' + (i + 1) + "</text>"; });
    return '<svg viewBox="0 0 ' + W + " " + H + '" style="width:' + W + "px;max-width:100%;color:var(--ink)" + '" role="img" aria-label="' + (opt.label || "benzene ring") + '">' + s + "</svg>";
  }

  // ================= Table 15.1 =================
  function table151Tool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Table 15.1: common names you need to know"));
    var row = el("div", "mols"), say = el("p", "out"), note = el("p", "simpl");
    Object.keys(S.table).forEach(function (k) {
      var t = S.table[k], card = svgMol(t.svg, 0.85, "<b>" + t.name + "</b><br>" + t.sys + " · " + t.prop);
      card.style.cursor = "pointer"; card.tabIndex = 0;
      card.addEventListener("click", function () { say.innerHTML = "<b>" + t.name + "</b> (" + SUB(t.formula) + "): " + t.sys + "; " + t.prop + "."; });
      row.appendChild(card);
    });
    box.appendChild(row); box.appendChild(say); box.appendChild(note);
    say.textContent = "Click a structure for its formula.";
    note.textContent = "Names and boiling or melting points from Table 15.1 of the textbook; structures drawn with RDKit. IUPAC allows these common names to be used as parent names (for example, 4-bromotoluene).";
    return box;
  }
  function SUB(f) { return String(f).replace(/(\d+)/g, function (d) { return d.split("").map(function (c) { return String.fromCharCode(0x2080 + Number(c)); }).join(""); }); }

  // ================= name builder =================
  var ORDER = ["Br", "Cl", "NO2", "CH3", "NH2", "OH", "CHO", "COOH"];
  function findName(a, b, rel) { return S.names[a + "|" + b + "|" + rel] || S.names[b + "|" + a + "|" + rel]; }
  function namerTool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Name builder: two groups on a benzene ring"));
    var ins = el("div", "ins"), sa = el("select"), sb = el("select"), sr = el("select");
    ORDER.forEach(function (g) { [sa, sb].forEach(function (s) { var o = el("option", null, S.labels[g]); o.value = g; s.appendChild(o); }); });
    [["ortho", "ortho (1,2)"], ["meta", "meta (1,3)"], ["para", "para (1,4)"]].forEach(function (r) { var o = el("option", null, r[1]); o.value = r[0]; sr.appendChild(o); });
    sa.value = "Br"; sb.value = "CH3"; sr.value = "para";
    sa.setAttribute("aria-label", "First group"); sb.setAttribute("aria-label", "Second group"); sr.setAttribute("aria-label", "Relationship");
    ins.appendChild(el("span", "lab", "Group")); ins.appendChild(sa); ins.appendChild(el("span", "lab", "and")); ins.appendChild(sb); ins.appendChild(el("span", "lab", "placed")); ins.appendChild(sr);
    box.appendChild(ins);
    var row = el("div", "mols"), say = el("div"), note = el("p", "simpl");
    box.appendChild(row); box.appendChild(say); box.appendChild(note);
    function go() {
      var a = sa.value, b = sb.value, rel = sr.value, n = findName(a, b, rel);
      if (!n) {
        row.innerHTML = ""; say.innerHTML = '<p class="out">Two ' + S.labels[a] + " groups would make a different parent name (for example a benzenediol), which Section 15.1 doesn't cover. Pick two different groups.</p>"; return;
      }
      var ga = S.groups[a], gb = S.groups[b], k = { ortho: 2, meta: 3, para: 4 }[rel];
      var c1 = a, c2 = b, why;
      if (a !== b && (ga.sen || gb.sen)) { c1 = ga.sen > gb.sen ? a : b; c2 = c1 === a ? b : a; why = S.labels[c1] + " gives the parent name <b>" + S.groups[c1].parent + "</b>, so its carbon is C1" + (ga.sen && gb.sen ? " (it outranks " + S.labels[c2] + ": " + "COOH > CHO > OH > NH₂ > CH₃)" : "") + "; " + S.labels[c2] + " becomes the prefix <i>" + S.groups[c2].prefix + "</i> on C" + k + "."; }
      else if (a === b) why = "Two identical groups: \"di\" + the prefix, numbered 1," + k + ".";
      else { var al = [a, b].sort(function (x, y) { return S.groups[x].prefix < S.groups[y].prefix ? -1 : 1; }); c1 = al[0]; c2 = al[1]; why = "Neither group gives a parent name, so the parent is benzene. Both numberings give 1," + k + "; the tie goes to the group first in the alphabet, <i>" + S.groups[c1].prefix + "</i>, on C1."; }
      var subs = {}; subs[1] = S.labels[c1].slice(1); subs[k] = S.labels[c2].slice(1);
      row.innerHTML = ""; var cell = el("span", "mol"); cell.innerHTML = ringSVG(subs, { numbers: true, label: n.iupac }); cell.appendChild(el("span", "nm", SUB(n.formula))); row.appendChild(cell);
      say.innerHTML = '<p class="out"><b>IUPAC name:</b> ' + n.iupac + '<br><b>With o/m/p:</b> ' + n.omp.replace(/^([omp])-/, "<i>$1</i>-") + '</p><p class="out">' + why + "</p>";
    }
    [sa, sb, sr].forEach(function (s) { s.addEventListener("change", go); });
    note.textContent = "Names follow the rules of Section 15.1 (accepted parent names, lowest numbers, alphabetical order). Each structure was built and its substitution pattern checked with RDKit.";
    go();
    return box;
  }

  // ================= heats of hydrogenation =================
  function hydrog15Tool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "How much more stable is benzene?"));
    var pic = el("div"), out = el("div"), note = el("p", "simpl");
    box.appendChild(pic); box.appendChild(out); box.appendChild(note);
    var rows = [["cyclohexene (1 C=C)", -118, null], ["1,3-cyclohexadiene (2 C=C)", -230, -236], ["benzene (as 3 C=C)", -206, -354]];
    var W = 640, L0 = 210, X = function (v) { return L0 + (-v) / 400 * (W - L0 - 24); }, s = "", rh = 42;
    rows.forEach(function (r, i) {
      var y = 14 + i * rh;
      s += '<text class="bandlab" x="' + (L0 - 8) + '" y="' + (y + 16) + '" text-anchor="end">' + r[0] + "</text>";
      s += '<rect x="' + L0 + '" y="' + (y + 5) + '" width="' + (X(r[1]) - L0) + '" height="16" rx="3" style="fill:var(--accent)"/><text class="sub" x="' + (X(r[1]) + 5) + '" y="' + (y + 18) + '">' + minus(r[1]) + " kJ/mol</text>";
      if (r[2]) s += '<rect x="' + L0 + '" y="' + (y + 23) + '" width="' + (X(r[2]) - L0) + '" height="8" rx="2" style="fill:#c0392b;opacity:.45"/><text class="sub" x="' + (X(r[2]) + 5) + '" y="' + (y + 31) + '" style="fill:#c0392b">expected ' + minus(r[2]) + "</text>";
    });
    var y0 = 14 + rows.length * rh + 6;
    s += '<line class="ax" x1="' + L0 + '" x2="' + (W - 24) + '" y1="' + y0 + '" y2="' + y0 + '"/>';
    for (var t = 0; t <= 400; t += 100) s += '<text x="' + X(-t) + '" y="' + (y0 + 15) + '" text-anchor="middle">' + (t ? "−" + t : 0) + "</text>";
    s += '<text class="ttl" x="' + ((W + L0) / 2) + '" y="' + (y0 + 30) + '" text-anchor="middle">ΔH°hydrog (kJ/mol); red bars: expected if the C=C bonds did not interact</text>';
    pic.innerHTML = '<svg class="ir" viewBox="0 0 ' + W + " " + (y0 + 36) + '" role="img" aria-label="Heats of hydrogenation of cyclohexene, 1,3-cyclohexadiene and benzene">' + s + "</svg>";
    out.innerHTML = '<p class="out"><b>Expected</b> for three isolated C=C: 3 × (−118 kJ/mol) = −354 kJ/mol. <b>Observed</b> for benzene: −206 kJ/mol. Difference: (−206 kJ/mol) − (−354 kJ/mol) = <b>+148 kJ/mol</b>: benzene holds about 148 kJ/mol (about 150 kJ/mol) less energy than expected.</p>' +
      wrapDim(dimHTML([{ top: ["148", ["kJ"]], bot: ["1", ["mol"]] }, { top: ["1", ["kcal"]], bot: ["4.184", ["kJ"]] }], "35.4 kcal/mol")) +
      '<p class="out">Compare 1,3-cyclohexadiene: expected 2 × (−118 kJ/mol) = −236 kJ/mol, observed −230 kJ/mol, only 6 kJ/mol of extra stability from ordinary conjugation.</p>';
    note.textContent = "Values from Section 15.2 of the textbook (Figure 15.3).";
    return box;
  }

  // ================= bonds and resonance =================
  function bonds15Tool() {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Two resonance forms, one real benzene"));
    var chips = el("div", "ins"), row = el("div", "mols"), bars = el("div"), say = el("p", "out"), on = "hybrid";
    [["A", "Kekulé form 1"], ["B", "Kekulé form 2"], ["hybrid", "The real molecule (hybrid)"]].forEach(function (m) { var b = el("button", "chip", m[1]); b.setAttribute("data-m", m[0]); b.addEventListener("click", function () { on = m[0]; go(); }); chips.appendChild(b); });
    box.appendChild(chips); box.appendChild(row); box.appendChild(bars); box.appendChild(say);
    var W = 640, X = function (v) { return 170 + (v - 120) / 40 * (W - 200); }, s = "";
    [["C=C double bond", 134], ["benzene C–C", 139], ["C–C single bond", 154]].forEach(function (r, i) {
      var y = 12 + i * 28;
      s += '<text class="bandlab" x="162" y="' + (y + 14) + '" text-anchor="end">' + r[0] + '</text><rect x="170" y="' + (y + 3) + '" width="' + (X(r[1]) - 170) + '" height="14" rx="3" style="fill:' + (i === 1 ? "var(--accent)" : "var(--muted)") + '"/><text class="sub" x="' + (X(r[1]) + 5) + '" y="' + (y + 15) + '">' + r[1] + " pm</text>";
    });
    bars.innerHTML = '<svg class="ir" viewBox="0 0 ' + W + ' 96" role="img" aria-label="Bond lengths">' + s + "</svg>";
    function go() {
      each(chips.querySelectorAll(".chip"), function (b) { b.setAttribute("aria-pressed", String(b.getAttribute("data-m") === on)); });
      row.innerHTML = ""; var c = el("span", "mol"); c.innerHTML = ringSVG({}, { mode: on, label: "benzene" }); row.appendChild(c);
      say.innerHTML = on === "hybrid" ? "<b>The real benzene:</b> every C–C bond is 139 pm, every angle 120°, and the six π electrons are shared equally around the ring (dashed). Each bond is, on average, 1.5 bonds." : "<b>One Kekulé form</b> shows three short C=C and three long C–C bonds. Real benzene has no short or long bonds, so neither form alone is correct; they differ only in where the electrons are drawn.";
    }
    go();
    return box;
  }

  var TOOLS = { table151: table151Tool, namer: namerTool, hydrog15: hydrog15Tool, bonds15: bonds15Tool };

  // ---------------- practice problems for this page (new each time) ----------------
  function makeProblem(kind) {
    var P = { kind: kind };
    if (kind === "common") {
      var keys = Object.keys(S.table), k = pick(keys), set = shuffle([k].concat(shuffle(keys.filter(function (x) { return x !== k; })).slice(0, 3)));
      P.q = "What is the common name of this compound?";
      P.figure = S.table[k].svg;
      P.options = set.map(function (x) { return S.table[x].name; }); P.a = set.indexOf(k);
      P.why = set.map(function (x) { return x === k ? "" : S.table[x].name + " is " + S.table[x].sys + "."; });
      P.steps = S.table[k].name + " = " + S.table[k].sys + " (Table 15.1).";
    } else if (kind === "omp") {
      var rel = pick(["ortho", "meta", "para"]), pairs = Object.keys(S.names).filter(function (x) { return x.split("|")[2] === rel && x.split("|")[0] !== x.split("|")[1]; }), key = pick(pairs), n = S.names[key];
      var parts = key.split("|"), k2 = { ortho: 2, meta: 3, para: 4 }[rel], subs = {}; subs[1] = S.labels[parts[0]].slice(1); subs[k2] = S.labels[parts[1]].slice(1);
      var o = ["ortho", "meta", "para"];
      P.q = "Is this compound ortho-, meta- or para-disubstituted? (Problem 15-1 style)";
      P.figure = ringSVG(subs, { label: "a disubstituted benzene" });
      P.options = o; P.a = o.indexOf(rel);
      P.why = o.map(function (x) { return x === rel ? "" : "Count the ring bonds between the two groups: 1 bond = ortho, 2 = meta, 3 = para."; });
      P.steps = "The groups are 1," + k2 + ": " + rel + ". Name: " + n.iupac + " (" + n.omp + ").";
    } else if (kind === "name") {
      var all = Object.keys(S.names), key2 = pick(all), n2 = S.names[key2], p2 = key2.split("|"), k3 = { ortho: 2, meta: 3, para: 4 }[p2[2]];
      var subs2 = {}; subs2[1] = S.labels[p2[0]].slice(1); subs2[k3] = S.labels[p2[1]].slice(1);
      var others = shuffle(all.filter(function (x) { var q = x.split("|"); return x !== key2 && ((q[0] === p2[0] && q[1] === p2[1]) || (q[0] === p2[1] && q[1] === p2[0])); })).map(function (x) { return S.names[x].iupac; });
      var more = shuffle(all.filter(function (x) { return x.split("|")[2] === p2[2] && x !== key2; })).slice(0, 2).map(function (x) { return S.names[x].iupac; });
      var opts = shuffle([n2.iupac].concat(others).concat(more).filter(function (x, i, a) { return a.indexOf(x) === i; }).slice(0, 4));
      if (opts.indexOf(n2.iupac) < 0) opts[0] = n2.iupac, opts = shuffle(opts);
      P.q = "What is the IUPAC name of this compound?";
      P.figure = ringSVG(subs2, { label: "a disubstituted benzene" });
      P.options = opts; P.a = opts.indexOf(n2.iupac);
      P.why = opts.map(function (x) { return x === n2.iupac ? "" : "Check the positions (count ring bonds between the groups) and which group, if any, gives the parent name."; });
      P.steps = n2.iupac + " (" + n2.omp + ").";
    } else if (kind === "stability") {
      var Q = pick([
        ["Benzene's ΔH°hydrog is −206 kJ/mol, and three isolated C=C would release about 354 kJ/mol. How much more stable is benzene than expected?", ["about 150 kJ/mol", "about 354 kJ/mol", "about 206 kJ/mol", "about 6 kJ/mol"], 0, "354 kJ/mol − 206 kJ/mol = 148 kJ/mol, about 150 kJ/mol."],
        ["Benzene and Br₂ with an iron catalyst give:", ["bromobenzene + HBr", "1,2-dibromocyclohexane", "an addition product", "no reaction at all"], 0, "Substitution, not addition: the aromatic ring is kept."],
        ["Each C–C bond of benzene is:", ["139 pm, between single and double", "154 pm, a single bond", "134 pm, a double bond", "alternately 134 and 154 pm"], 0, "All six bonds are the same, 139 pm."],
        ["How many π molecular orbitals does benzene have?", ["6", "3", "2", "12"], 0, "Six p orbitals give six π MOs: three bonding, three antibonding."],
        ["Which statement about benzene's π orbitals is true?", ["ψ₂ and ψ₃ have the same energy (degenerate)", "all six are filled", "ψ₁ has three nodes", "there are no antibonding π orbitals"], 0, "ψ₂/ψ₃ and ψ₄*/ψ₅* are degenerate pairs."]
      ]);
      var idx = shuffle([0, 1, 2, 3]);
      P.q = Q[0]; P.options = idx.map(function (i) { return Q[1][i]; }); P.a = idx.indexOf(Q[2]);
      P.why = idx.map(function (i) { return i === Q[2] ? "" : Q[3]; }); P.steps = Q[3];
    }
    return P;
  }
  window.__page = { makeProblem: makeProblem, findName: findName, ringSVG: ringSVG };
