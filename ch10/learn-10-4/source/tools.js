  // ================= Section 10.4 tools =================
  // The page's own renderers: the resonance forms, buttons that turn the live
  // figure to a view (and, for the pi orbitals, a chosen orbital), reaction
  // schemes, the step-through worked example and the try-it question.
  function resonanceSVG() {
    function zig(x0, y0) { return [[x0, y0 + 34], [x0 + 52, y0 + 4], [x0 + 104, y0 + 34]]; }
    function line(a, b, cls) { return '<line class="b ' + (cls || "") + '" x1="' + a[0] + '" y1="' + a[1] + '" x2="' + b[0] + '" y2="' + b[1] + '"/>'; }
    function inner(a, b) { // second line of a double bond, drawn below the zigzag, a little shorter
      var dx = b[0] - a[0], dy = b[1] - a[1], len = Math.hypot(dx, dy), nx = -dy / len, ny = dx / len;
      if (ny < 0) { nx = -nx; ny = -ny; }
      var o = 7, s = 0.14;
      return [[a[0] + dx * s + nx * o, a[1] + dy * s + ny * o], [b[0] - dx * s + nx * o, b[1] - dy * s + ny * o]];
    }
    function nums(p) { return '<text class="num" x="' + (p[0][0] - 4) + '" y="' + (p[0][1] + 20) + '">C1</text><text class="num" x="' + (p[1][0] - 7) + '" y="' + (p[1][1] - 10) + '">C2</text><text class="num" x="' + (p[2][0] - 4) + '" y="' + (p[2][1] + 20) + '">C3</text>'; }
    var A = zig(24, 36), B = zig(252, 36), H = zig(486, 36), s = "";
    // form A: C1=C2, dot on C3
    var iA = inner(A[0], A[1]);
    s += line(A[0], A[1]) + line(iA[0], iA[1]) + line(A[1], A[2]) + '<circle class="dot" cx="' + (A[2][0] + 11) + '" cy="' + (A[2][1] - 4) + '" r="4.5"/>' + nums(A);
    // arrow
    s += '<line class="b" x1="152" y1="58" x2="212" y2="58"/><polyline class="b" points="160,51 152,58 160,65"/><polyline class="b" points="204,51 212,58 204,65"/>';
    // form B: dot on C1, C2=C3
    var iB = inner(B[1], B[2]);
    s += line(B[0], B[1]) + line(B[1], B[2]) + line(iB[0], iB[1]) + '<circle class="dot" cx="' + (B[0][0] - 11) + '" cy="' + (B[0][1] - 4) + '" r="4.5"/>' + nums(B);
    // divider and hybrid
    s += '<line x1="418" y1="14" x2="418" y2="112" style="stroke:var(--line);stroke-width:1.4"/>';
    var h1 = inner(H[0], H[1]), h2 = inner(H[1], H[2]);
    s += line(H[0], H[1]) + line(H[1], H[2]) + line(h1[0], h1[1], "d") + line(h2[0], h2[1], "d");
    s += '<circle class="half" cx="' + (H[0][0] - 11) + '" cy="' + (H[0][1] - 4) + '" r="4.5"/><circle class="half" cx="' + (H[2][0] + 11) + '" cy="' + (H[2][1] - 4) + '" r="4.5"/>';
    s += '<text class="hf" x="' + (H[0][0] - 30) + '" y="' + (H[0][1] - 10) + '">½</text><text class="hf" x="' + (H[2][0] + 18) + '" y="' + (H[2][1] - 10) + '">½</text>' + nums(H);
    s += '<text class="big" x="52" y="128">Form A</text><text class="big" x="280" y="128">Form B</text><text class="big" x="476" y="128">Resonance hybrid</text>';
    s += '<text x="440" y="146">(the real radical: one structure)</text>';
    return '<div class="res"><svg viewBox="0 0 640 152" role="img" aria-label="Form A, with the double bond between C1 and C2 and the unpaired electron on C3, and form B, with the unpaired electron on C1 and the double bond between C2 and C3, are connected by a double-headed resonance arrow. The resonance hybrid shows both C–C bonds as one and a half bonds and half of the unpaired electron on each end carbon.">' + s + '</svg></div>';
  }

  // turn the page's live figure (the first "figure" visual) to a view; mo picks a pi orbital
  function showView(view, mo) {
    var mains = figs.filter(function (x) { return x.main; }), g = mains[0];
    if (!g) return;
    var msg = { type: "live-figure-view", view: view };
    if (mo != null) msg.mo = mo;
    if (g.ready) { try { g.f.contentWindow.postMessage(msg, "*"); } catch (e) {} }
    else { g.pending = msg; g.f.loading = "eager"; }
    g.f.scrollIntoView({ behavior: "smooth", block: "start" });
  }
  function gotos(v) {
    var box = el("div", "gotos");
    v.items.forEach(function (it) {
      var b = el("button", "goto", "&#8593; " + it.label);
      b.addEventListener("click", function () { showView(it.view, it.mo); });
      box.appendChild(b);
    });
    return box;
  }
  function scheme(v) {
    var box = el("div", "scheme"); if (v.title) box.appendChild(el("div", "st", v.title));
    v.rows.forEach(function (row) {
      var r = el("div", "row");
      row.forEach(function (k) { if (S[k]) r.appendChild(mol(k, v.labels && v.labels[k], 1.0)); else r.appendChild(el("span", "arrow", k)); });
      box.appendChild(r);
    });
    return box;
  }
  function sectionStepper() {
    var box = el("div", "stepper"), mols = el("div", "mols"), txt = el("p", "stxt"), nav = el("div", "nav");
    var back = el("button", "btn ghost", "&larr; Back"), next = el("button", "btn", "Next step &rarr;"), lab = el("span");
    nav.appendChild(back); nav.appendChild(next); nav.appendChild(lab);
    box.appendChild(mols); box.appendChild(txt); box.appendChild(nav);
    var i = 0;
    function draw() {
      var st = L.stepper[i]; mols.innerHTML = "";
      st.mols.forEach(function (k, j) {
        if (j > 0 && S[k].name === S[st.mols[j - 1]].name) { mols.appendChild(el("span", "arrow", "same compound as")); }
        mols.appendChild(mol(k));
      });
      txt.innerHTML = st.text;
      back.disabled = i === 0; next.disabled = i === L.stepper.length - 1;
      lab.textContent = "Step " + (i + 1) + " of " + L.stepper.length;
    }
    back.addEventListener("click", function () { if (i > 0) { i--; draw(); } });
    next.addEventListener("click", function () { if (i < L.stepper.length - 1) { i++; draw(); } });
    draw();
    return box;
  }
  function tryit() {
    var t = L.tryit, box = el("div", "tryit");
    box.appendChild(el("div", "q", t.q));
    var row = el("div", "scheme"), r = el("div", "row");
    r.appendChild(mol(t.mols[0])); r.appendChild(el("span", "arrow", "→ NBS →"));
    r.appendChild(mol(t.mols[1], "major")); r.appendChild(el("span", "arrow", "+"));
    r.appendChild(mol(t.mols[2], "minor"));
    row.appendChild(r); box.appendChild(row);
    var b = el("button", "btn ghost", "Show the answer"), a = el("div", "ans", t.answer);
    a.hidden = true;
    b.addEventListener("click", function () { a.hidden = !a.hidden; b.innerHTML = a.hidden ? "Show the answer" : "Hide the answer"; });
    box.appendChild(b); box.appendChild(a);
    return box;
  }
  var TOOLS = {
    resonance: function () { return el("div", null, resonanceSVG()); },
    gotos: gotos,
    scheme: scheme,
    stepper: sectionStepper,
    tryit: tryit
  };
  function makeProblem(kind) { return null; }   // this page has no practice drill
  window.__page = { resonanceSVG: resonanceSVG, showView: showView };
