  // ---------- Henderson–Hasselbalch: how much of an acid is dissociated at a given pH ----------
  TOOLS.hh = function () {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Henderson–Hasselbalch: acid or carboxylate at this pH?"));
    var A = S.hhAcids, cur = 0;
    var mark = chips(box, A.map(function (a) { return a[0]; }), function (i) { cur = i; mark(i); draw(); });
    var ins = el("div", "ins"), lab = el("label", "lab", "pH "), sl = document.createElement("input"), val = el("b", null, "");
    sl.type = "range"; sl.min = "0"; sl.max = "14"; sl.step = "0.1"; sl.value = "7.3"; sl.setAttribute("aria-label", "pH");
    lab.appendChild(sl); lab.appendChild(val); ins.appendChild(lab);
    var phys = el("button", "chip", "cell pH 7.3"); phys.addEventListener("click", function () { sl.value = "7.3"; draw(); }); ins.appendChild(phys);
    var bar = el("div", "mols"), out = el("div", "out");
    box.appendChild(ins); box.appendChild(bar); box.appendChild(out);
    noteP(box, "pKa values from Table 20.3 (ethanol from Section 20.2). The calculation is the Henderson–Hasselbalch equation, log([A⁻]/[HA]) = pH − pKa, as in Section 20.3.");
    function fmt(x) { if (x >= 0.995) return ">99%"; if (x < 0.005) return "<1%"; return Math.round(x * 100) + "%"; }
    function draw() {
      var a = A[cur], pH = Number(sl.value), d = pH - a[1], ratio = Math.pow(10, d), fA = ratio / (1 + ratio);
      val.textContent = " " + pH.toFixed(1);
      var W = 560, s = '<rect x="0" y="0" width="' + (W * (1 - fA)).toFixed(1) + '" height="34" fill="var(--accent)" opacity=".85"/>' +
        '<rect x="' + (W * (1 - fA)).toFixed(1) + '" y="0" width="' + (W * fA).toFixed(1) + '" height="34" fill="#c0611a" opacity=".85"/>';
      bar.innerHTML = '<svg viewBox="0 0 ' + W + ' 34" style="width:' + W + 'px;max-width:100%" role="img" aria-label="Fraction dissociated ' + fmt(fA) + '">' + s + "</svg>";
      var r = Math.abs(d) < 0.05 ? "equal amounts" : (d > 0 ? "[A⁻]/[HA] = 10<sup>" + d.toFixed(2) + "</sup> ≈ " + (ratio >= 100 ? ratio.toExponential(1).replace("e+", " × 10<sup>") + "</sup>" : ratio.toPrecision(2)) : "[HA]/[A⁻] = 10<sup>" + (-d).toFixed(2) + "</sup> ≈ " + (1 / ratio >= 100 ? (1 / ratio).toExponential(1).replace("e+", " × 10<sup>") + "</sup>" : (1 / ratio).toPrecision(2)));
      out.innerHTML = '<p><span style="color:var(--accent)">■</span> ' + a[2] + " (acid, HA): <b>" + fmt(1 - fA) + '</b> &nbsp; <span style="color:#c0611a">■</span> ' + a[3] + " (A⁻): <b>" + fmt(fA) + "</b></p>" +
        "<p>pH − pKa = " + pH.toFixed(1) + " − " + a[1] + " = " + d.toFixed(2) + ", so " + r + ".</p>" +
        (a[2] === "acetic acid" && Math.abs(pH - 7.3) < 0.05 ? "<p>This is the textbook's example: at pH 7.3, a 0.0010 M acetic acid solution is essentially all acetate, [A⁻] = 0.0010 M and [HA] = 3 × 10⁻⁶ M. That's why cellular acids are named as their anions: acetate, lactate, citrate.</p>" : "");
    }
    sl.addEventListener("input", draw); mark(0); draw();
    return box;
  };
