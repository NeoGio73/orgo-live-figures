  // ---------- Figure 19.10: why imine formation is fastest near pH 4.5 ----------
  TOOLS.ph = function () {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Figure 19.10: rate of acetone + hydroxylamine against pH"));
    var plot = el("div", "mols"), ins = el("div", "ins"), say = el("p", "out");
    var lab = el("label", "lab", "pH "), sl = document.createElement("input"), val = el("b", null, "4.5");
    sl.type = "range"; sl.min = "1"; sl.max = "8"; sl.step = "0.1"; sl.value = "4.5"; sl.setAttribute("aria-label", "pH");
    lab.appendChild(sl); lab.appendChild(val); ins.appendChild(lab);
    box.appendChild(plot); box.appendChild(ins); box.appendChild(say);
    noteP(box, "Schematic curve with its maximum at pH 4.5, as in Figure 19.10; its exact shape is not taken from the measured data.");
    var W = 560, H = 200, L = 40, R = 540, X = function (p) { return L + (p - 1) / 7 * (R - L); };
    function rate(p) { return Math.exp(-Math.pow((p - 4.5) / 1.1, 2)); }
    function draw() {
      var p = Number(sl.value), pts = [], s = "";
      for (var q = 1; q <= 8.001; q += 0.05) pts.push(X(q).toFixed(1) + "," + (H - 30 - rate(q) * (H - 50)).toFixed(1));
      s += '<polyline fill="none" stroke="var(--accent)" stroke-width="2" points="' + pts.join(" ") + '"/>';
      s += '<circle cx="' + X(p) + '" cy="' + (H - 30 - rate(p) * (H - 50)) + '" r="6" fill="#c0611a"/>';
      for (var t = 1; t <= 8; t++) s += '<text x="' + X(t) + '" y="' + (H - 12) + '" text-anchor="middle" style="font:11px var(--font-num);fill:var(--muted)">' + t + "</text>";
      s += '<line x1="' + L + '" x2="' + R + '" y1="' + (H - 30) + '" y2="' + (H - 30) + '" stroke="currentColor" opacity=".5"/><text x="' + L + '" y="14" style="font:11px var(--font-ui);fill:var(--muted)">relative rate</text><text x="' + R + '" y="14" text-anchor="end" style="font:11px var(--font-ui);fill:var(--muted)">pH across, 1 to 8</text>';
      plot.innerHTML = '<svg viewBox="0 0 ' + W + " " + H + '" style="width:' + W + 'px;max-width:100%;color:var(--ink)" role="img" aria-label="Schematic rate against pH, highest at pH 4.5">' + s + "</svg>";
      val.textContent = " " + p.toFixed(1);
      say.innerHTML = p < 3.5 ? "<b>Too acidic.</b> Most of the hydroxylamine is protonated (H₃N⁺OH), and a protonated amine has no lone pair to add to the carbonyl: step 1 can't happen."
        : p > 5.5 ? "<b>Not acidic enough.</b> The amine adds, but there's too little acid to protonate the carbinolamine –OH in step 3, so water leaves only slowly."
        : "<b>The compromise.</b> Enough acid to catalyze the rate-limiting loss of water, not so much that the amine is all protonated. The maximum is at pH 4.5.";
    }
    sl.addEventListener("input", draw); draw();
    return box;
  };
