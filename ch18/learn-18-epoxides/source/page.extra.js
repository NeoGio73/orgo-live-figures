  // ---------- crown ethers: what the name means, and what 18-crown-6 does ----------
  TOOLS.crown = function () {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Crown ethers: x-crown-y"));
    var C = [["12", 12, 4], ["15", 15, 5], ["18", 18, 6]], row = el("div", "mols"), say = el("p", "out"), cur = 2;
    var mark = chips(box, C.map(function (c) { return c[1] + "-crown-" + c[2]; }), function (i) { cur = i; mark(i); draw(); });
    box.appendChild(row); box.appendChild(say);
    noteP(box, "Section 18.6 discusses 18-crown-6 and K⁺. 12-crown-4 and 15-crown-5 are shown only to make the naming rule concrete; which cations they prefer is not covered in the textbook.");
    function draw() {
      var c = C[cur], m = S.crowns[c[0]]; row.innerHTML = ""; row.appendChild(svgMol(m.svg, 0.8, m.name + ", " + subF(m.formula)));
      say.innerHTML = "<b>" + c[1] + "-crown-" + c[2] + "</b>: " + c[1] + " atoms in the ring, " + c[2] + " of them oxygen, each pair of oxygens joined by –CH₂CH₂–." +
        (c[0] === "18" ? " 18-Crown-6 binds K⁺ strongly in its cavity, so KMnO₄ dissolves in toluene with it: the cation is held and the permanganate ion left bare, a useful oxidizing reagent for alkenes. Bare anions are also much more reactive in S<sub>N</sub>2 reactions, the same effect as a polar aprotic solvent (DMSO, DMF, HMPA)." : "");
    }
    mark(cur); draw();
    return box;
  };
