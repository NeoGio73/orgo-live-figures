  // ---------- Table 28.1: the codon table, read first base (rows), second base (columns), third base (within a cell) ----------
  TOOLS.codons = function () {
    var box = el("div", "tool");
    box.appendChild(el("h3", null, "Table 28.1: codon assignments of base triplets (mRNA, 5′ → 3′)"));
    var B = ["U", "C", "A", "G"];
    var AA = {   // the standard genetic code; three-letter amino acid abbreviations, as in the textbook
      UUU: "Phe", UUC: "Phe", UUA: "Leu", UUG: "Leu", CUU: "Leu", CUC: "Leu", CUA: "Leu", CUG: "Leu",
      AUU: "Ile", AUC: "Ile", AUA: "Ile", AUG: "Met", GUU: "Val", GUC: "Val", GUA: "Val", GUG: "Val",
      UCU: "Ser", UCC: "Ser", UCA: "Ser", UCG: "Ser", CCU: "Pro", CCC: "Pro", CCA: "Pro", CCG: "Pro",
      ACU: "Thr", ACC: "Thr", ACA: "Thr", ACG: "Thr", GCU: "Ala", GCC: "Ala", GCA: "Ala", GCG: "Ala",
      UAU: "Tyr", UAC: "Tyr", UAA: "Stop", UAG: "Stop", CAU: "His", CAC: "His", CAA: "Gln", CAG: "Gln",
      AAU: "Asn", AAC: "Asn", AAA: "Lys", AAG: "Lys", GAU: "Asp", GAC: "Asp", GAA: "Glu", GAG: "Glu",
      UGU: "Cys", UGC: "Cys", UGA: "Stop", UGG: "Trp", CGU: "Arg", CGC: "Arg", CGA: "Arg", CGG: "Arg",
      AGU: "Ser", AGC: "Ser", AGA: "Arg", AGG: "Arg", GGU: "Gly", GGC: "Gly", GGA: "Gly", GGG: "Gly"
    };
    var ins = el("div", "ins"), lab = el("label", "lab", "Look up a codon "), inp = document.createElement("input"), out = el("b", null, "");
    inp.type = "text"; inp.maxLength = 3; inp.size = 4; inp.value = "AUG"; inp.setAttribute("aria-label", "codon, three letters of U, C, A, G");
    lab.appendChild(inp); ins.appendChild(lab); ins.appendChild(out); box.appendChild(ins);
    var t = "<table class='codons' style='border-collapse:collapse;font:13px var(--font-num);margin-top:8px'><thead><tr><th style='padding:4px 8px'>1st ↓ 2nd →</th>";
    B.forEach(function (b) { t += "<th style='padding:4px 8px'>" + b + "</th>"; });
    t += "<th style='padding:4px 8px'>3rd</th></tr></thead><tbody>";
    B.forEach(function (b1) {
      B.forEach(function (b3, k) {
        t += "<tr>" + (k === 0 ? "<th rowspan='4' style='padding:4px 8px;border-top:1px solid var(--line)'>" + b1 + "</th>" : "");
        B.forEach(function (b2) { var c = b1 + b2 + b3; t += "<td data-c='" + c + "' style='padding:2px 8px;" + (k === 0 ? "border-top:1px solid var(--line);" : "") + "'>" + c + " " + AA[c] + "</td>"; });
        t += "<td style='padding:2px 8px;color:var(--muted);" + (k === 0 ? "border-top:1px solid var(--line);" : "") + "'>" + b3 + "</td></tr>";
      });
    });
    t += "</tbody></table>";
    var wrap = el("div", null, ""); wrap.style.overflowX = "auto"; wrap.innerHTML = t; box.appendChild(wrap);
    noteP(box, "Table 28.1. AUG (Met) also starts a protein; UAA, UAG and UGA are stop codons.");
    function look() {
      var c = (inp.value || "").toUpperCase().replace(/T/g, "U");
      wrap.querySelectorAll("td[data-c]").forEach(function (td) { td.style.background = td.getAttribute("data-c") === c ? "color-mix(in srgb, var(--accent) 22%, transparent)" : ""; });
      out.textContent = AA[c] ? " " + c + " → " + AA[c] + (c === "AUG" ? " (start)" : "") : (c.length === 3 ? " not a codon (use U, C, A, G)" : "");
    }
    inp.addEventListener("input", look); look();
    return box;
  };
