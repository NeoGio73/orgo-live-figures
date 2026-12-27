"""Structures and tool data for the three Chapter 28 section pages (RDKit).

Writes learn-28-nucleotides (28.1-28.2), learn-28-replication (28.3-28.5) and learn-28-sequencing
(28.6-28.8) structures.json. Every sugar is beta-D: each nucleoside, nucleotide and oligonucleotide below
is written from one template, and stereo() picks the chirality tags whose RDKit CIP labels match the known
ones (beta-D-ribonucleosides 1'R,2'R,3'S,4'R; 2'-deoxy 1'R,3'S,4'R; 2',3'-dideoxy 1'R,4'S, the label
changing only because C3' loses its oxygen), so no tag is typed by hand; the peptide's L residues are set
the same way. "DMT" is the 4,4'-dimethoxytrityl group, as in the textbook; "silica", "DNA", "tRNA" and
"sugar" stand for a support or the rest of a chain. The codon table, base compositions, PCR figures and
other numbers are the textbook's (Table 28.1, Sections 28.2 and 28.8).
Run: python3 learn_structures.py
"""
import json, os, sys
from itertools import product
from rdkit.Chem import rdCIPLabeler
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tools"))
from molsvg import entry, real

_c = {}
def M(smi, name, hl=None):
    k = ("m", smi, name, tuple(hl or ()))
    if k not in _c: _c[k] = entry(smi, name, hl=hl)
    return _c[k]
def case(label, react, cond, prods, why, alt=None):
    c = {"label": label, "react": react, "cond": cond, "prods": prods, "why": why}
    if alt: c["alt"] = alt
    return c
PLUS = "+"

def stereo(tmpl, want):
    """tmpl has one {} after each chirality center's C; returns the SMILES whose CIP labels, in order, are want"""
    n = tmpl.count("{}")
    for combo in product(["@", "@@"], repeat=n):
        smi = tmpl.format(*combo); m = real(smi); rdCIPLabeler.AssignCIPLabels(m)
        if [a.GetProp("_CIPCode") for a in m.GetAtoms() if a.HasProp("_CIPCode")] == want: return smi
    raise ValueError(tmpl)

B = {"A": "n2cnc3c(N)ncnc32", "G": "n2cnc3c2nc(N)[nH]c3=O", "C": "N2C=CC(N)=NC2=O", "T": "N2C=C(C)C(=O)NC2=O", "U": "N2C=CC(=O)NC2=O"}
BASE = {"adenine": "Nc1ncnc2[nH]cnc12", "guanine": "Nc1nc2[nH]cnc2c(=O)[nH]1", "cytosine": "Nc1cc[nH]c(=O)n1", "thymine": "Cc1c[nH]c(=O)[nH]c1=O", "uracil": "O=c1cc[nH]c(=O)[nH]1",
        "purine": "c1ncc2[nH]cnc2n1", "pyrimidine": "c1cncnc1"}
P5 = {"OH": "O", "P": "[O-]P(=O)([O-])O", "PPP": "OP(=O)(O)OP(=O)(O)OP(=O)(O)O", "DMT": "[Qd]O", "DNA": "[Qn]O", "tRNA": "[Qr]O"}
def ribo(b, five="OH", three="O"): return stereo(P5[five] + "C[C{}H]1O[C{}H](" + B[b] + ")[C{}H](O)[C{}H]1" + three, ["R", "R", "R", "S"])
def deoxy(b, five="OH", three="O"): return stereo(P5[five] + "C[C{}H]1O[C{}H](" + B[b] + ")C[C{}H]1" + three, ["R", "R", "S"])
def dideoxy(b, five="PPP"): return stereo(P5[five] + "C[C{}H]1O[C{}H](" + B[b] + ")CC1", ["S", "R"])
def dimer(b1, b2, link, five="OH", three="O"):   # 5'-b1-3' link 5'-b2-3' (two deoxynucleosides)
    t = P5[five] + "C[C{}H]1O[C{}H](" + B[b1] + ")C[C{}H]1O" + link + "C[C{}H]4O[C{}H](" + B[b2] + ")C[C{}H]4" + three
    return stereo(t, ["R", "R", "S", "R", "R", "S"])
RIBOSE = stereo("OC[C{}H]1O[C{}H](O)[C{}H](O)[C{}H]1O", ["R", "R", "R", "S"])
DEOXYRIBOSE = stereo("OC[C{}H]1O[C{}H](O)C[C{}H]1O", ["R", "R", "S"])
PPi, PI = "OP(=O)(O)OP(=O)(O)O", "OP(=O)(O)O"

# Table 28.1, the standard genetic code: codon (5'->3') -> amino acid
BASES4 = "UCAG"
AA = ("Phe Phe Leu Leu Ser Ser Ser Ser Tyr Tyr Stop Stop Cys Cys Stop Trp "
      "Leu Leu Leu Leu Pro Pro Pro Pro His His Gln Gln Arg Arg Arg Arg "
      "Ile Ile Ile Met Thr Thr Thr Thr Asn Asn Lys Lys Ser Ser Arg Arg "
      "Val Val Val Val Ala Ala Ala Ala Asp Asp Glu Glu Gly Gly Gly Gly").split()
CODE = {}
for i, f in enumerate(BASES4):
    for j, s in enumerate(BASES4):
        for k, t in enumerate(BASES4): CODE[f + s + t] = AA[16 * i + 4 * j + k]
assert sum(1 for v in CODE.values() if v != "Stop") == 61 and CODE["UUC"] == "Phe" and CODE["AUG"] == "Met" and CODE["UGG"] == "Trp"
COMP = {"A": "T", "T": "A", "G": "C", "C": "G"}
def complement(s): return "".join(COMP[c] for c in reversed(s))   # written 5'->3'
assert complement("TATGCAT") == "ATGCATA"   # Worked Example 28.1
def translate(sense):
    m = sense.replace("-", "").replace("T", "U"); return [CODE[m[i:i + 3]] for i in range(0, len(m) - 2, 3)]
assert translate("CTA-ACT-AGC-GGG-TCG-CCG") == ["Leu", "Thr", "Ser", "Gly", "Ser", "Pro"]   # Worked Example 28.2

# ================================================================ page 1: 28.1-28.2
P1 = {"names": {}, "bars": {}, "steps": {}, "bank": {}}
NUC = [("2′-deoxyadenosine 5′-phosphate (dAMP)", deoxy("A", "P"), "DNA", "adenine"), ("2′-deoxyguanosine 5′-phosphate (dGMP)", deoxy("G", "P"), "DNA", "guanine"),
       ("2′-deoxycytidine 5′-phosphate (dCMP)", deoxy("C", "P"), "DNA", "cytosine"), ("thymidine 5′-phosphate (dTMP)", deoxy("T", "P"), "DNA", "thymine"),
       ("adenosine 5′-phosphate (AMP)", ribo("A", "P"), "RNA", "adenine"), ("guanosine 5′-phosphate (GMP)", ribo("G", "P"), "RNA", "guanine"),
       ("cytidine 5′-phosphate (CMP)", ribo("C", "P"), "RNA", "cytosine"), ("uridine 5′-phosphate (UMP)", ribo("U", "P"), "RNA", "uracil")]
P1["names"]["nucleotides"] = {"title": "Name that nucleotide (Figure 28.2)", "note": "Each drawn as its 5′-phosphate dianion; every sugar β-D, its configuration checked with RDKit. Formal charges circled.", "items": [
    {"mol": M(s, ""), "name": n, "why": f"{'2′-Deoxyribose' if w == 'DNA' else 'Ribose (2′-OH)'} + {b}: {'an' if w == 'RNA' else 'a'} {w} nucleotide."} for n, s, w, b in NUC]}
P1["names"]["bases"] = {"title": "Name that base", "note": "Section 28.1.", "items": [
    {"mol": M(BASE["adenine"], ""), "name": "adenine (A)", "why": "A substituted purine (not purine itself), with –NH₂ at C6; in DNA and RNA."},
    {"mol": M(BASE["guanine"], ""), "name": "guanine (G)", "why": "A substituted purine, with C=O at C6 and –NH₂ at C2; in DNA and RNA."},
    {"mol": M(BASE["cytosine"], ""), "name": "cytosine (C)", "why": "A substituted pyrimidine, with –NH₂ at C4; in DNA and RNA."},
    {"mol": M(BASE["thymine"], ""), "name": "thymine (T)", "why": "A substituted pyrimidine, with two C=O and a methyl at C5; DNA only."},
    {"mol": M(BASE["uracil"], ""), "name": "uracil (U)", "why": "Thymine without the methyl; replaces thymine in RNA."},
    {"mol": M(BASE["purine"], ""), "name": "purine", "why": "The parent of adenine and guanine: a pyrimidine ring fused to an imidazole."},
    {"mol": M(BASE["pyrimidine"], ""), "name": "pyrimidine", "why": "The parent of cytosine, thymine and uracil."}]}
DA = deoxy("A")
P1["steps"]["hydrolysis"] = {"title": "From DNA to its pieces", "note": "Section 28.1. Shown for one adenine nucleotide; formal charges circled.", "steps": [
    {"d": ["DNA, nuclease, H₂O →", M(deoxy("A", "P"), "a nucleotide (dAMP)")], "t": "<b>1.</b> Nucleases hydrolyze DNA to its <b>nucleotides</b>, the monomers: each is a nucleoside bonded to a phosphate group."},
    {"d": [M(deoxy("A", "P"), "dAMP"), "nucleotidase →", M(DA, "a nucleoside (2′-deoxyadenosine)"), "+ phosphate"], "t": "<b>2.</b> A nucleotidase removes the phosphate, leaving a <b>nucleoside</b>: a sugar linked through its anomeric carbon to a nitrogen of the base."},
    {"d": [M(DA, "2′-deoxyadenosine"), "nucleosidase →", M(BASE["adenine"], "adenine"), PLUS, M(DEOXYRIBOSE, "2-deoxyribose")], "t": "<b>3.</b> A nucleosidase cuts the base–sugar bond: a free base (a purine or pyrimidine) and an aldopentose."}]}
P1["steps"]["sugars"] = {"title": "The sugars and the bases (Section 28.1)", "note": "Both sugars drawn as the β-D-furanose, configurations checked with RDKit.", "steps": [
    {"d": [M(RIBOSE, "ribose (RNA)"), M(DEOXYRIBOSE, "2-deoxyribose (DNA)")], "t": "<b>1.</b> RNA's sugar is ribose; DNA's is 2′-deoxyribose, with no oxygen at C2′. Primed numbers are positions on the sugar, unprimed ones positions on the base."},
    {"d": [M(BASE["adenine"], "adenine (A)"), M(BASE["guanine"], "guanine (G)")], "t": "<b>2.</b> Two bases are substituted <b>purines</b>: adenine and guanine. The sugar is bonded to N9."},
    {"d": [M(BASE["cytosine"], "cytosine (C)"), M(BASE["thymine"], "thymine (T)"), M(BASE["uracil"], "uracil (U)")], "t": "<b>3.</b> Three are substituted <b>pyrimidines</b>, bonded to the sugar through N1: cytosine and thymine in DNA; in RNA uracil, thymine without its methyl group, replaces thymine."}]}
DINUC = dimer("A", "T", "P(=O)([O-])O", five="P")
P1["steps"]["chain"] = {"title": "Phosphodiester links, 5′ end and 3′ end", "note": "Section 28.1. A two-nucleotide piece of DNA, 5′-AT-3′; formal charges circled.", "steps": [
    {"d": [M(DINUC, "5′-AT-3′")], "t": "<b>1.</b> Nucleotides are joined by <b>phosphodiester</b> bonds, RO–PO₂⁻–OR′: a phosphate between the 3′-OH of one nucleoside and the 5′-OH of the next."},
    {"d": [M(DINUC, "5′ end: the phosphate on C5′ · 3′ end: the free 3′-OH")], "t": "<b>2.</b> One end of the chain has a phosphate on C5′, the <b>5′ end</b>; the other a free –OH on C3′, the <b>3′ end</b>."},
    {"d": ["5′-TAGGCT-3′"], "t": "<b>3.</b> A sequence is written from the 5′ end to the 3′ end with the base letters: TAGGCT means T at the 5′ end and T at the 3′ end."}]}
P1["steps"]["pairing"] = {"title": "Base pairing (Figure 28.3)", "note": "Section 28.2. The live figure computes both pairs, their hydrogen bonds and charge maps, and the measured double helix.", "steps": [
    {"d": [M(BASE["guanine"], "G"), "···", M(BASE["cytosine"], "C")], "t": "<b>1.</b> G pairs with C through three hydrogen bonds: C=O···H–N, N–H···N and N–H···O=C."},
    {"d": [M(BASE["adenine"], "A"), "···", M(BASE["thymine"], "T")], "t": "<b>2.</b> A pairs with T through two: N–H···O=C and N···H–N."},
    {"d": ["5′-TATGCAT-3′ pairs with 3′-ATACGTA-5′"], "t": "<b>3.</b> The two strands run in opposite directions and are complementary, not identical: whenever one has A, the other has T; whenever one has G, the other has C. So A = T and G = C in any double-stranded DNA."},
    {"d": ["20 Å wide · 10 base pairs and 34 Å per turn · major groove 12 Å, minor groove 6 Å"], "t": "<b>4.</b> The strands coil into a <b>double helix</b>, sugar–phosphate backbone outside and bases stacked inside (Figure 28.4). Flat aromatic molecules can slip, or <i>intercalate</i>, between the stacked bases."}]}
P1["bars"]["chargaff"] = {"title": "Base composition of DNA (Section 28.2)", "unit": "%", "keyA": "first base of the pair", "keyB": "its partner",
    "rows": [["human: A", 30, "T", 30], ["human: G", 20, "C", 20], ["C. perfringens: A", 37, "T", 37], ["C. perfringens: G", 13, "C", 13]],
    "text": "Different species, different proportions, but always A = T and G = C: every A on one strand faces a T on the other, and every G a C.", "note": "Values from Section 28.2."}
COMPL = [("TATGCAT", "Worked Example 28.1"), ("GGCAT", ""), ("AAGTC", ""), ("CGTTA", ""), ("TTAGGC", "")]
P1["bank"]["nucleotides"] = [
    ["Nucleic acids are polymers of:", ["nucleotides", "nucleosides", "amino acids", "monosaccharides"], 0, "Section 28.1."],
    ["A nucleoside is a base bonded to:", ["a sugar", "a phosphate", "a sugar and a phosphate", "an amino acid"], 0, "A nucleotide adds the phosphate."],
    ["The sugar in DNA is:", ["2′-deoxyribose", "ribose", "glucose", "2-deoxyglucose"], 0, "No –OH at C2′."],
    ["Which base is found only in RNA?", ["uracil", "thymine", "adenine", "cytosine"], 0, "It replaces thymine."],
    ["Which bases are purines?", ["adenine and guanine", "cytosine and thymine", "cytosine and uracil", "guanine and cytosine"], 0, "Section 28.1."],
    ["Nucleotides are linked through the:", ["3′-OH of one and the 5′-OH of the next", "2′-OH of each", "bases", "1′ carbons"], 0, "Phosphodiester bonds."],
    ["A DNA sequence is written from the:", ["5′ end to the 3′ end", "3′ end to the 5′ end", "purines to the pyrimidines", "middle outward"], 0, "Section 28.1."],
    ["How many hydrogen bonds hold a G·C pair?", ["three", "two", "one", "four"], 0, "Figure 28.3."],
    ["If a DNA sample is 22% G, it is what % A?", ["28%", "22%", "44%", "56%"], 0, "G = C = 22%, so A + T = 56% and A = 28%."],
    ["The two strands of DNA are:", ["complementary and antiparallel", "identical and parallel", "identical and antiparallel", "complementary and parallel"], 0, "Section 28.2."],
    ["One full turn of the DNA double helix is:", ["34 Å long, 10 base pairs", "20 Å long, 10 base pairs", "34 Å long, 20 base pairs", "12 Å long, 6 base pairs"], 0, "Figure 28.4."],
    ["Flat aromatic molecules that slip between stacked bases are said to:", ["intercalate", "hybridize", "transcribe", "denature"], 0, "Section 28.2."]] + [
    [f"What strand pairs with (5′) {s} (3′)? (written 5′ → 3′)", [complement(s), s.translate(str.maketrans("ATGC", "TACG")), s[::-1], s],
     0, (note + ": " if note else "") + f"Replace A↔T and G↔C, then reverse to read 5′ → 3′: (3′) {s.translate(str.maketrans('ATGC', 'TACG'))} (5′) = (5′) {complement(s)} (3′)."] for s, note in COMPL]

# ================================================================ page 2: 28.3-28.5
P2 = {"bars": {}, "steps": {}, "rx": {}, "bank": {}}
END3 = deoxy("T", "DNA")
P2["steps"]["replication"] = {"title": "Replication (Figure 28.5)", "note": "Section 28.3. The chain end and the incoming dATP are drawn uncharged; “DNA” is the rest of the growing strand.", "steps": [
    {"d": ["helicase: the double helix partly unwinds → a bubble with two replication forks"], "t": "<b>1.</b> Helicases break the hydrogen bonds and open a bubble, exposing the bases."},
    {"d": [M(END3, "growing strand, free 3′-OH"), PLUS, M(deoxy("A", "PPP"), "dATP")], "t": "<b>2.</b> Nucleotides line up opposite their partners on each old strand, A to T and G to C. DNA polymerase adds each one to the free 3′-OH of the growing chain."},
    {"d": [M(END3, "3′-OH attacks"), "→", M(dimer("T", "A", "P(=O)(O)O", five="DNA"), "one nucleotide longer"), PLUS, M(PPi, "diphosphate")], "t": "<b>3.</b> The 3′-OH attacks the α phosphorus of the nucleoside 5′-triphosphate and diphosphate leaves. The chain grows 5′ → 3′."},
    {"d": ["leading strand: continuous · lagging strand: Okazaki fragments joined by DNA ligase"], "t": "<b>4.</b> Both new strands grow 5′ → 3′, so one is made continuously toward the fork and the other in short Okazaki fragments, later joined by ligases. Each new double helix keeps one old strand: <b>semiconservative</b> replication."}]}
P2["steps"]["transcription"] = {"title": "Transcription (Figure 28.6)", "note": "Section 28.4.", "steps": [
    {"d": ["promoter (~40 bp long, upstream): consensus sequences at −10 and −35"], "t": "<b>1.</b> In bacteria, RNA polymerase binds a promoter sequence upstream (5′) of the start site."},
    {"d": ["bubble of ~14 bp; ~12 bp of RNA paired to the template at a time"], "t": "<b>2.</b> Several turns untwist; ribonucleotides pair with the template and are joined 5′ → 3′ as the polymerase moves along."},
    {"d": ["sense (coding) strand 5′-ATG-3′ · antisense (template) strand 3′-TAC-5′ · mRNA 5′-AUG-3′"], "t": "<b>3.</b> Only the <b>antisense</b> strand is copied, so the RNA is the complement of the complement: the same sequence as the <b>sense</b> strand, with U for T."},
    {"d": ["exon · intron · exon → spliceosome → mRNA"], "t": "<b>4.</b> In vertebrates and flowering plants, noncoding <i>introns</i> are cut out and the coding <i>exons</i> joined. Maize triose phosphate isomerase: 8 introns (about 70% of the gene) and 9 exons."}]}
LTSGSP = stereo("N[C{}H](CC(C)C)C(=O)N[C{}H]([C{}H](C)O)C(=O)N[C{}H](CO)C(=O)NCC(=O)N[C{}H](CO)C(=O)N1CCC[C{}H]1C(=O)O", ["S", "S", "R", "S", "S", "S"])
PHE_TRNA = stereo("[Qr]OC[C{}H]1O[C{}H](" + B["A"] + ")[C{}H](O)[C{}H]1OC(=O)[C{}H](N)Cc1ccccc1", ["R", "R", "R", "S", "S"])
P2["steps"]["translation"] = {"title": "Translation (Figures 28.7 and 28.8)", "note": "Section 28.5 and Worked Example 28.2. Peptide L residues checked with RDKit.", "steps": [
    {"d": [M(PHE_TRNA, "Phe ester on the 3′-OH of tRNA's last nucleotide")], "t": "<b>1.</b> Each tRNA (about 70–100 nucleotides, a cloverleaf) carries its amino acid as an ester on the 3′-OH of the ribose at its 3′ end."},
    {"d": ["mRNA codon (5′)-UUC-(3′) · tRNA anticodon (3′)-AAG-(5′), written (5′)-GAA-(3′)"], "t": "<b>2.</b> The tRNA's <b>anticodon</b> pairs with the mRNA's <b>codon</b>. Both are written 5′ → 3′, so the anticodon reads backward."},
    {"d": ["sense DNA (5′) CTA-ACT-AGC-GGG-TCG-CCG → mRNA (5′) CUA-ACU-AGC-GGG-UCG-CCG"], "t": "<b>3.</b> Worked Example 28.2: the mRNA copies the sense strand with U for T…"},
    {"d": [M(LTSGSP, "Leu-Thr-Ser-Gly-Ser-Pro")], "t": "<b>4.</b> …and each codon gives one residue (Table 28.1): Leu-Thr-Ser-Gly-Ser-Pro. A stop codon (UAA, UAG or UGA) ends the chain."}]}
deg = {}
for aa in CODE.values(): deg[aa] = deg.get(aa, 0) + 1
order = sorted((a for a in deg if a != "Stop"), key=lambda a: (-deg[a], a))
P2["bars"]["codons"] = {"title": "How many codons per amino acid? (Table 28.1)", "unit": "codons", "keyA": "codons", "keyB": "",
    "rows": [[a, deg[a], "", 0] for a in order] + [["stop", deg["Stop"], "", 0]],
    "text": f"Counted from Table 28.1: 61 codons for 20 amino acids, so most have more than one. Leu, Ser and Arg have six each; only Met (AUG) and Trp (UGG) have one. Three codons mean stop.",
    "note": "Counted from the codon table (Table 28.1)."}
P2["rx"]["read"] = {"title": "From DNA to protein", "q": "What does this give?", "note": "Sections 28.4 and 28.5; residues from Table 28.1, L configurations checked with RDKit.", "cases": [
    case("sense strand (5′) ATG-GCT-TGG (3′)", ["(5′) ATG-GCT-TGG (3′), sense strand"], "transcription, then translation", [M(stereo("C[C{}H](NC(=O)[C{}H](N)CCSC)C(=O)N[C{}H](Cc1c[nH]c2ccccc12)C(=O)O", ["S", "S", "S"]), "Met-Ala-Trp")],
         "mRNA (5′) AUG-GCU-UGG: AUG = Met, GCU = Ala, UGG = Trp.", alt=["Tyr-Arg-Thr"]),
    case("sense strand (5′) TTC-AAA-GGT (3′)", ["(5′) TTC-AAA-GGT (3′), sense strand"], "transcription, then translation", [M(stereo("N[C{}H](Cc1ccccc1)C(=O)N[C{}H](CCCCN)C(=O)NCC(=O)O", ["S", "S"]), "Phe-Lys-Gly")],
         "mRNA (5′) UUC-AAA-GGU: UUC = Phe, AAA = Lys, GGU = Gly.", alt=["Lys-Phe-Pro"]),
    case("antisense strand (3′) TAC-CGA-ATT (5′)", ["(3′) TAC-CGA-ATT (5′), antisense (template) strand"], "transcription, then translation", ["mRNA (5′) AUG-GCU-UAA (3′) → Met-Ala, then stop"],
         "The mRNA is the template's complement: AUG (Met), GCU (Ala), UAA (stop).", alt=["Tyr-Arg-Ile"])]}
P2["bank"]["replication"] = [
    ["DNA replication is called semiconservative because each new double helix has:", ["one old strand and one new strand", "two new strands", "two old strands", "half its bases changed"], 0, "Section 28.3."],
    ["New nucleotides are added to the growing chain's:", ["3′-OH", "5′-phosphate", "2′-OH", "base"], 0, "Growth is 5′ → 3′."],
    ["In each addition, the leaving group is:", ["diphosphate", "phosphate", "water", "the base"], 0, "From the nucleoside triphosphate."],
    ["Okazaki fragments make up the:", ["lagging strand", "leading strand", "mRNA", "promoter"], 0, "Joined by DNA ligase."],
    ["Which RNA carries the genetic message to the ribosome?", ["mRNA", "tRNA", "rRNA", "small RNA"], 0, "Section 28.4."],
    ["The DNA strand copied in transcription is the:", ["antisense (template) strand", "sense (coding) strand", "both strands", "lagging strand"], 0, "So the RNA matches the sense strand."],
    ["mRNA has the same sequence as the sense strand except:", ["U in place of T", "T in place of U", "it is reversed", "G in place of C"], 0, "Section 28.4."],
    ["Noncoding segments cut out of an RNA are:", ["introns", "exons", "codons", "promoters"], 0, "Spliceosomes join the exons."],
    ["How many codons specify amino acids?", ["61", "64", "20", "3"], 0, "Three of the 64 are stop codons."],
    ["The codon UUC codes for:", ["Phe", "Leu", "Ser", "Lys"], 0, "Table 28.1."],
    ["The anticodon for the codon (5′)-UUC-(3′) is:", ["(5′)-GAA-(3′)", "(5′)-AAG-(3′)", "(5′)-UUC-(3′)", "(5′)-CUU-(3′)"], 0, "Complement, then reverse."],
    ["A tRNA carries its amino acid as:", ["an ester on the 3′-OH of its 3′ end", "an amide on a base", "a phosphate ester", "a hydrogen-bonded pair"], 0, "Section 28.5."]] + [
    [f"The mRNA codon {c} codes for:", [CODE[c]] + [x for x in ("Gly", "Ala", "Leu", "Ser", "Val", "Pro", "Lys") if x != CODE[c]][:3], 0, "Table 28.1."]
    for c in ("AUG", "UGG", "GCC", "AAA", "CCU", "GUA")] + [
    ["Which codon is a stop codon?", ["UAG", "UGG", "AUG", "UAU"], 0, "UAA, UAG and UGA."]]

# ================================================================ page 3: 28.6-28.8
P3 = {"bars": {}, "steps": {}, "bank": {}}
P3["steps"]["sanger"] = {"title": "The Sanger dideoxy method (Figure 28.9)", "note": "Section 28.6. Triphosphates drawn uncharged; configurations checked with RDKit (C4′ is labeled S in the dideoxy sugar only because C3′ has lost its oxygen; the shape is the same).", "steps": [
    {"d": [M(deoxy("A", "PPP"), "dATP: has a 3′-OH"), M(dideoxy("A"), "ddATP: no 3′-OH")], "t": "<b>1.</b> The mixture: the fragment to sequence, a primer complementary to its 3′ end, the four dNTPs, and small amounts of the four ddNTPs (2′,3′-dideoxy), each carrying a dye of a different color on its base."},
    {"d": ["… primer–dN–dN–dN–ddA (stop)"], "t": "<b>2.</b> DNA polymerase extends the primer. Now and then it adds a ddNTP instead of a dNTP, and the chain stops: there is no 3′-OH to add the next nucleotide to."},
    {"d": ["fragments of every length, each ending in a dyed ddN → electrophoresis by size → read the colors"], "t": "<b>3.</b> Gel electrophoresis sorts the fragments by length, and the color of each one's terminal dye gives the sequence. Up to 1100 nucleotides at 98% accuracy; the first human genome (3.0 billion base pairs) was read this way."}]}
DMT_T = deoxy("T", "DMT")
T_SI = deoxy("T", "OH", "OC(=O)CC[Qi]")
DMT_T_SI = deoxy("T", "DMT", "OC(=O)CC[Qi]")
AMIDITE = deoxy("T", "DMT", "OP(OCCC#N)N(C(C)C)C(C)C")
PHOSPHITE = dimer("T", "T", "P(OCCC#N)O", five="DMT", three="OC(=O)CC[Qi]")
PHOSPHATE = dimer("T", "T", "P(=O)(OCCC#N)O", five="DMT", three="OC(=O)CC[Qi]")
TPT = dimer("T", "T", "P(=O)([O-])O")
DMT_CAT = "COc1ccc(cc1)[C+](c1ccccc1)c1ccc(OC)cc1"
P3["steps"]["synthesis"] = {"title": "Automated DNA synthesis (Section 28.7)", "note": "Drawn with thymidine, which needs no base protection; the linker to the silica is shortened. DMT = 4,4′-dimethoxytrityl. Formal charges circled. The live figure computes why the DMT cation forms so easily.", "steps": [
    {"d": [M(DMT_T, "5′-DMT thymidine"), "→", M(DMT_T_SI, "bonded to silica through a 3′ ester")], "t": "<b>1.</b> A protected deoxynucleoside is bonded to a silica (SiO₂) support through an ester to its 3′-OH. The 5′-OH is protected as its DMT ether; A and C bases as benzamides, G as an isobutyramide; T needs nothing."},
    {"d": [M(DMT_T_SI, "DMT on"), "Cl₂CHCO₂H, CH₂Cl₂ →", M(T_SI, "free 5′-OH"), PLUS, M(DMT_CAT, "DMT cation")], "t": "<b>2.</b> Dichloroacetic acid removes the DMT group by an S<sub>N</sub>1 reaction, fast because the dimethoxytrityl cation is tertiary, benzylic and stabilized by the two methoxy groups."},
    {"d": [M(AMIDITE, "a 3′-phosphoramidite"), PLUS, M(T_SI, "5′-OH on silica"), "tetrazole, CH₃CN →", M(PHOSPHITE, "a phosphite, P(OR)₃")], "t": "<b>3.</b> Coupling: the free 5′-OH attacks the phosphorus of a 3′-phosphoramidite, R₂NP(OR)₂, catalyzed by tetrazole in acetonitrile. One phosphorus oxygen is protected by a β-cyanoethyl group. Better than 99% yield."},
    {"d": [M(PHOSPHITE, "phosphite"), "I₂, H₂O, THF, 2,6-dimethylpyridine →", M(PHOSPHATE, "phosphate")], "t": "<b>4.</b> Iodine oxidizes the phosphite to a phosphate. Deprotection, coupling and oxidation repeat until the chain is complete; synthesizers make chains up to 200 nucleotides."},
    {"d": [M(PHOSPHATE, "protected, on silica"), "aqueous NH₃, then acid →", M(TPT, "5′-TT-3′, free")], "t": "<b>5.</b> Aqueous ammonia removes the cyanoethyl group and the base amides and cleaves the ester to the silica at once; acid then removes the last DMT. Electrophoresis purifies the product."}]}
P3["steps"]["pcr"] = {"title": "The polymerase chain reaction (Figure 28.10)", "note": "Section 28.8.", "steps": [
    {"d": ["95 °C: double strands come apart"], "t": "<b>1. Denature.</b> The target DNA is heated with <i>Taq</i> polymerase, Mg²⁺, the four dNTPs and a large excess of two primers of about 20 bases, one complementary to each end of the target."},
    {"d": ["37–50 °C: primers bind their complementary ends"], "t": "<b>2. Anneal.</b> On cooling, the primers, in large excess, pair with the end of each target strand before the long strands can find each other."},
    {"d": ["72 °C: Taq polymerase extends each primer"], "t": "<b>3. Extend.</b> The heat-stable <i>Taq</i> polymerase (from <i>Thermus aquaticus</i>, a Yellowstone hot-spring bacterium) builds each complementary strand: two copies."},
    {"d": ["2 → 4 → 8 → … 2ⁿ copies"], "t": "<b>4.</b> Each cycle doubles the copies. About 30 cycles take an hour: 2³⁰ ≈ 10⁹ in theory, 10⁶–10⁸ in practice, because no cycle is 100% efficient."}]}
P3["steps"]["fingerprint"] = {"title": "DNA fingerprinting (Chemistry Matters)", "note": "Chemistry Matters, end of Chapter 28.", "steps": [
    {"d": ["short tandem repeat (STR) loci: noncoding repeats, different in everyone except identical twins"], "t": "<b>1.</b> Human DNA has short, repeating noncoding sequences, STR loci, discovered in 1984."},
    {"d": ["restriction enzymes → PCR → sequence 13 core loci"], "t": "<b>2.</b> Forensic laboratories in the United States use 13 core STR loci; the profiles are kept in the Combined DNA Index System (CODIS)."},
    {"d": ["match: about 82 billion to 1 · paternity: about 100,000 to 1"], "t": "<b>3.</b> A matching profile means the samples come from the same person with a probability of about 82 billion to 1. Y-chromosome DNA traces male lines over generations; DNA patterns also diagnose genetic diseases and identify casualties."}]}
import math
n = 30; th = n * math.log10(2)
P3["bars"]["pcr"] = {"title": "Copies after 30 PCR cycles, on a log scale", "unit": "", "keyA": "log₁₀ (copies from one molecule)", "keyB": "",
    "rows": [["theory: 2³⁰", round(th, 2), "", 0], ["practice, upper: 10⁸", 8.0, "", 0], ["practice, lower: 10⁶", 6.0, "", 0]],
    "text": f"Each step of 1 is a factor of 10. A perfect cycle doubles the DNA; 10⁸ after 30 cycles means each cycle multiplies it by {10 ** (8 / n):.2f} on average, and 10⁶ by {10 ** (6 / n):.2f}.",
    "note": "Section 28.8; the per-cycle factors are (10⁸)^(1/30) and (10⁶)^(1/30)."}
P3["bank"]["sequencing"] = [
    ["Restriction endonucleases cut DNA:", ["at specific base sequences", "at random", "only at the ends", "between every base"], 0, "Section 28.6."],
    ["AluI cuts the sequence AG-CT, which is a:", ["palindrome", "codon", "promoter", "primer"], 0, "It reads the same as its complement, 5′ → 3′."],
    ["In the Sanger method, chain growth stops when the polymerase adds a:", ["2′,3′-dideoxynucleotide", "2′-deoxynucleotide", "ribonucleotide", "primer"], 0, "No 3′-OH."],
    ["Sanger fragments are separated by:", ["gel electrophoresis", "distillation", "PCR", "crystallization"], 0, "By size."],
    ["In each fragment, the sequence is read from the:", ["color of the dye on its last nucleotide", "length of the primer", "number of phosphates", "melting point"], 0, "Figure 28.9."],
    ["About how many genes does the human genome contain?", ["21,000", "3 billion", "500,000", "150,000"], 0, "Section 28.6."],
    ["In DNA synthesis, the 5′-OH is protected as a:", ["DMT ether", "benzoyl ester", "TBS ether", "methyl ether"], 0, "Section 28.7."],
    ["The DMT group comes off easily in acid because:", ["the dimethoxytrityl cation is very stable", "it is a primary ether", "it is an ester", "acid oxidizes it"], 0, "S<sub>N</sub>1."],
    ["The coupling step forms a:", ["phosphite", "phosphate", "phosphoramide", "diphosphate"], 0, "Then I₂ oxidizes it."],
    ["Which reagent removes all the protecting groups at the end?", ["aqueous NH₃", "dichloroacetic acid", "iodine", "tetrazole"], 0, "And cleaves the chain from the silica."],
    ["The DNA in a PCR is denatured at about:", ["95 °C", "72 °C", "37 °C", "0 °C"], 0, "Primers anneal at 37–50 °C, Taq extends at 72 °C."],
    ["Taq polymerase is useful in PCR because it:", ["survives heating to 95 °C", "needs no primer", "works without Mg²⁺", "copies RNA"], 0, "From a hot-spring bacterium."],
    ["30 perfect PCR cycles would multiply the DNA by about:", ["10⁹", "30", "10³", "60"], 0, "2³⁰ ≈ 1.07 × 10⁹."]]

for name, data in (("learn-28-nucleotides", P1), ("learn-28-replication", P2), ("learn-28-sequencing", P3)):
    d = os.path.join(HERE, name, "source"); os.makedirs(d, exist_ok=True)
    json.dump(data, open(os.path.join(d, "structures.json"), "w"), ensure_ascii=False)
    print(name, round(os.path.getsize(os.path.join(d, "structures.json")) / 1024), "KB")
