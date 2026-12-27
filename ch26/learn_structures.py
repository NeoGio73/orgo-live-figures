"""Structures and tool data for the three Chapter 26 section pages (RDKit).

Writes learn-26-amino (26.1-26.3), learn-26-peptides (26.4-26.8) and learn-26-proteins (26.9-26.11)
structures.json. Every amino acid SMILES was checked with RDKit's CIP labeler: all the L amino acids
are S except L-cysteine (R); L-isoleucine is 2S,3S and L-threonine 2S,3R; the Knowles substrate is Z.
pKa values, isoelectric points, yields and other numbers are the textbook's (Table 26.1 and the sections),
unless a note says an example was chosen only to show a rule.
Run: python3 learn_structures.py
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tools"))
from molsvg import entry
from sugarsvg import fischer

_c = {}
def M(smi, name, hl=None):
    k = ("m", smi, name, tuple(hl or ()))
    if k not in _c: _c[k] = entry(smi, name, hl=hl)
    return _c[k]
def F(smi, name):
    k = ("f", smi, name)
    if k not in _c: _c[k] = fischer(smi, name)
    return _c[k]
def case(label, react, cond, prods, why, alt=None, **kw):   # kw: drill (the question's reactants), answer (the right option's text), class_answer
    c = {"label": label, "react": react, "cond": cond, "prods": prods, "why": why}
    if alt: c["alt"] = alt
    c.update(kw)
    return c
PLUS = "+"

# Table 26.1: name, three-letter, one-letter, SMILES (uncharged), class, pKa1, pKa2, pKa side chain, pI
AA = [("alanine", "Ala", "A", "N[C@@H](C)C(=O)O", "neutral", 2.34, 9.69, None, 6.01),
      ("asparagine", "Asn", "N", "N[C@@H](CC(N)=O)C(=O)O", "neutral", 2.02, 8.80, None, 5.41),
      ("cysteine", "Cys", "C", "N[C@@H](CS)C(=O)O", "neutral", 1.96, 10.28, 8.18, 5.07),
      ("glutamine", "Gln", "Q", "N[C@@H](CCC(N)=O)C(=O)O", "neutral", 2.17, 9.13, None, 5.65),
      ("glycine", "Gly", "G", "NCC(=O)O", "neutral", 2.34, 9.60, None, 5.97),
      ("isoleucine", "Ile", "I", "CC[C@H](C)[C@H](N)C(=O)O", "neutral", 2.36, 9.60, None, 6.02),
      ("leucine", "Leu", "L", "N[C@@H](CC(C)C)C(=O)O", "neutral", 2.36, 9.60, None, 5.98),
      ("methionine", "Met", "M", "N[C@@H](CCSC)C(=O)O", "neutral", 2.28, 9.21, None, 5.74),
      ("phenylalanine", "Phe", "F", "N[C@@H](Cc1ccccc1)C(=O)O", "neutral", 1.83, 9.13, None, 5.48),
      ("proline", "Pro", "P", "OC(=O)[C@@H]1CCCN1", "neutral", 1.99, 10.60, None, 6.30),
      ("serine", "Ser", "S", "N[C@@H](CO)C(=O)O", "neutral", 2.21, 9.15, None, 5.68),
      ("threonine", "Thr", "T", "C[C@@H](O)[C@H](N)C(=O)O", "neutral", 2.09, 9.10, None, 5.60),
      ("tryptophan", "Trp", "W", "N[C@@H](Cc1c[nH]c2ccccc12)C(=O)O", "neutral", 2.83, 9.39, None, 5.89),
      ("tyrosine", "Tyr", "Y", "N[C@@H](Cc1ccc(O)cc1)C(=O)O", "neutral", 2.20, 9.11, 10.07, 5.66),
      ("valine", "Val", "V", "CC(C)[C@H](N)C(=O)O", "neutral", 2.32, 9.62, None, 5.96),
      ("aspartic acid", "Asp", "D", "N[C@@H](CC(=O)O)C(=O)O", "acidic", 1.88, 9.60, 3.65, 2.77),
      ("glutamic acid", "Glu", "E", "N[C@@H](CCC(=O)O)C(=O)O", "acidic", 2.19, 9.67, 4.25, 3.22),
      ("arginine", "Arg", "R", "N[C@@H](CCCNC(=N)N)C(=O)O", "basic", 2.17, 9.04, 12.48, 10.76),
      ("histidine", "His", "H", "N[C@@H](Cc1c[nH]cn1)C(=O)O", "basic", 1.82, 9.17, 6.00, 7.59),
      ("lysine", "Lys", "K", "N[C@@H](CCCCN)C(=O)O", "basic", 2.18, 8.95, 10.53, 9.74)]
SIDE = {"alanine": "–CH₃", "asparagine": "an amide, –CH₂CONH₂", "cysteine": "a thiol, –CH₂SH", "glutamine": "an amide, –CH₂CH₂CONH₂", "glycine": "just –H (no chirality center)",
        "isoleucine": "sec-butyl (a second chirality center)", "leucine": "isobutyl", "methionine": "a sulfide, –CH₂CH₂SCH₃", "phenylalanine": "benzyl",
        "proline": "a ring: N and the α carbon are in a pyrrolidine", "serine": "–CH₂OH", "threonine": "–CH(OH)CH₃ (a second chirality center)",
        "tryptophan": "an indole ring", "tyrosine": "a phenol", "valine": "isopropyl", "aspartic acid": "–CH₂CO₂H", "glutamic acid": "–CH₂CH₂CO₂H",
        "arginine": "a guanidino group", "histidine": "an imidazole ring", "lysine": "–(CH₂)₄NH₂"}
S = {n: s for n, _a, _b, s, *_ in AA}
ALA_CAT, ALA_ZW, ALA_AN = "[NH3+][C@@H](C)C(=O)O", "[NH3+][C@@H](C)C(=O)[O-]", "N[C@@H](C)C(=O)[O-]"

# ================================================================ page 1: 26.1-26.3
P1 = {"names": {}, "bars": {}, "steps": {}, "rx": {}, "plan": {}, "bank": {}}
P1["steps"]["zwitter"] = {"title": "Alanine in acid, at neutral pH and in base", "note": "Section 26.1. Formal charges circled.", "steps": [
    {"d": [M(ALA_ZW, "zwitterion (neutral pH)")], "t": "<b>1.</b> Near neutral pH an amino acid is a dipolar ion, a <b>zwitterion</b>: –CO₂⁻ and –NH₃⁺ in the same molecule. It is an internal salt: high melting, soluble in water, insoluble in hydrocarbons."},
    {"d": [M(ALA_ZW, "zwitterion"), "+ H₃O⁺ →", M(ALA_CAT, "cation")], "t": "<b>2.</b> In acid, the zwitterion is a base: the –CO₂⁻ takes a proton and the amino acid becomes a cation."},
    {"d": [M(ALA_ZW, "zwitterion"), "+ OH⁻ →", M(ALA_AN, "anion")], "t": "<b>3.</b> In base, the zwitterion is an acid: the –NH₃⁺ loses a proton and the amino acid becomes an anion. Acting as either acid or base, amino acids are <b>amphiprotic</b>."}]}
P1["names"]["aa20"] = {"title": "Name that amino acid (Table 26.1)", "note": "The 20 common amino acids, drawn uncharged so the side chain stands out. The explanation gives the three- and one-letter abbreviations.", "items": [
    {"mol": M(s, ""), "name": n, "why": f"{a} ({b}); {cls} side chain: {SIDE[n]}."} for n, a, b, s, cls, *_ in AA]}
P1["steps"]["lconfig"] = {"title": "L amino acids in Fischer projections", "note": "Section 26.1. Fischer projections drawn from each molecule's 3D structure; the configurations were checked with RDKit.", "steps": [
    {"d": [F(S["alanine"], "L-alanine")], "t": "<b>1.</b> Put the –CO₂H at the top and the side chain at the bottom, as for a sugar. In the natural amino acids the –NH₂ is then on the <b>left</b>: these are <b>L amino acids</b>, like the L sugars."},
    {"d": [F(S["serine"], "L-serine (S)"), F(S["alanine"], "L-alanine (S)")], "t": "<b>2.</b> In the Cahn–Ingold–Prelog system, most L amino acids are <i>S</i>…"},
    {"d": [F(S["cysteine"], "L-cysteine (R)")], "t": "<b>3.</b> …but L-cysteine is <i>R</i>: its –CH₂SH outranks –CO₂H because sulfur outranks oxygen. L and <i>S</i> are not the same thing."},
    {"d": [F("N[C@H](C)C(=O)O", "D-alanine (R)")], "t": "<b>4.</b> The mirror images, with –NH₂ on the right, are D amino acids. They don't occur in proteins. Glycine, H₂NCH₂CO₂H, has no chirality center."}]}
P1["steps"]["his"] = {"title": "Which nitrogen of histidine is basic?", "note": "Section 26.1. The live figure computes both possible cations of histidine's side chain.", "steps": [
    {"d": [M(S["histidine"], "histidine", hl=None)], "t": "<b>1.</b> Histidine's side chain is an <b>imidazole</b> ring with two nitrogens."},
    {"d": [M("Cc1c[nH]cn1", "the side chain (4-methylimidazole)")], "t": "<b>2.</b> The N–H nitrogen is pyrrole-like: its lone pair is one of the six π electrons of the aromatic ring, so it is <b>not</b> basic."},
    {"d": [M("Cc1c[nH]cn1", "side chain"), "+ H⁺ →", M("Cc1c[nH]c[nH+]1", "imidazolium ion")], "t": "<b>3.</b> The doubly bonded nitrogen is pyridine-like: its lone pair lies in the ring's plane, outside the π system, and takes the proton. The ring stays aromatic. With a side-chain pKa of 6.00, histidine is mostly not protonated at pH 7.3."}]}
P1["bars"]["pI"] = {"title": "Isoelectric points (Table 26.1)", "unit": "", "keyA": "pI", "keyB": "",
    "rows": [["aspartic acid", 2.77, "", 0], ["glutamic acid", 3.22, "", 0], ["cysteine", 5.07, "", 0], ["glycine", 5.97, "", 0], ["alanine", 6.01, "", 0],
             ["histidine", 7.59, "", 0], ["lysine", 9.74, "", 0], ["arginine", 10.76, "", 0]],
    "text": "The neutral amino acids sit near pH 5 to 6.5. The acidic ones have low pI, so the extra –CO₂H isn't deprotonated at their pI; the basic ones have high pI, so the extra amino group isn't protonated at theirs.",
    "note": "Values from Table 26.1."}
P1["steps"]["hh"] = {"title": "Alanine at pH 9.00 (Henderson–Hasselbalch)", "note": "Section 26.2: a 1.00 M solution of alanine; pKa values from Table 26.1.", "steps": [
    {"d": [M(ALA_CAT, "H₂A⁺, pKa₁ = 2.34"), "⇌", M(ALA_ZW, "HA, pKa₂ = 9.69"), "⇌", M(ALA_AN, "A⁻")], "t": "<b>1.</b> Alanine has two acidic protons. pH 9.00 is much closer to pKa₂ = 9.69, so the zwitterion HA and the anion A⁻ are the species that matter."},
    {"d": ["log([A⁻]/[HA]) = pH − pKa₂ = 9.00 − 9.69 = −0.69"], "t": "<b>2.</b> Henderson–Hasselbalch."},
    {"d": ["[A⁻]/[HA] = 10^−0.69 = 0.20"], "t": "<b>3.</b> Take the antilog: [A⁻] = 0.20 [HA]."},
    {"d": ["[A⁻] + [HA] = 1.00 M  →  [HA] = 0.83 M, [A⁻] = 0.17 M"], "t": "<b>4.</b> Solve the two equations together: at pH 9.00, 83% of the alanine is the zwitterion and 17% the anion."}]}
P1["bars"]["ala9"] = {"title": "1.00 M alanine at pH 9.00", "unit": "M", "keyA": "concentration", "keyB": "",
    "rows": [["zwitterion, HA", 0.83, "", 0], ["anion, A⁻", 0.17, "", 0], ["cation, H₂A⁺", 0.0, "", 0]],
    "text": "pH 9.00 is 6.66 units above pKa₁, so essentially none of the alanine is the cation.", "note": "Section 26.2."}
P1["steps"]["pI"] = {"title": "Calculating a pI: average the two pKa values around the zwitterion", "note": "Section 26.2. pKa values from Table 26.1.", "steps": [
    {"d": [M(S["alanine"], "alanine")], "t": "<b>1. Neutral side chain:</b> average pKa₁ and pKa₂. Alanine: (2.34 + 9.69)/2 = 6.01."},
    {"d": [M(S["aspartic acid"], "aspartic acid")], "t": "<b>2. Acidic side chain:</b> average the two <i>lowest</i> pKa values. Aspartic acid: (1.88 + 3.65)/2 = 2.77."},
    {"d": [M(S["lysine"], "lysine")], "t": "<b>3. Basic side chain:</b> average the two <i>highest</i>. Lysine: (8.95 + 10.53)/2 = 9.74."},
    {"d": ["at pH 6.00:  lysine (pI 9.74) → toward −   |   alanine (6.01) stays   |   aspartic acid (2.77) → toward +"], "t": "<b>4. Electrophoresis.</b> Below its pI a molecule is protonated, positive, and moves toward the negative electrode; above its pI it is negative and moves toward the positive electrode. Proteins separate the same way; lysozyme has pI 11.0 and pepsin about 1.0."}]}
P1["rx"]["synth"] = {"title": "Synthesis of amino acids (Section 26.3)", "q": "What forms from", "note": "Reactions, conditions and yields from Section 26.3.", "cases": [
    case("4-methylpentanoic acid (Hell–Volhard–Zelinskii, then NH₃)", [M("CC(C)CCC(=O)O", "4-methylpentanoic acid")], "1. Br₂, PBr₃  2. H₂O  3. NH₃ (excess)", [M("CC(C)CC(N)C(=O)O", "(R,S)-leucine (45%)")],
         "α Bromination, then S<sub>N</sub>2 substitution of the bromide by ammonia. The product is racemic.", alt=["(S)-leucine only"]),
    case("diethyl acetamidomalonate (amidomalonate synthesis)", [M("CCOC(=O)C(NC(C)=O)C(=O)OCC", "diethyl acetamidomalonate")], "1. NaOEt, BrCH₂CO₂Et  2. H₃O⁺, heat", [M("NC(CC(=O)O)C(=O)O", "(R,S)-aspartic acid (55%)")],
         "Like the malonic ester synthesis: alkylate the enolate, then hydrolyze the esters and the amide and decarboxylate. Racemic.", alt=["(R,S)-alanine"]),
    case("pyruvic acid (reductive amination)", [M("CC(=O)C(=O)O", "pyruvic acid")], "NH₃, NaBH₄", [M("CC(N)C(=O)O", "(R,S)-alanine")],
         "An imine forms from the ketone and ammonia, and NaBH₄ reduces it. Racemic.", alt=["lactic acid"]),
    case("a Z enamido acid (Knowles)", [M("CC(=O)N/C(=C\\c1ccccc1)C(=O)O", "(Z)-2-acetamido-3-phenylpropenoic acid")], "1. H₂, [Rh(DiPAMP)(COD)]⁺ BF₄⁻  2. NaOH, H₂O", [M(S["phenylalanine"], "(S)-phenylalanine (98.7%, only 1.3% R)")],
         "A chiral rhodium catalyst adds H₂ to one face of the double bond: an enantioselective synthesis (Knowles, 2001 Nobel Prize).", alt=["(R,S)-phenylalanine"], drill="(Z)-2-acetamido-3-phenylpropenoic acid")]}
P1["plan"]["make"] = {"title": "Choose the route", "q": "Which route makes", "intro": "Two targets.", "note": "Section 26.3. The ✗ routes were added here to show common mistakes.", "targets": [
    {"label": "(S)-phenylalanine", "mol": M(S["phenylalanine"], "(S)-phenylalanine"), "routes": [
        {"label": "chiral hydrogenation", "react": [M("CC(=O)N/C(=C\\c1ccccc1)C(=O)O", "(Z)-enamido acid")], "cond": "1. H₂, Rh(DiPAMP) catalyst  2. NaOH, H₂O", "prods": [M(S["phenylalanine"], "(S)-phenylalanine")], "ok": True, "why": "The chiral catalyst gives 98.7% S."},
        {"label": "amidomalonate synthesis", "react": [M("CCOC(=O)C(NC(C)=O)C(=O)OCC", "diethyl acetamidomalonate")], "cond": "1. NaOEt, PhCH₂Br  2. H₃O⁺, heat", "prods": [M("NC(Cc1ccccc1)C(=O)O", "(R,S)-phenylalanine")], "ok": False, "why": "Gives the racemate; you would still have to resolve it."}]},
    {"label": "(R,S)-alanine", "mol": M("CC(N)C(=O)O", "(R,S)-alanine"), "routes": [
        {"label": "reductive amination", "react": [M("CC(=O)C(=O)O", "pyruvic acid")], "cond": "NH₃, NaBH₄", "prods": [M("CC(N)C(=O)O", "(R,S)-alanine")], "ok": True, "why": "Imine formation and reduction."},
        {"label": "NaBH₄ alone", "react": [M("CC(=O)C(=O)O", "pyruvic acid")], "cond": "NaBH₄", "prods": [M("CC(O)C(=O)O", "lactic acid")], "ok": False, "why": "Without ammonia there is no imine: the ketone is simply reduced to an alcohol."}]}]}
P1["bank"]["amino"] = [
    ["In water near pH 7, an amino acid exists mainly as a:", ["zwitterion", "neutral molecule with no charges", "cation", "anion"], 0, "Section 26.1."],
    ["Which amino acid has no chirality center?", ["glycine", "alanine", "proline", "serine"], 0, "Its side chain is –H."],
    ["Which amino acid is a secondary amine?", ["proline", "lysine", "glycine", "histidine"], 0, "Its N is part of a pyrrolidine ring."],
    ["L-Cysteine has the configuration:", ["R", "S", "neither", "both"], 0, "Sulfur makes –CH₂SH outrank –CO₂H."],
    ["The basic amino acids are:", ["lysine, arginine and histidine", "aspartic and glutamic acids", "serine and threonine", "cysteine and tyrosine"], 0, "Section 26.1."],
    ["The pI of an amino acid with a neutral side chain is:", ["the average of pKa₁ and pKa₂", "pKa₁", "7.00", "pKa₂"], 0, "Section 26.2: halfway between the two pKa values."],
    ["The pI of glutamic acid (pKa 2.19, 4.25, 9.67) is:", ["3.22", "5.93", "6.93", "9.67"], 0, "(2.19 + 4.25)/2: the two lowest."],
    ["At pH 6.00 in electrophoresis, lysine (pI 9.74) moves toward the:", ["negative electrode", "positive electrode", "it doesn't move", "center"], 0, "Below its pI it is positive."],
    ["A protein is usually least soluble in water at:", ["its isoelectric point", "pH 7", "pH 1", "pH 14"], 0, "No net charge there."],
    ["Reductive amination of pyruvic acid gives:", ["(R,S)-alanine", "(S)-alanine only", "glycine", "lactic acid"], 0, "Section 26.3."],
    ["The amidomalonate synthesis is an extension of the:", ["malonic ester synthesis", "Strecker synthesis", "Grignard reaction", "Diels–Alder reaction"], 0, "Section 26.3."],
    ["Enantioselective amino acid synthesis uses:", ["a chiral rhodium hydrogenation catalyst", "NaBH₄", "excess ammonia", "PBr₃"], 0, "Knowles, DiPAMP."]]

# ================================================================ page 2: 26.4-26.8
P2 = {"steps": {}, "rx": {}, "plan": {}, "bank": {}}
ALASER = "C[C@H](N)C(=O)N[C@@H](CO)C(=O)O"; SERALA = "OC[C@H](N)C(=O)N[C@@H](C)C(=O)O"
CYSTINE = "N[C@@H](CSSC[C@H](N)C(=O)O)C(=O)O"
P2["steps"]["peptide"] = {"title": "Peptide bonds and disulfides", "note": "Section 26.4. Structures checked with RDKit (both residues of each dipeptide are S).", "steps": [
    {"d": [M(S["alanine"], "L-alanine"), PLUS, M(S["serine"], "L-serine"), "→", M(ALASER, "alanylserine, Ala-Ser (A-S)", hl=[3, 4, 5])], "t": "<b>1.</b> An amide bond, the <b>peptide bond</b>, joins the alanine carboxyl to the serine amino group. Each amino acid in the chain is a <b>residue</b>."},
    {"d": [M(SERALA, "serylalanine, Ser-Ala (S-A)")], "t": "<b>2.</b> Joining them the other way gives a different dipeptide. Peptides are written with the <b>N-terminal</b> residue (free –NH₂) on the left and the <b>C-terminal</b> residue (free –CO₂H) on the right."},
    {"d": [M("CC(=O)NC", "an amide: N-methylacetamide")], "t": "<b>3.</b> The amide nitrogen's lone pair is shared with the C=O, so the C–N bond has partial double-bond character: no free rotation, a planar amide, and the N–H pointing 180° from the C=O. The live figure measures this."},
    {"d": [M(S["cysteine"], "cysteine"), PLUS, M(S["cysteine"], "cysteine"), "→ [O] →", M(CYSTINE, "a disulfide (cystine)")], "t": "<b>4.</b> Mild oxidation joins two cysteine thiols as a disulfide, RS–SR; mild reduction breaks it. Insulin's two chains (21 and 30 residues) are held together by two such bridges."}]}
P2["steps"]["ninhydrin"] = {"title": "Amino acid analysis", "note": "Section 26.5.", "steps": [
    {"d": ["peptide → 1. reduce S–S, cap –SH with ICH₂CO₂H  2. 6 M HCl, 110 °C, 24 h → amino acids"], "t": "<b>1.</b> Break the peptide into its amino acids: reduce the disulfides, cap the cysteine thiols by S<sub>N</sub>2 with iodoacetic acid, and hydrolyze every amide bond."},
    {"d": ["amino acid mixture → HPLC or ion-exchange column → each amino acid elutes at its own time"], "t": "<b>2.</b> Separate them by chromatography. The time each amino acid takes to come off a standard column is reproducible, which identifies it."},
    {"d": [M("OC1(O)C(=O)c2ccccc2C1=O", "ninhydrin"), PLUS, M("NC(C)C(=O)O", "an α-amino acid (alanine)"), "NaOH, H₂O →", M("O=C1c2ccccc2C(=O)C1=NC1=C([O-])c2ccccc2C1=O", "purple anion"), PLUS, "CH₃CHO + CO₂"], "t": "<b>3.</b> As each amino acid comes off, it reacts with ninhydrin to give an intense purple color, whose intensity measures how much is there. About 100 picomoles (2–3 μg) is enough for a 200-residue protein."}]}
PEP = "C[C@H](N)C(=O)NCC(=O)O"   # Ala-Gly, to show the Edman steps
P2["steps"]["edman"] = {"title": "The Edman degradation (Figure 26.5)", "note": "Section 26.6. Drawn for Ala-Gly; the same steps cut the N-terminal residue from any peptide.", "steps": [
    {"d": [M(PEP, "Ala-Gly"), PLUS, M("S=C=Nc1ccccc1", "phenyl isothiocyanate (PITC)")], "t": "<b>1.</b> The N-terminal –NH₂ adds to the C=N of phenyl isothiocyanate (nucleophilic addition)."},
    {"d": [M("S=C(Nc1ccccc1)N[C@@H](C)C(=O)NCC(=O)O", "phenylthiourea")], "t": "<b>2.</b> The product is a thiourea attached to the N terminus."},
    {"d": [M("C[C@@H]1N=C(Nc2ccccc2)SC1=O", "anilinothiazolinone (ATZ)"), PLUS, M("NCC(=O)O", "the shortened peptide")], "t": "<b>3.</b> With trifluoroacetic acid, the sulfur attacks the first amide carbonyl and the N-terminal residue splits off as an ATZ derivative, leaving the peptide one residue shorter."},
    {"d": [M("C[C@@H]1NC(=S)N(c2ccccc2)C1=O", "phenylthiohydantoin (PTH) of alanine")], "t": "<b>4.</b> Aqueous acid rearranges the ATZ to a phenylthiohydantoin, identified by its chromatography time. The shortened peptide goes back for another cycle; up to about 50 cycles are possible."}]}
P2["rx"]["cleave"] = {"title": "Cutting a peptide with enzymes", "q": "What fragments form from", "note": "Section 26.6. Trypsin cuts on the carboxyl side of Arg and Lys; chymotrypsin on the carboxyl side of Phe, Tyr and Trp. The peptides were made up here to show the rules.", "cases": [
    case("Val-Phe-Lys-Gly-Arg-Ala (trypsin)", ["Val-Phe-Lys-Gly-Arg-Ala"], "trypsin", ["Val-Phe-Lys", PLUS, "Gly-Arg", PLUS, "Ala"], "Cut after each Lys and Arg.", alt=["Val-Phe + Lys-Gly-Arg-Ala"]),
    case("Val-Phe-Lys-Gly-Arg-Ala (chymotrypsin)", ["Val-Phe-Lys-Gly-Arg-Ala"], "chymotrypsin", ["Val-Phe", PLUS, "Lys-Gly-Arg-Ala"], "Cut after the aromatic residue, Phe.", alt=["Val-Phe-Lys + Gly-Arg-Ala"]),
    case("Gly-Tyr-Ser-Lys-Trp-Leu (chymotrypsin)", ["Gly-Tyr-Ser-Lys-Trp-Leu"], "chymotrypsin", ["Gly-Tyr", PLUS, "Ser-Lys-Trp", PLUS, "Leu"], "Cut after Tyr and after Trp.", alt=["Gly-Tyr-Ser-Lys + Trp-Leu"]),
    case("Gly-Tyr-Ser-Lys-Trp-Leu (trypsin)", ["Gly-Tyr-Ser-Lys-Trp-Leu"], "trypsin", ["Gly-Tyr-Ser-Lys", PLUS, "Trp-Leu"], "Cut after Lys.", alt=["Gly-Tyr + Ser-Lys-Trp-Leu"])]}
BOCALA = "CC(C)(C)OC(=O)N[C@@H](C)C(=O)O"; FMOCALA = "C[C@H](NC(=O)OCC1c2ccccc2-c2ccccc21)C(=O)O"
LEUOME = "COC(=O)[C@@H](N)CC(C)C"; LEUOBN = "N[C@@H](CC(C)C)C(=O)OCc1ccccc1"
BOCALALEUOME = "COC(=O)[C@H](CC(C)C)NC(=O)[C@H](C)NC(=O)OC(C)(C)C"; ALALEU = "C[C@H](N)C(=O)N[C@@H](CC(C)C)C(=O)O"
P2["rx"]["protect"] = {"title": "Protecting groups for peptide synthesis", "q": "What forms from", "note": "Section 26.7. Reagents from the section.", "cases": [
    case("L-alanine + di-tert-butyl dicarbonate", [M(S["alanine"], "L-alanine")], "(t-BuOCO)₂O, (CH₃CH₂)₃N", [M(BOCALA, "Boc-Ala")], "The amino group is protected as its tert-butyloxycarbonyl (Boc) amide.", alt=["the tert-butyl ester"]),
    case("L-alanine + Fmoc-Cl", [M(S["alanine"], "L-alanine")], "Fmoc-Cl, (CH₃CH₂)₃N", [M(FMOCALA, "Fmoc-Ala")], "The amino group is protected as its fluorenylmethyloxycarbonyl (Fmoc) amide.", alt=["Boc-Ala"]),
    case("L-leucine + methanol", [M(S["leucine"], "L-leucine")], "CH₃OH, HCl", [M(LEUOME, "leucine methyl ester")], "The carboxyl group is protected as a methyl ester.", alt=["Boc-Leu"]),
    case("L-leucine + benzyl alcohol", [M(S["leucine"], "L-leucine")], "PhCH₂OH, HCl", [M(LEUOBN, "leucine benzyl ester")], "A benzyl ester, removable by NaOH or by H₂ over Pd (hydrogenolysis).", alt=["leucine methyl ester"]),
    case("Boc-Ala (deprotection)", [M(BOCALA, "Boc-Ala")], "CF₃CO₂H", [M(S["alanine"], "L-alanine")], "Brief treatment with a strong acid removes Boc.", alt=["Fmoc-Ala"]),
    case("Fmoc-Ala (deprotection)", [M(FMOCALA, "Fmoc-Ala")], "piperidine (20% in DMF)", [M(S["alanine"], "L-alanine")], "Fmoc comes off with the amine base piperidine.", alt=["Boc-Ala"]),
    case("leucine benzyl ester (deprotection)", [M(LEUOBN, "leucine benzyl ester")], "H₂, Pd", [M(S["leucine"], "L-leucine"), PLUS, M("Cc1ccccc1", "toluene")], "Hydrogenolysis of the weak benzylic C–O bond.", alt=["benzyl alcohol + leucine"])]}
P2["steps"]["alaleu"] = {"title": "Five steps to Ala-Leu", "note": "Section 26.7.", "steps": [
    {"d": [M(S["alanine"], "alanine"), "→", M(BOCALA, "Boc-Ala")], "t": "<b>1.</b> Protect the amino group of alanine as its Boc derivative."},
    {"d": [M(S["leucine"], "leucine"), "→", M(LEUOME, "Leu-OCH₃")], "t": "<b>2.</b> Protect the carboxyl group of leucine as its methyl ester."},
    {"d": [M(BOCALA, "Boc-Ala"), PLUS, M(LEUOME, "Leu-OCH₃"), "DCC →", M(BOCALALEUOME, "Boc-Ala-Leu-OCH₃")], "t": "<b>3.</b> Couple the free –CO₂H of one with the free –NH₂ of the other using dicyclohexylcarbodiimide (DCC): only one amide bond can form."},
    {"d": [M(BOCALALEUOME, "Boc-Ala-Leu-OCH₃"), "CF₃CO₂H →", M("COC(=O)[C@H](CC(C)C)NC(=O)[C@H](C)N", "Ala-Leu-OCH₃")], "t": "<b>4.</b> Remove the Boc group with trifluoroacetic acid."},
    {"d": [M("COC(=O)[C@H](CC(C)C)NC(=O)[C@H](C)N", "Ala-Leu-OCH₃"), "NaOH, H₂O →", M(ALALEU, "Ala-Leu")], "t": "<b>5.</b> Hydrolyze the methyl ester. Repeat steps like these to add one residue at a time."}]}
P2["plan"]["make"] = {"title": "Choose the route", "q": "Which route makes", "intro": "A dipeptide.", "note": "Section 26.7. The ✗ route was added here to show a common mistake.", "targets": [
    {"label": "Ala-Leu", "mol": M(ALALEU, "Ala-Leu"), "routes": [
        {"label": "protect, couple, deprotect", "react": [M(BOCALA, "Boc-Ala"), PLUS, M(LEUOME, "Leu-OCH₃")], "cond": "1. DCC  2. CF₃CO₂H  3. NaOH, H₂O", "prods": [M(ALALEU, "Ala-Leu")], "ok": True, "why": "Only one –CO₂H and one –NH₂ are free, so only one amide can form."},
        {"label": "mix and couple", "react": [M(S["alanine"], "alanine"), PLUS, M(S["leucine"], "leucine")], "cond": "DCC", "prods": ["Ala-Leu + Leu-Ala + Ala-Ala + Leu-Leu + longer chains"], "ok": False, "why": "With both ends of both amino acids free, every combination forms."}]}]}
P2["steps"]["merrifield"] = {"title": "The Merrifield solid-phase method (Section 26.8)", "note": "The original Boc/polystyrene version; today the Wang resin with Fmoc is common.", "steps": [
    {"d": ["Boc-NHCHRCO₂⁻ + ClCH₂–polystyrene → Boc-NHCHRCO₂CH₂–polystyrene"], "t": "<b>1.</b> Attach the Boc-protected C-terminal amino acid to the resin by an ester bond, formed by S<sub>N</sub>2 on a chloromethyl group (about one ring in a hundred carries one)."},
    {"d": ["CF₃CO₂H → H₂N–residue–resin"], "t": "<b>2.</b> Remove the Boc group; wash."},
    {"d": ["+ Boc-NHCHR′CO₂H, DCC → Boc-dipeptide–resin"], "t": "<b>3.</b> Couple the next Boc amino acid with DCC; wash away the excess reagents."},
    {"d": ["repeat steps 2 and 3 …"], "t": "<b>4.</b> Repeat deprotection and coupling, one residue at a time. The growing chain never leaves the bead, so losses are tiny; robots do 20-residue peptides in a few hours."},
    {"d": ["HF → peptide + resin"], "t": "<b>5.</b> Finally, anhydrous HF cleaves the finished peptide from the resin (and removes the last Boc)."}]}
P2["bank"]["peptides"] = [
    ["In Ala-Ser, the N-terminal residue is:", ["alanine", "serine", "neither", "both"], 0, "Written on the left."],
    ["Rotation around a peptide C–N bond is restricted because:", ["the nitrogen lone pair is delocalized into the C=O", "of steric hindrance only", "the N is protonated", "of a disulfide"], 0, "Section 26.4."],
    ["A disulfide bridge forms between two residues of:", ["cysteine", "methionine", "serine", "tyrosine"], 0, "Mild oxidation of two thiols."],
    ["Before amino acid analysis, peptides are hydrolyzed with:", ["6 M HCl at 110 °C for 24 h", "NaBH₄", "trypsin only", "PITC"], 0, "Section 26.5."],
    ["Ninhydrin is used to:", ["detect and measure amino acids (purple color)", "cleave peptides", "protect amines", "couple amino acids"], 0, "Section 26.5."],
    ["The Edman degradation removes one residue from the:", ["N terminus", "C terminus", "middle", "side chains"], 0, "Section 26.6."],
    ["The Edman reagent is:", ["phenyl isothiocyanate", "ninhydrin", "DCC", "Boc anhydride"], 0, "PITC."],
    ["Trypsin cleaves on the carboxyl side of:", ["Lys and Arg", "Phe, Tyr and Trp", "Gly", "Pro"], 0, "Section 26.6."],
    ["Chymotrypsin cleaves on the carboxyl side of:", ["Phe, Tyr and Trp", "Lys and Arg", "Asp and Glu", "Cys"], 0, "Section 26.6."],
    ["The Fmoc group is removed with:", ["piperidine in DMF", "CF₃CO₂H", "H₂, Pd", "NaOH only"], 0, "Section 26.7."],
    ["The Boc group is removed with:", ["CF₃CO₂H", "piperidine", "NaBH₄", "NaOH"], 0, "Section 26.7: Boc is removed by acid; Fmoc by base (piperidine)."],
    ["DCC is used in peptide synthesis to:", ["form the amide bond", "remove Boc", "cleave from the resin", "detect amino acids"], 0, "Section 26.7."],
    ["In the Merrifield method, the growing peptide is attached to:", ["a polymer bead", "a glass plate", "an enzyme", "ninhydrin"], 0, "Section 26.8."]]

# ================================================================ page 3: 26.9-26.11
P3 = {"bars": {}, "steps": {}, "bank": {}}
P3["bars"]["turnover"] = {"title": "Turnover numbers, on a log scale", "unit": "", "keyA": "log₁₀ (turnover number, per second)", "keyB": "",
    "rows": [["typical enzyme, 10³ per s", 3.0, "", 0], ["carbonic anhydrase, 600,000 per s", 5.78, "", 0]],
    "text": "Each step of 1 on this scale is a factor of 10: carbonic anhydrase turns over 600 times more substrate molecules per second than a typical enzyme.", "note": "Values from Section 26.10."}
ACCOA, ENOL = "CC(=O)SC", "C=C(O)SC"
OAA, CITRATE = "O=C([O-])CC(=O)C(=O)[O-]", "O=C([O-])CC(O)(CC(=O)[O-])C(=O)[O-]"
CITRYL = "CSC(=O)C[C@@](O)(CC(=O)[O-])C(=O)[O-]"   # S, checked with RDKit
P3["steps"]["citrate"] = {"title": "How citrate synthase works (Figure 26.11)", "note": "Section 26.11. Coenzyme A is drawn as –SCH₃ to keep the structures small; formal charges circled. Residue numbers are the textbook's.", "steps": [
    {"d": [M(ACCOA, "acetyl CoA"), PLUS, M(OAA, "oxaloacetate"), "+ H₂O →", M(CITRATE, "citrate"), PLUS, "HSCoA + H⁺"], "t": "<b>1.</b> Citrate synthase (433 residues; a dimer) joins acetyl CoA to oxaloacetate in an aldol-like addition: the first step of the citric acid cycle."},
    {"d": [M(ACCOA, "acetyl CoA"), "Asp³⁷⁵ takes an α-H; His²⁷⁴ gives H⁺ to O →", M(ENOL, "the enol of acetyl CoA")], "t": "<b>2.</b> In the enzyme's cleft, the side-chain carboxylate of Asp³⁷⁵ removes an α proton while the imidazole of His²⁷⁴ donates H⁺ to the carbonyl oxygen: acetyl CoA becomes its enol."},
    {"d": [M(ENOL, "enol"), PLUS, M(OAA, "oxaloacetate"), "→", M(CITRYL, "(S)-citryl CoA")], "t": "<b>3.</b> The enol adds to the ketone carbonyl of oxaloacetate. His²⁷⁴ takes back the enol's O–H proton while a second histidine donates H⁺ to the oxaloacetate oxygen, giving (<i>S</i>)-citryl CoA."},
    {"d": [M(CITRYL, "(S)-citryl CoA"), "+ H₂O →", M(CITRATE, "citrate"), PLUS, "HSCoA + H⁺"], "t": "<b>4.</b> Water hydrolyzes the thioester by nucleophilic acyl substitution, releasing citrate and coenzyme A. The live figure shows why a thioester's α hydrogens are easier to remove than an ester's."}]}
P3["steps"]["levels"] = {"title": "Four levels of protein structure", "note": "Section 26.9.", "steps": [
    {"d": ["Ala-Gly-Ser-Leu-Lys-…"], "t": "<b>1. Primary:</b> the amino acid sequence, found by sequencing."},
    {"d": ["α helix  |  β-pleated sheet"], "t": "<b>2. Secondary:</b> how segments of the backbone fold into regular patterns, held by backbone hydrogen bonds."},
    {"d": ["the whole chain folded into a shape"], "t": "<b>3. Tertiary:</b> the overall 3D shape, held by hydrophobic interactions inside, polar and charged groups outside, disulfide bridges, hydrogen bonds and salt bridges."},
    {"d": ["several chains together"], "t": "<b>4. Quaternary:</b> how separate protein molecules come together, as in the dimer of citrate synthase. Denaturing by heat or pH unfolds the tertiary structure into a randomly looped chain but leaves the primary structure, the sequence, intact."}]}
P3["bank"]["proteins"] = [
    ["The primary structure of a protein is its:", ["amino acid sequence", "α helices", "overall shape", "subunit arrangement"], 0, "Section 26.9."],
    ["An α helix has about how many residues per turn?", ["3.6", "2.0", "5.4", "10"], 0, "Section 26.9."],
    ["In an α helix, each N–H hydrogen bonds to the C=O of the residue:", ["four residues away", "next to it", "in another chain", "two residues away"], 0, "Section 26.9."],
    ["In a β-pleated sheet, hydrogen bonds join:", ["residues in neighboring chains", "residues four apart in one chain", "side chains only", "disulfides"], 0, "Section 26.9."],
    ["Which arrangement of β-sheet strands is more common?", ["antiparallel", "parallel", "perpendicular", "they never pair"], 0, "Section 26.9."],
    ["Collagen and myosin are:", ["fibrous proteins", "globular proteins", "enzymes", "coenzymes"], 0, "Section 26.9."],
    ["Nonpolar side chains in a globular protein tend to be:", ["inside, away from water", "on the surface", "in the active site only", "bonded by disulfides"], 0, "Hydrophobic interactions."],
    ["Denaturation leaves which level of structure intact?", ["primary", "secondary", "tertiary", "quaternary"], 0, "Section 26.9."],
    ["Enzymes speed up reactions by:", ["lowering the activation energy", "changing the equilibrium constant", "making unfavorable reactions favorable", "raising the transition-state energy"], 0, "Section 26.10."],
    ["Enzymes bind most tightly to the:", ["transition state", "substrate", "product", "solvent"], 0, "Section 26.10."],
    ["Kinases are:", ["transferases", "hydrolases", "lyases", "isomerases"], 0, "They transfer a phosphate group."],
    ["Proteases are:", ["hydrolases", "oxidoreductases", "ligases", "transferases"], 0, "They hydrolyze amides."],
    ["Decarboxylases are:", ["lyases", "hydrolases", "ligases", "isomerases"], 0, "Loss of CO₂."],
    ["A coenzyme is:", ["a small organic molecule cofactor", "a metal ion", "the protein part", "a substrate analog"], 0, "Section 26.10."],
    ["In citrate synthase, the base that removes the α proton of acetyl CoA is:", ["Asp³⁷⁵", "His²⁷⁴", "a lysine", "water"], 0, "Section 26.11."]]

for name, data in (("learn-26-amino", P1), ("learn-26-peptides", P2), ("learn-26-proteins", P3)):
    d = os.path.join(HERE, name, "source"); os.makedirs(d, exist_ok=True)
    json.dump(data, open(os.path.join(d, "structures.json"), "w"), ensure_ascii=False)
    print(name, round(os.path.getsize(os.path.join(d, "structures.json")) / 1024), "KB")
