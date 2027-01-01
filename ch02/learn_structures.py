"""Structures and tool data for the three Chapter 2 section pages (RDKit).

Writes learn-2-1 (2.1-2.3), learn-2-4 (2.4-2.6) and learn-2-7 (2.7-2.12 and Chemistry Matters) structures.json.
Lone pairs aren't drawn (the drawing program draws bonds, not electron dots); the captions count them.
Alkaloids: cocaine from ChEMBL (CHEMBL370805); (1R,2S)-ephedrine and morphine checked against their InChIKeys
(KWGRBVOPPLSCSI-WPRPVWTQSA-N for ephedrine, BQJCRHHNABKAKU-KBQPJGBKSA-N for morphine). The caine anesthetics are drawn without stereochemistry, as the textbook draws them.
Electronegativities, dipole moments and pKa values are the textbook's (Section 2.1, Tables 2.1 and 2.3).
Run: python3 learn_structures.py
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tools"))
from molsvg import entry
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

_c = {}
def M(smi, name, hl=None, like=None):   # like: a resonance partner whose layout to share, so only the bonds and charges move
    k = (smi, name, tuple(hl or ()), like)
    if k not in _c: _c[k] = entry(smi, name, hl=hl, layout_from=like)
    return _c[k]
R = "↔"

# ================================================================ page 1: 2.1-2.3
P1 = {"steps": {}, "names": {}, "bars": {}, "bank": {}}
P1["bars"]["en"] = {"title": "Electronegativity (Section 2.1)", "unit": "", "keyA": "electronegativity (Pauling scale, F = 4.0)", "keyB": "",
    "rows": [[e, v, "", 0, f"EN {v:.1f}"] for e, v in (("Cs", 0.7), ("H", 2.1), ("C", 2.5), ("N", 3.0), ("O", 3.5), ("F", 4.0))],
    "text": "Difference under 0.5: nonpolar covalent (C–H, 0.4). 0.5 to 2: polar covalent (C–O, 1.0). Over 2: largely ionic.", "note": "An arbitrary scale with no units, F = 4.0 and Cs = 0.7 (Section 2.1)."}
DIP = [("NaCl", 9.00), ("CH₂O", 2.33), ("CH₃Cl", 1.87), ("H₂O", 1.85), ("CH₃OH", 1.70), ("CH₃CO₂H", 1.70), ("CH₃SH", 1.52), ("NH₃", 1.47), ("CH₃NH₂", 1.31),
       ("CO₂", 0), ("CH₄", 0), ("CH₃CH₃", 0), ("benzene", 0)]
P1["bars"]["dipoles"] = {"title": "Dipole moments of some compounds (Table 2.1)", "unit": "D", "keyA": "dipole moment, debyes", "keyB": "",
    "rows": [[n, v, "", 0, f"{v:.2f} D" if v else "0 D"] for n, v in DIP],
    "text": "NaCl is ionic. Water, methanol and ammonia are polar because of electronegative O and N and their lone pairs; CO₂, methane, ethane and benzene are symmetric, so their bond polarities cancel.",
    "note": "Table 2.1. 1 D = 3.336 × 10⁻³⁰ C·m."}
P1["steps"]["polar"] = {"title": "Polar covalent bonds and dipole moments (Sections 2.1 and 2.2)", "note": "δ+ is the electron-poor end, δ− the electron-rich end; the crossed arrow points toward δ−.", "steps": [
    {"d": [M("CO", "methanol")], "t": "<b>C–O.</b> Oxygen (3.5) is more electronegative than carbon (2.5): the C–O bond is polarized with carbon δ+ and oxygen δ−."},
    {"d": [M("C[Li]", "methyllithium")], "t": "<b>C–Li.</b> Lithium is less electronegative than carbon: carbon is δ− and lithium δ+. Metals donate electrons inductively; O, N and halogens withdraw them (the <b>inductive effect</b>)."},
    {"d": ["μ = Q × r = (1.60 × 10⁻¹⁹ C)(100 × 10⁻¹² m) × (1 D / 3.336 × 10⁻³⁰ C·m) = 4.80 D"], "t": "<b>Dipole moment.</b> One electron charge separated by 100 pm gives 4.80 D."},
    {"d": [M("O", "water, μ = 1.85 D"), M("CO", "methanol, 1.70 D"), M("N", "ammonia, 1.47 D")], "t": "<b>Lone pairs</b> stick out away from the nuclei and add a lot to the dipole moment."},
    {"d": [M("O=C=O", "CO₂, μ = 0 D"), M("C", "methane, μ = 0 D")], "t": "<b>Symmetry cancels.</b> CO₂, methane, ethane and benzene have polar or slightly polar bonds, but their contributions cancel: μ = 0."},
    {"d": [M("CN", "methylamine, μ = 1.31 D")], "t": "<b>Worked example.</b> Methylamine has an electronegative N with a lone pair, so its dipole points from the CH₃ group toward the lone pair."}]}
P1["steps"]["formal"] = {"title": "Formal charges (Section 2.3)", "note": "Formal charge = (valence electrons of the free atom) − (½ bonding electrons + nonbonding electrons).", "steps": [
    {"d": [M("C", "methane")], "t": "<b>Methane.</b> Carbon owns 8/2 = 4 electrons, the same as a free carbon atom: formal charge 0."},
    {"d": [M("N", "ammonia")], "t": "<b>Ammonia.</b> Nitrogen owns 6/2 + 2 = 5 electrons, the same as a free nitrogen atom: 0."},
    {"d": [M("C[S+](C)[O-]", "dimethyl sulfoxide")], "t": "<b>Dimethyl sulfoxide.</b> Sulfur: 6 − (6/2 + 2) = +1. Oxygen: 6 − (2/2 + 6) = −1. The charge map agrees: oxygen red, sulfur blue."},
    {"d": [M("[CH3+]", "CH₃⁺: 4 − (3 + 0) = +1"), M("[CH3]", "CH₃·: 4 − (3 + 1) = 0"), M("[CH3-]", "CH₃⁻: 4 − (3 + 2) = −1")], "t": "<b>Carbon (Table 2.2)</b> with three bonds and 0, 1 or 2 nonbonding electrons."},
    {"d": [M("[NH4+]", "NH₄⁺: +1"), M("[NH2-]", "NH₂⁻: −1"), M("[OH3+]", "H₃O⁺: +1"), M("C[O-]", "CH₃O⁻: −1")], "t": "<b>Nitrogen and oxygen.</b> Four bonds on N, or three on O, means +1; two bonds on N (two lone pairs), or one on O (three lone pairs), means −1."}]}
P1["bank"]["polar"] = [
    ["Which element is most electronegative?", ["F", "O", "C", "Cs"], 0, "EN 4.0."],
    ["Carbon's electronegativity is:", ["2.5", "2.1", "3.5", "4.0"], 0, "Section 2.1."],
    ["A C–H bond is:", ["relatively nonpolar", "highly polar", "ionic", "polarized with H δ−"], 0, "EN difference 0.4."],
    ["In the C–O bond of methanol, carbon is:", ["δ+", "δ−", "neutral", "a formal +1"], 0, "Oxygen draws electrons away."],
    ["In methyllithium, carbon is:", ["δ−", "δ+", "neutral", "positively charged"], 0, "Lithium is less electronegative."],
    ["On a charge map, red means:", ["electron-rich (δ−)", "electron-poor (δ+)", "neutral", "a nucleus"], 0, "Section 2.1."],
    ["The shift of σ electrons toward an electronegative atom is the:", ["inductive effect", "resonance effect", "dipole force", "hydrogen bond"], 0, "Section 2.1."],
    ["1 debye equals:", ["3.336 × 10⁻³⁰ C·m", "1.60 × 10⁻¹⁹ C", "100 pm", "4.80 C·m"], 0, "Section 2.2."],
    ["Which has a zero dipole moment?", ["CO₂", "H₂O", "NH₃", "CH₃Cl"], 0, "Symmetric."],
    ["The largest dipole moment in Table 2.1 belongs to:", ["NaCl", "H₂O", "CH₂O", "CH₃Cl"], 0, "9.00 D, ionic."],
    ["The formal charge on sulfur in DMSO is:", ["+1", "−1", "0", "+2"], 0, "6 − (3 + 2)."],
    ["Oxygen with one bond and three lone pairs has formal charge:", ["−1", "0", "+1", "−2"], 0, "6 − (1 + 6)."],
    ["Nitrogen with four bonds has formal charge:", ["+1", "0", "−1", "+2"], 0, "5 − 4."],
    ["A carbon with three bonds and an empty orbital has formal charge:", ["+1", "0", "−1", "+3"], 0, "4 − 3."]]

# ================================================================ page 2: 2.4-2.6
P2 = {"steps": {}, "bank": {}}
P2["steps"]["resonance"] = {"title": "Resonance forms (Sections 2.4 and 2.5)", "note": "Only π and nonbonding electrons move; atoms stay put.", "steps": [
    {"d": [M("CC(=O)[O-]", "acetate", like="CC(=O)[O-]"), R, M("CC([O-])=O", "acetate", like="CC(=O)[O-]")], "t": "<b>Acetate.</b> Which oxygen gets the double bond? Neither: both C–O bonds are 127 pm, between a C–O single bond (135 pm) and a C=O double bond (120 pm). The real ion is a <b>resonance hybrid</b>."},
    {"d": [M("C1=CC=CC=C1", "benzene", like="C1=CC=CC=C1"), R, M("C1=CC=CC=C1", "benzene", like="C1=CC=CC=C1|1")], "t": "<b>Benzene.</b> Two resonance forms with alternating single and double bonds; all six C–C bonds are really the same."},
    {"d": ["Rule 1: resonance forms are imaginary; the hybrid is real.", "Rule 2: they differ only in where π and nonbonding electrons are.", "Rule 3: they don't have to be equivalent.", "Rule 4: normal valence rules still hold.", "Rule 5: the hybrid is more stable than any one form."], "t": "<b>The five rules.</b> A curved arrow shows electrons moving, never atoms."},
    {"d": [M("[CH2-]C(C)=O", "acetone anion"), R, M("C=C(C)[O-]", "acetone anion")], "t": "<b>Rule 3.</b> The two forms of the acetone anion aren't equivalent; the hybrid looks more like the one with the charge on oxygen."},
    {"d": ["Not valid: a lone pair from O⁻ pushed into the C–O single bond (making a second C=O) while the other C=O's π electrons stay put would leave carbon with five bonds and ten valence electrons."], "t": "<b>Rule 4.</b> Moving a lone pair into acetate's C–O single bond without moving the other C=O's π electrons would give carbon five bonds: not a valid resonance form."}]}
P2["steps"]["drawing"] = {"title": "Drawing resonance forms (Section 2.6)", "note": "Look for three-atom groups: a multiple bond next to an atom with a p orbital (empty, one electron or a lone pair).", "steps": [
    {"d": [M("CC(=O)[CH-]C(C)=O", "2,4-pentanedione anion"), R, M("CC([O-])=CC(C)=O", ""), R, M("CC(=O)C=C(C)[O-]", "")], "t": "<b>2,4-Pentanedione anion.</b> A C=O on each side of the carbanion: three resonance forms."},
    {"d": [M("[O-]C(=O)[O-]", "carbonate", like="[O-]C(=O)[O-]"), R, M("O=C([O-])[O-]", "", like="[O-]C(=O)[O-]"), R, M("[O-]C([O-])=O", "", like="[O-]C(=O)[O-]")], "t": "<b>Worked example: carbonate.</b> Each O⁻ next to the C=O gives a three-atom group; swapping the double bond and a lone pair gives three forms."},
    {"d": [M("C=CC=C[CH2]", "pentadienyl radical"), R, M("C=C[CH]C=C", ""), R, M("[CH2]C=CC=C", "")], "t": "<b>Worked example: the pentadienyl radical.</b> The unpaired electron moves to carbons 1, 3 and 5."}]}
P2["bank"]["resonance"] = [
    ["Acetate's two C–O bonds are:", ["both 127 pm", "120 and 135 pm", "both 120 pm", "both 135 pm"], 0, "Section 2.4."],
    ["Resonance forms differ in the positions of:", ["π and nonbonding electrons", "atoms", "σ bonds", "nuclei"], 0, "Rule 2."],
    ["Does acetate flip back and forth between its two forms?", ["no, it has one unchanging hybrid structure", "yes, very fast", "yes, slowly", "only in water"], 0, "Rule 1."],
    ["A curved arrow shows the movement of:", ["electrons", "atoms", "protons", "nuclei"], 0, "Section 2.5."],
    ["When resonance forms aren't equivalent, the hybrid resembles:", ["the more stable form", "the less stable form", "an average of all equally", "neither"], 0, "Rule 3."],
    ["The resonance hybrid is:", ["more stable than any single form", "less stable", "as stable as the best form", "not a real structure"], 0, "Rule 5."],
    ["How many resonance forms does the carbonate ion have?", ["3", "2", "4", "1"], 0, "Worked example."],
    ["How many resonance forms does the 2,4-pentanedione anion have?", ["3", "2", "4", "5"], 0, "Section 2.6."],
    ["In the pentadienyl radical, the unpaired electron appears on carbons:", ["1, 3 and 5", "1 and 5 only", "2 and 4", "all five"], 0, "Worked example."],
    ["Which is not a valid resonance form?", ["one that gives carbon five bonds", "one with the charge on oxygen", "one with the charge on carbon", "one with a C=C"], 0, "Rule 4."],
    ["The hybridization of acetate's carbon in each form is:", ["sp² in both", "sp³ in one, sp² in the other", "sp in both", "it changes"], 0, "Rule 2."]]

# ================================================================ page 3: 2.7-2.12 + Chemistry Matters
P3 = {"steps": {}, "names": {}, "bars": {}, "bank": {}}
PKA = [("ethanol, CH₃CH₂OH", 16.00, "16.00"), ("water, H₂O", 15.74, "15.74"), ("hydrocyanic acid, HCN", 9.31, "9.31"), ("dihydrogen phosphate, H₂PO₄⁻", 7.21, "7.21"), ("acetic acid, CH₃CO₂H", 4.76, "4.76"),
       ("phosphoric acid, H₃PO₄", 2.16, "2.16"), ("nitric acid, HNO₃", -1.3, "−1.3"), ("hydrochloric acid, HCl", -7.0, "−7.0")]
P3["bars"]["pka"] = {"title": "Relative strengths of some common acids (Table 2.3)", "unit": "", "keyA": "pKa (lower = stronger acid)", "keyB": "",
    "rows": [[n, v, "", 0, f"pKa {t}"] for n, v, t in PKA],
    "text": "Each unit of pKa is a factor of 10 in Ka: HCl (pKa −7.0) is about 10²³ times stronger an acid than ethanol (16.00). The stronger the acid, the weaker its conjugate base.",
    "note": "Table 2.3. pKa = −log Ka has no units."}
P3["steps"]["bronsted"] = {"title": "Brønsted–Lowry acids and bases (Sections 2.7–2.9)", "note": "H⁺ always goes from the stronger acid to the stronger base.", "steps": [
    {"d": [M("Cl", "HCl, acid"), "+", M("O", "H₂O, base"), "⇌", M("[Cl-]", "Cl⁻, conjugate base"), "+", M("[OH3+]", "H₃O⁺, conjugate acid")], "t": "<b>HCl in water.</b> HCl donates H⁺; water accepts it."},
    {"d": [M("O", "H₂O, acid"), "+", M("N", "NH₃, base"), "⇌", M("[OH-]", "HO⁻"), "+", M("[NH4+]", "NH₄⁺")], "t": "<b>Water as an acid.</b> With ammonia, water donates H⁺. Water can act either way."},
    {"d": [M("CC(=O)O", "acetic acid, pKa 4.76"), "+", M("[OH-]", "HO⁻"), "→", M("CC(=O)[O-]", "acetate"), "+", M("O", "H₂O, pKa 15.74")], "t": "<b>Predicting a reaction.</b> Acetic acid (4.76) is stronger than water (15.74), so hydroxide pulls H⁺ from acetic acid: the reaction goes to the right."},
    {"d": [M("C#C", "acetylene, pKa 25"), "+", M("[OH-]", "HO⁻"), "⇸", M("C#[C-]", "acetylide"), "+", M("O", "H₂O")], "t": "<b>Worked example.</b> Water (15.74) is a stronger acid than acetylene (25), so the acetylide ion is a stronger base than hydroxide: this reaction doesn't go to a significant extent."},
    {"d": ["Kₐ = 10⁻ᵖᴷᵃ = 10⁻⁴·⁷⁶ = 1.74 × 10⁻⁵"], "t": "<b>Worked example.</b> Acetic acid's Ka from its pKa."}]}
P3["steps"]["organic"] = {"title": "Organic acids and bases, and Lewis acids and bases (Sections 2.10 and 2.11)", "note": "pKa values from Section 2.10.", "steps": [
    {"d": [M("CO", "methanol, pKa 15.54"), M("CC(=O)O", "acetic acid, 4.76"), M("CC(C)=O", "acetone, 19.3")], "t": "<b>Organic acids.</b> O–H acids (methanol, acetic acid) and C–H acids next to a C=O (acetone)."},
    {"d": [M("C[O-]", "methoxide"), M("CC(=O)[O-]", "acetate"), M("C=C(C)[O-]", "acetone enolate")], "t": "<b>Their conjugate bases.</b> Each keeps its negative charge on electronegative oxygen; acetate and the enolate are also resonance-stabilized."},
    {"d": [M("C[C@H](N)C(=O)O", "alanine"), "⇌", M("C[C@H]([NH3+])C(=O)[O-]", "alanine zwitterion")], "t": "<b>Organic bases.</b> Amines like methylamine bond to H⁺ with their lone pair. Amino acids such as alanine react with themselves and exist mostly as zwitterions."},
    {"d": [M("FB(F)F", "BF₃, Lewis acid"), "+", M("COC", "dimethyl ether, Lewis base"), "⇌", M("C[O+](C)[B-](F)(F)F", "acid–base complex")], "t": "<b>Lewis acids and bases.</b> A Lewis acid accepts an electron pair (empty orbital on boron); a Lewis base donates one (a lone pair on oxygen). The curved arrow goes from base to acid."},
    {"d": [M("CC=O", "acetaldehyde"), "+", "H–A", "⇌", M("CC=[OH+]", "protonated acetaldehyde"), "+", "A⁻"], "t": "<b>Worked example.</b> Acetaldehyde acts as a Lewis base: a lone pair on oxygen bonds to H⁺."}]}
# morphine (CN1CC[C@]23[C@@H]4[C@H]1CC5=C2C(=C(C=C5)O)O[C@H]3[C@H](C=C4)O, InChIKey checked) is left out of the drill:
# no 2D layout available here draws its bridged rings and stereocenters cleanly
ALK = [("ephedrine", "C[C@H](NC)[C@H](O)c1ccccc1", "a bronchodilator and decongestant, from Ephedra sinica"),
       ("cocaine", "COC(=O)[C@H]1[C@@H](OC(=O)c2ccccc2)C[C@@H]2CC[C@H]1N2C", "an anesthetic and stimulant, from the coca bush"),
       ("procaine (Novocain)", "CCN(CC)CCOC(=O)c1ccc(N)cc1", "the first synthetic caine, 1898"),
       ("lidocaine (Xylocaine)", "CCN(CC)CC(=O)Nc1c(C)cccc1C", "introduced in 1943"),
       ("mepivacaine (Carbocaine)", "CN1CCCCC1C(=O)Nc1c(C)cccc1C", "early 1960s"),
       ("bupivacaine (Marcaine)", "CCCCN1CCCCC1C(=O)Nc1c(C)cccc1C", "lasts 3 to 6 hours"),
       ("prilocaine (Citanest)", "CCCNC(C)C(=O)Nc1ccccc1C", "fades after about 45 minutes")]
P3["names"]["alkaloids"] = {"title": "Name the alkaloid or anesthetic (Chemistry Matters)", "note": "Every one has a basic amine nitrogen.", "items": [{"mol": M(s, ""), "name": n, "why": w} for n, s, w in ALK]}
P3["bank"]["acidbase"] = [
    ["A Brønsted–Lowry acid:", ["donates H⁺", "accepts H⁺", "donates an electron pair", "accepts an electron pair"], 0, "Section 2.7."],
    ["The conjugate base of HCl is:", ["Cl⁻", "H₃O⁺", "H₂O", "HCl₂⁻"], 0, "Section 2.7."],
    ["A smaller pKa means:", ["a stronger acid", "a weaker acid", "a stronger base", "no difference"], 0, "Section 2.8."],
    ["The pKa of water used in Table 2.3 is:", ["15.74", "14.00", "7.00", "16.00"], 0, "Section 2.8."],
    ["A strong acid has a:", ["weak conjugate base", "strong conjugate base", "high pKa", "large Kb"], 0, "Section 2.8."],
    ["Does hydroxide remove H⁺ from acetic acid?", ["yes, acetic acid (4.76) is the stronger acid", "no, water is the stronger acid", "only partly", "only with heat"], 0, "Section 2.9."],
    ["Acetic acid's Ka is:", ["1.74 × 10⁻⁵", "4.76", "1.74 × 10⁻⁴", "1.74 × 10⁵"], 0, "Worked example: K<sub>a</sub> = 10<sup>−pK<sub>a</sub></sup> = 10<sup>−4.76</sup> = 1.74 × 10⁻⁵."],
    ["At pH 7.3 in cells, carboxylic acids exist mostly as:", ["carboxylate anions", "neutral acids", "cations", "zwitterions"], 0, "Section 2.10."],
    ["Amino acids exist mostly as:", ["zwitterions", "neutral molecules", "anions only", "cations only"], 0, "Section 2.10."],
    ["A Lewis acid:", ["accepts an electron pair", "donates an electron pair", "donates H⁺ only", "has a lone pair"], 0, "Section 2.11."],
    ["Which is a Lewis acid?", ["BF₃", "NH₃", "H₂O as a base", "dimethyl ether"], 0, "Empty orbital on B."],
    ["Acetic acid is protonated by H₂SO₄ on:", ["the C=O oxygen", "the OH oxygen", "the methyl carbon", "the carbonyl carbon"], 0, "Two resonance forms."],
    ["A hydrogen bond forms between H on O or N and:", ["a lone pair on another O or N", "any carbon", "a C–H bond", "a metal cation"], 0, "Section 2.12."],
    ["Dispersion forces arise from:", ["temporary dipoles", "permanent ions", "covalent bonds", "formal charges"], 0, "Section 2.12."],
    ["Hydrophilic substances usually have:", ["OH groups that hydrogen-bond", "long hydrocarbon chains", "no polar groups", "only C–H bonds"], 0, "Section 2.12."],
    ["Alkaloids are:", ["basic amines from natural sources", "carboxylic acids", "sugars", "fats"], 0, "Chemistry Matters."]]

for name, data in (("learn-2-1", P1), ("learn-2-4", P2), ("learn-2-7", P3)):
    d = os.path.join(HERE, name, "source"); os.makedirs(d, exist_ok=True)
    json.dump(data, open(os.path.join(d, "structures.json"), "w"), ensure_ascii=False)
    print(name, round(os.path.getsize(os.path.join(d, "structures.json")) / 1024), "KB")
for n, s, _ in ALK: print(n, rdMolDescriptors.CalcMolFormula(Chem.MolFromSmiles(s)))
