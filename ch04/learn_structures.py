"""Structures and tool data for the three Chapter 4 section pages (RDKit; chair drawings from tools/chair.py).

Writes learn-4-1 (4.1-4.3), learn-4-4 (4.4-4.6) and learn-4-7 (4.7-4.9 and Chemistry Matters) structures.json.
Strain energies, bond strengths, Table 4.1 values and conformational energies are the textbook's. Cis/trans assignments
checked on 3D models (substituent faces); testosterone checked against its InChIKey (MUMGGOZAMZWBJJ-DYKIIFRCSA-N).
Run: python3 learn_structures.py
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tools"))
from molsvg import entry
from chair import chair
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors, rdCIPLabeler

_c = {}
def M(smi, name, hl=None):
    k = (smi, name, tuple(hl or ()))
    if k not in _c: _c[k] = entry(smi, name, hl=hl)
    return _c[k]
ME, H = "CH3", "H"

# ================================================================ page 1: 4.1-4.3
P1 = {"steps": {}, "names": {}, "bars": {}, "bank": {}}
P1["steps"]["naming"] = {"title": "Naming cycloalkanes (Section 4.1)", "note": "Cycloalkanes: (CH₂)ₙ, CₙH₂ₙ.", "steps": [
    {"d": [M("C1CC1", "cyclopropane"), M("C1CCC1", "cyclobutane"), M("C1CCCC1", "cyclopentane"), M("C1CCCCC1", "cyclohexane")], "t": "<b>Cycloalkanes</b> (alicyclic compounds) are rings of –CH₂– units, drawn as polygons."},
    {"d": [M("CC1CCCC1", "methylcyclopentane"), M("CCCCC1CC1", "1-cyclopropylbutane")], "t": "<b>Step 1. Find the parent.</b> If the ring has at least as many carbons as the largest substituent, it's a substituted cycloalkane; if not, a cycloalkyl-substituted alkane."},
    {"d": [M("CC1CCCC(C)C1", "1,3-dimethylcyclohexane"), M("CCC1CC(C)CCCC1C", "2-ethyl-1,4-dimethylcycloheptane")], "t": "<b>Step 2. Number the substituents</b> so the second one gets the lowest number possible (1,3 not 1,5); if still tied, the third or fourth."},
    {"d": [M("CCC1CCCC1C", "1-ethyl-2-methylcyclopentane"), M("CC1CCC1Br", "1-bromo-2-methylcyclobutane")], "t": "<b>Ties</b> go by alphabetical order (ethyl before methyl, bromo before methyl); halogens count like alkyl groups."},
    {"d": [M("CCC1CC(C)CC(Br)C1", "1-bromo-3-ethyl-5-methylcyclohexane"), M("CCC(C)C1CCC1", "(1-methylpropyl)cyclobutane"), M("CCC1CCC(Cl)C1C", "1-chloro-3-ethyl-2-methylcyclopentane")], "t": "<b>More examples.</b> The name lists substituents alphabetically, each with its ring position."}]}
P1["steps"]["cistrans"] = {"title": "Cis–trans isomerism (Section 4.2)", "note": "Cis = same face; trans = opposite faces. Wedge: toward you; dash: away.", "steps": [
    {"d": [M("CC", "ethane: rotation"), M("C1CC1", "cyclopropane: no rotation")], "t": "<b>Rings are rigid.</b> Rotating a ring C–C bond would break the ring; cyclopropane must be flat (three points define a plane)."},
    {"d": [M("C[C@@H]1C[C@@H]1C", "cis-1,2-dimethylcyclopropane"), M("C[C@@H]1C[C@H]1C", "trans-1,2-dimethylcyclopropane")], "t": "<b>Two faces, two isomers.</b> The methyls are on the same face (cis) or opposite faces (trans). Same connections, different 3D arrangement: <b>stereoisomers</b>, here <b>cis–trans isomers</b>."},
    {"d": [M("C[C@H]1C[C@@H](C)C1", "cis-1,3-dimethylcyclobutane"), M("CC[C@@H]1CC[C@@H](Br)C1", "trans-1-bromo-3-ethylcyclopentane")], "t": "<b>Common in rings</b> of any size."},
    {"d": [M("C[C@H]1CC[C@H](C)C1", "trans-1,3-dimethylcyclopentane"), M("Cl[C@H]1CCCC[C@H]1Cl", "cis-1,2-dichlorocyclohexane")], "t": "<b>Worked example.</b> Both wedges (or both dashes): cis. One wedge, one dash: trans."}]}
STR = [("cyclopropane", 115), ("cyclobutane", 110), ("cyclopentane", 26), ("cyclohexane", 0)]
P1["bars"]["strain"] = {"title": "Ring strain, C₃ to C₆ (Section 4.3; the textbook's Figure 4.4 continues to C₁₄)", "unit": "kJ/mol", "keyA": "strain energy", "keyB": "",
    "rows": [[n, v, "", 0, f"{v} kJ/mol"] for n, v in STR],
    "text": "Baeyer (1885) predicted flat rings strained by their angles. Only C₃ and C₄ fit: cyclopentane is more strained than predicted, and cyclohexane is strain-free, because real rings pucker.", "note": "Values given in Sections 4.3 and 4.4."}
P1["steps"]["strain"] = {"title": "Three kinds of strain (Section 4.3)", "note": "Strain is measured from heats of combustion per CH₂, compared with a strain-free chain.", "steps": [
    {"d": ["(CH₂)ₙ + 3n/2 O₂ → n CO₂ + n H₂O + heat"], "t": "<b>Measuring strain.</b> More strain, more heat on burning. Compare heat per CH₂ with a strain-free chain and multiply by n."},
    {"d": ["<b>Angle strain</b>: bond angles squeezed or spread from 109°", "<b>Torsional strain</b>: eclipsed bonds on neighboring atoms", "<b>Steric strain</b>: nonbonded atoms too close"], "t": "<b>Three contributions.</b> Angle strain matters only for C₃ and C₄; torsional and steric strain dominate in medium rings (C₇–C₁₁). Rings of 14 carbons or more are strain-free."}]}
P1["bank"]["rings"] = [
    ["Cycloalkanes have the general formula:", ["CₙH₂ₙ", "CₙH₂ₙ₊₂", "CₙHₙ", "CₙH₂ₙ₋₂"], 0, "Section 4.1."],
    ["A ring with 3 carbons and a 4-carbon substituent is named as a:", ["cycloalkyl-substituted alkane", "substituted cycloalkane", "bicycloalkane", "cycloalkene"], 0, "Step 1."],
    ["Which numbering is correct for a dimethylcyclohexane with one CH₂ between the two methyl-bearing carbons?", ["1,3", "1,5", "2,4", "1,4"], 0, "Lowest second number."],
    ["Cis means the substituents are:", ["on the same face", "on opposite faces", "on adjacent carbons", "axial"], 0, "Section 4.2."],
    ["Cis and trans isomers are:", ["stereoisomers", "constitutional isomers", "conformers", "identical"], 0, "Section 4.2."],
    ["Can cis- and trans-1,2-dimethylcyclopropane interconvert by rotation?", ["no, only by breaking bonds", "yes, easily", "only by ring flip", "only when heated mildly"], 0, "Section 4.2."],
    ["Who proposed angle strain in 1885?", ["Adolf von Baeyer", "van't Hoff", "Kekulé", "Allinger"], 0, "Section 4.3."],
    ["Which ring is strain-free?", ["cyclohexane", "cyclopentane", "cyclobutane", "cyclopropane"], 0, "Section 4.3."],
    ["Cyclopropane's strain energy is:", ["115 kJ/mol", "110 kJ/mol", "26 kJ/mol", "0 kJ/mol"], 0, "Section 4.4."],
    ["Strain from eclipsed neighboring bonds is:", ["torsional strain", "angle strain", "steric strain", "ring flip"], 0, "Section 4.3."],
    ["Baeyer's theory failed because he assumed rings are:", ["flat", "puckered", "strain-free", "aromatic"], 0, "Section 4.3."]]

# ================================================================ page 2: 4.4-4.6
P2 = {"steps": {}, "bars": {}, "bank": {}}
P2["steps"]["small"] = {"title": "Conformations of small rings (Section 4.4)", "note": "Each ring balances angle strain against torsional strain.", "steps": [
    {"d": [M("C1CC1", "cyclopropane")], "t": "<b>Cyclopropane:</b> 60° angles (angle strain) and eclipsed C–H bonds (torsional strain). Its <b>bent bonds</b> overlap at an angle, so they are weak: 255 kJ/mol versus 370 kJ/mol for propane's C–C."},
    {"d": [M("C1CCC1", "cyclobutane")], "t": "<b>Cyclobutane:</b> less angle strain, more torsional strain; total 110 kJ/mol, nearly cyclopropane's 115. One carbon bends about 25° out of the plane of the other three, trading a little angle strain for less torsional strain."},
    {"d": [M("C1CCCC1", "cyclopentane")], "t": "<b>Cyclopentane:</b> a flat ring would have almost no angle strain but much torsional strain. It puckers, four carbons nearly in a plane and the fifth out of it: 26 kJ/mol of strain."}]}
P2["steps"]["chair"] = {"title": "The chair, axial and equatorial (Sections 4.5 and 4.6)", "note": "Each carbon: one axial (red) and one equatorial (blue) position.", "steps": [
    {"d": [chair({}, "chair cyclohexane")], "t": "<b>The chair.</b> All C–C–C angles 111.5°, near tetrahedral; all neighboring C–H bonds staggered: no angle or torsional strain. Draw two parallel lines, then a top carbon up and to the right and a bottom carbon down and to the left. The lower bond is in front."},
    {"d": [chair({}, "axial (red) and equatorial (blue)", all_bonds=True)], "t": "<b>Axial and equatorial.</b> Six axial bonds, parallel to the ring axis, alternating up and down; six equatorial bonds around the ring's equator, each parallel to the ring bonds one removed."},
    {"d": [chair({1: {"ax": "Br", "eq": "H"}}, "axial bromocyclohexane"), "⇌ ring flip ⇌", chair({1: {"ax": "Br", "eq": "H"}}, "equatorial bromocyclohexane", flip=True)], "t": "<b>The ring flip.</b> Fold the two end carbons in opposite directions: every axial position becomes equatorial and vice versa. The barrier is about 45 kJ/mol, so it happens rapidly at room temperature: there's only one bromocyclohexane."},
    {"d": [chair({1: {"ax": ME, "eq": ME}}, "1,1-dimethylcyclohexane")], "t": "<b>Worked example.</b> 1,1-Dimethylcyclohexane: one methyl axial (straight up or down), one equatorial (in the rough plane of the ring)."},
    {"d": ["the twist-boat in 3D: live figure, Sections 4.4–4.5, ring shapes"], "t": "<b>The twist-boat</b> is nearly free of angle strain but has steric and torsional strain, about 23 kJ/mol above the chair; molecules adopt it only rarely."}]}
P2["bars"]["bde"] = {"title": "Cyclopropane's bent C–C bond is weak (Section 4.4)", "unit": "kJ/mol", "keyA": "C–C bond strength", "keyB": "",
    "rows": [["cyclopropane C–C", 255, "", 0, "255 kJ/mol"], ["propane C–C", 370, "", 0, "370 kJ/mol"]], "text": "Orbitals that can't point at each other overlap less and bond less strongly.", "note": "Section 4.4 (61 and 88 kcal/mol)."}
P2["bank"]["chairs"] = [
    ["Cyclopropane's C–C–C angles are:", ["60°", "90°", "109°", "120°"], 0, "Section 4.4."],
    ["Cyclopropane's C–C bonds are weaker than propane's because they are:", ["bent", "longer", "π bonds", "ionic"], 0, "Section 4.4."],
    ["Cyclobutane's ring is:", ["slightly bent, about 25°", "perfectly flat", "a chair", "a twist-boat"], 0, "Section 4.4."],
    ["Cyclopentane's strain energy is:", ["26 kJ/mol", "0 kJ/mol", "110 kJ/mol", "115 kJ/mol"], 0, "Section 4.4."],
    ["Chair cyclohexane's C–C–C angles are:", ["111.5°", "120°", "109.5° exactly", "90°"], 0, "Section 4.5."],
    ["The twist-boat lies how far above the chair?", ["about 23 kJ/mol", "about 45 kJ/mol", "0 kJ/mol", "about 7.6 kJ/mol"], 0, "Section 4.5."],
    ["How many axial positions does cyclohexane have?", ["6", "3", "12", "2"], 0, "Section 4.6."],
    ["Axial bonds are:", ["parallel to the ring axis", "in the plane of the ring", "always pointing up", "between carbons"], 0, "Section 4.6."],
    ["A ring flip converts axial positions into:", ["equatorial positions", "axial positions", "cis positions", "trans positions"], 0, "Section 4.6."],
    ["The chair–chair barrier is about:", ["45 kJ/mol", "4 kJ/mol", "450 kJ/mol", "0 kJ/mol"], 0, "Section 4.6."],
    ["Two hydrogens on the same face of the ring are:", ["always cis", "always trans", "cis only if axial", "trans if equatorial"], 0, "Section 4.6."]]

# ================================================================ page 3: 4.7-4.9 + Chemistry Matters
P3 = {"steps": {}, "bars": {}, "names": {}, "bank": {}}
P3["steps"]["mono"] = {"title": "Monosubstituted cyclohexanes (Section 4.7)", "note": "ΔE = −RT ln K: 7.6 kJ/mol means 95% : 5% at 25 °C.", "steps": [
    {"d": [chair({1: {"ax": ME, "eq": H}}, "axial methyl"), "⇌", chair({1: {"ax": ME, "eq": H}}, "equatorial methyl, 7.6 kJ/mol lower", flip=True)], "t": "<b>Methylcyclohexane.</b> Equatorial is 7.6 kJ/mol more stable: about 95% equatorial at any instant."},
    {"d": [chair({1: {"ax": ME}, 3: {"ax": H}, 5: {"ax": H}}, "1,3-diaxial interactions")], "t": "<b>Why: 1,3-diaxial interactions.</b> An axial methyl on C1 is too close to the axial hydrogens on C3 and C5, the same steric strain as gauche butane: 2 × 3.8 = 7.6 kJ/mol."},
    {"d": [chair({1: {"ax": "C(CH3)3"}, 3: {"ax": H}, 5: {"ax": H}}, "axial tert-butyl: 2 × 11.4 kJ/mol")], "t": "<b>Size matters (Table 4.1).</b> CH₃ 3.8 < CH₂CH₃ 4.0 < CH(CH₃)₂ 4.6 ≪ C(CH₃)₃ 11.4 kJ/mol per H–Y interaction; double it for a monosubstituted cyclohexane."}]}
A = [("F", 0.5), ("Cl, Br", 1.0), ("OH", 2.1), ("CH₃", 3.8), ("CH₂CH₃", 4.0), ("CH(CH₃)₂", 4.6), ("C(CH₃)₃", 11.4), ("C₆H₅", 6.3), ("CO₂H", 2.9), ("CN", 0.4)]
P3["bars"]["diaxial"] = {"title": "Steric strain of 1,3-diaxial interactions (Table 4.1)", "unit": "kJ/mol", "keyA": "strain per H–Y interaction", "keyB": "",
    "rows": [[y, v, "", 0, f"{v} kJ/mol"] for y, v in A], "text": "Each value is one H–Y interaction; an axial substituent has two, so double it.", "note": "Table 4.1."}
P3["steps"]["di"] = {"title": "Disubstituted cyclohexanes (Section 4.8)", "note": "1,2-cis: a,e. 1,2-trans: a,a or e,e. 1,3-cis: a,a or e,e. 1,3-trans: a,e. 1,4-cis: a,e. 1,4-trans: a,a or e,e.", "steps": [
    {"d": [chair({1: {"ax": ME, "eq": H}, 2: {"ax": H, "eq": ME}}, "cis-1,2: one axial, one equatorial"), "⇌", chair({1: {"ax": ME, "eq": H}, 2: {"ax": H, "eq": ME}}, "the same strain after the flip", flip=True)], "t": "<b>cis-1,2-Dimethylcyclohexane.</b> Each chair has one axial and one equatorial methyl: two CH₃–H diaxial interactions plus a gauche interaction, 3 × 3.8 = 11.4 kJ/mol either way."},
    {"d": [chair({1: {"ax": H, "eq": ME}, 2: {"ax": H, "eq": ME}}, "trans, diequatorial: 3.8 kJ/mol"), "⇌", chair({1: {"ax": H, "eq": ME}, 2: {"ax": H, "eq": ME}}, "trans, diaxial: 15.2 kJ/mol", flip=True)], "t": "<b>trans-1,2-Dimethylcyclohexane.</b> Diequatorial has only a gauche interaction (3.8 kJ/mol); diaxial has four CH₃–H diaxial interactions (15.2 kJ/mol). Diequatorial is favored by 11.4 kJ/mol."},
    {"d": [chair({1: {"eq": "C(CH3)3", "ax": H}, 4: {"ax": "Cl", "eq": H}}, "tert-butyl equatorial, Cl axial: 2.0 kJ/mol"), "⇌", chair({1: {"eq": "C(CH3)3", "ax": H}, 4: {"ax": "Cl", "eq": H}}, "tert-butyl axial: 22.8 kJ/mol", flip=True)], "t": "<b>Worked example: cis-1-tert-butyl-4-chlorocyclohexane.</b> Axial tert-butyl costs 2 × 11.4 = 22.8 kJ/mol, axial Cl only 2 × 1.0 = 2.0 kJ/mol: the chair with tert-butyl equatorial is favored by 20.8 kJ/mol."}]}
P3["steps"]["poly"] = {"title": "Polycyclic molecules (Section 4.9)", "note": "Bridgehead carbons are shared by two rings.", "steps": [
    {"d": [M("C1CC[C@H]2CCCC[C@@H]2C1", "trans-decalin"), M("C1CC[C@H]2CCCC[C@H]2C1", "cis-decalin")], "t": "<b>Decalin:</b> two cyclohexane rings sharing a bond. Trans: bridgehead hydrogens on opposite faces; cis: same face. They can't interconvert by ring flips."},
    {"d": [M("C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2O)CCC4=CC(=O)CC[C@]34C", "testosterone")], "t": "<b>Steroids</b> such as testosterone: three six-membered rings and one five-membered ring, fused; conformational analysis works the same way."},
    {"d": [M("C1CC2CCC1C2", "norbornane, bicyclo[2.2.1]heptane"), M("CC1(C)[C@@H]2CC[C@@]1(C)C(=O)C2", "camphor")], "t": "<b>Norbornane:</b> a cyclohexane locked as a boat by a one-carbon bridge between C1 and C4. Bridges of 2, 2 and 1 carbons: bicyclo[2.2.1]heptane. Camphor is a substituted norbornane."}]}
CM = [("C1CCCCC1", "cyclohexane"), ("CC1CCCCC1", "methylcyclohexane"), ("CC(C)(C)C1CCCCC1", "tert-butylcyclohexane"), ("C1CC2CCC1C2", "norbornane"),
      ("C1CCC2CCCCC2C1", "decalin"), ("CC1CCC(C)CC1", "1,4-dimethylcyclohexane"), ("CCC1CCCC1C", "1-ethyl-2-methylcyclopentane"), ("CC1CCC1Br", "1-bromo-2-methylcyclobutane"),
      ("CCCCC1CC1", "1-cyclopropylbutane"), ("OC1CCCCC1", "cyclohexanol")]
P3["names"]["rings"] = {"title": "Name the cyclic compound", "note": "Ring or chain parent? Lowest numbers, alphabetical ties.", "items": [{"mol": M(s, ""), "name": n, "why": "Sections 4.1 and 4.9."} for s, n in CM]}
P3["bank"]["conformations"] = [
    ["Equatorial methylcyclohexane is more stable by:", ["7.6 kJ/mol", "3.8 kJ/mol", "23 kJ/mol", "0 kJ/mol"], 0, "Section 4.7."],
    ["About what percent of methylcyclohexane is equatorial at 25 °C?", ["95%", "50%", "75%", "99.9%"], 0, "Section 4.7."],
    ["1,3-Diaxial strain of axial methyl equals:", ["two gauche butane interactions", "one eclipsing interaction", "angle strain", "zero"], 0, "Section 4.7."],
    ["Which group has the largest 1,3-diaxial strain?", ["C(CH₃)₃", "CH₃", "OH", "CN"], 0, "Table 4.1."],
    ["Table 4.1 values must be ___ for a monosubstituted cyclohexane:", ["doubled", "halved", "tripled", "used as is"], 0, "Section 4.7."],
    ["cis-1,2-Disubstituted cyclohexanes are:", ["a,e or e,a", "a,a or e,e", "always diaxial", "always diequatorial"], 0, "Table 4.2."],
    ["trans-1,4-Disubstituted cyclohexanes are:", ["a,a or e,e", "a,e or e,a", "always axial", "planar"], 0, "Table 4.2."],
    ["trans-1,2-Dimethylcyclohexane prefers:", ["diequatorial", "diaxial", "one of each", "a twist-boat"], 0, "Section 4.8."],
    ["In cis-1-tert-butyl-4-chlorocyclohexane, which group is axial in the favored chair?", ["Cl", "tert-butyl", "both", "neither"], 0, "Worked example."],
    ["In mannose, compared with glucose:", ["one –OH is axial, so it's more strained", "all –OH are equatorial", "it's planar", "it has no ring"], 0, "Section 4.8."],
    ["Bridgehead carbons are:", ["shared by two rings", "in the bridge only", "always quaternary", "sp²"], 0, "Section 4.9."],
    ["Norbornane's six-membered ring is locked as a:", ["boat", "chair", "twist-boat", "flat ring"], 0, "Section 4.9."],
    ["Molecular mechanics finds the lowest strain by:", ["adjusting the geometry over many iterations", "solving quantum equations exactly", "measuring heats of combustion", "X-ray crystallography"], 0, "Chemistry Matters."],
    ["Molecular mechanics sums which terms?", ["stretching, angle, torsional and van der Waals strain", "only bond energies", "only charges", "heats of combustion"], 0, "Chemistry Matters."]]

for name, data in (("learn-4-1", P1), ("learn-4-4", P2), ("learn-4-7", P3)):
    d = os.path.join(HERE, name, "source"); os.makedirs(d, exist_ok=True)
    json.dump(data, open(os.path.join(d, "structures.json"), "w"), ensure_ascii=False)
    print(name, round(os.path.getsize(os.path.join(d, "structures.json")) / 1024), "KB")
t = Chem.MolFromSmiles("C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2O)CCC4=CC(=O)CC[C@]34C"); rdCIPLabeler.AssignCIPLabels(t)
print("testosterone", rdMolDescriptors.CalcMolFormula(t), Chem.MolToInchiKey(t), [(a.GetIdx(), a.GetProp("_CIPCode")) for a in t.GetAtoms() if a.HasProp("_CIPCode")])
c = Chem.MolFromSmiles("CC1(C)[C@@H]2CC[C@@]1(C)C(=O)C2"); rdCIPLabeler.AssignCIPLabels(c)
print("camphor", Chem.MolToInchiKey(c), [a.GetProp("_CIPCode") for a in c.GetAtoms() if a.HasProp("_CIPCode")])
for s in ("C[C@@H]1C[C@H]1C", "C[C@@H]1C[C@@H]1C", "C[C@H]1C[C@@H](C)C1", "CC[C@@H]1CC[C@@H](Br)C1", "C[C@H]1CC[C@H](C)C1", "Cl[C@H]1CCCC[C@H]1Cl", "C1CC[C@H]2CCCC[C@@H]2C1", "C1CC[C@H]2CCCC[C@H]2C1"):
    m = Chem.MolFromSmiles(s); rdCIPLabeler.AssignCIPLabels(m); print(s, [a.GetProp("_CIPCode") for a in m.GetAtoms() if a.HasProp("_CIPCode")])
