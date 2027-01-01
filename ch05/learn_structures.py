"""Structures and tool data for the three Chapter 5 section pages (RDKit).

Writes learn-5-1 (5.1-5.4), learn-5-5 (5.5-5.7) and learn-5-8 (5.8-5.12 and Chemistry Matters) structures.json.
Every R/S label shown is RDKit's new CIP labeler (rdCIPLabeler), checked against the textbook where it gives one;
specific rotations and tartaric acid properties are the textbook's (Tables 5.1 and 5.3).
Run: python3 learn_structures.py
"""
import json, os, sys, random
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tools"))
from molsvg import entry, draw
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler

_c = {}
def M(smi, name, hl=None):
    k = (smi, name, tuple(hl or ()))
    if k not in _c: _c[k] = entry(smi, name, hl=hl)
    return _c[k]
def cip(smi):
    m = Chem.MolFromSmiles(smi); rdCIPLabeler.AssignCIPLabels(m)
    return [(a.GetIdx(), a.GetProp("_CIPCode")) for a in m.GetAtoms() if a.HasProp("_CIPCode")]
def centers(smi): return [i for i, _ in cip(smi)]
CHECK = {}   # smiles -> expected labels, asserted below
def L(smi, *want):
    CHECK[smi] = list(want); return smi

# ================================================================ page 1: 5.1-5.4
P1 = {"steps": {}, "bars": {}, "bank": {}}
LR, LS = L("C[C@@H](O)C(=O)O", "R"), L("C[C@H](O)C(=O)O", "S")
P1["steps"]["handed"] = {"title": "Enantiomers and chirality (Sections 5.1 and 5.2)", "note": "Chiral: not superimposable on its mirror image. A plane of symmetry means achiral.", "steps": [
    {"d": [M("CCl", "CH₃X: identical to its mirror image"), M("ClCBr", "CH₂XY: identical to its mirror image"), M("F[C@H](Cl)Br", "CHXYZ: not identical")], "t": "<b>Handedness.</b> CH₃X and CH₂XY molecules superimpose on their mirror images. A carbon bonded to four <i>different</i> groups (CHXYZ) does not: the molecule and its mirror image are <b>enantiomers</b>."},
    {"d": [M(LR, "(R)-(−)-lactic acid", hl=[1]), "mirror", M(LS, "(S)-(+)-lactic acid", hl=[1])], "t": "<b>Lactic acid</b> has −H, −OH, −CH₃ and −CO₂H on its central carbon, so it exists as two enantiomers. If any two groups line up, the other two don't. Both are in sour milk; only (+) occurs in muscle."},
    {"d": [M("CCC(=O)O", "propanoic acid: symmetry plane, achiral"), M(LR, "lactic acid: no symmetry plane, chiral", hl=[1])], "t": "<b>Plane of symmetry.</b> A coffee mug has one; a hand doesn't. A molecule with a symmetry plane in any conformation is <b>achiral</b>; without one it is <b>chiral</b> (Greek <i>cheir</i>, hand)."},
    {"d": [M("CCCCC(Br)CCCCC", "5-bromodecane: chiral", hl=[4]), M("CC1CCCCC1", "methylcyclohexane: achiral"), M("CC1CCCCC1=O", "2-methylcyclohexanone: chiral", hl=[1])], "t": "<b>Chirality centers</b> (stereocenters): a tetrahedral carbon with four different groups. The difference can be far away: butyl versus pentyl in 5-bromodecane. Methylcyclohexane's C1 has two identical ring paths; 2-methylcyclohexanone's C2 does not."},
    {"d": [M(L("CC1=CC[C@H](CC1=O)C(C)=C", "R"), "(R)-carvone (spearmint oil)", hl=[4]), M("CC1CC(=O)C=C2CCC(CC12C)C(C)=C", "nootkatone (grapefruit oil)", hl=[1, 9, 11])], "t": "<b>Practice spotting them.</b> −CH₂−, −CH₃, C=O, C=C and C≡C carbons can't be chirality centers: they can't have four different groups."},
    {"d": [M("CC[C@@H](C)O", "2-butanol", hl=[2])], "t": "<b>Worked example.</b> Draw a chiral alcohol: put −H, −OH, −CH₃ and −CH₂CH₃ on one carbon. That's 2-butanol."}]}
P1["steps"]["optical"] = {"title": "Optical activity and specific rotation (Sections 5.3 and 5.4)", "note": "(+) dextrorotatory, clockwise; (−) levorotatory, counterclockwise.", "steps": [
    {"d": ["light → polarizer → sample tube → analyzer → observer"], "t": "<b>Polarimeter.</b> Plane-polarized light passes through the sample; an <b>optically active</b> compound rotates the plane by an angle α (Biot, early 1800s)."},
    {"d": ["(+): clockwise, dextrorotatory", "(−): counterclockwise, levorotatory"], "t": "<b>Direction.</b> Seen by the observer, rotation to the right is (+), to the left (−): (−)-morphine, (+)-sucrose."},
    {"d": ["[α]<sub>D</sub> = α / (l × c)", "l in dm, c in g/cm³, sodium D line 589.6 nm"], "t": "<b>Specific rotation.</b> The observed rotation doubles if the concentration or the pathlength doubles, so [α]<sub>D</sub> divides them out. Enantiomers have equal and opposite values: (+)-lactic acid +3.82, (−)-lactic acid −3.82."},
    {"d": ["l = 5.00 cm × (1 dm / 10 cm) = 0.500 dm", "c = 1.20 g / 7.50 cm³ = 0.160 g/cm³", "α = (−16 deg·cm³ g⁻¹ dm⁻¹) × (0.500 dm) × (0.160 g/cm³) = −1.3°"], "t": "<b>Worked example.</b> 1.20 g of cocaine ([α]<sub>D</sub> = −16) in 7.50 mL of chloroform, 5.00 cm tube: α = [α]<sub>D</sub> × l × c = −1.3°. (The units of [α]<sub>D</sub> include dm⁻¹, so dm and g/cm³ cancel to leave degrees.)"},
    {"d": ["50 : 50 crystals → separated by hand → (+) and (−) solutions"], "t": "<b>Pasteur (1848)</b> sorted mirror-image crystals of sodium ammonium tartrate with tweezers. Each pile was optically active, with equal and opposite rotations: he had discovered <b>enantiomers</b>, also called optical isomers."}]}
ROT = [("penicillin V", 233), ("sucrose", 66.47), ("camphor", 44.26), ("chloroform", 0), ("acetic acid", 0), ("cocaine", -16), ("cholesterol", -31.5), ("morphine", -132)]
P1["bars"]["rotation"] = {"title": "Specific rotations (Table 5.1)", "unit": "", "keyA": "[α]D", "keyB": "",
    "rows": [[n, v, "", 0, ("+" if v > 0 else "") + f"{v:g}".replace("-", "−")] for n, v in ROT],
    "text": "Achiral compounds such as chloroform and acetic acid don't rotate the light at all. The sign of a rotation says nothing about R or S.", "note": "Table 5.1; units (deg·cm²)/g, usually omitted."}
P1["bank"]["chiral"] = [
    ["Enantiomers are:", ["nonsuperimposable mirror images", "superimposable mirror images", "constitutional isomers", "conformers"], 0, "Section 5.1."],
    ["A carbon with four different groups is a:", ["chirality center", "symmetry plane", "meso center", "prochiral face"], 0, "Section 5.2."],
    ["A molecule with a plane of symmetry is:", ["achiral", "chiral", "always optically active", "a racemate"], 0, "Section 5.2."],
    ["Which compound is chiral?", ["2-butanol", "propanoic acid", "methylcyclohexane", "chloroform"], 0, "Section 5.2."],
    ["Which compound is chiral?", ["2-methylcyclohexanone", "methylcyclohexane", "2-propanol", "cyclohexanone"], 0, "Section 5.2."],
    ["Why can't a C=O carbon be a chirality center?", ["it has only three groups", "oxygen is too electronegative", "it is too small", "it is always achiral by definition"], 0, "Section 5.2."],
    ["A levorotatory compound rotates light:", ["counterclockwise, (−)", "clockwise, (+)", "not at all", "by 90° always"], 0, "Section 5.3."],
    ["Doubling the concentration doubles the:", ["observed rotation α", "specific rotation [α]D", "wavelength", "pathlength"], 0, "Section 5.3."],
    ["The sodium D line has a wavelength of:", ["589.6 nm", "400 nm", "656 nm", "254 nm"], 0, "Section 5.3."],
    ["(−)-Lactic acid has [α]D = −3.82. (+)-Lactic acid has:", ["+3.82", "−3.82", "0", "+7.64"], 0, "Section 5.3."],
    ["Pasteur separated enantiomers of a salt of:", ["tartaric acid", "lactic acid", "glucose", "camphor"], 0, "Section 5.4."],
    ["Enantiomers differ in:", ["the direction they rotate polarized light", "melting point", "boiling point", "density"], 0, "Section 5.4."]]

# ================================================================ page 2: 5.5-5.7
P2 = {"steps": {}, "bars": {}, "bank": {}}
P2["steps"]["cip"] = {"title": "Sequence rules: R and S (Section 5.5)", "note": "Rank 1-4 by atomic number, lowest (4) to the back; 1 → 2 → 3 clockwise is R, counterclockwise S.", "steps": [
    {"d": ["Br > Cl > S > P > O > N > C > ²H > ¹H"], "t": "<b>Rule 1.</b> Rank the four atoms directly attached by atomic number. For isotopes, the heavier ranks higher."},
    {"d": [M("CC[C@@H](C)Cl", "−CH₂CH₃ > −CH₃"), M("CC(C)[C@@H](Cl)CO", "−CH₂OH > −CH(CH₃)₂")], "t": "<b>Rule 2.</b> If tied, go out to the second, third or fourth atoms until the first difference. Compare the sets of atoms: ethyl (C,H,H) beats methyl (H,H,H); −CH₂OH (O,H,H) beats −CH(CH₃)₂ (C,C,H)."},
    {"d": ["−CH=O counts as −C(O)(O)H", "−CH=CH₂ counts as −CH(C)−CH₂(C)", "−C≡CH counts as −C(C)(C)−CH(C)(C)"], "t": "<b>Rule 3.</b> Multiple-bonded atoms count as the same number of single-bonded atoms."},
    {"d": ["4 to the back: 1 → 2 → 3 clockwise = <b>R</b> (rectus)", "counterclockwise = <b>S</b> (sinister)"], "t": "<b>The steering wheel.</b> With the lowest-ranked group pointing away, the other three radiate toward you; a right turn is R, a left turn S."},
    {"d": [M(LR, "(R)-(−)-lactic acid", hl=[1]), M(LS, "(S)-(+)-lactic acid", hl=[1])], "t": "<b>Lactic acid.</b> −OH (1) &gt; −CO₂H (2: O beats H in the second atoms) &gt; −CH₃ (3) &gt; −H (4). (−)-Lactic acid is R."},
    {"d": [M(L("O=C[C@@H](O)CO", "S"), "(S)-(−)-glyceraldehyde", hl=[2]), M(L("C[C@H](N)C(=O)O", "S"), "(S)-(+)-alanine", hl=[1])], "t": "<b>No link between sign and R/S.</b> Both are S; glyceraldehyde is (−), [α]<sub>D</sub> −8.7, and alanine (+), +8.5. X-ray diffraction (1951) settled which absolute configuration is which."},
    {"d": [M(L("CC[C@@H](C)Cl", "R"), "(R)-2-chlorobutane", hl=[2])], "t": "<b>Worked example.</b> (R)-2-chlorobutane: −Cl (1) &gt; −CH₂CH₃ (2) &gt; −CH₃ (3) &gt; −H (4); put H at the back and place 1 → 2 → 3 clockwise."}]}
TH = {"2R,3R": L("C[C@@H](O)[C@@H](N)C(=O)O", "R", "R"), "2S,3S": L("C[C@H](O)[C@H](N)C(=O)O", "S", "S"), "2R,3S": L("C[C@H](O)[C@@H](N)C(=O)O", "S", "R"), "2S,3R": L("C[C@@H](O)[C@H](N)C(=O)O", "R", "S")}
P2["steps"]["diast"] = {"title": "Diastereomers (Section 5.6)", "note": "Enantiomers: opposite at every center. Diastereomers: opposite at some, the same at others.", "steps": [
    {"d": [M(TH["2R,3R"], "2R,3R", hl=[1, 3]), M(TH["2S,3S"], "2S,3S", hl=[1, 3]), M(TH["2R,3S"], "2R,3S", hl=[1, 3]), M(TH["2S,3R"], "2S,3R: threonine", hl=[1, 3])], "t": "<b>Threonine</b> (2-amino-3-hydroxybutanoic acid) has two chirality centers, so up to 2² = 4 stereoisomers: two pairs of enantiomers."},
    {"d": ["2R,3R ↔ 2S,3S: enantiomers", "2R,3R ↔ 2R,3S: diastereomers"], "t": "<b>Diastereomers</b> are stereoisomers that are not mirror images, like hands of different people. Only 2S,3R ([α]<sub>D</sub> −28.3) occurs in nature and is an essential nutrient."},
    {"d": ["cholestanol (5S) and coprostanol (5R)"], "t": "<b>Epimers</b> are diastereomers that differ at only one of several centers: cholestanol and coprostanol differ only at C5 of nine."}]}
TA = {"RR": L("O=C(O)[C@H](O)[C@@H](O)C(=O)O", "R", "R"), "SS": L("O=C(O)[C@@H](O)[C@H](O)C(=O)O", "S", "S"), "meso": L("O=C(O)[C@H](O)[C@H](O)C(=O)O", "R", "S")}
P2["steps"]["meso"] = {"title": "Meso compounds (Section 5.7)", "note": "Chirality centers but a plane of symmetry: achiral.", "steps": [
    {"d": [M(TA["RR"], "(2R,3R)-tartaric acid", hl=[3, 5]), M(TA["SS"], "(2S,3S)-tartaric acid", hl=[3, 5])], "t": "<b>Tartaric acid</b>, Pasteur's acid: 2R,3R and 2S,3S are enantiomers."},
    {"d": [M(TA["meso"], "meso-tartaric acid (2R,3S = 2S,3R)", hl=[3, 5])], "t": "<b>2R,3S and 2S,3R are the same compound:</b> rotate one 180° and it fits on the other. A symmetry plane cuts the C2–C3 bond, so the molecule is achiral: a <b>meso compound</b>. Tartaric acid has three stereoisomers, not four."},
    {"d": [M(L("C[C@@H]1CC[C@@H]1C", "R", "S"), "cis-1,2-dimethylcyclobutane: meso", hl=[1, 4])], "t": "<b>Worked example.</b> cis-1,2-Dimethylcyclobutane has two chirality centers, but a symmetry plane between C1 and C2: meso."}]}
P2["bars"]["tartaric"] = {"title": "The three tartaric acids (Table 5.3)", "unit": "°C", "keyA": "melting point", "keyB": "",
    "rows": [["(+)-tartaric acid", 169, "", 0, "168–170 °C, [α]D +12"], ["(−)-tartaric acid", 169, "", 0, "168–170 °C, [α]D −12"], ["meso-tartaric acid", 147, "", 0, "146–148 °C, [α]D 0"]],
    "text": "Enantiomers share melting point, density (1.7598 g/cm³) and solubility (139.0 g/100 mL water); the meso diastereomer differs in all of them (1.6660 g/cm³, 125.0 g/100 mL).", "note": "Table 5.3."}
# R/S drill, generated: each molecule in both configurations, drawn with wedges; answer from RDKit's CIP labeler
RS = [("CC[C@@H](C)O", "2-butanol"), ("CC[C@@H](C)Cl", "2-chlorobutane"), ("C[C@@H](O)C(=O)O", "lactic acid"), ("C[C@H](N)C(=O)O", "alanine"),
      ("O=C[C@@H](O)CO", "glyceraldehyde"), ("C[C@@H](Br)CO", "2-bromo-1-propanol"), ("C[C@H](C(=O)O)c1ccc(CC(C)C)cc1", "ibuprofen"),
      ("CC[C@H](C)C=C", "3-methyl-1-pentene"), ("OC[C@@H](C)CC", "2-methyl-1-butanol"), ("N[C@@H](CS)C(=O)O", "cysteine"), ("C[C@@H](O)c1ccccc1", "1-phenylethanol"),
      ("Cl[C@@H](Br)F", "bromochlorofluoromethane")]
def flip(s): return s.replace("@@", "§").replace("@", "@@").replace("§", "@")
rsq = []
for s, n in RS:
    for t in (s, flip(s)):
        lab = cip(t); assert len(lab) == 1, (t, lab)
        svg = draw(t, n, chiral_h=True)
        rsq.append([f"Assign R or S to the chirality center of {n}:<br><span class=\"mol\">{svg}</span>", ["R", "S"], 0 if lab[0][1] == "R" else 1,
                    f"Rank the four groups by the sequence rules, put the lowest-ranked group at the back, and follow 1 → 2 → 3. This is ({lab[0][1]})-{n}."])
P2["bank"]["rs"] = rsq
P2["bank"]["stereo"] = [
    ["Which ranks highest by rule 1?", ["−Br", "−Cl", "−OH", "−NH₂"], 0, "Atomic number."],
    ["Which ranks higher: −CH₂CH₃ or −CH₃?", ["−CH₂CH₃", "−CH₃", "they tie", "it depends on R or S"], 0, "Rule 2."],
    ["Which ranks higher: −CH₂OH or −CH(CH₃)₂?", ["−CH₂OH", "−CH(CH₃)₂", "they tie", "can't tell"], 0, "Rule 2: O beats C at the first difference."],
    ["A −CH=O group counts as a carbon bonded to:", ["O, O, H", "O, H, H", "O, C, H", "C, C, H"], 0, "Rule 3."],
    ["With group 4 at the back, 1 → 2 → 3 clockwise is:", ["R", "S", "meso", "(+)"], 0, "Section 5.5."],
    ["(S)-Alanine is dextrorotatory. This shows that:", ["R/S says nothing about the sign of rotation", "all S compounds are (+)", "all S compounds are (−)", "alanine is achiral"], 0, "Section 5.5."],
    ["A molecule with 3 chirality centers can have up to:", ["8 stereoisomers", "6", "3", "9"], 0, "2ⁿ."],
    ["2R,3R and 2R,3S threonine are:", ["diastereomers", "enantiomers", "identical", "constitutional isomers"], 0, "Section 5.6."],
    ["Diastereomers that differ at only one center are:", ["epimers", "enantiomers", "meso compounds", "anomers"], 0, "Section 5.6."],
    ["meso-Tartaric acid is achiral because it has:", ["a plane of symmetry", "no chirality centers", "four different groups", "a racemic composition"], 0, "Section 5.7."],
    ["How many stereoisomers does tartaric acid have?", ["3", "4", "2", "8"], 0, "Section 5.7."],
    ["(+)- and meso-tartaric acid differ in melting point because they are:", ["diastereomers", "enantiomers", "identical", "racemates"], 0, "Table 5.3."]]

# ================================================================ page 3: 5.8-5.12 and Chemistry Matters
P3 = {"steps": {}, "names": {}, "bank": {}}
PEA = L("C[C@@H](N)c1ccccc1", "R")
P3["steps"]["resolution"] = {"title": "Racemates and resolution (Section 5.8)", "note": "Racemate (±): 50 : 50 enantiomers, no optical rotation.", "steps": [
    {"d": [M(LR, "(R)-lactic acid"), "+", M(LS, "(S)-lactic acid")], "t": "<b>A racemate</b> (racemic mixture, (±) or d,l) shows no rotation: the two rotations cancel. Pasteur's optically inactive salt was a racemate."},
    {"d": [M(LR, "(R)-lactic acid"), "+", M(LS, "(S)-lactic acid"), "+ CH₃NH₂ →", "enantiomeric salts"], "t": "<b>An achiral base</b> (methylamine) gives mirror-image salts, a racemate again: two hands picking up a ball."},
    {"d": [M(LR, "(R)-lactic acid"), "+", M(LS, "(S)-lactic acid"), "+", M(PEA, "(R)-1-phenylethylamine"), "→ R,R and S,R salts"], "t": "<b>A chiral base</b>, one enantiomer of (R)-1-phenylethylamine, gives <b>diastereomeric</b> salts (R,R and S,R): two hands putting on a right glove. They differ in properties and can be separated, then acidified to give the pure enantiomers."},
    {"d": [M("COC(=O)[C@@H](C)O", "methyl (R)-lactate"), M("COC(=O)[C@H](C)O", "methyl (S)-lactate")], "t": "<b>Worked example.</b> (±)-Lactic acid with achiral methanol gives racemic methyl lactate: enantiomeric products."}]}
P3["steps"]["isomers"] = {"title": "A review of isomerism (Section 5.9)", "note": "Constitutional isomers: different connections. Stereoisomers: same connections, different arrangement in space.", "steps": [
    {"d": [M("CC(C)C", "2-methylpropane"), M("CCCC", "butane"), M("CCO", "ethanol"), M("COC", "dimethyl ether"), M("CC(C)N", "isopropylamine"), M("CCCN", "propylamine")], "t": "<b>Constitutional isomers</b>: different carbon skeletons, different functional groups, or different positions of a functional group."},
    {"d": [M(LR, "(R)-lactic acid"), M(LS, "(S)-lactic acid")], "t": "<b>Enantiomers</b>: mirror-image stereoisomers."},
    {"d": [M(TH["2R,3R"], "(2R,3R)"), M(TH["2R,3S"], "(2R,3S)"), M(L("C[C@H]1CC[C@H](C)C1", "S", "S"), "trans-1,3-dimethylcyclopentane"), M(L("C[C@H]1CC[C@@H](C)C1", "R", "S"), "cis-1,3-dimethylcyclopentane")], "t": "<b>Diastereomers</b>: non-mirror-image stereoisomers, both configurational and cis–trans. Cis–trans isomers are a kind of diastereomer."}]}
P3["steps"]["nps"] = {"title": "Chirality at N, P and S (Section 5.10)", "note": "The lone pair counts as the fourth, lowest-ranked group.", "steps": [
    {"d": [M("CCNC", "ethylmethylamine"), "⇌ rapid umbrella inversion ⇌", "its mirror image"], "t": "<b>Amines:</b> chiral in principle, but they invert like an umbrella in a wind, so the enantiomers interconvert too fast to isolate."},
    {"d": [M(L("C[P@](CCC)c1ccccc1", "R"), "(R)-methylpropylphenylphosphine")], "t": "<b>Phosphines</b> invert much more slowly: (R)- and (S)-methylpropylphenylphosphine are configurationally stable for hours at 100 °C."},
    {"d": ["(S)-S-adenosylmethionine, R₃S⁺"], "t": "<b>Sulfonium salts</b> (R₃S⁺) also invert slowly. S-Adenosylmethionine, the biological methyl donor, is S at sulfur and stable for days at room temperature; its R form is inactive."}]}
P3["steps"]["prochiral"] = {"title": "Prochirality (Section 5.11)", "note": "Re: 1 → 2 → 3 clockwise; Si: counterclockwise.", "steps": [
    {"d": [M("CCC(C)=O", "2-butanone: prochiral"), "+ H₂ →", M("CC[C@@H](C)O", "(R)-2-butanol"), "or", M("CC[C@H](C)O", "(S)-2-butanol")], "t": "<b>Prochiral</b>: achiral but made chiral in one step. Which 2-butanol forms depends on the face of the C=O that reacts: adding hydrogen from the Re face gives (S)-2-butanol, from the Si face (R)-2-butanol."},
    {"d": [M("CCO", "ethanol: a prochirality center", hl=[1]), M(L("[2H][C@H](C)O", "R"), "pro-R H replaced by ²H: (R)"), M(L("[2H][C@@H](C)O", "S"), "pro-S H replaced: (S)")], "t": "<b>Prochirality centers</b>: replace one of two identical groups (¹H → ²H, which ranks higher but still below the others). The H whose replacement gives R is <b>pro-R</b>; the other is <b>pro-S</b>."},
    {"d": [M("O=C([O-])/C=C/C(=O)[O-]", "fumarate"), "+ H₂O →", M(L("O=C([O-])C[C@H](O)C(=O)[O-]", "S"), "(S)-malate")], "t": "<b>In biochemistry</b>: in the citric acid cycle, −OH adds to the Si face of fumarate to give (S)-malate; yeast alcohol dehydrogenase removes only the pro-R hydrogen of ethanol; citrate loses a pro-R hydrogen on the way to cis-aconitate."}]}
P3["steps"]["drugs"] = {"title": "Chirality in nature and chiral drugs (Section 5.12 and Chemistry Matters)", "note": "A chiral receptor fits one enantiomer, like a hand in a glove.", "steps": [
    {"d": [M(L("CNCC[C@H](Oc1ccc(cc1)C(F)(F)F)c1ccccc1", "S"), "(S)-fluoxetine")], "t": "<b>Different enantiomers, different biology.</b> Racemic fluoxetine (Prozac) treats depression; the pure S enantiomer prevents migraine."},
    {"d": ["three-point fit: thumb, palm, pinkie"], "t": "<b>Why:</b> a receptor is chiral, so it provides a <b>chiral environment</b>. One enantiomer fits all three binding sites; its mirror image can't. A chiral environment also tells apart the two \"identical\" groups of a prochiral molecule, as your hand makes one side of a coffee mug the side you drink from."},
    {"d": [M(L("C[C@H](C(=O)O)c1ccc(CC(C)C)cc1", "S"), "(S)-ibuprofen: active"), M(L("C[C@@H](C(=O)O)c1ccc(CC(C)C)cc1", "R"), "(R)-ibuprofen: inactive")], "t": "<b>Ibuprofen</b> is sold as a racemate (Advil, Motrin), but only S is an analgesic. R is slowly converted to S in the body, and its presence slows the S form's action from 12 to 38 minutes. Penicillin V, from a mold, is a single enantiomer (2S,5R,6R); its mirror image has no antibiotic activity."}]}
NM = [("CC[C@@H](C)O", "(R)-2-butanol"), ("CC[C@H](C)O", "(S)-2-butanol"), ("CC[C@@H](C)Cl", "(R)-2-chlorobutane"), ("CC[C@H](C)Cl", "(S)-2-chlorobutane"),
      (LR, "(R)-lactic acid"), (LS, "(S)-lactic acid"), ("C[C@H](N)C(=O)O", "(S)-alanine"), ("C[C@@H](N)C(=O)O", "(R)-alanine"),
      (TA["RR"], "(2R,3R)-tartaric acid"), (TA["meso"], "meso-tartaric acid"), (PEA, "(R)-1-phenylethylamine"), ("C[C@H](N)c1ccccc1", "(S)-1-phenylethylamine")]
for s, n in NM:
    lab = "".join(l for _, l in cip(s)); want = n.split(")")[0].strip("(").replace("2", "").replace("3", "").replace(",", "")
    assert (n.startswith("meso") and sorted(lab) == ["R", "S"]) or lab == want, (n, lab)
P3["names"]["stereo"] = {"title": "Name the stereoisomer", "note": "Find the chirality center, rank the groups, and assign R or S.", "items": [{"mol": M(s, ""), "name": n, "why": "Sections 5.5–5.7."} for s, n in NM]}
P3["bank"]["isomers"] = [
    ["A racemate shows:", ["no optical rotation", "twice the rotation of one enantiomer", "a positive rotation", "a negative rotation"], 0, "Section 5.8."],
    ["Racemic lactic acid + an achiral amine gives:", ["a racemic mixture of salts", "diastereomeric salts", "only the R salt", "no reaction"], 0, "Section 5.8."],
    ["Racemic lactic acid + (R)-1-phenylethylamine gives salts that are:", ["diastereomers", "enantiomers", "identical", "meso"], 0, "Section 5.8."],
    ["Diastereomeric salts can be separated because they:", ["have different physical properties", "rotate light oppositely", "are mirror images", "have different formulas"], 0, "Section 5.8."],
    ["Ethanol and dimethyl ether are:", ["constitutional isomers", "enantiomers", "diastereomers", "conformers"], 0, "Section 5.9."],
    ["Cis–trans isomers of a cycloalkane are a kind of:", ["diastereomer", "enantiomer", "constitutional isomer", "racemate"], 0, "Section 5.9."],
    ["Why can't ethylmethylamine be resolved?", ["rapid nitrogen inversion interconverts the enantiomers", "it has no chirality center", "it is meso", "it is too volatile"], 0, "Section 5.10."],
    ["Which is configurationally stable for hours at 100 °C?", ["methylpropylphenylphosphine", "ethylmethylamine", "ammonia", "2-butanone"], 0, "Section 5.10."],
    ["In S-adenosylmethionine the chirality center at sulfur is:", ["S", "R", "absent", "meso"], 0, "Section 5.10."],
    ["2-Butanone is:", ["prochiral", "chiral", "meso", "a racemate"], 0, "Section 5.11."],
    ["The face where 1 → 2 → 3 runs clockwise is the:", ["Re face", "Si face", "pro-R face", "R face"], 0, "Section 5.11."],
    ["Fumarate + H₂O in the citric acid cycle gives:", ["(S)-malate", "(R)-malate", "racemic malate", "citrate"], 0, "Section 5.11."],
    ["Only one enantiomer fits a biological receptor because the receptor is:", ["chiral", "achiral", "racemic", "planar"], 0, "Section 5.12."],
    ["Which ibuprofen enantiomer is the active analgesic?", ["S", "R", "both equally", "neither"], 0, "Chemistry Matters."],
    ["(S)-Fluoxetine is especially effective against:", ["migraine", "depression only", "infection", "inflammation"], 0, "Section 5.12."]]

bad = [(s, w, [l for _, l in cip(s)]) for s, w in CHECK.items() if sorted(l for _, l in cip(s)) != sorted(w)]
assert not bad, bad
for name, data in (("learn-5-1", P1), ("learn-5-5", P2), ("learn-5-8", P3)):
    d = os.path.join(HERE, name, "source"); os.makedirs(d, exist_ok=True)
    json.dump(data, open(os.path.join(d, "structures.json"), "w"), ensure_ascii=False)
    print(name, round(os.path.getsize(os.path.join(d, "structures.json")) / 1024), "KB")
print("R/S drill:", len(rsq), "questions;", sum(q[2] == 0 for q in rsq), "R")
