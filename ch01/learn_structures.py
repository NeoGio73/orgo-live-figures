"""Structures and tool data for the three Chapter 1 section pages (RDKit).

Writes learn-1-1 (1.1-1.5), learn-1-6 (1.6-1.9) and learn-1-10 (1.10-1.12 and Chemistry Matters)
structures.json. Lone pairs aren't drawn (the drawing program draws bonds, not electron dots); the captions
count them. Carvone and atrazine are drawn without stereochemistry, as the textbook draws them.
Bond lengths, strengths, angles and LD50 values are the textbook's (Sections 1.5-1.10, Table 1.2 and Table 1.4).
Run: python3 learn_structures.py
"""
import json, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tools"))
from rdkit import Chem
from molsvg import entry

_c = {}
def M(smi, name, hl=None):
    k = ("m", smi, name, tuple(hl or ()))
    tiny = (Chem.MolFromSmiles(smi) or Chem.MolFromSmiles("CCC")).GetNumAtoms() <= 2   # CH4, NH3, H2O, CH3OH...: draw every H, as a line-bond structure
    if k not in _c: _c[k] = entry(smi, name, hl=hl, all_h=tiny)
    return _c[k]
PLUS = "+"

# ================================================================ page 1: 1.1-1.5
P1 = {"steps": {}, "names": {}, "bars": {}, "bank": {}}
P1["steps"]["config"] = {"title": "Ground-state electron configurations (Section 1.3)", "note": "Aufbau: 1s → 2s → 2p → 3s → 3p → 4s → 3d. Pauli: two electrons per orbital, opposite spins. Hund: one electron in each equal-energy orbital before pairing.", "steps": [
    {"d": ["H (Z = 1): 1s¹"], "t": "<b>Hydrogen.</b> One electron, in the lowest-energy orbital."},
    {"d": ["C (Z = 6): 1s² 2s² 2p², one electron in each of two 2p orbitals"], "t": "<b>Carbon.</b> The two 2p electrons go into different 2p orbitals with parallel spins (Hund's rule). Four valence electrons."},
    {"d": ["N (Z = 7): 1s² 2s² 2p³ · O (Z = 8): 1s² 2s² 2p⁴"], "t": "<b>Nitrogen and oxygen.</b> Five and six valence electrons."},
    {"d": ["P (Z = 15): 1s² 2s² 2p⁶ 3s² 3p³, one electron in each 3p orbital"], "t": "<b>Phosphorus.</b> A full second shell, then five valence electrons in the third shell, like nitrogen above it."}]}
P1["steps"]["lewis"] = {"title": "Covalent bonds and lone pairs (Section 1.4)", "note": "Line-bond structures; lone pairs aren't drawn here, so the captions count them.", "steps": [
    {"d": [M("C", "methane, CH₄")], "t": "<b>Carbon</b> has four valence electrons and needs four more: four bonds, no lone pairs."},
    {"d": [M("N", "ammonia, NH₃")], "t": "<b>Nitrogen</b>: five valence electrons, three bonds and one lone pair."},
    {"d": [M("O", "water, H₂O")], "t": "<b>Oxygen</b>: six valence electrons, two bonds and two lone pairs."},
    {"d": [M("CO", "methanol, CH₃OH")], "t": "<b>Methanol</b>: carbon with four bonds, oxygen with two bonds and two lone pairs."},
    {"d": [M("P", "phosphine, PH₃")], "t": "<b>Worked example.</b> Phosphorus is in group 5A, like nitrogen: five valence electrons, three bonds to hydrogen."},
    {"d": [M("CCl", "chloromethane, CH₃Cl")], "t": "<b>Worked example.</b> Carbon makes four bonds; chlorine one bond and three lone pairs."}]}
P1["names"]["bonds"] = {"title": "Name the molecule from its line-bond structure (Section 1.4)", "note": "Count the bonds on each atom: H 1, C 4, N 3, O 2, halogens 1.", "items": [
    {"mol": M("C", ""), "name": "methane", "why": "Carbon with four C–H bonds."},
    {"mol": M("N", ""), "name": "ammonia", "why": "Nitrogen with three bonds and a lone pair."},
    {"mol": M("O", ""), "name": "water", "why": "Oxygen with two bonds and two lone pairs."},
    {"mol": M("CO", ""), "name": "methanol", "why": "C–O–H."},
    {"mol": M("CCl", ""), "name": "chloromethane", "why": "Chlorine forms one bond."},
    {"mol": M("P", ""), "name": "phosphine", "why": "P, like N, forms three bonds."},
    {"mol": M("CN", ""), "name": "methylamine", "why": "C–N with two N–H bonds."}]}
P1["bars"]["bonds"] = {"title": "How many covalent bonds does each atom form? (Section 1.4)", "unit": "bonds", "keyA": "usual number of bonds", "keyB": "",
    "rows": [["H", 1, "", 0], ["F, Cl, Br, I", 1, "", 0], ["O", 2, "", 0], ["N", 3, "", 0], ["C", 4, "", 0]],
    "text": "Each atom forms as many bonds as it needs electrons to reach a noble-gas configuration: an octet, or two electrons for hydrogen.", "note": "Section 1.4."}
P1["bank"]["atoms"] = [
    ["The atomic number Z gives the number of:", ["protons", "neutrons", "protons plus neutrons", "isotopes"], 0, "Section 1.1."],
    ["Isotopes have the same atomic number but different:", ["mass numbers", "numbers of electrons", "chemical properties entirely", "numbers of protons"], 0, "Section 1.1."],
    ["A typical atom's diameter is about:", ["200 pm", "2 pm", "20,000 pm", "1 m"], 0, "2 × 10⁻¹⁰ m."],
    ["The natural abundance of carbon-13 is about:", ["1.11%", "98.89%", "50%", "0%"], 0, "Section 1.1."],
    ["An s orbital is:", ["spherical", "dumbbell-shaped", "cloverleaf-shaped", "ring-shaped"], 0, "Section 1.2."],
    ["The second shell holds at most:", ["8 electrons", "2 electrons", "18 electrons", "32 electrons"], 0, "One 2s and three 2p orbitals."],
    ["A node is a region of:", ["zero electron density", "highest electron density", "positive charge", "nuclear mass"], 0, "Section 1.2."],
    ["Two electrons in one orbital must have opposite spins: the", ["Pauli exclusion principle", "Aufbau principle", "Hund's rule", "octet rule"], 0, "Section 1.3."],
    ["Carbon's ground-state configuration is:", ["1s² 2s² 2p²", "1s² 2s² 2p⁴", "1s² 2s¹ 2p³", "1s² 2p⁴"], 0, "Section 1.3."],
    ["Who proposed in 1874 that carbon's four bonds point to the corners of a tetrahedron?", ["van't Hoff", "Kekulé", "Lewis", "Pauling"], 0, "Section 1.4: van't Hoff and Le Bel both proposed specific directions for the bonds; van't Hoff suggested the regular tetrahedron."],
    ["A covalent bond is a shared:", ["pair of electrons", "pair of protons", "single electron", "ion pair"], 0, "Lewis, 1916."],
    ["How many lone pairs does the nitrogen of NH₃ have?", ["1", "0", "2", "3"], 0, "Section 1.4."],
    ["The H–H bond strength is:", ["436 kJ/mol", "74 kJ/mol", "104 kJ/mol", "963 kJ/mol"], 0, "Section 1.5."],
    ["The H–H bond length is:", ["74 pm", "109 pm", "153 pm", "436 pm"], 0, "Section 1.5."],
    ["A bond with a circular cross-section, from head-on overlap, is a:", ["σ bond", "π bond", "ionic bond", "hydrogen bond"], 0, "Section 1.5."]]

# ================================================================ page 2: 1.6-1.9
P2 = {"steps": {}, "bars": {}, "rx": {}, "bank": {}}
P2["steps"]["hybrids"] = {"title": "Hybrid orbitals and the shapes of carbon compounds (Sections 1.6–1.9)", "note": "Bond lengths, angles and strengths from the textbook; the live figure computes them.", "steps": [
    {"d": [M("C", "methane")], "t": "<b>sp³.</b> One 2s and three 2p orbitals mix to four equivalent hybrids pointing to the corners of a tetrahedron (Pauling, 1931). Four C–H σ bonds, 109 pm and 439 kJ/mol; H–C–H 109.5°."},
    {"d": [M("CC", "ethane")], "t": "<b>sp³–sp³.</b> A C–C σ bond by head-on overlap: 153 pm, 377 kJ/mol. The C–H bonds are a bit weaker than methane's (421 kJ/mol); all angles near 109.5°."},
    {"d": [M("C=C", "ethylene")], "t": "<b>sp².</b> 2s + two 2p orbitals give three hybrids in a plane at 120°; one p orbital stays, perpendicular. The double bond is one σ (sp²–sp²) and one π (p–p, sideways): 134 pm, 728 kJ/mol. H–C–H 117.4°, H–C–C 121.3°; C–H 108.7 pm, 464 kJ/mol."},
    {"d": [M("C=O", "formaldehyde")], "t": "<b>Worked example.</b> Formaldehyde, CH₂O: carbon in a double bond to oxygen, so its orbitals are sp²."},
    {"d": [M("C#C", "acetylene")], "t": "<b>sp.</b> 2s + one 2p give two hybrids 180° apart; two p orbitals stay. The triple bond is one σ (sp–sp) and two π: 120 pm, 965 kJ/mol, the shortest and strongest C–C bond. Linear; C–H 106 pm, 558 kJ/mol."}]}
P2["bars"]["ccbde"] = {"title": "Carbon–carbon bond strength (Table 1.2)", "unit": "kJ/mol", "keyA": "bond strength", "keyB": "",
    "rows": [["C–C, ethane (sp³)", 377, "", 0], ["C=C, ethylene (sp²)", 728, "", 0], ["C≡C, acetylene (sp)", 965, "", 0]],
    "text": "More shared electrons, stronger bond, but a double bond is less than twice a single: sideways π overlap is weaker than head-on σ overlap.", "note": "Table 1.2 (90, 174 and 231 kcal/mol)."}
P2["bars"]["cclen"] = {"title": "Carbon–carbon bond length (Table 1.2)", "unit": "pm", "keyA": "bond length", "keyB": "",
    "rows": [["C–C, ethane", 153, "", 0], ["C=C, ethylene", 134, "", 0], ["C≡C, acetylene", 120, "", 0]],
    "text": "Each added π bond pulls the carbons closer.", "note": "Table 1.2."}
P2["bars"]["chbde"] = {"title": "C–H bond strength by the carbon's hybridization (Table 1.2)", "unit": "kJ/mol", "keyA": "bond strength", "keyB": "",
    "rows": [["ethane, sp³ C–H", 421, "", 0], ["methane, sp³ C–H", 439, "", 0], ["ethylene, sp² C–H", 464, "", 0], ["acetylene, sp C–H", 558, "", 0]],
    "text": "More s character in the carbon hybrid (25% sp³, 33% sp², 50% sp) means a shorter, stronger C–H bond: 109, 109 and 106 pm.", "note": "Table 1.2."}
P2["bank"]["hybrid"] = [
    ["sp³ hybrids form from:", ["one s and three p orbitals", "one s and two p", "one s and one p", "three s and one p"], 0, "Section 1.6."],
    ["The H–C–H angle in methane is:", ["109.5°", "120°", "180°", "90°"], 0, "The tetrahedral angle."],
    ["Why do sp³ hybrids form stronger bonds than s or p orbitals?", ["one lobe is larger and overlaps better", "they are spherical", "they hold four electrons", "they have no nodes"], 0, "Section 1.6."],
    ["The C–C bond in ethane forms by:", ["sp³–sp³ σ overlap", "p–p π overlap", "s–s overlap", "sp²–sp² π overlap"], 0, "Section 1.7."],
    ["The angle between sp² hybrids is:", ["120°", "109.5°", "180°", "90°"], 0, "Section 1.8."],
    ["A carbon–carbon double bond is:", ["one σ and one π bond", "two σ bonds", "two π bonds", "one σ bond only"], 0, "Section 1.8."],
    ["π electrons occupy regions:", ["above and below the bond axis", "on the bond axis only", "around the nuclei only", "in sp³ hybrids"], 0, "Section 1.8."],
    ["Why is C=C less than twice as strong as C–C?", ["sideways π overlap is weaker than head-on σ overlap", "π bonds are ionic", "sp² carbons are larger", "ethylene is unstable"], 0, "Section 1.8."],
    ["The carbon of formaldehyde is:", ["sp²", "sp³", "sp", "unhybridized"], 0, "Worked example, Section 1.8."],
    ["A triple bond is:", ["one σ and two π bonds", "three σ bonds", "two σ and one π", "three π bonds"], 0, "Section 1.9."],
    ["Acetylene's H–C–C angle is:", ["180°", "120°", "109.5°", "90°"], 0, "Linear."],
    ["The shortest and strongest C–C bond is in:", ["acetylene", "ethylene", "ethane", "methane"], 0, "120 pm, 965 kJ/mol."],
    ["The strongest C–H bond in Table 1.2 is in:", ["acetylene", "ethylene", "methane", "ethane"], 0, "558 kJ/mol."]]

# ================================================================ page 3: 1.10-1.12 + Chemistry Matters
P3 = {"steps": {}, "names": {}, "bars": {}, "bank": {}}
P3["steps"]["hetero"] = {"title": "Hybridization of N, O, P and S (Section 1.10)", "note": "Measured angles from the textbook; the live figure computes them. Lone pairs aren't drawn: N has one, O and each S two.", "steps": [
    {"d": [M("CN", "methylamine")], "t": "<b>Nitrogen, sp³.</b> H–N–H 107.1° and C–N–H 110.3°, near tetrahedral. Three hybrids bond; the fourth holds the lone pair, which takes as much room as a bond and drives the chemistry of amines. (Methylamine gives rotting fish its odor.)"},
    {"d": [M("CO", "methanol")], "t": "<b>Oxygen, sp³.</b> C–O–H 108.5°. Two hybrids bond, two hold lone pairs."},
    {"d": [M("COP(=O)([O-])[O-]", "methyl phosphate")], "t": "<b>Phosphorus, sp³.</b> In organophosphates P bonds to four oxygens; O–P–O angles 110–112°. Phosphorus can expand its octet and often forms five bonds."},
    {"d": [M("CS", "methanethiol"), M("CSC", "dimethyl sulfide")], "t": "<b>Sulfur, roughly sp³.</b> A thiol (C–S–H) and a sulfide (C–S–C); the angles at sulfur, 96.5° and 99.1°, are well below tetrahedral."}]}
P3["steps"]["skeletal"] = {"title": "Condensed and skeletal structures (Section 1.12)", "note": "Skeletal rules: a carbon at each end and junction; H on carbon not shown; all other atoms shown.", "steps": [
    {"d": ["2-methylbutane: CH₃CH(CH₃)CH₂CH₃ = (CH₃)₂CHCH₂CH₃ =", M("CC(C)CC", "skeletal")], "t": "<b>Condensed</b> structures leave out C–H and most C–C bonds; <b>skeletal</b> structures leave out the carbons and their hydrogens too."},
    {"d": [M("C=CC(C)=C", "isoprene, C₅H₈"), M("CC1CCCCC1", "methylcyclohexane, C₇H₁₄"), M("Oc1ccccc1", "phenol, C₆H₆O")], "t": "<b>Table 1.3.</b> Supply the hydrogens mentally: each carbon makes four bonds."},
    {"d": [M("CC1=CCC(CC1=O)C(C)=C", "carvone, C₁₀H₁₄O")], "t": "<b>Worked example.</b> Carvone (spearmint): a line end is CH₃, a two-way junction CH₂, a three-way junction CH, a four-way junction C. Count them: C₁₀H₁₄O."}]}
P3["names"]["skeletal"] = {"title": "Name that skeletal structure", "note": "Section 1.12 and Chemistry Matters.", "items": [
    {"mol": M("CC(C)CC", ""), "name": "2-methylbutane", "why": "Five carbons, a methyl branch on C2."},
    {"mol": M("C=CC(C)=C", ""), "name": "isoprene", "why": "C₅H₈: two double bonds."},
    {"mol": M("CC1CCCCC1", ""), "name": "methylcyclohexane", "why": "C₇H₁₄."},
    {"mol": M("Oc1ccccc1", ""), "name": "phenol", "why": "C₆H₆O."},
    {"mol": M("CC1=CCC(CC1=O)C(C)=C", ""), "name": "carvone", "why": "C₁₀H₁₄O, the odor of spearmint."},
    {"mol": M("CCNc1nc(Cl)nc(NC(C)C)n1", ""), "name": "atrazine", "why": "A herbicide (Chemistry Matters)."}]}
LD50 = [("strychnine", 0.005), ("arsenic trioxide", 0.015), ("DDT", 0.115), ("aspirin", 1.1), ("chloroform", 1.2), ("iron(II) sulfate", 1.5), ("ethyl alcohol", 10.6), ("sodium cyclamate", 17)]
P3["bars"]["ld50"] = {"title": "Some LD₅₀ values (Table 1.4), on a log scale: shorter bar = more toxic", "unit": "", "keyA": "LD₅₀, mg per kg of body weight (bar length on a log scale)", "keyB": "",
    "rows": [[n, round(math.log10(v * 1000), 2), "", 0, f"{v * 1000:g} mg/kg"] for n, v in LD50],
    "text": "Atrazine's LD₅₀ is 1–4 g/kg depending on the species, near aspirin's 1.1 g/kg. LD₅₀ measures only short, heavy exposure, not long-term risks such as cancer.",
    "note": "Table 1.4, converted to mg/kg (1 g/kg = 1000 mg/kg). Bar length is log₁₀ of the LD₅₀ in mg/kg, so each tenfold increase in the dose adds the same length."}
P3["bank"]["struct"] = [
    ["Methylamine's H–N–H angle is about:", ["107°", "120°", "180°", "90°"], 0, "107.1°."],
    ["The nitrogen of methylamine is:", ["sp³", "sp²", "sp", "unhybridized"], 0, "Section 1.10."],
    ["How many lone pairs does the oxygen of methanol have?", ["2", "1", "0", "3"], 0, "Section 1.10."],
    ["Because it can expand its octet, phosphorus often forms how many covalent bonds?", ["5", "6", "4 always", "2"], 0, "Section 1.4: phosphorus often forms five covalent bonds (it forms three in PH₃)."],
    ["The C–S–C angle in dimethyl sulfide is about:", ["99°", "109.5°", "120°", "180°"], 0, "99.1°."],
    ["In MO theory, H₂'s two 1s orbitals combine to give:", ["a bonding and an antibonding MO", "two bonding MOs", "an sp hybrid", "a π bond"], 0, "Section 1.11."],
    ["An antibonding MO has:", ["a node between the nuclei", "electrons between the nuclei", "lower energy", "no sign changes"], 0, "Section 1.11."],
    ["In ethylene, which π MO is occupied?", ["the bonding π MO", "the antibonding π* MO", "both", "neither"], 0, "Section 1.11."],
    ["In a skeletal structure, a carbon is assumed:", ["at each end and junction of lines", "only where C is written", "only at junctions", "nowhere"], 0, "Section 1.12."],
    ["A three-way junction in a skeletal structure is a:", ["CH", "CH₂", "CH₃", "C"], 0, "Section 1.12."],
    ["Carvone's formula is:", ["C₁₀H₁₄O", "C₁₀H₁₆O", "C₉H₁₄O", "C₁₀H₁₂O"], 0, "Worked example."],
    ["A lower LD₅₀ means a substance is:", ["more toxic", "less toxic", "more carcinogenic", "safer long-term"], 0, "Chemistry Matters."],
    ["Which is more acutely toxic by LD₅₀: aspirin or ethyl alcohol?", ["aspirin", "ethyl alcohol", "they are equal", "neither is toxic"], 0, "1.1 vs 10.6 g/kg."]]

for name, data in (("learn-1-1", P1), ("learn-1-6", P2), ("learn-1-10", P3)):
    d = os.path.join(HERE, name, "source"); os.makedirs(d, exist_ok=True)
    json.dump(data, open(os.path.join(d, "structures.json"), "w"), ensure_ascii=False)
    print(name, round(os.path.getsize(os.path.join(d, "structures.json")) / 1024), "KB")
print(_c[("m", "CC1=CCC(CC1=O)C(C)=C", "carvone, C₁₀H₁₄O", ())]["formula"], _c[("m", "CCNc1nc(Cl)nc(NC(C)C)n1", "", ())]["formula"])
