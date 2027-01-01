"""Structures and tool data for the three Chapter 3 section pages (RDKit; Newman projections from tools/newman.py).

Writes learn-3-1 (3.1), learn-3-2 (3.2-3.5) and learn-3-6 (3.6-3.7 and Chemistry Matters) structures.json.
Boiling points, isomer counts, rotation barriers, interaction energies (Table 3.5) and octane numbers are the textbook's.
Run: python3 learn_structures.py
"""
import json, math, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tools"))
from molsvg import entry
from newman import newman
from rdkit import Chem
from rdkit.Chem import rdMolDescriptors

_c = {}
def M(smi, name, hl=None):
    k = (smi, name, tuple(hl or ()))
    if k not in _c: _c[k] = entry(smi, name, hl=hl)
    return _c[k]

# ================================================================ page 1: 3.1
P1 = {"steps": {}, "names": {}, "bank": {}}
P1["steps"]["groups"] = {"title": "Functional groups (Section 3.1, Table 3.1)", "note": "A functional group reacts in nearly the same way in every molecule that has it.", "steps": [
    {"d": [M("C=C", "ethylene"), M("CC(C)C1CC=C(C)CC1", "menthene")], "t": "<b>Same group, same chemistry.</b> Ethylene (a plant hormone) and menthene (from peppermint oil) both have a C=C, and both add Br₂ the same way: one Br to each double-bond carbon."},
    {"d": [M("C=C", "alkene, -ene"), M("C#C", "alkyne, -yne"), M("c1ccccc1", "arene")], "t": "<b>Carbon–carbon multiple bonds.</b> Alkenes (C=C), alkynes (C≡C) and arenes (alternating double and single bonds in a six-membered ring)."},
    {"d": [M("CCl", "alkyl halide"), M("CO", "alcohol, -ol"), M("COC", "ether"), M("CN", "amine, -amine"), M("CS", "thiol, -thiol"), M("CSC", "sulfide"), M("CSSC", "disulfide")], "t": "<b>Carbon singly bonded to an electronegative atom.</b> The bond is polar: carbon δ+, the halogen, O, N or S δ−."},
    {"d": [M("COP(=O)([O-])[O-]", "monophosphate"), M("CC#N", "nitrile, -nitrile"), M("C[S+](C)[O-]", "sulfoxide"), M("CC=NC", "imine")], "t": "<b>More groups from Table 3.1:</b> organophosphates, nitriles, sulfoxides and imines."},
    {"d": [M("CC=O", "aldehyde, -al"), M("CC(C)=O", "ketone, -one"), M("CC(=O)O", "carboxylic acid"), M("COC(C)=O", "ester, -oate")], "t": "<b>Carbonyl groups, C=O.</b> Aldehydes have an H on the C=O; ketones two carbons; carboxylic acids an –OH; esters an ether-like oxygen."},
    {"d": [M("CSC(C)=O", "thioester"), M("CC(N)=O", "amide"), M("CC(Cl)=O", "acid chloride"), M("CC(=O)OC(C)=O", "acid anhydride")], "t": "<b>More carbonyl groups:</b> thioesters (sulfide-like S), amides (amine-like N), acid chlorides (Cl), anhydrides. In all of them the carbonyl carbon is δ+ and the oxygen δ−."}]}
FG = [("C=CCC", "alkene"), ("CC#CC", "alkyne"), ("Cc1ccccc1", "arene"), ("CCBr", "alkyl halide"), ("CCCO", "alcohol"), ("CCOCC", "ether"), ("CCCN", "amine"),
      ("CCC#N", "nitrile"), ("CCS", "thiol"), ("CCSC", "sulfide"), ("CCSSCC", "disulfide"), ("CCCC=O", "aldehyde"), ("CCC(C)=O", "ketone"), ("CCC(=O)O", "carboxylic acid"),
      ("CCOC(C)=O", "ester"), ("CCC(N)=O", "amide"), ("CCC(Cl)=O", "acid chloride"), ("CSC(=O)CC", "thioester"), ("CC=NC", "imine")]
P1["names"]["groups"] = {"title": "Name the functional group", "note": "Look for the atoms that aren't plain C–C and C–H.", "items": [{"mol": M(s, ""), "name": n, "why": f"Table 3.1: {n}."} for s, n in FG]}
P1["bank"]["groups"] = [
    ["A functional group is:", ["a group of atoms with characteristic chemical behavior", "any carbon chain", "the longest chain", "a substituent's name"], 0, "Section 3.1."],
    ["Ethylene and menthene react alike with Br₂ because both have:", ["a C=C bond", "the same size", "a ring", "an –OH group"], 0, "Section 3.1."],
    ["An ether has:", ["two carbons bonded to the same oxygen", "an –OH on carbon", "a C=O", "an S–S bond"], 0, "Section 3.1."],
    ["A thiol has:", ["an –SH group", "a C–S–C group", "an S–S bond", "an S=O"], 0, "Section 3.1."],
    ["Which family has two carbons bonded to a C=O?", ["ketones", "aldehydes", "esters", "amides"], 0, "Section 3.1."],
    ["An aldehyde has:", ["at least one H on the C=O carbon", "two carbons on the C=O", "an –OH on the C=O", "an N on the C=O"], 0, "Section 3.1."],
    ["An amide has:", ["an amine-like nitrogen bonded to the C=O", "an –OH bonded to the C=O", "a C≡N", "a Cl bonded to the C=O"], 0, "Section 3.1."],
    ["In a carbonyl group, the carbon is:", ["δ+", "δ−", "neutral", "a formal −1"], 0, "Section 3.1."],
    ["The name ending for an alcohol is:", ["-ol", "-al", "-one", "-ene"], 0, "Table 3.1."],
    ["The name ending for a ketone is:", ["-one", "-al", "-oic acid", "-ol"], 0, "Table 3.1."],
    ["–C≡N is a:", ["nitrile", "alkyne", "imine", "amine"], 0, "Table 3.1."]]

# ================================================================ page 2: 3.2-3.5
P2 = {"steps": {}, "names": {}, "bars": {}, "bank": {}}
P2["steps"]["isomers"] = {"title": "Alkanes and isomers (Section 3.2)", "note": "Alkanes: CₙH₂ₙ₊₂, only C–C and C–H single bonds.", "steps": [
    {"d": [M("C", "methane"), M("CC", "ethane"), M("CCC", "propane")], "t": "<b>One structure each.</b> Methane, ethane and propane can be put together only one way."},
    {"d": [M("CCCC", "butane"), M("CC(C)C", "isobutane (2-methylpropane)")], "t": "<b>C₄H₁₀: two isomers.</b> A straight chain (butane) and a branched chain (isobutane): <b>constitutional isomers</b>, with atoms connected differently."},
    {"d": [M("CCCCC", "pentane"), M("CCC(C)C", "2-methylbutane"), M("CC(C)(C)C", "2,2-dimethylpropane")], "t": "<b>C₅H₁₂: three isomers.</b> The number grows fast: 75 for C₁₀H₂₂, over 4 billion for C₃₀H₆₂."},
    {"d": [M("CCO", "ethanol"), M("COC", "dimethyl ether"), M("CCCN", "propylamine"), M("CC(C)N", "isopropylamine")], "t": "<b>Not just alkanes.</b> Constitutional isomers can differ in functional group (ethanol, dimethyl ether) or its position (propylamine, isopropylamine)."},
    {"d": [M("CCN", "C–C–N"), M("CNC", "C–N–C")], "t": "<b>Worked example: C₂H₇N.</b> Carbon makes four bonds, nitrogen three, hydrogen one: two isomers."}]}
P2["steps"]["alkyl"] = {"title": "Alkyl groups (Section 3.3)", "note": "1°, 2°, 3°, 4°: a carbon bonded to one, two, three or four other carbons.", "steps": [
    {"d": [M("C[*]", "methyl (Me)"), M("CC[*]", "ethyl (Et)"), M("CCC[*]", "propyl (Pr)"), M("CCCC[*]", "butyl (Bu)")], "t": "<b>Straight-chain alkyl groups.</b> Remove an end hydrogen and change -ane to -yl."},
    {"d": [M("CCC[*]", "propyl"), M("CC(C)[*]", "isopropyl")], "t": "<b>Two C₃ groups.</b> Removing an H from the middle carbon of propane gives isopropyl."},
    {"d": [M("CCCC[*]", "butyl"), M("CCC(C)[*]", "sec-butyl"), M("CC(C)C[*]", "isobutyl"), M("CC(C)(C)[*]", "tert-butyl")], "t": "<b>Four C₄ groups.</b> <i>sec</i> = secondary, <i>tert</i> = tertiary: the attachment carbon has two or three other carbons."},
    {"d": [M("OC(CC(=O)O)(CC(=O)O)C(=O)O", "citric acid")], "t": "<b>Citric acid is a tertiary alcohol:</b> its –OH is on a carbon bonded to three other carbons. Hydrogens are named the same way: 1°, 2°, 3° (no 4° hydrogens exist)."}]}
P2["steps"]["naming"] = {"title": "Naming alkanes (Section 3.4)", "note": "Parent, prefix, locant, suffix.", "steps": [
    {"d": [M("CCCC(C)CC", "3-methylhexane")], "t": "<b>Step 1. Find the longest chain</b> (turn corners if needed). Six carbons: hexane."},
    {"d": [M("CCCC(C)CC", "3-methylhexane")], "t": "<b>Step 2. Number from the end nearer the first branch.</b> The methyl is on C3, not C4."},
    {"d": [M("CC(C)CC(C)(CC)CC", "4-ethyl-2,4-dimethylhexane")], "t": "<b>Step 3. Number every substituent;</b> two on one carbon both get that number."},
    {"d": [M("CCC(CC)C(C)CCC(C)CC", "3-ethyl-4,7-dimethylnonane")], "t": "<b>Step 4. Write one word:</b> alphabetical order (ethyl before methyl), di-, tri- not counted, commas between numbers, hyphens between numbers and words."},
    {"d": [M("CCCCC(CC(C)C)CCC(C)C(C)C", "2,3-dimethyl-6-(2-methylpropyl)decane")], "t": "<b>Step 5. Name a branched substituent as a compound,</b> numbered from its point of attachment, in parentheses."},
    {"d": [M("CCC(C)CCCC(C)C", "2,6-dimethyloctane")], "t": "<b>Worked example.</b> The longest chain has eight carbons (turn a corner); number from the end nearer a methyl: 2,6-dimethyloctane."},
    {"d": [M("CCCC(C(C)C)C(C)C", "3-isopropyl-2-methylhexane")], "t": "<b>Worked example, in reverse.</b> Draw hexane, put an isopropyl on C3 and a methyl on C2, add hydrogens."}]}
NAMES = [("CCCC(C)C", "2-methylpentane"), ("CCCC(C)CC", "3-methylhexane"), ("CC(C)C(C)C", "2,3-dimethylbutane"), ("CCC(C)(C)C", "2,2-dimethylbutane"),
         ("CCCC(CC)C(C)C", "3-ethyl-2-methylhexane"), ("CC(C)CC(C)(CC)CC", "4-ethyl-2,4-dimethylhexane"), ("CCC(C)CCCC(C)C", "2,6-dimethyloctane"),
         ("CCCC(C(C)C)C(C)C", "3-isopropyl-2-methylhexane"), ("CCCC(CCC)C(C)C", "4-isopropylheptane"), ("CC(C)CC(C)(C)C", "2,2,4-trimethylpentane"),
         ("CCC(CC)C(C)CCC(C)CC", "3-ethyl-4,7-dimethylnonane"), ("CCC(CC)CC", "3-ethylpentane")]
P2["names"]["alkanes"] = {"title": "Name the alkane", "note": "Longest chain, lowest numbers, alphabetical order.", "items": [{"mol": M(s, ""), "name": n, "why": "Section 3.4."} for s, n in NAMES]}
P2["bars"]["bp"] = {"title": "Branching lowers the boiling point (Section 3.5)", "unit": "°C", "keyA": "boiling point", "keyB": "",
    "rows": [["pentane (no branches)", 36.1, "", 0, "36.1 °C"], ["2-methylbutane (one)", 27.85, "", 0, "27.85 °C"], ["2,2-dimethylpropane (two)", 9.5, "", 0, "9.5 °C"],
             ["octane", 125.7, "", 0, "125.7 °C"], ["2,2,4-trimethylpentane (isooctane)", 99.3, "", 0, "99.3 °C"]],
    "text": "Branched alkanes are more nearly spherical, with smaller surface areas and smaller dispersion forces, so they boil lower.", "note": "Section 3.5."}
ISO = [("C₆H₁₄", 5), ("C₇H₁₆", 9), ("C₈H₁₈", 18), ("C₉H₂₀", 35), ("C₁₀H₂₂", 75), ("C₁₅H₃₂", 4347), ("C₂₀H₄₂", 366319), ("C₃₀H₆₂", 4111846763)]
P2["bars"]["isomers"] = {"title": "How many alkane isomers? (Table 3.2, log scale)", "unit": "", "keyA": "number of isomers (bar length: log₁₀ of the count)", "keyB": "",
    "rows": [[f, round(math.log10(n), 2), "", 0, f"{n:,}"] for f, n in ISO], "text": "Each added carbon multiplies the possibilities.", "note": "Table 3.2. Bar length is log₁₀ of the count, so each step of 1 is ten times more."}
P2["bank"]["alkanes"] = [
    ["Alkanes have the general formula:", ["CₙH₂ₙ₊₂", "CₙH₂ₙ", "CₙH₂ₙ₋₂", "CₙHₙ"], 0, "Section 3.2."],
    ["Alkanes are 'saturated' because they have:", ["only single bonds and the most H's possible", "double bonds", "rings", "oxygen"], 0, "Section 3.2."],
    ["How many C₅H₁₂ isomers are there?", ["3", "2", "5", "4"], 0, "Section 3.2."],
    ["Butane and isobutane are:", ["constitutional isomers", "the same compound", "conformers", "functional-group isomers"], 0, "Section 3.2."],
    ["How many isomers does C₁₀H₂₂ have?", ["75", "35", "18", "366,319"], 0, "Table 3.2."],
    ["The eight-carbon straight-chain alkane is:", ["octane", "heptane", "nonane", "hexane"], 0, "Table 3.3."],
    ["A tert-butyl group's attachment carbon is:", ["tertiary", "primary", "secondary", "quaternary"], 0, "Section 3.3."],
    ["Which prefix is alphabetized?", ["iso (isopropyl)", "sec (sec-butyl)", "tert (tert-butyl)", "di (dimethyl)"], 0, "Section 3.4."],
    ["In 3-ethyl-2-methylhexane, the parent chain has:", ["6 carbons", "9 carbons", "3 carbons", "8 carbons"], 0, "Section 3.4."],
    ["Burning methane releases:", ["890 kJ/mol", "213 kJ/mol", "12 kJ/mol", "439 kJ/mol"], 0, "Section 3.5."],
    ["Which boils lowest?", ["2,2-dimethylpropane", "2-methylbutane", "pentane", "octane"], 0, "9.5 °C."],
    ["Larger alkanes boil higher because of stronger:", ["dispersion forces", "hydrogen bonds", "ionic bonds", "covalent bonds"], 0, "Section 3.5."],
    ["Alkanes react with Cl₂ when:", ["irradiated with UV light", "dissolved in water", "cooled", "never"], 0, "Section 3.5."]]

# ================================================================ page 3: 3.6-3.7 + Chemistry Matters
P3 = {"steps": {}, "bars": {}, "bank": {}}
H3, ME = ["H", "H", "H"], "CH3"
P3["steps"]["conf"] = {"title": "Conformations of ethane, propane and butane (Sections 3.6 and 3.7)", "note": "Newman projections: front carbon's bonds meet at the center; the back carbon is the circle.", "steps": [
    {"d": [newman(H3, H3, 60, "staggered"), "→ rotate 60° →", newman(H3, H3, 0, "eclipsed")], "t": "<b>Ethane.</b> Staggered is lowest; eclipsed is 12 kJ/mol higher. That <b>torsional strain</b> comes from three H⟷H eclipsing interactions, about 4.0 kJ/mol each."},
    {"d": [newman([ME, "H", "H"], H3, 60, "staggered propane"), "→", newman([ME, "H", "H"], H3, 0, "eclipsed propane")], "t": "<b>Propane.</b> The barrier is 14 kJ/mol: two H⟷H (2 × 4.0) plus one H⟷CH₃, so H⟷CH₃ costs about 6.0 kJ/mol."},
    {"d": [newman([ME, "H", "H"], [ME, "H", "H"], 180, "anti, 0 kJ/mol", hl=(ME,)), newman([ME, "H", "H"], ["H", ME, "H"], 0, "eclipsed, 16 kJ/mol", hl=(ME,))], "t": "<b>Butane, anti → eclipsed.</b> Anti has the methyls 180° apart. Rotating 60° eclipses CH₃ with H twice and H with H once: 2 × 6.0 + 4.0 = 16 kJ/mol."},
    {"d": [newman([ME, "H", "H"], [ME, "H", "H"], 60, "gauche, 3.8 kJ/mol", hl=(ME,)), newman([ME, "H", "H"], [ME, "H", "H"], 0, "eclipsed (syn), 19 kJ/mol", hl=(ME,))], "t": "<b>Gauche and syn.</b> Gauche (methyls 60° apart) has no eclipsing but costs 3.8 kJ/mol of <b>steric strain</b>. With the methyls eclipsed, 19 kJ/mol total: CH₃⟷CH₃ = 19 − 2 × 4.0 = 11 kJ/mol."},
    {"d": [newman(["Cl", "H", "H"], ["H", ME, "H"], 60, "most stable (staggered, anti)", hl=("Cl", ME)), newman(["Cl", "H", "H"], [ME, "H", "H"], 0, "least stable (eclipsed)", hl=("Cl", ME))], "t": "<b>Worked example: 1-chloropropane along C1–C2.</b> Most stable: staggered with Cl and CH₃ anti. Least stable: Cl and CH₃ eclipsed."},
    {"d": [M("CCCCCCCCCC", "decane, all anti")], "t": "<b>Larger alkanes.</b> The most stable conformation has every C–C bond staggered and the big groups anti: a zigzag chain."}]}
P3["bars"]["strain"] = {"title": "Energy costs of interactions in alkane conformers (Table 3.5)", "unit": "kJ/mol", "keyA": "energy cost", "keyB": "",
    "rows": [["H ⟷ H eclipsed (torsional)", 4.0, "", 0, "4.0 kJ/mol"], ["H ⟷ CH₃ eclipsed (mostly torsional)", 6.0, "", 0, "6.0 kJ/mol"],
             ["CH₃ ⟷ CH₃ eclipsed (torsional + steric)", 11.0, "", 0, "11.0 kJ/mol"], ["CH₃ ⟷ CH₃ gauche (steric)", 3.8, "", 0, "3.8 kJ/mol"]],
    "text": "Add them up to estimate any conformer's strain: butane eclipsed = 2 × 6.0 + 4.0 = 16 kJ/mol.", "note": "Table 3.5 (1.0, 1.4, 2.6 and 0.9 kcal/mol)."}
P3["bars"]["octane"] = {"title": "Octane numbers (Chemistry Matters)", "unit": "", "keyA": "octane number (an assigned scale)", "keyB": "",
    "rows": [["heptane (straight chain)", 0, "", 0, "0"], ["2,2,4-trimethylpentane (isooctane)", 100, "", 0, "100"]],
    "text": "Straight-chain hydrocarbons knock; highly branched ones don't. Gasoline: about 15% C₄–C₈ straight-chain alkanes, 25–40% branched C₄–C₁₀ alkanes, 10% cyclic alkanes, 10% alkenes, 25% arenes.", "note": "The octane scale is defined by these two compounds, so it has no units."}
P3["bank"]["conf"] = [
    ["Rotation around a C–C single bond is possible because σ bonds are:", ["cylindrically symmetrical", "weak", "ionic", "π bonds"], 0, "Section 3.6."],
    ["A Newman projection views the C–C bond:", ["end-on", "from the side", "from above", "at 45°"], 0, "Section 3.6."],
    ["Ethane's barrier to rotation is:", ["12 kJ/mol", "4 kJ/mol", "19 kJ/mol", "0 kJ/mol"], 0, "Section 3.6."],
    ["At any instant, about what fraction of ethane is near-staggered?", ["99%", "50%", "1%", "75%"], 0, "Section 3.6."],
    ["The extra energy of eclipsed ethane is called:", ["torsional strain", "steric strain", "angle strain", "ring strain"], 0, "Section 3.6."],
    ["Propane's barrier is:", ["14 kJ/mol", "12 kJ/mol", "16 kJ/mol", "19 kJ/mol"], 0, "Section 3.7."],
    ["The H⟷CH₃ eclipsing cost is:", ["6.0 kJ/mol", "4.0 kJ/mol", "11 kJ/mol", "3.8 kJ/mol"], 0, "Table 3.5."],
    ["Butane's lowest-energy conformation is:", ["anti", "gauche", "eclipsed", "syn"], 0, "Section 3.7."],
    ["Gauche butane is higher than anti by:", ["3.8 kJ/mol", "16 kJ/mol", "19 kJ/mol", "0"], 0, "Steric strain."],
    ["Steric strain comes from:", ["atoms forced closer than their radii allow", "bond-angle distortion", "eclipsed bonding orbitals", "charge"], 0, "Section 3.7."],
    ["The CH₃⟷CH₃ eclipsing cost is:", ["11 kJ/mol", "6.0 kJ/mol", "3.8 kJ/mol", "19 kJ/mol"], 0, "Table 3.5."],
    ["Can conformers often be isolated?", ["no, they often interconvert too rapidly", "yes, easily", "only gauche", "only at high temperature"], 0, "Section 3.6."],
    ["The octane number of heptane is:", ["0", "100", "50", "125"], 0, "Chemistry Matters."],
    ["Reforming converts C₆–C₈ alkanes into:", ["aromatics like benzene and toluene", "methane", "kerosene", "asphalt"], 0, "Chemistry Matters."]]

for name, data in (("learn-3-1", P1), ("learn-3-2", P2), ("learn-3-6", P3)):
    d = os.path.join(HERE, name, "source"); os.makedirs(d, exist_ok=True)
    json.dump(data, open(os.path.join(d, "structures.json"), "w"), ensure_ascii=False)
    print(name, round(os.path.getsize(os.path.join(d, "structures.json")) / 1024), "KB")
for s, n in NAMES: print(n, rdMolDescriptors.CalcMolFormula(Chem.MolFromSmiles(s)))
