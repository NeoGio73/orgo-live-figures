"""Structures and tool data for the three Chapter 30 section pages (RDKit).

Writes learn-30-orbitals (30.1-30.4), learn-30-cycloadditions (30.5-30.6) and learn-30-sigmatropic (30.7-30.9
and Chemistry Matters) structures.json. Every chirality center and every E/Z double bond is set by stereo(),
which picks the tags whose RDKit CIP labels match the wanted ones: cis-disubstituted rings are the meso (R,S)
isomers and trans ones are drawn as one enantiomer (R,R) of the racemate the reaction gives. 7-Dehydrocholesterol,
ergosterol, cholecalciferol and ergocalciferol are ChEMBL's structures (CHEMBL1797131, CHEMBL1232562, CHEMBL1042,
CHEMBL1536); previtamin D3 is made from cholecalciferol's C/D rings and side chain and checked against its labels.
Chorismate is (3R,4R); prephenate and the photoadduct are drawn without their ring stereochemistry.
Yields and other numbers are the textbook's (Sections 30.1-30.9).
Run: python3 learn_structures.py
"""
import json, os, sys
from itertools import product
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tools"))
from molsvg import entry, real

_c = {}
def M(smi, name, hl=None):
    k = ("m", smi, name, tuple(hl or ()))
    if k not in _c: _c[k] = entry(smi, name, hl=hl)
    return _c[k]
def case(label, react, cond, prods, why, alt=None, **kw):   # kw: drill (the question's reactants), answer (the right option's text), class_answer
    c = {"label": label, "react": react, "cond": cond, "prods": prods, "why": why}
    if alt: c["alt"] = alt
    for tail in (", heat", ", light", ", room temperature", ", KH then H₃O⁺"):   # the practice question adds the conditions itself
        if label.endswith(tail): c["drill"] = label[: -len(tail)]
    c.update(kw)
    return c
PLUS = "+"

def labels(s):
    m = real(s); rdCIPLabeler.AssignCIPLabels(m)
    return ([a.GetProp("_CIPCode") for a in m.GetAtoms() if a.HasProp("_CIPCode")],
            [b.GetProp("_CIPCode") for b in m.GetBonds() if b.HasProp("_CIPCode")])

def stereo(tmpl, want, bonds=None):
    """tmpl has {} after each chirality center's C (filled with @ or @@) and [] for each double-bond mark (/ or \\);
    returns the SMILES whose atom CIP labels, in order, are want and whose bond labels are bonds"""
    n, nb = tmpl.count("{}"), tmpl.count("[]")
    t = tmpl.replace("[]", "<>")
    for combo in product(["@", "@@"], repeat=n):
        for bc in product(["/", "\\"], repeat=nb):
            s = t.format(*combo) if n else t
            for b in bc: s = s.replace("<>", b, 1)
            try: a, b_ = labels(s)
            except AssertionError: continue
            if a != want: continue
            if bonds is not None and b_ != bonds: continue
            return s
    raise ValueError(tmpl)

# ---------------------------------------------------------------- the textbook's molecules
OCT_EZE = stereo("C[]C=C[]C=C[]C=C[]C", [], ["E", "Z", "E"])      # (2E,4Z,6E)-2,4,6-octatriene
OCT_EZZ = stereo("C[]C=C[]C=C[]C=C[]C", [], ["E", "Z", "Z"])
CHD_CIS = stereo("C[C{}H]1C=CC=C[C{}H]1C", ["R", "S"])            # cis-5,6-dimethyl-1,3-cyclohexadiene (meso)
CHD_TRANS = stereo("C[C{}H]1C=CC=C[C{}H]1C", ["R", "R"])
CB_CIS = stereo("C[C{}H]1C=C[C{}H]1C", ["R", "S"])                # cis-3,4-dimethylcyclobutene (meso)
CB_TRANS = stereo("C[C{}H]1C=C[C{}H]1C", ["R", "R"])
HEX_EZ = stereo("C[]C=C[]C=C[]C", [], ["E", "Z"])
HEX_EE = stereo("C[]C=C[]C=C[]C", [], ["E", "E"])
HEXATRIENE, CHD, BUTADIENE, CYCLOBUTENE = "C=CC=CC=C", "C1=CCCC=C1", "C=CC=C", "C1=CCC1"
for s, n_ in ((CHD_CIS, ["R", "S"]), (CB_TRANS, ["R", "R"])):
    assert labels(s)[0] == n_

MALEATE = stereo("CCOC(=O)[]C=C[]C(=O)OCC", [], ["Z"]); FUMARATE = stereo("CCOC(=O)[]C=C[]C(=O)OCC", [], ["E"])
DA_CIS = stereo("CCOC(=O)[C{}H]1CC=CC[C{}H]1C(=O)OCC", ["R", "S"]); DA_TRANS = stereo("CCOC(=O)[C{}H]1CC=CC[C{}H]1C(=O)OCC", ["R", "R"])
ENONE, ISOBUTENE, PHOTO = "O=C1C=CCCC1", "C=C(C)C", "O=C1CCCC2C(C)(C)CC12"   # 7,7-dimethylbicyclo[4.2.0]octan-2-one

MECP5, MECP1, MECP2 = "CC1C=CC=C1", "CC1=CC=CC1", "CC1=CCC=C1"
PD3 = stereo("[2H]C([2H])([2H])[]C=C[]C=C", [], ["Z"]); PD3_SHIFT = stereo("[2H]C[]C=C[]C=C([2H])[2H]", [], ["Z"])
APE, DIENONE, OAP = "C=CCOc1ccccc1", "C=CCC1C=CC=CC1=O", "C=CCc1ccccc1O"
APE14, OAP14 = "C=C[14CH2]Oc1ccccc1", "[14CH2]=CCc1ccccc1O"
AVE, PENTENAL, HEXADIENE = "C=CCOC=C", "C=CCCC=O", "C=CCCC=C"
HDOL, HDO_K, ENOLATE, ENOL, HEXENAL = "C=CC(O)CC=C", "C=CC([O-])CC=C", stereo("[O-][]C=C[]CCC=C", [], ["E"]), stereo("O[]C=C[]CCC=C", [], ["E"]), "O=CCCCC=C"
CHORISMATE = stereo("[O-]C(=O)C1=C[C{}H](OC(=C)C(=O)[O-])[C{}H](O)C=C1", ["R", "R"])   # the ether carbon is allylic to the C1=C2 bearing the carboxylate, so the [3,3] shift gives prephenate (checked with an RDKit [3,3] transform, Dec 2026)
PREPHENATE = "[O-]C(=O)C(=O)CC1(C(=O)[O-])C=CC(O)C=C1"
PHPYR, PHE = "[O-]C(=O)C(=O)Cc1ccccc1", stereo("[NH3+][C{}H](Cc1ccccc1)C(=O)[O-]", ["S"])
DHC = "CC(C)CCC[C@@H](C)[C@H]1CC[C@H]2C3=CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C"            # ChEMBL CHEMBL1797131
ERGOSTEROL = "CC(C)[C@@H](C)/C=C/[C@@H](C)[C@H]1CC[C@H]2C3=CC=C4C[C@@H](O)CC[C@]4(C)[C@H]3CC[C@]12C"   # CHEMBL1232562
D3 = "C=C1CC[C@H](O)C/C1=C/C=C1\\CCC[C@]2(C)[C@@H]([C@H](C)CCCC(C)C)CC[C@@H]12"                    # CHEMBL1042
D2 = "C=C1CC[C@H](O)C/C1=C/C=C1\\CCC[C@]2(C)[C@@H]([C@H](C)/C=C/[C@H](C)C(C)C)CC[C@@H]12"          # CHEMBL1536
# previtamin D3: (6Z)-9,10-secocholesta-5(10),6,8-trien-3beta-ol; C/D rings and side chain as in cholecalciferol
CD = "CCC[C@]2(C)[C@@H]([C@H](C)CCCC(C)C)CC[C@@H]12"   # C/D rings and side chain, written exactly as in cholecalciferol's SMILES
assert CD in D3
PRE = stereo("CC1=C(C[C{}H](O)CC1)[]C=C[]C1=" + CD, ["S", "R", "R", "R", "R"], ["Z"])
# 3S as in cholecalciferol and 7-dehydrocholesterol (same priorities: C4 > C2). C14 reads R here and S in
# cholecalciferol only because its neighbor C8 is in a C=C here; its spatial tag is cholecalciferol's.

# ================================================================ page 1: 30.1-30.4
P1 = {"steps": {}, "rx": {}, "bank": {}}
P1["steps"]["electro"] = {"title": "Electrocyclic reactions and their stereochemistry (Figures 30.4 and 30.5)", "note": "Sections 30.2 and 30.3. cis rings are the meso (R,S) isomers; a trans product is the racemate, one enantiomer shown. Every E/Z and R/S checked with RDKit.", "steps": [
    {"d": [M(HEXATRIENE, "1,3,5-hexatriene"), "heat ⇌", M(CHD, "1,3-cyclohexadiene")], "t": "<b>1.</b> One π bond breaks, the other π bonds move, a new σ bond forms between the ends. For a triene, the equilibrium favors the ring."},
    {"d": [M(BUTADIENE, "1,3-butadiene"), "heat ⇌", M(CYCLOBUTENE, "cyclobutene")], "t": "<b>2.</b> For a diene the strained four-membered ring loses: the equilibrium favors the open diene, so the reaction is seen as a ring-opening."},
    {"d": [M(OCT_EZE, "(2E,4Z,6E)-2,4,6-octatriene"), "heat, disrotatory →", M(CHD_CIS, "cis-5,6-dimethyl-1,3-cyclohexadiene")], "t": "<b>3. Three electron pairs, thermal: disrotatory.</b> The ends turn in opposite directions, so the two outward methyls end up on the same face."},
    {"d": [M(OCT_EZZ, "(2E,4Z,6Z)-2,4,6-octatriene"), "heat, disrotatory →", M(CHD_TRANS, "trans-5,6-dimethyl-1,3-cyclohexadiene")], "t": "<b>4.</b> Same motion, but one methyl starts pointing inward, so the methyls end on opposite faces."},
    {"d": [M(OCT_EZE, "(2E,4Z,6E)-2,4,6-octatriene"), "hν, conrotatory →", M(CHD_TRANS, "trans-5,6-dimethyl-1,3-cyclohexadiene")], "t": "<b>5. Light reverses it.</b> In the excited state the HOMO is ψ₄*, whose end lobes are the other way round: conrotatory, trans product."},
    {"d": [M(CB_CIS, "cis-3,4-dimethylcyclobutene"), "heat, conrotatory →", M(HEX_EZ, "(2E,4Z)-2,4-hexadiene")], "t": "<b>6. Two electron pairs, thermal: conrotatory.</b> Both ends turn the same way: one methyl rotates outward, the other inward."},
    {"d": [M(CB_TRANS, "trans-3,4-dimethylcyclobutene"), "heat, conrotatory →", M(HEX_EE, "(2E,4E)-2,4-hexadiene")], "t": "<b>7.</b> From the trans isomer both methyls rotate outward."},
    {"d": [M(HEX_EE, "(2E,4E)-2,4-hexadiene"), "hν, disrotatory →", M(CB_CIS, "cis-3,4-dimethylcyclobutene")], "t": "<b>8.</b> Photochemically a diene closes disrotatory: thermal and photochemical reactions always go with opposite stereochemistry (Table 30.1)."}]}
P1["rx"]["electro"] = {"title": "Electrocyclic reactions: which product?", "q": "What forms from", "note": "Sections 30.2–30.4. Count the electron pairs, then apply thermal or photochemical.", "cases": [
    case("(2E,4Z,6E)-2,4,6-octatriene, heat", [M(OCT_EZE, "(2E,4Z,6E)-2,4,6-octatriene")], "heat", [M(CHD_CIS, "cis-5,6-dimethyl-1,3-cyclohexadiene")], "Three pairs, thermal: disrotatory.", alt=["trans-5,6-dimethyl-1,3-cyclohexadiene"]),
    case("(2E,4Z,6E)-2,4,6-octatriene, light", [M(OCT_EZE, "(2E,4Z,6E)-2,4,6-octatriene")], "hν", [M(CHD_TRANS, "trans-5,6-dimethyl-1,3-cyclohexadiene")], "Three pairs, photochemical: conrotatory.", alt=["cis-5,6-dimethyl-1,3-cyclohexadiene"]),
    case("(2E,4Z,6Z)-2,4,6-octatriene, heat", [M(OCT_EZZ, "(2E,4Z,6Z)-2,4,6-octatriene")], "heat", [M(CHD_TRANS, "trans-5,6-dimethyl-1,3-cyclohexadiene")], "Disrotatory with one methyl inward.", alt=["cis-5,6-dimethyl-1,3-cyclohexadiene"]),
    case("cis-3,4-dimethylcyclobutene, heat", [M(CB_CIS, "cis-3,4-dimethylcyclobutene")], "heat", [M(HEX_EZ, "(2E,4Z)-2,4-hexadiene")], "Two pairs, thermal: conrotatory.", alt=["(2E,4E)-2,4-hexadiene"]),
    case("trans-3,4-dimethylcyclobutene, heat", [M(CB_TRANS, "trans-3,4-dimethylcyclobutene")], "heat", [M(HEX_EE, "(2E,4E)-2,4-hexadiene")], "Conrotatory, both methyls outward.", alt=["(2E,4Z)-2,4-hexadiene"]),
    case("(2E,4E)-2,4-hexadiene, light", [M(HEX_EE, "(2E,4E)-2,4-hexadiene")], "hν", [M(CB_CIS, "cis-3,4-dimethylcyclobutene")], "Two pairs, photochemical: disrotatory.", alt=["trans-3,4-dimethylcyclobutene"])]}
P1["bank"]["orbitals"] = [
    ["A pericyclic reaction is one that goes:", ["in one concerted step through a cyclic transition state", "through a carbocation", "through a radical chain", "in two steps"], 0, "Chapter 30 introduction."],
    ["1,3-Butadiene has how many π molecular orbitals?", ["4", "2", "3", "6"], 0, "One per p orbital."],
    ["In ground-state 1,3,5-hexatriene, the HOMO is:", ["ψ₃", "ψ₄*", "ψ₂", "ψ₁"], 0, "Three bonding MOs are filled."],
    ["In excited-state 1,3,5-hexatriene, the HOMO is:", ["ψ₄*", "ψ₃", "ψ₅*", "ψ₂"], 0, "One electron promoted from ψ₃."],
    ["The frontier orbitals are the:", ["HOMO and LUMO", "lowest two MOs", "σ and σ*", "bonding MOs"], 0, "Fukui's simplification."],
    ["More nodes between nuclei means a π MO is:", ["higher in energy", "lower in energy", "more bonding", "unchanged"], 0, "Section 30.1."],
    ["When the ends rotate in opposite directions, the motion is:", ["disrotatory", "conrotatory", "suprafacial", "antarafacial"], 0, "Section 30.2."],
    ["Thermal electrocyclic reactions with an even number of electron pairs are:", ["conrotatory", "disrotatory", "forbidden", "photochemical only"], 0, "Table 30.1."],
    ["A thermal 6π electrocyclic ring closure is:", ["disrotatory", "conrotatory", "antarafacial", "not possible"], 0, "Three pairs, odd."],
    ["The diene ⇌ cyclobutene equilibrium favors:", ["the open diene", "cyclobutene", "neither", "the transition state"], 0, "Ring strain."],
    ["Thermal ring-opening of cis-3,4-dimethylcyclobutene gives:", ["(2E,4Z)-2,4-hexadiene", "(2E,4E)-2,4-hexadiene", "(2Z,4Z)-2,4-hexadiene", "cyclohexene"], 0, "Conrotatory."],
    ["Thermal and photochemical electrocyclic reactions go with:", ["opposite stereochemistry", "the same stereochemistry", "no stereochemistry", "random stereochemistry"], 0, "The HOMO changes."]]

# ================================================================ page 2: 30.5-30.6
P2 = {"steps": {}, "rx": {}, "bank": {}}
P2["steps"]["cyclo"] = {"title": "Cycloadditions (Sections 30.5 and 30.6)", "note": "Diels–Alder products: cis (meso, R,S) and trans (racemate, one enantiomer shown), checked with RDKit. The photoadduct's ring-fusion stereochemistry is not shown.", "steps": [
    {"d": [M(BUTADIENE, "1,3-butadiene"), PLUS, M(MALEATE, "diethyl maleate (cis)"), "→", M(DA_CIS, "cis product only")], "t": "<b>1. [4 + 2], thermal.</b> The Diels–Alder reaction is stereospecific: a cis dienophile gives the cis-disubstituted cyclohexene."},
    {"d": [M(BUTADIENE, "1,3-butadiene"), PLUS, M(FUMARATE, "diethyl fumarate (trans)"), "→", M(DA_TRANS, "trans product only")], "t": "<b>2.</b> A trans dienophile gives only the trans product. Three electron pairs, thermal: suprafacial on both components."},
    {"d": [M("C=C", "ethylene"), PLUS, M("C=C", "ethylene"), "heat → no reaction"], "t": "<b>3. [2 + 2], thermal: no reaction.</b> Ground-state HOMO + LUMO would need an antarafacial approach, too strained to happen."},
    {"d": [M("C=C", "an alkene"), PLUS, M("C=C", "an alkene"), "hν →", M("C1CCC1", "a cyclobutane")], "t": "<b>4. [2 + 2], photochemical.</b> Light puts an electron in ψ₂*, which becomes the HOMO; its lobes match the other alkene's LUMO suprafacially."},
    {"d": [M(ENONE, "2-cyclohexenone"), PLUS, M(ISOBUTENE, "2-methylpropene"), "hν →", M(PHOTO, "7,7-dimethylbicyclo[4.2.0]octan-2-one (40%)")], "t": "<b>5.</b> α,β-Unsaturated carbonyl compounds work especially well: one of the best ways to make a cyclobutane ring."}]}
P2["rx"]["cyclo"] = {"title": "Cycloadditions: what forms?", "q": "What forms from", "note": "Sections 30.5 and 30.6.", "cases": [
    case("butadiene + diethyl maleate", [M(BUTADIENE, "1,3-butadiene"), PLUS, M(MALEATE, "diethyl maleate")], "room temperature", [M(DA_CIS, "cis-diester")], "Suprafacial and stereospecific: cis stays cis.", alt=["trans-diester"]),
    case("butadiene + diethyl fumarate", [M(BUTADIENE, "1,3-butadiene"), PLUS, M(FUMARATE, "diethyl fumarate")], "room temperature", [M(DA_TRANS, "trans-diester")], "Trans stays trans.", alt=["cis-diester"]),
    case("two alkenes, heat", [M("C=C", "an alkene"), PLUS, M("C=C", "an alkene")], "heat", ["no reaction"], "Thermal [2 + 2] would have to be antarafacial.", alt=["cyclobutane"], drill="two alkenes (drawn as ethylene)"),
    case("two alkenes, light", [M("C=C", "an alkene"), PLUS, M("C=C", "an alkene")], "hν", [M("C1CCC1", "cyclobutane")], "Photochemical [2 + 2] is suprafacial. (Ethylene itself barely absorbs usable UV; it stands in for an alkene that does.)", alt=["no reaction"], drill="two alkenes (drawn as ethylene)"),
    case("2-cyclohexenone + 2-methylpropene", [M(ENONE, "2-cyclohexenone"), PLUS, M(ISOBUTENE, "2-methylpropene")], "hν", [M(PHOTO, "7,7-dimethylbicyclo[4.2.0]octan-2-one")], "A fused cyclobutane, 40%.", alt=["a Diels–Alder adduct"])]}
P2["bank"]["cyclo"] = [
    ["A cycloaddition joins two unsaturated molecules to give:", ["a cyclic product", "two radicals", "an acyclic dimer", "a carbocation"], 0, "Section 30.5."],
    ["The Diels–Alder reaction is a:", ["[4 + 2] cycloaddition", "[2 + 2] cycloaddition", "[3,3] rearrangement", "electrocyclic reaction"], 0, "Four π + two π electrons."],
    ["Butadiene + diethyl maleate gives the diester:", ["cis only", "trans only", "as a cis/trans mixture", "no product"], 0, "Stereospecific."],
    ["A thermal [2 + 2] cycloaddition of two alkenes:", ["is not observed", "goes easily", "needs a catalyst only", "gives cyclohexene"], 0, "Antarafacial is too strained."],
    ["Suprafacial means bonding on:", ["the same face of each component", "opposite faces of both", "the same face of one and opposite faces of the other", "no face"], 0, "Section 30.5."],
    ["An antarafacial cycloaddition needs:", ["a twist in one π system", "light", "a metal", "a radical"], 0, "Figure 30.9."],
    ["Frontier orbital theory pairs the:", ["HOMO of one reactant with the LUMO of the other", "two HOMOs", "two LUMOs", "σ orbitals"], 0, "Section 30.6."],
    ["Thermal reactions with an odd number of electron pairs are:", ["suprafacial", "antarafacial", "conrotatory", "forbidden"], 0, "Table 30.2."],
    ["Light lets two alkenes react because the excited-state HOMO is:", ["ψ₂*", "ψ₁", "σ*", "the LUMO of the other"], 0, "Section 30.6."],
    ["A good way to make a cyclobutane is the photochemical [2 + 2] of an alkene with:", ["an α,β-unsaturated ketone", "an alkane", "an alcohol", "water"], 0, "Section 30.6."]]

# ================================================================ page 3: 30.7-30.9, Chemistry Matters
P3 = {"steps": {}, "rx": {}, "bank": {}}
P3["steps"]["shift"] = {"title": "[1,5] hydrogen shifts (Section 30.8)", "note": "Deuterium drawn as ²H; the 3Z double bond checked with RDKit.", "steps": [
    {"d": [M(MECP5, "5-methyl-1,3-cyclopentadiene"), "[1,5] H →", M(MECP1, "1-methyl-1,3-cyclopentadiene"), "[1,5] H →", M(MECP2, "2-methyl-1,3-cyclopentadiene")], "t": "<b>1.</b> At room temperature a hydrogen walks around the ring, giving a mixture of the three isomers. Three electron pairs (two π, one σ), thermal: suprafacial."},
    {"d": [M(PD3, "5,5,5-trideuterio-(3Z)-1,3-pentadiene"), "heat →", M(PD3_SHIFT, "D moved from C5 to C1")], "t": "<b>2.</b> Heating scrambles deuterium between C1 and C5, the same suprafacial [1,5] shift. A thermal [1,3] H shift would have to be antarafacial and is unknown."}]}
P3["steps"]["claisen"] = {"title": "Claisen and Cope rearrangements (Figures 30.14 and 30.15)", "note": "¹⁴C shown as the isotope label. All [3,3]: three electron pairs, suprafacial, a six-membered cyclic transition state.", "steps": [
    {"d": [M(APE, "allyl phenyl ether"), "heat →", M(DIENONE, "6-allyl-2,4-cyclohexadienone"), "→", M(OAP, "o-allylphenol")], "t": "<b>1. Claisen.</b> C–O breaks and C–C forms at the same time; the dienone intermediate then tautomerizes to the aromatic phenol."},
    {"d": [M(APE14, "¹⁴C on the ether carbon"), "→", M(OAP14, "¹⁴C on the terminal vinylic carbon")], "t": "<b>2. The evidence:</b> the allyl group is transposed. The labeled carbon ends up at the far end, exactly as the cyclic mechanism requires."},
    {"d": [M(AVE, "allyl vinyl ether"), "heat →", M(PENTENAL, "4-pentenal")], "t": "<b>3.</b> An allyl vinyl ether gives a γ,δ-unsaturated carbonyl compound."},
    {"d": [M(HEXADIENE, "a 1,5-hexadiene"), "heat ⇌", M(HEXADIENE, "an isomeric 1,5-hexadiene")], "t": "<b>4. Cope.</b> The all-carbon version: C3–C4 breaks, C1–C6 forms. In 1,5-hexadiene itself product and reactant are the same molecule, with the atoms renumbered."},
    {"d": [M(HDOL, "1,5-hexadien-3-ol"), "KH →", M(HDO_K, "alkoxide"), "Cope →", M(ENOLATE, "enolate"), "H₃O⁺ →", M(ENOL, "enol"), "→", M(HEXENAL, "5-hexenal")], "t": "<b>5. Oxy-Cope.</b> The alkoxide speeds the rearrangement; protonation gives an enol, which tautomerizes to the aldehyde."}]}
P3["steps"]["bio"] = {"title": "Pericyclic reactions in living things", "note": "Chorismate (3R,4R) and L-phenylalanine checked with RDKit; prephenate drawn without its ring stereochemistry. Vitamin D structures from ChEMBL; previtamin D₃'s 6Z bond and its centers checked against cholecalciferol.", "steps": [
    {"d": [M(CHORISMATE, "chorismate"), "Claisen →", M(PREPHENATE, "prephenate"), "− CO₂, − H₂O →", M(PHPYR, "phenylpyruvate"), "reductive amination →", M(PHE, "phenylalanine")], "t": "<b>1. Phenylalanine in bacteria (Figure 30.16).</b> The key step is a Claisen rearrangement of chorismate's allyl vinyl ether unit; reductive amination is the reverse of transamination (Section 29.9)."},
    {"d": [M(DHC, "7-dehydrocholesterol"), "UVB, 295–300 nm →", M(PRE, "previtamin D₃"), "[1,7] H, heat →", M(D3, "cholecalciferol (vitamin D₃)")], "t": "<b>2. Vitamin D (Chemistry Matters).</b> Light opens ring B, a cyclohexadiene, to a hexatriene (an electrocyclic ring-opening); a thermal [1,7] H shift then gives the vitamin in the skin."},
    {"d": [M(ERGOSTEROL, "ergosterol"), "UVB, then [1,7] H →", M(D2, "ergocalciferol (vitamin D₂)")], "t": "<b>3.</b> The same two steps from ergosterol, a sterol of fungi such as mushrooms, give vitamin D₂ (ergocalciferol, which the textbook says comes from some vegetables). The liver and kidney later add two –OH groups to make the active forms."}]}
P3["rx"]["sig"] = {"title": "Sigmatropic rearrangements: what forms?", "q": "What forms from", "note": "Sections 30.7 and 30.8.", "cases": [
    case("allyl phenyl ether, heat", [M(APE, "allyl phenyl ether")], "heat (Claisen)", [M(OAP, "o-allylphenol")], "Through 6-allyl-2,4-cyclohexadienone.", alt=["p-allylphenol"]),
    case("allyl vinyl ether, heat", [M(AVE, "allyl vinyl ether")], "heat (Claisen)", [M(PENTENAL, "4-pentenal")], "A γ,δ-unsaturated aldehyde.", alt=["2-pentenal"]),
    case("1,5-hexadien-3-ol, KH then H₃O⁺", [M(HDOL, "1,5-hexadien-3-ol")], "KH; then H₃O⁺ (oxy-Cope)", [M(HEXENAL, "5-hexenal")], "Cope of the alkoxide, then enol → aldehyde.", alt=["1,5-hexadien-3-one"]),
    case("5-methyl-1,3-cyclopentadiene, room temperature", [M(MECP5, "5-methyl-1,3-cyclopentadiene")], "25 °C", [M(MECP1, "1-methyl-1,3-cyclopentadiene"), PLUS, M(MECP2, "2-methyl-1,3-cyclopentadiene")], "Suprafacial [1,5] H shifts.", alt=["methylenecyclopentane"]),
    case("chorismate (enzyme)", [M(CHORISMATE, "chorismate")], "chorismate mutase", [M(PREPHENATE, "prephenate")], "A biological Claisen rearrangement.", alt=["phenylalanine directly"], drill="chorismate"),
    case("7-dehydrocholesterol in sunlit skin", [M(DHC, "7-dehydrocholesterol")], "UVB, then warmth", [M(D3, "cholecalciferol")], "Electrocyclic opening, then [1,7] H shift.", alt=["cholesterol"])]}
P3["bank"]["sig"] = [
    ["In a sigmatropic rearrangement, a σ-bonded group:", ["migrates across a π system", "adds to an alkene", "is eliminated", "is oxidized"], 0, "Section 30.7."],
    ["A [1,5] H shift involves how many electron pairs?", ["3", "2", "5", "1"], 0, "Two π bonds and one σ bond."],
    ["A thermal [1,5] H shift is:", ["suprafacial", "antarafacial", "conrotatory", "unknown"], 0, "Odd number of pairs."],
    ["Thermal [1,3] H shifts are:", ["unknown; they would have to be antarafacial", "very fast", "suprafacial", "photochemical only and common"], 0, "Section 30.8."],
    ["The Claisen rearrangement of allyl phenyl ether gives:", ["o-allylphenol", "allyl alcohol + phenol", "p-allylphenol", "allylbenzene"], 0, "Then tautomerization."],
    ["The ¹⁴C label on the allyl ether carbon ends up:", ["on the terminal vinylic carbon", "on the ring", "on the same carbon", "lost as CO₂"], 0, "Transposition of the allyl group."],
    ["A Cope rearrangement converts a 1,5-hexadiene into:", ["an isomeric 1,5-hexadiene", "a cyclohexene", "a 1,3-diene", "benzene"], 0, "A [3,3] shift."],
    ["In the oxy-Cope, KH first:", ["deprotonates the –OH", "reduces the alkene", "adds hydride to C=C", "makes a radical"], 0, "An alkoxide."],
    ["Chorismate → prephenate is a:", ["Claisen rearrangement", "Cope rearrangement", "Diels–Alder reaction", "[1,5] H shift"], 0, "Phenylalanine biosynthesis."],
    ["Vitamin D₃ forms from 7-dehydrocholesterol by an electrocyclic ring-opening and then a:", ["[1,7] H shift", "[3,3] shift", "Diels–Alder", "[2 + 2]"], 0, "Chemistry Matters."],
    ["Which step of vitamin D synthesis needs light?", ["only the ring-opening", "only the H shift", "both", "neither"], 0, "UVB, 295–300 nm."],
    ["“The Electrons Circle Around”: thermal + even number of pairs gives:", ["conrotatory or antarafacial", "disrotatory or suprafacial", "no reaction", "racemization"], 0, "Section 30.9."],
    ["Photochemical + odd number of pairs gives:", ["conrotatory or antarafacial", "disrotatory or suprafacial", "no change in stereochemistry", "radicals"], 0, "Two changes cancel."]]

for name, data in (("learn-30-orbitals", P1), ("learn-30-cycloadditions", P2), ("learn-30-sigmatropic", P3)):
    d = os.path.join(HERE, name, "source"); os.makedirs(d, exist_ok=True)
    json.dump(data, open(os.path.join(d, "structures.json"), "w"), ensure_ascii=False)
    print(name, round(os.path.getsize(os.path.join(d, "structures.json")) / 1024), "KB")
print("previtamin D3", PRE, labels(PRE)); print("chorismate", CHORISMATE)
