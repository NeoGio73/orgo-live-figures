"""Structures and tool data for the three Chapter 25 section pages (RDKit).

Writes learn-25-stereo (25.1-25.4), learn-25-rings (25.5-25.6) and learn-25-di (25.7-25.10)
structures.json. Fischer and Haworth projections come from tools/sugarsvg.py, which decides every
left/right and up/down from a 3D model of the molecule; ring sugars use PubChem's SMILES, open chains
are built from their Fischer pattern and were checked against PubChem. Reactions, conditions, yields,
percentages and rotations are the textbook's unless a note says an example was chosen only to show a rule.
Run: python3 learn_structures.py
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tools"))
from molsvg import entry
from sugarsvg import fischer, haworth, chain_smiles

_c = {}
def M(smi, name, hl=None):
    k = ("m", smi, name, tuple(hl or ()))
    if k not in _c: _c[k] = entry(smi, name, hl=hl)
    return _c[k]
def F(smi, name):
    k = ("f", smi, name)
    if k not in _c: _c[k] = fischer(smi, name)
    return _c[k]
def H(smi, name, **kw):
    k = ("h", smi, name, tuple(sorted(kw.items())))
    if k not in _c: _c[k] = haworth(smi, name, **kw)
    return _c[k]
def AL(pattern, name, **kw): return F(chain_smiles(pattern, **kw), name)
def KE(pattern, name): return F(chain_smiles(pattern, top="OCC(=O)"), name)
def case(label, react, cond, prods, why, alt=None):
    c = {"label": label, "react": react, "cond": cond, "prods": prods, "why": why}
    if alt: c["alt"] = alt
    return c
PLUS = "+"

# ring sugars (PubChem SMILES)
A_GLC = "C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)O)O)O)O)O"
B_GLC = "C([C@@H]1[C@H]([C@@H]([C@H]([C@@H](O1)O)O)O)O)O"
B_FRUP = "C1[C@H]([C@H]([C@@H]([C@](O1)(CO)O)O)O)O"
B_FRUF = "C([C@@H]1[C@H]([C@@H]([C@](O1)(CO)O)O)O)O"
B_RIBF = "C([C@@H]1[C@H]([C@H]([C@@H](O1)O)O)O)O"
ME_A_GLC = "CO[C@@H]1[C@@H]([C@H]([C@@H]([C@H](O1)CO)O)O)O"
ME_B_GLC = "CO[C@H]1[C@@H]([C@H]([C@@H]([C@H](O1)CO)O)O)O"
PENTAAC = "CC(=O)OC[C@@H]1[C@H]([C@@H]([C@H]([C@@H](O1)OC(=O)C)OC(=O)C)OC(=O)C)OC(=O)C"
ACBR = "CC(=O)OC[C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)Br)OC(=O)C)OC(=O)C)OC(=O)C"
PERME = "COC[C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)OC)OC)OC)OC"
METHYLARBUTIN = "COc1ccc(cc1)O[C@H]2[C@@H]([C@H]([C@@H]([C@H](O2)CO)O)O)O"
MAN_B = "C([C@@H]1[C@H]([C@@H]([C@@H]([C@@H](O1)O)O)O)O)O"
GAL_B = "C([C@@H]1[C@@H]([C@@H]([C@H]([C@@H](O1)O)O)O)O)O"

GLC = chain_smiles("RLRR"); FRU = chain_smiles("LRR", top="OCC(=O)")
D_GLC_F = F(GLC, "D-glucose"); D_FRU_F = F(FRU, "D-fructose")

# ================================================================ page 1: 25.1-25.4
P1 = {"names": {}, "bars": {}, "steps": {}, "bank": {}}
P1["names"]["classify"] = {"title": "Classify the monosaccharide", "note": "Section 25.1: aldo- or keto-, plus the number of carbons. Structures from the section and Problem 25-1.", "items": [
    {"mol": F(GLC, ""), "name": "aldohexose", "why": "Glucose: an aldehyde (C1) and six carbons."},
    {"mol": F(FRU, ""), "name": "ketohexose", "why": "Fructose: a ketone at C2 and six carbons."},
    {"mol": AL("RRR", ""), "name": "aldopentose", "why": "Ribose: an aldehyde and five carbons."},
    {"mol": F(chain_smiles("LRRR", top="OCC(=O)"), ""), "name": "ketoheptose", "why": "Sedoheptulose: a ketone at C2 and seven carbons."},
    {"mol": AL("LR", ""), "name": "aldotetrose", "why": "D-Threose (Problem 25-1): an aldehyde and four carbons."},
    {"mol": F(chain_smiles("RR", top="OCC(=O)"), ""), "name": "ketopentose", "why": "D-Ribulose (Problem 25-1): a ketone and five carbons."},
    {"mol": AL("R", ""), "name": "aldotriose", "why": "Glyceraldehyde, the simplest aldose: three carbons."}]}
ALDOSES = [("RR", "D-erythrose"), ("LR", "D-threose"), ("RRR", "D-ribose"), ("LRR", "D-arabinose"), ("RLR", "D-xylose"), ("LLR", "D-lyxose"),
           ("RRRR", "D-allose"), ("LRRR", "D-altrose"), ("RLRR", "D-glucose"), ("LLRR", "D-mannose"),
           ("RRLR", "D-gulose"), ("LRLR", "D-idose"), ("RLLR", "D-galactose"), ("LLLR", "D-talose")]
P1["names"]["aldoses"] = {"title": "Name that D-aldose (Figure 25.4)", "note": "Fischer projections of the D-aldoses, drawn from each sugar's structure. Use the mnemonics: \"All altruists gladly make gum in gallon tanks\" and \"RIBs ARe eXtra Lean.\"",
    "items": [{"mol": AL(p, ""), "name": n, "why": f"C2 down to C{len(p) + 1}: " + ", ".join("right" if c == "R" else "left" for c in p) + "."} for p, n in ALDOSES]}
P1["bars"]["count"] = {"title": "How many aldoses? 2ⁿ stereoisomers for n chirality centers", "unit": "", "keyA": "number of stereoisomers", "keyB": "",
    "rows": [["aldotriose (1 center)", 2, "", 0], ["aldotetroses (2)", 4, "", 0], ["aldopentoses (3)", 8, "", 0], ["aldohexoses (4)", 16, "", 0]],
    "text": "Half of each set are D sugars and half are their L enantiomers: 2 D-aldotetroses, 4 D-aldopentoses and 8 D-aldohexoses.",
    "note": "Section 25.4."}
P1["steps"]["rules"] = {"title": "Fischer projections, step by step (Figure 25.2 and Worked Example 25.1)", "note": "Section 25.2. Projections drawn from each molecule's 3D structure.", "steps": [
    {"d": [AL("R", "(R)-glyceraldehyde")], "t": "<b>1. The convention.</b> At each crossing, the horizontal bonds come out of the page toward you and the vertical bonds go back into it."},
    {"d": ["Rotate 180° on the page → same molecule (still <i>R</i>)"], "t": "<b>2. Allowed:</b> a 180° rotation keeps the in and out bonds in and out."},
    {"d": ["Rotate 90° → the enantiomer (<i>S</i>)"], "t": "<b>3. Not allowed:</b> a 90° rotation swaps the bonds going in with those coming out, so the drawing now shows the other enantiomer."},
    {"d": ["Hold one group still and turn the other three → same molecule"], "t": "<b>4. Allowed:</b> rotating three groups around the one held still is only a rotation about a single bond."},
    {"d": [F("C[C@@H](C(=O)O)N", "L-alanine")], "t": "<b>5. Assign <i>R</i> or <i>S</i> (Worked Example 25.1).</b> Rank: –NH₂ > –CO₂H > –CH₃ > –H. Hold –CH₃ still and turn the other three to bring –H to the top (pointing away). 1 → 2 → 3 then runs counterclockwise: <i>S</i>."}]}
P1["steps"]["dl"] = {"title": "D and L sugars (Figure 25.3 and Worked Example 25.2)", "note": "Section 25.3. D/L says nothing about the sign of rotation, and nothing about the other chirality centers.", "steps": [
    {"d": [AL("R", "D-glyceraldehyde"), AL("L", "L-glyceraldehyde")], "t": "<b>1.</b> (<i>R</i>)-(+)-Glyceraldehyde is D-glyceraldehyde; its enantiomer, (<i>S</i>)-(–)-glyceraldehyde, is L."},
    {"d": [AL("RRR", "D-ribose"), D_GLC_F, D_FRU_F], "t": "<b>2.</b> A D sugar has the –OH of its lowest chirality center (the one farthest from the carbonyl) on the right, like D-glyceraldehyde. Most natural sugars are D."},
    {"d": [D_GLC_F, AL("LRLL", "L-glucose")], "t": "<b>3.</b> L-Glucose is the mirror image of D-glucose: every center is inverted, not just the bottom one. L-Glucose does not occur naturally."},
    {"d": [D_FRU_F, F(chain_smiles("RLL", top="OCC(=O)"), "L-fructose")], "t": "<b>4. Worked Example 25.2:</b> to draw L-fructose, reverse the configuration at every chirality center of D-fructose."}]}
P1["steps"]["fieser"] = {"title": "Fieser's procedure for the eight D-aldohexoses", "note": "Section 25.4 and Figure 25.4. Projections drawn from each sugar's structure.", "steps": [
    {"d": ["CHO on top, CH₂OH at the bottom, eight times"], "t": "<b>1.</b> Draw eight Fischer projections."},
    {"d": ["C5: right ×8"], "t": "<b>2.</b> All D sugars: the C5 –OH goes right in all eight."},
    {"d": ["C4: R R R R L L L L"], "t": "<b>3.</b> At C4, four right, then four left."},
    {"d": ["C3: R R L L R R L L"], "t": "<b>4.</b> At C3, two right, two left."},
    {"d": ["C2: R L R L R L R L"], "t": "<b>5.</b> At C2, alternate right and left."},
    {"d": [AL(p, n) for p, n in ALDOSES[6:10]], "t": "<b>6.</b> Name them: <i>All altruists gladly make…</i> allose, altrose, glucose, mannose."},
    {"d": [AL(p, n) for p, n in ALDOSES[10:]], "t": "<b>7.</b> …<i>gum in gallon tanks:</i> gulose, idose, galactose, talose. Only D-glucose and D-galactose are widely distributed in nature."}]}
P1["bank"]["stereo"] = [
    ["Glucose is an:", ["aldohexose", "ketohexose", "aldopentose", "ketopentose"], 0, "Section 25.1."],
    ["Simple sugars that can't be hydrolyzed to smaller sugars are:", ["monosaccharides", "disaccharides", "polysaccharides", "glycosides"], 0, "Section 25.1."],
    ["In a Fischer projection, the horizontal bonds:", ["point toward the viewer", "point away from the viewer", "lie in the page", "are always to H"], 0, "Section 25.2."],
    ["Rotating a Fischer projection 90° on the page:", ["gives the enantiomer", "gives the same molecule", "gives a diastereomer", "is not possible"], 0, "Section 25.2."],
    ["Rotating a Fischer projection 180° on the page:", ["gives the same molecule", "gives the enantiomer", "gives a diastereomer", "breaks a bond"], 0, "Section 25.2."],
    ["A sugar is D if:", ["the –OH at the chirality center farthest from the carbonyl points right", "it rotates light to the right", "all its –OH groups point right", "C2 is R"], 0, "Section 25.3."],
    ["L-Glucose differs from D-glucose:", ["at every chirality center", "only at C5", "only at C2", "only in its rotation"], 0, "Section 25.3."],
    ["How many aldohexoses are there?", ["16", "8", "4", "32"], 0, "Four chirality centers: 2⁴ (Section 25.4)."],
    ["D-Glucose and D-mannose differ only at:", ["C2", "C3", "C4", "C5"], 0, "Figure 25.4."],
    ["D-Glucose and D-galactose differ only at:", ["C4", "C2", "C3", "C5"], 0, "Figure 25.4."],
    ["The aldopentoses are:", ["ribose, arabinose, xylose and lyxose", "erythrose and threose", "glucose and mannose", "allose and altrose"], 0, "\"RIBs ARe eXtra Lean.\""]]

# ================================================================ page 2: 25.5-25.6
P2 = {"steps": {}, "bars": {}, "rx": {}, "plan": {}, "bank": {}}
P2["steps"]["ring"] = {"title": "From open chain to pyranose: α and β anomers (Figure 25.5)", "note": "Section 25.5. Haworth projections with the ring oxygen at the back right; groups on the right in the Fischer projection point down.", "steps": [
    {"d": [D_GLC_F], "t": "<b>1.</b> D-Glucose's C5 –OH can reach back and add to the C1 aldehyde, as any alcohol adds to an aldehyde, giving a cyclic hemiacetal (Section 19.10)."},
    {"d": [M("O=C[C@H](O)[C@@H](O)[C@H](O)[C@H](O)CO", "open-chain D-glucose"), "⇌", H(A_GLC, "α-D-glucopyranose"), PLUS, H(B_GLC, "β-D-glucopyranose")], "t": "<b>2.</b> The six-membered ring is a <b>pyranose</b>. C1 becomes a new chirality center, the <b>anomeric center</b>, so two <b>anomers</b> form."},
    {"d": [H(A_GLC, "α: C1 –OH down")], "t": "<b>3. α anomer:</b> the C1 –OH is cis to the –OH at the lowest chirality center in the Fischer projection; in the Haworth drawing it points down, trans to the –CH₂OH. In the chair it is axial."},
    {"d": [H(B_GLC, "β: C1 –OH up")], "t": "<b>4. β anomer:</b> the C1 –OH points up, on the same face as the –CH₂OH. In the chair every substituent of β-D-glucopyranose is equatorial: the least crowded of the eight D-aldohexoses."},
    {"d": [H(A_GLC, "α, [α]D +112.2"), "⇌ open chain ⇌", H(B_GLC, "β, [α]D +18.7")], "t": "<b>5. Mutarotation.</b> In water either pure anomer slowly changes to the same 37 : 63 α : β mixture ([α]D +52.6), by opening to the aldehyde and closing again. Acid and base both catalyze it."}]}
P2["bars"]["mutarot"] = {"title": "Mutarotation of glucose", "unit": "", "keyA": "specific rotation [α]D", "keyB": "",
    "rows": [["pure α-D-glucopyranose", 112.2, "", 0, "+112.2"], ["equilibrium mixture (37 : 63)", 52.6, "", 0, "+52.6"], ["pure β-D-glucopyranose", 18.7, "", 0, "+18.7"]],
    "text": "Each pure anomer drifts to the same equilibrium rotation in water. The mixture's +52.6 lies between the two because it is 37% α and 63% β.",
    "note": "Values from Section 25.5."}
P2["bars"]["fructose"] = {"title": "Figure 25.6: D-fructose in water", "unit": "%", "keyA": "percentage at equilibrium", "keyB": "",
    "rows": [["β-pyranose", 68, "", 0], ["β-furanose", 22.4, "", 0], ["α-furanose", 6.2, "", 0], ["α-pyranose", 2.7, "", 0], ["open chain", 0.5, "", 0]],
    "text": "Fructose closes either through C6–OH (six-membered pyranose) or C5–OH (five-membered furanose) onto the C2 ketone. The pyranose forms win, but the furanose forms still make up more than a quarter.",
    "note": "Values from Section 25.5."}
P2["steps"]["fruring"] = {"title": "Pyranose and furanose forms of fructose (Figure 25.6)", "note": "Section 25.5. Haworth projections drawn from each structure.", "steps": [
    {"d": [D_FRU_F], "t": "<b>1.</b> D-Fructose has its carbonyl at C2."},
    {"d": [H(B_FRUP, "β-D-fructopyranose")], "t": "<b>2.</b> The C6 –OH adds to C2: a six-membered pyranose (68% as the β anomer)."},
    {"d": [H(B_FRUF, "β-D-fructofuranose")], "t": "<b>3.</b> The C5 –OH adds to C2: a five-membered <b>furanose</b> (22.4% as the β anomer)."}]}
P2["rx"]["react"] = {"title": "Reactions of monosaccharides", "q": "What forms from", "note": "Reactions, conditions and yields from Section 25.6. Haworth and Fischer projections drawn from each structure.", "cases": [
    case("β-D-glucopyranose + acetic anhydride", [H(B_GLC, "β-D-glucopyranose")], "(CH₃CO)₂O, pyridine, 0 °C", [H(PENTAAC, "penta-O-acetyl-β-D-glucopyranose")], "Every –OH, the anomeric one included, becomes an acetate ester (91%). Esters dissolve in organic solvents and crystallize easily.", alt=["methyl β-D-glucopyranoside"]),
    case("α-D-glucopyranose + iodomethane", [H(A_GLC, "α-D-glucopyranose")], "CH₃I, Ag₂O", [H(PERME, "α-D-glucopyranose pentamethyl ether")], "A Williamson ether synthesis with silver oxide as a mild base (85%); strong bases would degrade the sugar.", alt=["the β pentamethyl ether"]),
    case("β-D-glucopyranose + methanol", [H(B_GLC, "β-D-glucopyranose")], "CH₃OH, HCl", [H(ME_A_GLC, "methyl α-D-glucopyranoside (66%)"), PLUS, H(ME_B_GLC, "methyl β-D-glucopyranoside (33%)")], "The anomeric –OH becomes –OCH₃: an acetal, called a <b>glycoside</b>. Glycosides don't open to the chain, don't mutarotate, and are nonreducing.", alt=["only the β glycoside"]),
    case("tetraacetyl-α-D-glucopyranosyl bromide (Koenigs–Knorr)", [H(ACBR, "tetraacetyl-α-D-glucopyranosyl bromide"), PLUS, M("COc1ccc(O)cc1", "p-methoxyphenol")], "1. Ag₂O  2. NaOH, H₂O (removes the acetates)", [H(METHYLARBUTIN, "methylarbutin (a β-glucoside)")], "The Koenigs–Knorr reaction gives the β-glycoside, here methylarbutin, found in pears; the C2 acetate takes part (Figure 25.7). The acetates are then removed, giving methylarbutin itself.", alt=["the α-glycoside"]),
    case("D-glucose, reduction", [D_GLC_F], "NaBH₄, H₂O", [AL("RLRR", "D-glucitol (D-sorbitol)", top="CO")], "Reduction of the open-chain aldehyde gives an <b>alditol</b>; more chain opens as it is used up.", alt=["D-gluconic acid"]),
    case("D-glucose + bromine water", [D_GLC_F], "Br₂, H₂O, pH 6", [AL("RLRR", "D-gluconic acid", top="C(=O)O")], "Mild oxidation of the aldehyde: an <b>aldonic acid</b>.", alt=["D-glucaric acid"]),
    case("D-glucose + nitric acid", [D_GLC_F], "warm dilute HNO₃", [AL("RLRR", "D-glucaric acid", top="C(=O)O", bottom="C(=O)O")], "Both the aldehyde and the –CH₂OH end are oxidized: an <b>aldaric acid</b>.", alt=["D-gluconic acid"]),
    case("D-glucose, enzymatic oxidation", [D_GLC_F], "enzyme", [AL("RLRR", "D-glucuronic acid", bottom="C(=O)O")], "Only the –CH₂OH end is oxidized, leaving the aldehyde: a <b>uronic acid</b>. No laboratory reagent does this selectively.", alt=["D-glucaric acid"]),
    case("D-arabinose (Kiliani–Fischer)", [AL("LRR", "D-arabinose")], "1. HCN  2. H₂, Pd/BaSO₄, H₃O⁺", [D_GLC_F, PLUS, AL("LLRR", "D-mannose")], "The chain grows by one carbon at the top; the new C2 forms both ways, so two C2 epimers result.", alt=["D-glucose only"]),
    case("D-galactose (Wohl degradation)", [AL("RLLR", "D-galactose")], "1. NH₂OH  2. (CH₃CO)₂O  3. NaOCH₃", [AL("LLR", "D-lyxose")], "The chain loses its top carbon (37%): roughly the reverse of the Kiliani–Fischer synthesis.", alt=["D-arabinose"])]}
P2["steps"]["kk"] = {"title": "Figure 25.7: the Koenigs–Knorr reaction and the neighboring acetate", "note": "Section 25.6. Drawn for methanol as the alcohol; formal charges circled.", "steps": [
    {"d": [H(ACBR, "α-glycosyl bromide")], "t": "<b>1.</b> Bromide leaves from C1 spontaneously (S<sub>N</sub>1-like); silver ion takes it up."},
    {"d": [M("CC1=[O+][C@@H]2[C@@H](OC(C)=O)[C@H](OC(C)=O)[C@@H](COC(C)=O)O[C@@H]2O1", "bridged acetoxonium ion")], "t": "<b>2.</b> The C2 acetate's carbonyl oxygen bonds to C1 from the bottom face, giving a bridged oxonium ion. The bottom face is now blocked."},
    {"d": [H("CO[C@@H]1O[C@H](COC(C)=O)[C@@H](OC(C)=O)[C@H](OC(C)=O)[C@H]1OC(C)=O", "methyl tetra-O-acetyl-β-D-glucopyranoside")], "t": "<b>3.</b> The alcohol attacks C1 from the top face, backside to the bridge (S<sub>N</sub>2), giving the β-glycoside and restoring the C2 acetate. A <b>neighboring-group effect</b>: both α and β bromides give the β product."}]}
P2["steps"]["fruredu"] = {"title": "Figure 25.9: why fructose is a reducing sugar", "note": "Section 25.6. Two base-catalyzed keto–enol tautomerizations.", "steps": [
    {"d": [D_FRU_F], "t": "<b>1.</b> D-Fructose, a ketose, in aqueous NaOH."},
    {"d": [M("OC=C(O)[C@@H](O)[C@H](O)[C@H](O)CO", "enediol")], "t": "<b>2.</b> Loss of a C1 proton and reprotonation on oxygen gives an enediol (C1=C2)."},
    {"d": [D_GLC_F, PLUS, AL("LLRR", "D-mannose")], "t": "<b>3.</b> Tautomerizing back the other way puts the carbonyl at C1, and C2 is set either way: a mixture of D-glucose and D-mannose, aldoses that reduce Tollens' reagent."}]}
P2["plan"]["make"] = {"title": "Choose the route", "q": "Which route makes", "intro": "Two targets from glucose.", "note": "Section 25.6. The ✗ routes were added here to show common mistakes.", "targets": [
    {"label": "a β-glucoside", "mol": H("CO[C@@H]1O[C@H](COC(C)=O)[C@@H](OC(C)=O)[C@H](OC(C)=O)[C@H]1OC(C)=O", "methyl tetra-O-acetyl-β-D-glucopyranoside"), "routes": [
        {"label": "Koenigs–Knorr", "react": [H(PENTAAC, "glucose pentaacetate")], "cond": "1. HBr  2. CH₃OH, Ag₂O", "prods": [H("CO[C@@H]1O[C@H](COC(C)=O)[C@@H](OC(C)=O)[C@H](OC(C)=O)[C@H]1OC(C)=O", "β-glycoside")], "ok": True, "why": "The neighboring acetate blocks the bottom face, so the alcohol comes in from the top: β."},
        {"label": "methanol and acid", "react": [H(B_GLC, "β-D-glucopyranose")], "cond": "CH₃OH, HCl", "prods": [H(ME_A_GLC, "mostly α (66%)")], "ok": False, "why": "Acid-catalyzed glycoside formation equilibrates: 66% α, 33% β."}]},
    {"label": "D-glucaric acid", "mol": AL("RLRR", "D-glucaric acid", top="C(=O)O", bottom="C(=O)O"), "routes": [
        {"label": "warm dilute HNO₃", "react": [D_GLC_F], "cond": "HNO₃, warm", "prods": [AL("RLRR", "D-glucaric acid", top="C(=O)O", bottom="C(=O)O")], "ok": True, "why": "Nitric acid oxidizes both ends."},
        {"label": "bromine water", "react": [D_GLC_F], "cond": "Br₂, H₂O", "prods": [AL("RLRR", "D-gluconic acid", top="C(=O)O")], "ok": False, "why": "Br₂ water oxidizes only the aldehyde: the aldonic acid."}]}]}
P2["bank"]["rings"] = [
    ["Glucose exists in water mainly as a:", ["six-membered cyclic hemiacetal (pyranose)", "open-chain aldehyde", "five-membered furanose", "cyclic acetal"], 0, "Section 25.5."],
    ["Anomers differ in configuration at:", ["the hemiacetal (anomeric) carbon", "C5", "every chirality center", "the lowest chirality center"], 0, "Section 25.5."],
    ["In β-D-glucopyranose, the ring substituents are:", ["all equatorial", "all axial", "alternately axial and equatorial", "equatorial except the anomeric –OH"], 0, "The least crowded D-aldohexose."],
    ["At equilibrium in water, glucose is α : β =", ["37 : 63", "50 : 50", "63 : 37", "1 : 99"], 0, "Section 25.5."],
    ["Mutarotation goes through:", ["the open-chain aldehyde", "a carbocation", "an enol", "a glycoside"], 0, "Ring opening and reclosure."],
    ["The main form of D-fructose in water is:", ["β-pyranose", "β-furanose", "open chain", "α-pyranose"], 0, "Figure 25.6: about 68% β-pyranose."],
    ["Glycosides are:", ["acetals", "hemiacetals", "esters", "ethers only"], 0, "Section 25.6."],
    ["Which is not a reducing sugar?", ["methyl β-D-glucopyranoside", "glucose", "fructose", "maltose"], 0, "Glycosides can't open to an aldehyde."],
    ["Warm dilute HNO₃ converts an aldose to an:", ["aldaric acid", "aldonic acid", "alditol", "uronic acid"], 0, "Both ends oxidized."],
    ["The Kiliani–Fischer synthesis gives:", ["two aldoses one carbon longer, epimeric at C2", "one aldose one carbon shorter", "an alditol", "a ketose"], 0, "D-Arabinose → D-glucose + D-mannose."],
    ["In the Koenigs–Knorr reaction, the C2 acetate:", ["blocks the bottom face, so the β-glycoside forms", "leaves", "is oxidized", "makes the α-glycoside"], 0, "Figure 25.7."]]

# ================================================================ page 3: 25.7-25.10
P3 = {"names": {}, "bars": {}, "rx": {}, "steps": {}, "bank": {}}
P3["names"]["essential"] = {"title": "The eight essential monosaccharides (Figure 25.10)", "note": "Section 25.7. Haworth projections (pyranose forms) drawn from each structure; neuraminic acid drawn as a skeletal structure.", "items": [
    {"mol": H("C[C@H]1[C@H]([C@H]([C@@H]([C@@H](O1)O)O)O)O", ""), "name": "L-fucose", "why": "6-Deoxy-L-galactose: an L sugar, with –CH₃ in place of –CH₂OH."},
    {"mol": H(GAL_B, ""), "name": "D-galactose", "why": "The C4 epimer of glucose: C4 –OH up."},
    {"mol": H(B_GLC, ""), "name": "D-glucose", "why": "The body's main energy source; β form, all equatorial."},
    {"mol": H(MAN_B, ""), "name": "D-mannose", "why": "The C2 epimer of glucose: C2 –OH up."},
    {"mol": H("CC(=O)N[C@@H]1[C@H]([C@@H]([C@H](O[C@H]1O)CO)O)O", ""), "name": "N-acetyl-D-glucosamine", "why": "An amino sugar (C2 –NH₂, here acetylated); the repeating unit of chitin."},
    {"mol": H("CC(=O)N[C@@H]1[C@H]([C@H]([C@H](O[C@H]1O)CO)O)O", ""), "name": "N-acetyl-D-galactosamine", "why": "The galactose version: C2 –NHAc and C4 –OH up."},
    {"mol": H("C1[C@H]([C@@H]([C@H]([C@@H](O1)O)O)O)O", ""), "name": "D-xylose", "why": "An aldopentose: the ring has no –CH₂OH."},
    {"mol": M("CC(=O)N[C@@H]1[C@H](C[C@](O[C@H]1[C@@H]([C@@H](CO)O)O)(C(=O)O)O)O", ""), "name": "N-acetylneuraminic acid", "why": "Nine carbons, from N-acetylmannosamine and pyruvate; the parent of the sialic acids."}]}
P3["bars"]["invert"] = {"title": "Invert sugar: the rotation changes sign", "unit": "", "keyA": "specific rotation [α]D", "keyB": "",
    "rows": [["sucrose", 66.5, "", 0, "+66.5"], ["1 : 1 glucose + fructose (invert sugar)", -22.0, "", 0, "−22.0"]],
    "text": "Hydrolysis of sucrose gives one equivalent each of glucose and fructose, and the rotation inverts. Honeybees' invertase enzymes do this, which is why honey is mostly glucose and fructose.",
    "note": "Values from Section 25.8."}
P3["bars"]["starch"] = {"title": "Starch: two fractions", "unit": "%", "keyA": "percentage by weight", "keyB": "",
    "rows": [["amylose (linear, 1→4-α)", 20, "", 0], ["amylopectin (branched)", 80, "", 0]],
    "text": "Glycogen, the animal's energy store, has the same two kinds of link as amylopectin but is larger, up to about 100,000 glucose units, and more branched.",
    "note": "Values from Section 25.9 (approximate)."}
P3["rx"]["di"] = {"title": "Disaccharides: hydrolysis and the reducing end", "q": "What forms from", "note": "Section 25.8; enzymes and products from the section. Disaccharides drawn as skeletal structures.", "cases": [
    case("sucrose + water", [M("C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)O[C@]2([C@H]([C@@H]([C@H](O2)CO)O)O)CO)O)O)O)O", "sucrose")], "invertase (honeybees), or acid", [H(B_GLC, "D-glucose"), PLUS, H(B_FRUF, "D-fructose (furanose, as released)")], "Sucrose is a 1,2-glycoside: C1 of α-glucose bonded to C2 of β-fructose, both anomeric carbons tied up. So sucrose is nonreducing and doesn't mutarotate.", alt=["two glucoses"]),
    case("maltose + water", [M("C([C@@H]1[C@H]([C@@H]([C@H]([C@H](O1)O[C@@H]2[C@H](O[C@H]([C@@H]([C@H]2O)O)O)CO)O)O)O)O", "maltose")], "enzyme (digestion)", [H(A_GLC, "D-glucose"), PLUS, H(B_GLC, "D-glucose")], "Two glucoses joined 1→4-α. Humans digest it, and yeast ferments it.", alt=["glucose + fructose"]),
    case("lactose + water", [M("C([C@@H]1[C@@H]([C@@H]([C@H]([C@@H](O1)O[C@@H]2[C@H](O[C@H]([C@@H]([C@H]2O)O)O)CO)O)O)O)O", "lactose")], "enzyme", [H(GAL_B, "D-galactose"), PLUS, H(B_GLC, "D-glucose")], "Lactose, the sugar of milk, is a 1→4-β-glycoside from C1 of galactose to C4 of glucose.", alt=["two glucoses"])]}
P3["steps"]["glycal"] = {"title": "The glycal assembly method (Section 25.9)", "note": "Drawn for D-galactal, whose C3 and C4 –OH groups are cis and can share one carbonate; chosen here only to show the steps (the face of the epoxide is not shown). The silyl group is tert-butyldimethylsilyl.", "steps": [
    {"d": [M("OC[C@H]1OC=C[C@@H](O)[C@H]1O", "D-galactal")], "t": "<b>1.</b> A <b>glycal</b> is a sugar with a C1=C2 double bond."},
    {"d": [M("CC(C)(C)[Si](C)(C)OC[C@H]1OC=C[C@H]2OC(=O)O[C@H]21", "protected glycal")], "t": "<b>2.</b> Protect the primary –OH as a silyl ether and the two neighboring secondary –OH groups together as a cyclic carbonate."},
    {"d": [M("CC(C)(C)[Si](C)(C)OC[C@H]1OC2OC2[C@H]2OC(=O)O[C@H]21", "glycal epoxide")], "t": "<b>3.</b> Epoxidize the C1=C2 double bond."},
    {"d": ["+ a second glycal with one free –OH, ZnCl₂ → disaccharide glycal"], "t": "<b>4.</b> The free –OH of a second glycal opens the epoxide at C1 (Lewis-acid S<sub>N</sub>2, backside), giving a disaccharide that is itself a glycal."},
    {"d": ["epoxidize again → couple again → … → remove protecting groups"], "t": "<b>5.</b> Repeat to build tri-, tetra- and larger saccharides, then remove the silyl ethers and carbonates. Synthetic tumor-associated carbohydrate antigens made this way are being tested as cancer vaccines."}]}
P3["steps"]["deoxy"] = {"title": "2-Deoxyribose in water (Section 25.10)", "note": "Haworth and Fischer projections drawn from each structure. The section gives the β fractions as about 35% (pyranose) and about 12% (furanose).", "steps": [
    {"d": [H("C1[C@@H]([C@@H](CO[C@@H]1O)O)O", "α-2-deoxy-D-ribopyranose")], "t": "<b>1.</b> A deoxy sugar: the C2 –OH is replaced by –H. 2-Deoxyribose is the sugar of DNA."},
    {"d": [F("O=CC[C@H](O)[C@H](O)CO", "2-deoxy-D-ribose, open chain")], "t": "<b>2.</b> The rings open through the aldehyde form…"},
    {"d": [H("C1[C@@H]([C@H](O[C@@H]1O)CO)O", "α-2-deoxy-D-ribofuranose")], "t": "<b>3.</b> …and close again, so the sugar is a complex equilibrium of pyranose and furanose forms, each as α and β."}]}
import math
# ---- Chemistry Matters: Sweetness (Table 25.1); sweetener structures from ChEMBL (stereocenters checked with RDKit: aspartame S,S; alitame L-Asp S, D-Ala R)
SWEET = [("lactose", "disaccharide", 0.16), ("glucose", "monosaccharide", 0.75), ("sucrose", "disaccharide", 1.00), ("fructose", "monosaccharide", 1.75),
         ("cyclamate", "synthetic", 40), ("aspartame", "semisynthetic", 180), ("acesulfame-K", "synthetic", 200), ("saccharin", "synthetic", 350),
         ("sucralose", "semisynthetic", 600), ("alitame", "semisynthetic", 2000), ("neotame", "semisynthetic", 6000), ("advantame", "semisynthetic", 20000)]
def _sw(x): return f"{x:,.2f}".rstrip("0").rstrip(".") if x < 10 else f"{x:,.0f}"
P3["bars"]["sweet"] = {"title": "Table 25.1: sweetness of some sugars and sugar substitutes (sucrose = 1)", "unit": "", "keyA": "log₁₀ of sweetness relative to sucrose", "keyB": "",
    "rows": [[f"{n} ({t})", round(math.log10(v), 3), "", 0, f"{_sw(v)} × sucrose"] for n, t, v in SWEET],
    "text": "Each bar is the logarithm of the sweetness, so one step is ten times sweeter: sugars less sweet than sucrose extend to the left. Fructose is nearly twice as sweet as sucrose and lactose only about one-sixth; the synthetic and semisynthetic sweeteners run from 40 to 20,000 times sweeter.",
    "note": "Values from Table 25.1 (Chemistry Matters). Perceived sweetness depends on concentration and on the taster, so these are generally accepted orderings, not exact numbers."}
P3["names"]["sweet"] = {"title": "Five sugar substitutes", "note": "Chemistry Matters. Structures from ChEMBL; acesulfame drawn as its potassium salt.", "items": [
    {"mol": M("O=C1NS(=O)(=O)c2ccccc21", ""), "name": "saccharin", "why": "The oldest synthetic sweetener, used for more than a century; 350 times as sweet as sucrose, with a somewhat metallic aftertaste."},
    {"mol": M("COC(=O)[C@H](Cc1ccccc1)NC(=O)[C@@H](N)CC(=O)O", ""), "name": "aspartame", "why": "A dipeptide, the methyl ester of L-aspartyl-L-phenylalanine; 180 times as sweet as sucrose."},
    {"mol": M("CC1=CC(=O)[N-]S(=O)(=O)O1.[K+]", ""), "name": "acesulfame potassium", "why": "200 times as sweet as sucrose; popular in soft drinks because it has little aftertaste."},
    {"mol": M("OC[C@H]1O[C@H](O[C@]2(CCl)O[C@H](CCl)[C@@H](O)[C@@H]2O)[C@H](O)[C@@H](O)[C@H]1Cl", ""), "name": "sucralose", "why": "The only one that looks like a carbohydrate: sucrose with three –OH groups replaced by Cl (and C4 inverted). Stable to heat, so useful in baking; 600 times as sweet."},
    {"mol": M("C[C@@H](NC(=O)[C@@H](N)CC(=O)O)C(=O)NC1C(C)(C)SC1(C)C", ""), "name": "alitame", "why": "A dipeptide amide (L-aspartyl-D-alanine); about 2000 times as sweet as sucrose, with no aftertaste. Not approved in the United States."}]}
P3["bank"]["sweet"] = [
    ["With sucrose as 1, fructose is about:", ["1.75 (nearly twice as sweet)", "0.75", "0.16", "180"], 0, "Table 25.1."],
    ["Which sugar is only about one-sixth as sweet as sucrose?", ["lactose", "fructose", "glucose", "maltose"], 0, "Lactose, 0.16."],
    ["Comparisons of sweetness are difficult because:", ["perceived sweetness depends on concentration and on the taster", "sugars can't be dissolved", "sweeteners decompose in water", "only rats can be tested"], 0, "Chemistry Matters."],
    ["Which sweetener clearly resembles a carbohydrate?", ["sucralose", "saccharin", "aspartame", "acesulfame-K"], 0, "A trichloro derivative of sucrose."],
    ["Which sweeteners in Table 25.1 are dipeptides?", ["aspartame, alitame and advantame", "saccharin and cyclamate", "sucralose and acesulfame-K", "glucose and fructose"], 0, "Chemistry Matters."],
    ["Sucralose is especially useful in baked goods because it is:", ["stable at high temperatures", "a dipeptide", "less sweet than sucrose", "an amino sugar"], 0, "Chemistry Matters."],
    ["The oldest synthetic sweetener, used for more than a century, is:", ["saccharin", "sucralose", "neotame", "advantame"], 0, "It has a somewhat metallic aftertaste."]]
P3["bank"]["di"] = [
    ["Which monosaccharide is a deoxy sugar among the essential eight?", ["L-fucose", "D-galactose", "D-xylose", "D-mannose"], 0, "6-Deoxy-L-galactose."],
    ["Maltose is two glucoses joined by a:", ["1→4-α-glycoside link", "1→4-β link", "1,2 link", "1→6-α link"], 0, "Section 25.8."],
    ["Humans can't digest cellobiose or cellulose because of their:", ["1→4-β links", "1→4-α links", "fructose units", "branches"], 0, "α-Glycosidases cleave only α links."],
    ["Lactose is made of:", ["galactose and glucose", "glucose and fructose", "two glucoses", "galactose and fructose"], 0, "Section 25.8."],
    ["Sucrose is nonreducing because:", ["both anomeric carbons are tied up in the glycoside link", "it has no –OH groups", "it is a ketone", "it is a polysaccharide"], 0, "A 1,2-glycoside."],
    ["Invert sugar is so called because hydrolysis:", ["changes the sign of the optical rotation", "inverts every chirality center", "turns D sugars to L", "reverses the glycoside"], 0, "+66.5 → −22.0."],
    ["Cellulose is made of glucose units joined by:", ["1→4-β links", "1→4-α links", "1→6-α links only", "1,2 links"], 0, "Section 25.9."],
    ["Amylopectin is branched by:", ["1→6-α links about every 25 units", "1→4-β links", "1,2 links", "disulfide bridges"], 0, "Section 25.9."],
    ["Glycogen is:", ["the animal's starch, larger and more branched than amylopectin", "a plant structural polymer", "a disaccharide", "linear"], 0, "Up to about 100,000 glucose units."],
    ["Chitin is a polymer of:", ["N-acetyl-D-glucosamine", "glucose", "galactose", "fructose"], 0, "Section 25.10."],
    ["A glycal has:", ["a C1=C2 double bond", "an aldehyde", "a ketone at C2", "no ring"], 0, "Section 25.9."]]

for name, data in (("learn-25-stereo", P1), ("learn-25-rings", P2), ("learn-25-di", P3)):
    d = os.path.join(HERE, name, "source"); os.makedirs(d, exist_ok=True)
    json.dump(data, open(os.path.join(d, "structures.json"), "w"), ensure_ascii=False)
    print(name, round(os.path.getsize(os.path.join(d, "structures.json")) / 1024), "KB")
