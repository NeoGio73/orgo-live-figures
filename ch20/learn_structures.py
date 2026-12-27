"""Structures and tool data for the three Chapter 20 section pages (RDKit).

Writes learn-20-acids (20.1-20.3), learn-20-effects (20.4-20.5) and
learn-20-nitriles (20.6-20.8 and Chemistry Matters) structures.json.
Reactions, yields, pKa values and spectrum values are the textbook's unless a note
says an example was chosen only to show a rule.  Run: python3 learn_structures.py
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tools"))
from molsvg import entry
from ringside import ring_side
assert ring_side("O[C@H]1CC[C@H](C(=O)O)CC1", 0, 5) == "trans"

_c = {}
def M(smi, name):
    if (smi, name) not in _c: _c[(smi, name)] = entry(smi, name)
    return _c[(smi, name)]
def case(label, react, cond, prods, why, alt=None, **kw):   # kw: drill (the question's reactants), answer (the right option's text), class_answer
    c = {"label": label, "react": react, "cond": cond, "prods": prods, "why": why}
    if alt: c["alt"] = alt
    c.update(kw)
    return c
PLUS = "+"

# ================================================================ page 1: 20.1-20.3
P1 = {"names": {}, "bars": {}, "bank": {}}
P1["names"]["acid"] = {"title": "Name that acid or nitrile", "note": "Naming rules and examples from Section 20.1 and Table 20.1.", "items": [
    {"mol": M("CCC(=O)O", ""), "name": "propanoic acid", "why": "Alkane name, -e replaced by -oic acid; the CO₂H carbon is C1."},
    {"mol": M("CC(C)CCC(=O)O", ""), "name": "4-methylpentanoic acid", "why": "Number from the CO₂H carbon."},
    {"mol": M("OC(=O)CC(CC)CCC(C)CC(=O)O", ""), "name": "3-ethyl-6-methyloctanedioic acid", "why": "Two CO₂H groups: -dioic acid, numbered so the substituents get the lowest numbers (ethyl first alphabetically)."},
    {"mol": M("O[C@H]1CC[C@H](C(=O)O)CC1", ""), "name": "trans-4-hydroxycyclohexanecarboxylic acid", "why": "CO₂H on a ring: -carboxylic acid; its ring carbon is C1."},
    {"mol": M("OC(=O)C1=CCCC1", ""), "name": "1-cyclopentenecarboxylic acid", "why": "The CO₂H carbon isn't numbered; the ring carbon bearing it is C1."},
    {"mol": M("CC(C)CCC#N", ""), "name": "4-methylpentanenitrile", "why": "Nitriles: alkane name + -nitrile; the nitrile carbon is C1."},
    {"mol": M("CC#N", ""), "name": "acetonitrile", "why": "Named from acetic acid: -ic acid becomes -onitrile."},
    {"mol": M("N#Cc1ccccc1", ""), "name": "benzonitrile", "why": "From benzoic acid."},
    {"mol": M("CC1(C)CCCCC1C#N", ""), "name": "2,2-dimethylcyclohexanecarbonitrile", "why": "From a -carboxylic acid: -carbonitrile."},
    {"mol": M("COC(=O)CCC(C)C#N", ""), "name": "methyl 4-cyanopentanoate", "why": "With another acid derivative present, –C≡N is a <i>cyano</i> substituent."},
    {"mol": M("OC(=O)CC(=O)O", ""), "name": "malonic acid", "why": "A common name from Table 20.1 (propanedioic acid)."},
    {"mol": M("OC(=O)CCC(=O)O", ""), "name": "succinic acid", "why": "Table 20.1 (butanedioic acid)."}]}
P1["bars"]["bp"] = {"title": "Hydrogen-bonded dimers: acetic acid boils far above ethanol", "unit": "°C", "keyA": "carboxylic acid", "keyB": "alcohol with the same number of carbons",
    "rows": [["acetic acid", 117.9, "ethanol", 78.3]],
    "text": "Most carboxylic acids exist as cyclic dimers held together by two hydrogen bonds, so acetic acid boils almost 40 °C higher than ethanol, though both have two carbons.",
    "note": "Boiling points from Section 20.2."}
P1["hhAcids"] = [["acetic acid", 4.76, "acetic acid", "acetate"], ["formic acid", 3.75, "formic acid", "formate"], ["benzoic acid", 4.19, "benzoic acid", "benzoate"],
                 ["trifluoroacetic acid", 0.23, "trifluoroacetic acid", "trifluoroacetate"], ["propanoic acid", 4.87, "propanoic acid", "propanoate"], ["ethanol", 16.0, "ethanol", "ethoxide"]]
P1["bank"]["acid"] = [
    ["The C–C=O and O=C–O bond angles of a carboxylic acid are about:", ["120°", "109.5°", "180°", "90°"], 0, "The carboxyl carbon is sp²."],
    ["Acetic acid boils at 117.9 °C and ethanol at 78.3 °C because acetic acid:", ["forms hydrogen-bonded dimers", "is heavier only", "is ionic", "has no hydrogen bonds"], 0, "Two hydrogen bonds per dimer."],
    ["A Ka near 10⁻⁵ means that in a 0.1 M solution about this much is dissociated:", ["1%", "100%", "50%", "10%"], 0, "x = √(Ka × C) = √(10⁻⁵ × 0.1) = 10⁻³ M, 1% of 0.1 M (the textbook's 0.1% is a slip)."],
    ["Acetic acid is a stronger acid than ethanol by a factor of about:", ["10¹¹", "10", "10³", "10²⁰"], 0, "Ka about 10⁻⁵ against about 10⁻¹⁶."],
    ["In sodium formate both C–O bonds are:", ["127 pm", "120 pm and 134 pm", "134 pm", "110 pm"], 0, "Midway between C=O (120 pm) and C–O (134 pm) of formic acid."],
    ["Why are carboxylic acids much more acidic than alcohols?", ["the carboxylate charge is shared by two oxygens", "carboxylic acids have more hydrogens", "the O–H bond is longer", "alkoxides are aromatic"], 0, "Resonance stabilization of the anion."],
    ["When pH = pKa, the ratio [A⁻]/[HA] is:", ["1", "10", "0", "0.1"], 0, "log 1 = 0."],
    ["At pH 7.3 in a cell, acetic acid exists almost entirely as:", ["acetate", "acetic acid", "acetaldehyde", "a dimer"], 0, "So cellular acids are named as anions."],
    ["Carboxylic acids are purified by extracting into aqueous base and then:", ["reacidifying and extracting back into an organic solvent", "heating to dryness", "adding more base", "distilling the salt"], 0, "The salts are water-soluble."]]

# ================================================================ page 2: 20.4-20.5
P2 = {"rx": {}, "plan": {}, "bars": {}, "bank": {}}
P2["bars"]["chloro"] = {"title": "Inductive effects fade with distance: chlorobutanoic acids", "unit": "", "keyA": "pKa", "keyB": "",
    "rows": [["2-chlorobutanoic acid", 2.86, "", 0], ["3-chlorobutanoic acid", 4.05, "", 0], ["4-chlorobutanoic acid", 4.52, "", 0]],
    "text": "The electron-withdrawing chlorine stabilizes the carboxylate most when it is closest: pKa 2.86 at C2, 4.05 at C3, and 4.52 at C4, already similar to butanoic acid itself. Inductive effects act through σ bonds and fall off with distance.",
    "note": "pKa values from Section 20.4. The textbook gives no value for butanoic acid, so no comparison bar is drawn."}
P2["bars"]["benz"] = {"title": "Table 20.4: substituted benzoic acids", "unit": "", "keyA": "pKa of p-Y-benzoic acid", "keyB": "",
    "rows": [[y, p, "", 0] for y, p in [("Y = –NO₂", 3.41), ("Y = –CN", 3.55), ("Y = –CHO", 3.75), ("Y = –Br", 3.96), ("Y = –Cl", 4.0), ("Y = –H", 4.19), ("Y = –CH₃", 4.34), ("Y = –OCH₃", 4.46), ("Y = –OH", 4.48)]],
    "text": "Electron-withdrawing (deactivating) groups lower the pKa: they stabilize the carboxylate. Electron-donating (activating) groups raise it. Because acidity is easy to measure, a benzoic acid's pKa predicts how that substituent affects electrophilic aromatic substitution: a pKa below 4.19 means a deactivating group.",
    "note": "pKa values from Table 20.4."}
alkB = M("CC(C)Cc1ccc(C(C)Cl)cc1", "1-(1-chloroethyl)-4-isobutylbenzene")
P2["rx"]["prep"] = {"title": "Four ways to a carboxylic acid", "q": "What forms from", "note": "Section 20.5 and Worked Example 20.2. The alkylbenzene oxidation is drawn with p-nitrotoluene as an example; the textbook states the rule (Section 16.8) without a specific compound here.", "cases": [
    case("a substituted alkylbenzene + KMnO₄", [M("Cc1ccc(cc1)[Nh]", "p-nitrotoluene")], "KMnO₄, H₂O, heat", [M("OC(=O)c1ccc(cc1)[Nh]", "p-nitrobenzoic acid")], "Primary and secondary alkyl side chains are oxidized to –CO₂H; tertiary ones are not affected.", alt=["p-nitrobenzaldehyde"], drill="p-nitrotoluene"),
    case("a primary alcohol + KMnO₄", [M("CCCCCO", "1-pentanol")], "KMnO₄", [M("CCCCC(=O)O", "pentanoic acid")], "Primary alcohols and aldehydes are oxidized to acids (Sections 17.7 and 19.3). Example chosen to show the rule.", alt=["pentanal"], drill="1-pentanol"),
    case("ibuprofen from its chloride", [alkB], "1. NaCN  2. NaOH, H₂O  3. H₃O⁺", [M("CC(C)Cc1ccc(C(C)C(=O)O)cc1", "ibuprofen")], "Cyanide displaces chloride (S<sub>N</sub>2), and hydrolysis turns the nitrile into a carboxylic acid: one carbon longer than the halide. A commercial route to ibuprofen.", alt=["an alcohol"], drill="1-(1-chloroethyl)-4-isobutylbenzene"),
    case("phenylmagnesium bromide + CO₂", [M("Br[Mg]c1ccccc1", "phenylmagnesium bromide")], "1. CO₂, ether  2. H₃O⁺", [M("OC(=O)c1ccccc1", "benzoic acid")], "Carboxylation: the Grignard reagent adds to a C=O of CO₂, and acid protonates the carboxylate.", alt=["benzaldehyde"], drill="phenylmagnesium bromide"),
    case("benzyl bromide, by cyanide", [M("BrCc1ccccc1", "benzyl bromide")], "1. NaCN  2. H₃O⁺, heat", [M("OC(=O)Cc1ccccc1", "phenylacetic acid")], "S<sub>N</sub>2 then nitrile hydrolysis (Worked Example 20.2).", alt=["benzoic acid"]),
    case("benzyl bromide, by Grignard", [M("BrCc1ccccc1", "benzyl bromide")], "1. Mg  2. CO₂  3. H₃O⁺", [M("OC(=O)Cc1ccccc1", "phenylacetic acid")], "Grignard then carboxylation: the other route of Worked Example 20.2.", alt=["toluene"])]}
P2["plan"]["make"] = {"title": "Alkyl halide to acid: cyanide or Grignard?", "q": "Which route makes", "intro": "Both add one carbon. Cyanide displacement is S<sub>N</sub>2 (primary or some secondary halides only); a Grignard reagent can't be made if the molecule has acidic hydrogens or reactive groups.",
    "note": "Section 20.5 and Worked Example 20.2. The second and third targets were chosen here to show each method's limit.", "targets": [
    {"label": "phenylacetic acid", "mol": M("OC(=O)Cc1ccccc1", "phenylacetic acid"), "routes": [
        {"label": "benzyl bromide → nitrile → acid", "react": [M("BrCc1ccccc1", "benzyl bromide")], "cond": "1. NaCN  2. H₃O⁺, heat", "prods": [M("OC(=O)Cc1ccccc1", "phenylacetic acid")], "ok": True, "why": "A primary (benzylic) halide: S<sub>N</sub>2 works."},
        {"label": "benzyl bromide → Grignard → acid", "react": [M("BrCc1ccccc1", "benzyl bromide")], "cond": "1. Mg  2. CO₂  3. H₃O⁺", "prods": [M("OC(=O)Cc1ccccc1", "phenylacetic acid")], "ok": True, "why": "No acidic hydrogens elsewhere: the Grignard route works too."}]},
    {"label": "2,2-dimethylpropanoic acid", "mol": M("CC(C)(C)C(=O)O", "2,2-dimethylpropanoic acid"), "routes": [
        {"label": "tert-butyl bromide → Grignard → acid", "react": [M("CC(C)(C)Br", "2-bromo-2-methylpropane")], "cond": "1. Mg  2. CO₂  3. H₃O⁺", "prods": [M("CC(C)(C)C(=O)O", "2,2-dimethylpropanoic acid")], "ok": True, "why": "Grignard formation doesn't care that the carbon is tertiary."},
        {"label": "tert-butyl bromide → nitrile → acid", "react": [M("CC(C)(C)Br", "2-bromo-2-methylpropane")], "cond": "1. NaCN  2. H₃O⁺", "prods": [M("C=C(C)C", "2-methylpropene")], "ok": False, "why": "A tertiary halide can't undergo S<sub>N</sub>2; cyanide acts as a base and gives the alkene."}]},
    {"label": "5-hydroxypentanoic acid", "mol": M("OCCCCC(=O)O", "5-hydroxypentanoic acid"), "routes": [
        {"label": "4-bromo-1-butanol → nitrile → acid", "react": [M("OCCCCBr", "4-bromo-1-butanol")], "cond": "1. NaCN  2. H₃O⁺, heat", "prods": [M("OCCCCC(=O)O", "5-hydroxypentanoic acid")], "ok": True, "why": "S<sub>N</sub>2 at a primary carbon; the –OH doesn't destroy the reagent (in practice the ring-closed ether and lactone are side products to watch)."},
        {"label": "4-bromo-1-butanol → Grignard → acid", "react": [M("OCCCCBr", "4-bromo-1-butanol")], "cond": "1. Mg  2. CO₂  3. H₃O⁺", "prods": ["fails"], "ok": False, "why": "The –OH hydrogen is acidic: it would destroy the Grignard reagent as soon as it formed."}]}]}
P2["bank"]["eff"] = [
    ["Trifluoroacetic acid is stronger than acetic acid by a factor of about:", ["33,000", "3", "300", "3 million"], 0, "Ka 0.59 against 1.75 × 10⁻⁵."],
    ["Glycolic acid (pKa 3.83) is stronger than acetic acid because:", ["its –OH oxygen withdraws electrons", "it forms more dimers", "it is larger", "it has two carboxyl groups"], 0, "An inductive effect."],
    ["The pKa of p-(trifluoromethyl)benzoic acid is 3.6. So –CF₃ is:", ["deactivating (electron-withdrawing)", "activating (electron-donating)", "neither", "ortho, para-directing"], 0, "Worked Example 20.1: stronger than benzoic acid (4.19)."],
    ["Which benzoic acid is the weakest acid?", ["p-hydroxybenzoic acid (4.48)", "p-nitrobenzoic acid (3.41)", "benzoic acid (4.19)", "p-chlorobenzoic acid (4.0)"], 0, "Table 20.4."],
    ["Cyanide displacement then hydrolysis turns RBr into:", ["RCO₂H with one more carbon", "ROH", "RCHO", "RCO₂H with the same carbons"], 0, "R–Br → R–C≡N → R–CO₂H."],
    ["Bubbling CO₂ through a Grignard reagent, then adding acid, gives:", ["a carboxylic acid", "an aldehyde", "an alcohol", "an ester"], 0, "Carboxylation."],
    ["In fatty-acid biosynthesis, acetyl CoA is carboxylated to:", ["malonyl CoA", "succinyl CoA", "pyruvate", "citrate"], 0, "Section 20.5."]]

# ================================================================ page 3: 20.6-20.8
P3 = {"rx": {}, "plan": {}, "steps": {}, "ir": {}, "nmr": {}, "bank": {}}
PhCN = M("N#Cc1ccccc1", "benzonitrile")
P3["rx"]["nit"] = {"title": "Making and using nitriles", "q": "What forms from", "note": "Reactions and yields from Section 20.7 and Worked Example 20.3. The nitrile hydrolysis is drawn for benzonitrile; the textbook gives it as a general reaction.", "cases": [
    case("2-ethylhexanamide + SOCl₂", [M("CCCCC(CC)C(N)=O", "2-ethylhexanamide")], "SOCl₂, benzene, 80 °C", [M("CCCCC(CC)C#N", "2-ethylhexanenitrile"), PLUS, "SO₂ + 2 HCl"], "Dehydration of a primary amide (94%). More general than S<sub>N</sub>2 with cyanide, because steric hindrance doesn't limit it.", alt=["2-ethylhexanoic acid"], drill="2-ethylhexanamide"),
    case("benzonitrile + aqueous base, then acid", [PhCN], "1. NaOH, H₂O, heat  2. H₃O⁺", [M("OC(=O)c1ccccc1", "benzoic acid"), PLUS, "NH₃"], "Hydrolysis goes through the amide to the carboxylic acid.", alt=["benzylamine"], drill="benzonitrile"),
    case("benzonitrile + LiAlH₄", [PhCN], "1. LiAlH₄  2. H₂O", [M("NCc1ccccc1", "benzylamine")], "Two hydride additions (an imine anion, then a dianion, both held by aluminum) and protonation give a primary amine.", alt=["benzaldehyde"], drill="benzonitrile"),
    case("benzonitrile + ethylmagnesium bromide", [PhCN], "1. CH₃CH₂MgBr, ether  2. H₃O⁺", [M("CCC(=O)c1ccccc1", "propiophenone")], "One addition of the carbanion gives an imine anion; hydrolysis (the reverse of imine formation) gives a ketone.", alt=["1-phenyl-1-propanol"]),
    case("propionitrile + isopropylmagnesium bromide", [M("CCC#N", "propionitrile")], "1. (CH₃)₂CHMgBr  2. H₃O⁺", [M("CCC(=O)C(C)C", "2-methyl-3-pentanone")], "The nitrile carbon becomes the C=O carbon (Worked Example 20.3).", alt=["2-methyl-3-pentanol"], drill="propionitrile"),
    case("isobutyronitrile + ethylmagnesium bromide", [M("CC(C)C#N", "isobutyronitrile")], "1. CH₃CH₂MgBr  2. H₃O⁺", [M("CCC(=O)C(C)C", "2-methyl-3-pentanone")], "The other way round to the same ketone (Worked Example 20.3).", alt=["3-methyl-2-butanone"], drill="isobutyronitrile")]}
P3["steps"]["hyd"] = {"title": "Figure 20.5, step by step: basic hydrolysis of a nitrile", "note": "Drawn for benzonitrile; formal charges circled. The amide's own hydrolysis is covered in Section 21.7.", "steps": []}
P3["steps"]["hyd"]["steps"] = [
    {"d": [PhCN, "+ OH⁻ →", M("OC(=[N-])c1ccccc1", "imine anion")], "t": "<b>1. Nucleophilic addition.</b> Hydroxide adds to the polar C≡N carbon, much as it adds to a C=O; the nitrogen takes the negative charge."},
    {"d": [M("OC(=[N-])c1ccccc1", "imine anion"), "+ H₂O →", M("OC(=N)c1ccccc1", "hydroxy imine"), "+ OH⁻"], "t": "<b>2. Protonation</b> on nitrogen gives a hydroxy imine."},
    {"d": [M("OC(=N)c1ccccc1", "hydroxy imine"), "⇌", M("NC(=O)c1ccccc1", "benzamide")], "t": "<b>3. Tautomerization</b> to the amide, like an enol becoming a ketone."},
    {"d": [M("NC(=O)c1ccccc1", "benzamide"), "+ OH⁻ →", M("[O-]C(=O)c1ccccc1", "benzoate"), "+ NH₃"], "t": "<b>4. Further hydrolysis.</b> Hydroxide adds to the amide carbonyl, amide ion (NH₂⁻) is expelled, and proton transfer gives the carboxylate and ammonia. Acid in a separate step gives the acid."}]
P3["plan"]["ketone"] = {"title": "Plan a ketone from a nitrile", "q": "Which route makes", "note": "Worked Example 20.3. The third route was added here to show why a free acid can't be used.", "targets": [
    {"label": "2-methyl-3-pentanone", "mol": M("CCC(=O)C(C)C", "2-methyl-3-pentanone"), "routes": [
        {"label": "propionitrile + isopropylmagnesium bromide", "react": [M("CCC#N", "propionitrile")], "cond": "1. (CH₃)₂CHMgBr  2. H₃O⁺", "prods": [M("CCC(=O)C(C)C", "2-methyl-3-pentanone")], "ok": True, "why": "The ethyl group comes from the nitrile, the isopropyl from the Grignard reagent."},
        {"label": "isobutyronitrile + ethylmagnesium bromide", "react": [M("CC(C)C#N", "isobutyronitrile")], "cond": "1. CH₃CH₂MgBr  2. H₃O⁺", "prods": [M("CCC(=O)C(C)C", "2-methyl-3-pentanone")], "ok": True, "why": "The groups swapped: also works."},
        {"label": "propanoic acid + isopropylmagnesium bromide", "react": [M("CCC(=O)O", "propanoic acid")], "cond": "(CH₃)₂CHMgBr", "prods": [M("CCC(=O)[O-]", "propanoate"), PLUS, M("CC(C)", "propane")], "ok": False, "why": "The Grignard reagent is a strong base: it just removes the acid's O–H proton."}]}]}
P3["ir"]["acid"] = {"title": "IR: carboxylic acids and nitriles", "note": "Band positions from Section 20.8, drawn schematically; C–H bands are typical values. Not measured spectra.", "spectra": [
    {"label": "butanoic acid (dimer)", "bands": [[3000, 700, 0.55, "O–H, 2500–3300"], [2960, 40, 0.3, ""], [1710, 40, 0.95, "C=O 1710"], [1280, 40, 0.5, ""], [940, 60, 0.35, ""]],
     "text": "A very broad O–H absorption over 2500–3300 cm⁻¹ and a C=O near 1710 cm⁻¹ for the usual hydrogen-bonded dimer. A free (monomeric) carboxyl absorbs at 1760 cm⁻¹."},
    {"label": "a saturated nitrile", "bands": [[2950, 50, 0.5, "C–H"], [2250, 25, 0.9, "C≡N 2250"], [1460, 25, 0.35, ""]],
     "text": "An intense C≡N band near 2250 cm⁻¹ (2230 cm⁻¹ when conjugated or aromatic); few other groups absorb there."}]}
P3["nmr"]["acid"] = {"title": "¹H NMR of phenylacetic acid", "note": "Shifts from Figure 20.7, drawn schematically; areas are the proton counts.", "spectra": [
    {"label": "phenylacetic acid", "max": 13, "mol": M("OC(=O)Cc1ccccc1", "phenylacetic acid"), "signals": [[12.0, 1, 1, "–CO₂H, s (1H)"], [7.3, 5, 5, "ring H, m (5H)"], [3.7, 1, 2, "–CH₂–, s (2H)"]],
     "text": "The carboxyl proton is a singlet near 12 δ; its position depends on concentration and solvent, it can be so broad it's hard to see, and it disappears on shaking with D₂O. In ¹³C NMR, carboxyl carbons absorb at 165–185 δ, nitrile carbons at 115–130 δ."}]}
P3["bank"]["nit"] = [
    ["A nitrile and a carboxylic acid are similar because both have:", ["a carbon with three bonds to an electronegative atom and a π bond", "an O–H group", "an sp³ carbon", "a leaving group"], 0, "Both are electrophiles."],
    ["Nitriles are made by dehydrating a primary amide with:", ["SOCl₂", "NaBH₄", "H₂O", "KMnO₄"], 0, "Or POCl₃."],
    ["Nitrile + LiAlH₄, then water, gives:", ["a primary amine", "a ketone", "an aldehyde", "an acid"], 0, "Two hydride additions."],
    ["Nitrile + Grignard reagent, then H₃O⁺, gives:", ["a ketone", "a tertiary alcohol", "a primary amine", "an alkane"], 0, "Only one addition."],
    ["A strong IR band near 2250 cm⁻¹ suggests:", ["a nitrile", "a carboxylic acid", "an alcohol", "an alkene"], 0, "Few groups absorb there."],
    ["Carboxyl carbons absorb in ¹³C NMR at:", ["165–185 δ", "190–215 δ", "115–130 δ", "50–80 δ"], 0, "Nitrile carbons: 115–130 δ."],
    ["The –CO₂H proton absorbs near:", ["12 δ", "2 δ", "7 δ", "10 δ"], 0, "And disappears with D₂O."],
    ["Humans need vitamin C in the diet because:", ["we can't synthesize ascorbic acid", "it is destroyed in the stomach", "it's needed in large amounts", "it's an amino acid"], 0, "More than 4000 mammal species can make it; humans can't."],
    ["Industrial vitamin C synthesis uses a microorganism for:", ["oxidizing only one of sorbitol's six –OH groups", "reducing glucose", "forming acetals", "the final acidification"], 0, "No chemical reagent is selective enough."]]

for name, data in (("learn-20-acids", P1), ("learn-20-effects", P2), ("learn-20-nitriles", P3)):
    d = os.path.join(HERE, name, "source"); os.makedirs(d, exist_ok=True)
    json.dump(data, open(os.path.join(d, "structures.json"), "w"), ensure_ascii=False)
    print(name, round(os.path.getsize(os.path.join(d, "structures.json")) / 1024), "KB")
