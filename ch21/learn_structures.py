"""Structures and tool data for the four Chapter 21 section pages (RDKit).

Writes learn-21-basics (21.1-21.2), learn-21-acids (21.3-21.5),
learn-21-esters (21.6-21.7) and learn-21-more (21.8-21.10 and Chemistry Matters)
structures.json. Reactions, conditions, yields and spectrum values are the
textbook's unless a note says an example was chosen only to show a rule.
Run: python3 learn_structures.py
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tools"))
from molsvg import entry
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler

_c = {}
def M(smi, name, hl=None):
    k = (smi, name, tuple(hl or ()))
    if k not in _c: _c[k] = entry(smi, name, hl=hl)
    return _c[k]
def case(label, react, cond, prods, why, alt=None, **kw):   # kw: drill (the question's reactants), answer (the right option's text), class_answer
    c = {"label": label, "react": react, "cond": cond, "prods": prods, "why": why}
    if alt: c["alt"] = alt
    c.update(kw)
    return c
PLUS = "+"

def cip(smi):
    m = Chem.MolFromSmiles(smi); rdCIPLabeler.AssignCIPLabels(m)
    return ([a.GetProp("_CIPCode") for a in m.GetAtoms() if a.HasProp("_CIPCode")],
            [b.GetProp("_CIPCode") for b in m.GetBonds() if b.HasProp("_CIPCode")])

PENG = "CC1(C)S[C@@H]2[C@H](NC(=O)Cc3ccccc3)C(=O)N2[C@H]1C(=O)O"     # (2S,5R,6R)
AMP = "CC1(C)S[C@@H]2[C@H](NC(=O)[C@H](N)c3ccccc3)C(=O)N2[C@H]1C(=O)O"
CEPH = "CC1=C(N2[C@@H]([C@@H](C2=O)NC(=O)[C@@H](c3ccccc3)N)SC1)C(=O)O"
GLCN = "C([C@@H]1[C@H]([C@@H]([C@H](C(O1)O)N)O)O)O"                   # D-glucosamine, anomer not shown
MANCL, MANK = "CCC(C)/C=C(\\C)C(=O)Cl", "CCC(C)/C=C(\\C)C(=O)CC"
assert sorted(cip(PENG)[0]) == ["R", "R", "S"] and cip(AMP)[0].count("R") == 3 and cip(CEPH)[0] == ["R", "R", "R"]
assert cip(MANCL)[1] == ["E"] and cip(MANK)[1] == ["E"]

def ring4(smi):
    return sorted(next(r for r in Chem.MolFromSmiles(smi).GetRingInfo().AtomRings() if len(r) == 4))

PhCOCl = M("O=C(Cl)c1ccccc1", "benzoyl chloride")
AcCl = M("CC(Cl)=O", "acetyl chloride")
Ac2O = M("CC(=O)OC(C)=O", "acetic anhydride")

# ================================================================ page 1: 21.1-21.2
P1 = {"names": {}, "steps": {}, "plan": {}, "rx": {}, "bank": {}}
P1["names"]["deriv"] = {"title": "Name that acid derivative", "note": "Names and examples from Section 21.1.", "items": [
    {"mol": AcCl, "name": "acetyl chloride", "why": "Acyl group (acetic → acetyl, one of IUPAC's eight -yl exceptions), then the halide."},
    {"mol": M("O=C(Br)c1ccccc1", ""), "name": "benzoyl bromide", "why": "Benzoic acid → benzoyl (-ic acid → -oyl), then bromide."},
    {"mol": M("O=C(Cl)C1CCCCC1", ""), "name": "cyclohexanecarbonyl chloride", "why": "A -carboxylic acid becomes -carbonyl."},
    {"mol": Ac2O, "name": "acetic anhydride", "why": "Symmetrical: replace <i>acid</i> with <i>anhydride</i>."},
    {"mol": M("O=C1CCC(=O)O1", ""), "name": "succinic anhydride", "why": "The cyclic anhydride of succinic acid."},
    {"mol": M("CC(=O)OC(=O)c1ccccc1", ""), "name": "acetic benzoic anhydride", "why": "Unsymmetrical: the two acids alphabetically, then anhydride."},
    {"mol": M("CCOC(C)=O", ""), "name": "ethyl acetate", "why": "The alkyl group on oxygen first, then the acid with -ic acid → -ate."},
    {"mol": M("COC(=O)CC(=O)OC", ""), "name": "dimethyl malonate", "why": "Two methyl groups on the two carboxyls of malonic acid."},
    {"mol": M("CC(C)(C)OC(=O)C1CCCCC1", ""), "name": "tert-butyl cyclohexanecarboxylate", "why": "-carboxylic acid → -carboxylate."},
    {"mol": M("CCCCCC(N)=O", ""), "name": "hexanamide", "why": "-oic acid → -amide."},
    {"mol": M("NC(=O)C1CCCC1", ""), "name": "cyclopentanecarboxamide", "why": "-carboxylic acid → -carboxamide."},
    {"mol": M("CCC(=O)NC", ""), "name": "N-methylpropanamide", "why": "A substituent on nitrogen is marked <i>N</i>."},
    {"mol": M("CCN(CC)C(=O)C1CCCCC1", ""), "name": "N,N-diethylcyclohexanecarboxamide", "why": "Two N substituents: <i>N</i>,<i>N</i>-diethyl."},
    {"mol": M("CSC(C)=O", ""), "name": "methyl thioacetate", "why": "Common ester name with thio-: acetate → thioacetate."},
    {"mol": M("CCCC(=O)SCC", ""), "name": "ethyl butanethioate", "why": "Systematic: -oate → -thioate."},
    {"mol": M("O=C(OP(=O)([O-])[O-])c1ccccc1", ""), "name": "benzoyl phosphate", "why": "The acyl group, then <i>phosphate</i>."}]}

Tet1 = M("CC(C)[OH+]C([O-])(Cl)c1ccccc1", "tetrahedral intermediate")
P1["steps"]["nas"] = {"title": "Nucleophilic acyl substitution, step by step", "note": "Drawn for Worked Example 21.1 (benzoyl chloride and 2-propanol); formal charges circled. The steps follow Figure 21.2 and Section 21.4; the textbook uses pyridine or NaOH to take up the HCl.", "steps": [
    {"d": [PhCOCl, "+", M("CC(C)O", "2-propanol"), "→", Tet1], "t": "<b>1. Addition.</b> An oxygen lone pair of the alcohol adds to the polar C=O carbon. The carbon becomes tetrahedral and the carbonyl oxygen takes the negative charge: a <i>tetrahedral alkoxide intermediate</i>. This step is usually rate-limiting."},
    {"d": [Tet1, "→", M("CC(C)[OH+]C(=O)c1ccccc1", "protonated ester"), "+ Cl⁻"], "t": "<b>2. Elimination.</b> The C=O re-forms and expels the leaving group, chloride ion. This is what aldehydes and ketones can't do: they have no leaving group, so their tetrahedral intermediate is protonated instead (Chapter 19)."},
    {"d": [M("CC(C)[OH+]C(=O)c1ccccc1", "protonated ester"), "→", M("CC(C)OC(=O)c1ccccc1", "isopropyl benzoate"), "+ H⁺"], "t": "<b>3. Loss of H⁺</b> gives the ester, isopropyl benzoate. Net result: –OCH(CH₃)₂ has replaced –Cl, a substitution in two steps (addition, then elimination), unlike the single step of an S<sub>N</sub>2 reaction."}]}

P1["plan"]["conv"] = {"title": "Downhill only: which conversion works?", "q": "Which route makes",
    "intro": "A more reactive derivative can be turned into a less reactive one, not the reverse. The order: acid chloride &gt; anhydride &gt; thioester &gt; ester &gt; amide.",
    "note": "The rule is from Section 21.2; the specific reactions are from Sections 21.4–21.6 (benzoyl chloride with alcohols, methyl benzoate with ammonia). The ✗ routes were added here to show the rule.", "targets": [
    {"label": "methyl benzoate (an ester)", "mol": M("COC(=O)c1ccccc1", "methyl benzoate"), "routes": [
        {"label": "benzoyl chloride + methanol", "react": [PhCOCl], "cond": "CH₃OH, pyridine", "prods": [M("COC(=O)c1ccccc1", "methyl benzoate")], "ok": True, "why": "Acid chloride → ester: downhill. The most common way to make esters in the lab."},
        {"label": "benzamide + methanol", "react": [M("NC(=O)c1ccccc1", "benzamide")], "cond": "CH₃OH", "prods": ["no reaction"], "ok": False, "why": "Amides are the least reactive derivatives; an amide can't be converted directly into an ester."},
        {"label": "sodium benzoate + methanol", "react": [M("[O-]C(=O)c1ccccc1.[Na+]", "sodium benzoate")], "cond": "CH₃OH", "prods": ["no reaction"], "ok": False, "why": "A carboxylate is even less reactive than an amide: its negative charge turns nucleophiles away."}]},
    {"label": "benzamide (an amide)", "mol": M("NC(=O)c1ccccc1", "benzamide"), "routes": [
        {"label": "methyl benzoate + ammonia", "react": [M("COC(=O)c1ccccc1", "methyl benzoate")], "cond": "NH₃, ether", "prods": [M("NC(=O)c1ccccc1", "benzamide"), PLUS, M("CO", "methanol")], "ok": True, "why": "Ester → amide: downhill (Section 21.6), though starting from the acid chloride is usually easier."},
        {"label": "benzoyl chloride + ammonia", "react": [PhCOCl], "cond": "2 NH₃", "prods": [M("NC(=O)c1ccccc1", "benzamide"), PLUS, "NH₄Cl"], "ok": True, "why": "Acid chloride → amide: the usual lab method."}]},
    {"label": "benzoyl chloride (an acid chloride)", "mol": PhCOCl, "routes": [
        {"label": "methyl benzoate + HCl", "react": [M("COC(=O)c1ccccc1", "methyl benzoate")], "cond": "HCl", "prods": ["no acid chloride"], "ok": False, "why": "Uphill: an ester can't be turned into the more reactive acid chloride. Acid chlorides are made from carboxylic acids with SOCl₂ (Section 21.3)."},
        {"label": "benzamide + HCl", "react": [M("NC(=O)c1ccccc1", "benzamide")], "cond": "HCl", "prods": ["no acid chloride"], "ok": False, "why": "Uphill: the amide, the least reactive derivative, can't become the most reactive one. With water and heat, acid only hydrolyzes it to benzoic acid."},
        {"label": "benzoic acid + SOCl₂", "react": [M("OC(=O)c1ccccc1", "benzoic acid")], "cond": "SOCl₂", "prods": [PhCOCl, PLUS, "SO₂ + HCl"], "ok": True, "why": "Thionyl chloride turns –OH into a much better leaving group (a chlorosulfite)."}]}]}

P1["rx"]["pred"] = {"title": "Predict the product: swap the nucleophile for the leaving group", "q": "What forms from", "note": "The first case is Worked Example 21.1; the others are reactions of Sections 21.4–21.6, listed here as practice in spotting the leaving group.", "cases": [
    case("benzoyl chloride + 2-propanol", [PhCOCl, PLUS, M("CC(C)O", "2-propanol")], "pyridine", [M("CC(C)OC(=O)c1ccccc1", "isopropyl benzoate"), PLUS, "HCl"], "Leaving group: Cl⁻. Nucleophile: the alcohol oxygen. Replace one by the other.", alt=["2-chloropropane", "benzyl alcohol"]),
    case("benzoyl chloride + cyclohexanol", [PhCOCl, PLUS, M("OC1CCCCC1", "cyclohexanol")], "pyridine", [M("O=C(OC1CCCCC1)c1ccccc1", "cyclohexyl benzoate")], "Alcoholysis of an acid chloride (97%, Section 21.4).", alt=["chlorocyclohexane"]),
    case("acetyl chloride + sodium formate", [AcCl, PLUS, M("O=C[O-]", "formate")], "ether, 25 °C", [M("CC(=O)OC=O", "acetic formic anhydride"), PLUS, "NaCl"], "A carboxylate is the nucleophile, so the product is an anhydride (64%).", alt=["acetic acid"]),
    case("methyl benzoate + ammonia", [M("COC(=O)c1ccccc1", "methyl benzoate"), PLUS, "NH₃"], "ether", [M("NC(=O)c1ccccc1", "benzamide"), PLUS, M("CO", "methanol")], "Leaving group: methoxide (as methanol). Aminolysis of an ester (Section 21.6).", alt=["methylamine"])]}

P1["bank"]["nas"] = [
    ["The usual rate-limiting step of nucleophilic acyl substitution is:", ["addition of the nucleophile", "loss of the leaving group", "protonation of the product", "breaking a C–H bond"], 0, "Section 21.2."],
    ["Aldehydes and ketones don't undergo nucleophilic acyl substitution because:", ["they have no leaving group on the carbonyl carbon", "their carbonyl is not polar", "they can't form tetrahedral intermediates", "they are too reactive"], 0, "–H and –R can't leave."],
    ["Nucleophilic acyl substitution differs from S<sub>N</sub>2 in that it:", ["has two steps, through a tetrahedral intermediate", "occurs with inversion", "happens in one step", "needs a carbocation"], 0, "Addition, then elimination."],
    ["The reactivity order of acid derivatives is:", ["acid chloride > anhydride > thioester > ester > amide", "amide > ester > thioester > anhydride > acid chloride", "ester > amide > acid chloride > anhydride", "all equal"], 0, "Section 21.2."],
    ["Why can't acid chlorides and anhydrides exist for long in living organisms?", ["they react too fast with water", "they are too large", "they are insoluble", "enzymes can't make carbonyls"], 0, "Only acyl phosphates, thioesters, esters and amides are common in nature."],
    ["Amino, methoxyl and methylthio groups lower acyl reactivity because they:", ["donate electrons to the acyl group by resonance", "withdraw electrons inductively", "are bulky", "are good leaving groups"], 0, "The same way they activate aromatic rings."],
    ["A hindered acyl compound reacts with nucleophiles:", ["more slowly", "faster", "at the same rate", "only by S<sub>N</sub>2"], 0, "Steric effects (Section 21.2)."],
    ["CH₃CON(CH₂CH₃)₂ is named:", ["N,N-diethylacetamide", "diethyl acetate", "acetic diethylamide", "N-ethylacetamide"], 0, "N for each substituent on nitrogen."]]

# ================================================================ page 2: 21.3-21.5
P2 = {"rx": {}, "steps": {}, "plan": {}, "bank": {}}
P2["rx"]["acid"] = {"title": "From carboxylic acids", "q": "What forms from", "note": "Reactions and yields from Section 21.3. The DCC case is drawn for benzoic acid and methylamine to show the method; the textbook shows it with amino acids.", "cases": [
    case("2,4,6-trimethylbenzoic acid + SOCl₂", [M("Cc1cc(C)c(C(=O)O)c(C)c1", "2,4,6-trimethylbenzoic acid")], "SOCl₂, CHCl₃", [M("Cc1cc(C)c(C(=O)Cl)c(C)c1", "2,4,6-trimethylbenzoyl chloride"), PLUS, "SO₂ + HCl"], "Thionyl chloride turns –OH into a chlorosulfite, a good leaving group; chloride then substitutes (90%).", alt=["2,4,6-trimethylbenzyl chloride"]),
    case("acetic acid, heated", [M("CC(=O)O", "acetic acid"), "(2 equiv)"], "800 °C", [Ac2O, PLUS, "H₂O"], "Loss of one water from two acids. The high temperature limits this route to acetic anhydride.", alt=["ethyl acetate"], drill="acetic acid (2 equivalents)"),
    case("sodium butanoate + iodomethane", [M("CCCC(=O)[O-]", "butanoate"), PLUS, M("CI", "iodomethane")], "S<sub>N</sub>2", [M("CCCC(=O)OC", "methyl butanoate"), PLUS, "NaI"], "Not an acyl substitution: the carboxylate is the nucleophile in an S<sub>N</sub>2 reaction (97%).", alt=["butanal"]),
    case("benzoic acid + ethanol (Fischer)", [M("OC(=O)c1ccccc1", "benzoic acid"), PLUS, M("CCO", "ethanol")], "HCl catalyst", [M("CCOC(=O)c1ccccc1", "ethyl benzoate"), PLUS, "H₂O"], "Fischer esterification (91%): acid-catalyzed, all steps reversible, driven by excess alcohol.", alt=["diethyl ether"]),
    case("benzoic acid + methylamine, with DCC", [M("OC(=O)c1ccccc1", "benzoic acid"), PLUS, M("CN", "methylamine")], "DCC", [M("CNC(=O)c1ccccc1", "N-methylbenzamide")], "The carbodiimide activates the acid; without it the amine would only make a carboxylate salt.", alt=["methyl benzoate"]),
    case("p-nitrophenylacetic acid + borane", [M("OC(=O)Cc1ccc(cc1)[Nh]", "p-nitrophenylacetic acid")], "1. BH₃, THF  2. H₃O⁺", [M("OCCc1ccc(cc1)[Nh]", "2-(p-nitrophenyl)ethanol")], "Borane reduces –CO₂H faster than any other group, so the nitro group survives (94%). LiAlH₄ would reduce both.", alt=["p-aminophenylacetic acid"])]}

def F(smi, n): return M(smi, n)
P2["steps"]["fischer"] = {"title": "Fischer esterification, step by step (Figure 21.5)", "note": "Drawn for benzoic acid and methanol, the textbook's isotope-labeling example (Section 21.3); formal charges circled. The ¹⁸O label from the methanol ends up in the ester.", "steps": [
    {"d": [M("OC(=O)c1ccccc1", "benzoic acid"), "+ H⁺ →", F("OC(=[OH+])c1ccccc1", "protonated acid")], "t": "<b>1. Protonation</b> of the carbonyl oxygen gives the acid a positive charge and makes it far more reactive toward nucleophiles."},
    {"d": [F("OC(=[OH+])c1ccccc1", "protonated acid"), "+", M("C[18OH]", "methanol"), "→", F("C[18OH+]C(O)(O)c1ccccc1", "adduct")], "t": "<b>2. Nucleophilic addition</b> of the alcohol gives a tetrahedral intermediate."},
    {"d": [F("C[18OH+]C(O)(O)c1ccccc1", "adduct"), "→", F("C[18O]C(O)([OH2+])c1ccccc1", "protonated intermediate")], "t": "<b>3. Proton transfer</b> turns an –OH into –OH₂⁺, a good leaving group (water)."},
    {"d": [F("C[18O]C(O)([OH2+])c1ccccc1", "protonated intermediate"), "→", M("C[18O]C(=O)c1ccccc1", "methyl benzoate"), "+ H₂O + H⁺"], "t": "<b>4. Loss of water</b> and of H⁺ gives the ester and regenerates the catalyst. The ¹⁸O stays in the ester, so the acid's C–OH bond and the alcohol's O–H bond are the ones that break."}]}

P2["plan"]["ester"] = {"title": "Plan an ester or an amide", "q": "Which route makes", "intro": "Split an ester into its acid part and its alcohol part; split an amide into its acid part and its amine part.",
    "note": "Worked Examples 21.2 and 21.3. The ✗ routes were added here to show common mistakes; the acid-chloride route to the ester follows Section 21.4.", "targets": [
    {"label": "propyl o-bromobenzoate", "mol": M("CCCOC(=O)c1ccccc1Br", "propyl o-bromobenzoate"), "routes": [
        {"label": "o-bromobenzoic acid + 1-propanol, HCl", "react": [M("OC(=O)c1ccccc1Br", "o-bromobenzoic acid"), PLUS, M("CCCO", "1-propanol")], "cond": "HCl catalyst", "prods": [M("CCCOC(=O)c1ccccc1Br", "propyl o-bromobenzoate"), PLUS, "H₂O"], "ok": True, "why": "Fischer esterification: the acyl part from the acid, the –OR part from the alcohol."},
        {"label": "o-bromobenzoyl chloride + 1-propanol", "react": [M("O=C(Cl)c1ccccc1Br", "o-bromobenzoyl chloride"), PLUS, M("CCCO", "1-propanol")], "cond": "pyridine", "prods": [M("CCCOC(=O)c1ccccc1Br", "propyl o-bromobenzoate")], "ok": True, "why": "Alcoholysis of the acid chloride also works."},
        {"label": "o-bromobenzoic acid + 2-propanol, HCl", "react": [M("OC(=O)c1ccccc1Br", "o-bromobenzoic acid"), PLUS, M("CC(C)O", "2-propanol")], "cond": "HCl catalyst", "prods": [M("CC(C)OC(=O)c1ccccc1Br", "isopropyl o-bromobenzoate")], "ok": False, "why": "The wrong alcohol: this gives the isopropyl ester, not the propyl ester."},
        {"label": "propyl benzoate + Br₂, FeBr₃", "react": [M("CCCOC(=O)c1ccccc1", "propyl benzoate")], "cond": "Br₂, FeBr₃", "prods": [M("CCCOC(=O)c1cccc(Br)c1", "propyl m-bromobenzoate")], "ok": False, "why": "The ester group is a meta director (Section 16.4): bromination puts Br meta, not ortho."}]},
    {"label": "N-methylpropanamide", "mol": M("CCC(=O)NC", "N-methylpropanamide"), "routes": [
        {"label": "propanoyl chloride + 2 CH₃NH₂", "react": [M("CCC(=O)Cl", "propanoyl chloride"), PLUS, M("CN", "methylamine"), "(2 equiv)"], "cond": "", "prods": [M("CCC(=O)NC", "N-methylpropanamide"), PLUS, "CH₃NH₃⁺ Cl⁻"], "ok": True, "why": "One equivalent of amine reacts, the second takes up the HCl."},
        {"label": "propanoic acid + CH₃NH₂", "react": [M("CCC(=O)O", "propanoic acid"), PLUS, M("CN", "methylamine")], "cond": "", "prods": [M("CCC(=O)[O-]", "propanoate"), PLUS, "CH₃NH₃⁺"], "ok": False, "why": "The amine is a base: it makes the unreactive carboxylate salt. An activator such as DCC is needed."},
        {"label": "propanoyl chloride + (CH₃)₃N", "react": [M("CCC(=O)Cl", "propanoyl chloride"), PLUS, M("CN(C)C", "trimethylamine")], "cond": "", "prods": ["no amide"], "ok": False, "why": "A trisubstituted amine has no N–H to lose, so it can't form an amide."}]}]}

P2["rx"]["halide"] = {"title": "Reactions of acid chlorides", "q": "What forms from", "note": "Reactions and yields from Section 21.4. The hydrolysis is drawn for acetyl chloride; the textbook gives it as a general reaction.", "cases": [
    case("acetyl chloride + water", [AcCl, PLUS, "H₂O"], "pyridine", [M("CC(=O)O", "acetic acid"), PLUS, "HCl"], "Hydrolysis. Pyridine or NaOH takes up the HCl.", alt=["ethanol"]),
    case("4-(hydroxymethyl)cyclohexanol + acetyl chloride", [M("OCC1CCC(O)CC1", "4-(hydroxymethyl)cyclohexanol"), PLUS, AcCl], "pyridine", [M("CC(=O)OCC1CCC(O)CC1", "(4-hydroxycyclohexyl)methyl acetate")], "Steric hindrance: primary &gt; secondary &gt; tertiary, so only the primary –OH is esterified.", alt=["the secondary acetate"]),
    case("2-methylpropanoyl chloride + ammonia", [M("CC(C)C(=O)Cl", "2-methylpropanoyl chloride"), PLUS, "2 NH₃"], "", [M("CC(C)C(N)=O", "2-methylpropanamide"), PLUS, "NH₄Cl"], "Aminolysis: two equivalents, one to react, one for the HCl.", alt=["2-methylpropanoic acid"]),
    case("3,4,5-trimethoxybenzoyl chloride + morpholine", [M("COc1cc(C(=O)Cl)cc(OC)c1OC", "3,4,5-trimethoxybenzoyl chloride"), PLUS, M("C1COCCN1", "morpholine")], "NaOH, H₂O", [M("COc1cc(C(=O)N2CCOCC2)cc(OC)c1OC", "trimetozine")], "The sedative trimetozine. Cheap NaOH, not a second equivalent of amine, takes up the HCl.", alt=["an ester"]),
    case("benzoyl chloride + LiAlH₄", [PhCOCl], "1. LiAlH₄, ether  2. H₃O⁺", [M("OCc1ccccc1", "benzyl alcohol")], "Hydride substitutes for Cl to give an aldehyde, which is reduced again (96%).", alt=["benzaldehyde"]),
    case("benzoyl chloride + methylmagnesium bromide", [PhCOCl], "1. 2 CH₃MgBr, ether  2. H₃O⁺", [M("CC(C)(O)c1ccccc1", "2-phenyl-2-propanol")], "The first equivalent gives acetophenone, which adds a second equivalent at once (92%).", alt=["acetophenone"]),
    case("(E)-2,4-dimethyl-2-hexenoyl chloride + lithium diethylcopper", [M(MANCL, "(E)-2,4-dimethyl-2-hexenoyl chloride")], "(CH₃CH₂)₂CuLi, ether, −78 °C", [M(MANK, "manicone")], "A Gilman reagent stops at the ketone: manicone, an ant pheromone (92%). Only acid chlorides react this way.", alt=["a tertiary alcohol"])]}

P2["rx"]["anh"] = {"title": "Acid anhydrides", "q": "What forms from", "note": "Reactions from Section 21.5.", "cases": [
    case("benzoyl chloride + sodium acetate", [PhCOCl, PLUS, M("CC(=O)[O-]", "acetate")], "ether", [M("CC(=O)OC(=O)c1ccccc1", "acetic benzoic anhydride"), PLUS, "NaCl"], "Anhydrides are made from an acid chloride and a carboxylate.", alt=["benzoic acid"]),
    case("salicylic acid + acetic anhydride", [M("OC(=O)c1ccccc1O", "salicylic acid"), PLUS, Ac2O], "NaOH, H₂O", [M("CC(=O)Oc1ccccc1C(=O)O", "aspirin"), PLUS, M("CC(=O)[O-]", "acetate")], "Acetylation of the phenol –OH: the commercial synthesis of aspirin.", alt=["methyl salicylate"]),
    case("p-hydroxyaniline + acetic anhydride", [M("Nc1ccc(O)cc1", "p-hydroxyaniline"), PLUS, Ac2O], "NaOH, H₂O", [M("CC(=O)Nc1ccc(O)cc1", "acetaminophen"), PLUS, M("CC(=O)[O-]", "acetate")], "Only the more nucleophilic –NH₂ reacts, not the –OH: acetaminophen.", alt=["p-acetoxyaniline"])]}

P2["bank"]["acyl"] = [
    ["Carboxylic acids are converted into acid chlorides with:", ["SOCl₂", "HCl", "NaCl", "Cl₂ and light"], 0, "Through an acyl chlorosulfite."],
    ["In Fischer esterification, ester formation is favored by:", ["a large excess of alcohol", "a large excess of water", "a base", "removing the acid catalyst"], 0, "K is close to 1."],
    ["¹⁸O-labeled methanol and benzoic acid give methyl benzoate in which the label is:", ["in the ester", "in the water", "lost as CO₂", "split evenly"], 0, "The acid's C–OH bond breaks."],
    ["Why can't an amine and a carboxylic acid simply be mixed to make an amide?", ["the amine deprotonates the acid to an unreactive carboxylate", "amines are not nucleophiles", "amides are unstable", "water is needed"], 0, "DCC activation is used instead."],
    ["Borane (BH₃/THF) reduces p-nitrophenylacetic acid to:", ["2-(p-nitrophenyl)ethanol", "p-aminophenylacetic acid", "p-nitrotoluene", "an aldehyde"], 0, "94%; the nitro group survives."],
    ["Benzoyl chloride + 2 CH₃MgBr, then H₃O⁺, gives:", ["2-phenyl-2-propanol", "acetophenone", "benzyl alcohol", "benzoic acid"], 0, "92%."],
    ["Which reagent turns an acid chloride into a ketone and stops there?", ["a lithium diorganocopper reagent", "a Grignard reagent", "LiAlH₄", "water"], 0, "Gilman reagents react only with acid chlorides."],
    ["Making an amide from an acid chloride needs two equivalents of amine because:", ["the second takes up the HCl", "two amide bonds form", "the first is destroyed", "it speeds up the reaction"], 0, "Or one equivalent plus NaOH."],
    ["Acetaminophen is made from p-hydroxyaniline and acetic anhydride. Which group reacts?", ["–NH₂", "–OH", "both", "the ring"], 0, "The more nucleophilic group."],
    ["Anhydrides are called inefficient acylating agents because:", ["half the molecule leaves as a carboxylate", "they don't react", "they explode", "they need high heat"], 0, "Section 21.5."]]

# ================================================================ page 3: 21.6-21.7
P3 = {"rx": {}, "steps": {}, "plan": {}, "bank": {}}
P3["rx"]["ester"] = {"title": "Reactions of esters", "q": "What forms from", "note": "Reactions and yields from Section 21.6. The ¹⁸O case is the textbook's labeling experiment.", "cases": [
    case("ethyl propanoate (¹⁸O in the ether oxygen) + NaOH", [M("CCC(=O)[18O]CC", "ethyl propanoate")], "1. NaOH, H₂O  2. H₃O⁺", [M("CCC(=O)O", "propanoic acid"), PLUS, M("CC[18OH]", "ethanol")], "Saponification. The label ends up in the ethanol, so the C–OR′ bond is the one that breaks.", alt=["propanoic acid with the label"]),
    case("methyl benzoate + ammonia", [M("COC(=O)c1ccccc1", "methyl benzoate")], "NH₃, ether", [M("NC(=O)c1ccccc1", "benzamide"), PLUS, M("CO", "methanol")], "Aminolysis; rarely used, because acid chlorides are easier.", alt=["methylamine"]),
    case("ethyl 2-pentenoate + LiAlH₄", [M("CCC=CC(=O)OCC", "ethyl 2-pentenoate")], "1. LiAlH₄, ether  2. H₃O⁺", [M("CCC=CCO", "2-penten-1-ol"), PLUS, M("CCO", "ethanol")], "Hydride adds, ethoxide leaves, the aldehyde is reduced again (92%). The C=C is not touched.", alt=["pentanoic acid"]),
    case("a five-membered lactone + LiAlH₄", [M("CC1CCC(=O)O1", "γ-valerolactone")], "1. LiAlH₄, ether  2. H₃O⁺", [M("CC(O)CCCO", "1,4-pentanediol")], "A cyclic ester gives a diol (86%).", alt=["a cyclic ether"], drill="γ-valerolactone"),
    case("ethyl dodecanoate + DIBAH", [M("CCCCCCCCCCCC(=O)OCC", "ethyl dodecanoate")], "1. DIBAH, toluene, −78 °C  2. H₃O⁺", [M("CCCCCCCCCCCC=O", "dodecanal"), PLUS, M("CCO", "ethanol")], "One equivalent of DIBAH at −78 °C stops at the aldehyde (88%).", alt=["1-dodecanol"]),
    case("methyl benzoate + phenylmagnesium bromide", [M("COC(=O)c1ccccc1", "methyl benzoate")], "1. 2 C₆H₅MgBr, ether  2. H₃O⁺", [M("OC(c1ccccc1)(c1ccccc1)c1ccccc1", "triphenylmethanol")], "Two equivalents: substitution gives benzophenone, which adds a second (96%).", alt=["benzophenone"])]}

P3["steps"]["sapon"] = {"title": "Saponification, step by step (Figure 21.8)", "note": "Drawn for ethyl propanoate (Section 21.6); formal charges circled.", "steps": [
    {"d": [M("CCC(=O)OCC", "ethyl propanoate"), "+ OH⁻ →", M("CCC([O-])(O)OCC", "tetrahedral intermediate")], "t": "<b>1. Addition.</b> Hydroxide adds to the ester carbonyl to give a tetrahedral alkoxide intermediate."},
    {"d": [M("CCC([O-])(O)OCC", "tetrahedral intermediate"), "→", M("CCC(=O)O", "propanoic acid"), "+", M("CC[O-]", "ethoxide")], "t": "<b>2. Elimination.</b> The C=O re-forms and ethoxide ion leaves."},
    {"d": [M("CCC(=O)O", "propanoic acid"), "+", M("CC[O-]", "ethoxide"), "→", M("CCC(=O)[O-]", "propanoate"), "+", M("CCO", "ethanol")], "t": "<b>3. Acid–base.</b> The acid is deprotonated at once. This final step pulls the whole reaction to completion (and uses up the base, so a full equivalent is needed)."},
    {"d": [M("CCC(=O)[O-]", "propanoate"), "+ H₃O⁺ →", M("CCC(=O)O", "propanoic acid")], "t": "<b>4. Acidification</b>, in a separate step after saponification, gives the carboxylic acid."}]}

P3["rx"]["amide"] = {"title": "Reactions of amides", "q": "What forms from", "note": "Reduction from Section 21.7 (95%); the hydrolyses are drawn for benzamide to show the general reactions the textbook gives.", "cases": [
    case("benzamide + aqueous acid, heat", [M("NC(=O)c1ccccc1", "benzamide")], "H₃O⁺, heat", [M("OC(=O)c1ccccc1", "benzoic acid"), PLUS, "NH₄⁺"], "Water adds to the protonated amide; NH₃ leaves and is protonated. Harsher conditions than for esters.", alt=["benzylamine"]),
    case("benzamide + aqueous base, heat", [M("NC(=O)c1ccccc1", "benzamide")], "NaOH, H₂O, heat", [M("[O-]C(=O)c1ccccc1", "benzoate"), PLUS, "NH₃"], "Harder still, because amide ion (⁻NH₂) is a poor leaving group.", alt=["benzaldehyde"]),
    case("N-methyldodecanamide + LiAlH₄", [M("CCCCCCCCCCCC(=O)NC", "N-methyldodecanamide")], "1. LiAlH₄, ether  2. H₂O", [M("CCCCCCCCCCCCNC", "dodecylmethylamine")], "C=O becomes CH₂: the oxygen leaves (as an aluminate), giving an iminium ion that is reduced again. Only amides do this.", alt=["1-dodecanol"])]}

P3["plan"]["amine"] = {"title": "An amine from an amide", "q": "Which route makes", "intro": "Look for a CH₂ next to the nitrogen and replace it with C=O: that's the amide to reduce.",
    "note": "Worked Example 21.4. The ✗ routes were added here to show the carbon count and where the C=O sits.", "targets": [
    {"label": "N-ethylaniline", "mol": M("CCNc1ccccc1", "N-ethylaniline"), "routes": [
        {"label": "N-phenylacetamide + LiAlH₄", "react": [M("CC(=O)Nc1ccccc1", "N-phenylacetamide")], "cond": "1. LiAlH₄, ether  2. H₂O", "prods": [M("CCNc1ccccc1", "N-ethylaniline")], "ok": True, "why": "The CH₂ next to nitrogen was the C=O."},
        {"label": "N-phenylformamide + LiAlH₄", "react": [M("O=CNc1ccccc1", "N-phenylformamide")], "cond": "1. LiAlH₄, ether  2. H₂O", "prods": [M("CNc1ccccc1", "N-methylaniline")], "ok": False, "why": "One carbon short: this gives N-methylaniline."},
        {"label": "N-ethylbenzamide + LiAlH₄", "react": [M("CCNC(=O)c1ccccc1", "N-ethylbenzamide")], "cond": "1. LiAlH₄, ether  2. H₂O", "prods": [M("CCNCc1ccccc1", "N-ethylbenzylamine")], "ok": False, "why": "The C=O was on the ring side: reducing it gives N-ethylbenzylamine, with a CH₂ between the ring and nitrogen."}]}]}

P3["bank"]["ea"] = [
    ["Ester hydrolysis in base is called:", ["saponification", "esterification", "transesterification", "aminolysis"], 0, "From <i>sapo</i>, soap."],
    ["Saponification of ethyl propanoate labeled with ¹⁸O in the ether oxygen puts the label in:", ["ethanol", "propanoic acid", "water", "both products"], 0, "The C–OR′ bond breaks."],
    ["Esters + LiAlH₄ give:", ["primary alcohols", "aldehydes", "ketones", "amines"], 0, "Through an aldehyde."],
    ["To stop an ester reduction at the aldehyde, use:", ["1 equivalent of DIBAH at −78 °C", "excess LiAlH₄", "NaBH₄ and heat", "H₃O⁺"], 0, "88% for dodecanal."],
    ["Methyl benzoate + 2 PhMgBr, then H₃O⁺, gives:", ["triphenylmethanol", "benzophenone", "benzyl alcohol", "benzoic acid"], 0, "96%."],
    ["Amides are abundant in living things because they:", ["are stable in water", "react fast with water", "are acidic", "are volatile"], 0, "Proteins are polyamides."],
    ["LiAlH₄ reduces an amide to:", ["an amine", "an alcohol", "an aldehyde", "a carboxylic acid"], 0, "C=O → CH₂."],
    ["Basic amide hydrolysis is harder than acidic hydrolysis because:", ["⁻NH₂ is a very poor leaving group", "amides are acidic", "hydroxide is a weak nucleophile", "ammonia is a strong acid"], 0, "Section 21.7."],
    ["Cyclic esters and cyclic amides are called:", ["lactones and lactams", "lactams and lactones", "anhydrides and imides", "acetals and aminals"], 0, "Lactone = ester; lactam = amide."]]

# ================================================================ page 4: 21.8-21.10, Chemistry Matters
P4 = {"rx": {}, "ir": {}, "nmr": {}, "bars": {}, "steps": {}, "bank": {}}
P4["rx"]["bio"] = {"title": "Biological acyl substitutions", "q": "What forms from", "note": "Section 21.8. Coenzyme A and the acyl adenylate are written as text; glucosamine is drawn without its anomeric configuration.", "cases": [
    case("coenzyme A + acetyl adenylate", ["CoA–SH", PLUS, "acetyl adenylate (acetyl–O–AMP)"], "enzyme", ["CH₃CO–SCoA (acetyl CoA)", PLUS, "AMP"], "The thiol of CoA attacks the acyl adenylate, a mixed anhydride: thioester formation.", alt=["acetic acid"]),
    case("glucosamine + acetyl CoA", [M(GLCN, "glucosamine"), PLUS, "CH₃CO–SCoA"], "enzyme", [M("C([C@@H]1[C@H]([C@@H]([C@H](C(O1)O)NC(C)=O)O)O)O", "N-acetylglucosamine"), PLUS, "HS–CoA"], "Aminolysis of a thioester: N-acetylglucosamine, a component of cartilage.", alt=["an ester of glucosamine"])]}

P4["rx"]["poly"] = {"title": "Step-growth polymers", "q": "What forms from", "note": "Section 21.9 and Table 21.2. Polymers are written as text.", "cases": [
    case("adipic acid + hexamethylenediamine", [M("OC(=O)CCCCC(=O)O", "adipic acid"), PLUS, M("NCCCCCCN", "hexamethylenediamine")], "280 °C", ["nylon 66, –[NH(CH₂)₆NHCO(CH₂)₄CO]ₙ–", PLUS, "H₂O"], "Each partner forms two amide bonds. 66: six carbons in the diamine, six in the diacid.", alt=["a polyester"]),
    case("dimethyl terephthalate + ethylene glycol", [M("COC(=O)c1ccc(C(=O)OC)cc1", "dimethyl terephthalate"), PLUS, M("OCCO", "ethylene glycol")], "200 °C", ["Dacron / Mylar, a polyester", PLUS, "CH₃OH"], "Transesterification, over and over. Mylar film's tensile strength nearly equals steel's.", alt=["a nylon"]),
    case("diphenyl carbonate + bisphenol A", [M("O=C(Oc1ccccc1)Oc1ccccc1", "diphenyl carbonate"), PLUS, M("CC(C)(c1ccc(O)cc1)c1ccc(O)cc1", "bisphenol A")], "300 °C", ["Lexan, a polycarbonate", PLUS, M("Oc1ccccc1", "phenol")], "A polyester of carbonic acid; very high impact strength (bicycle helmets).", alt=["a polyamide"], answer="Lexan (a polycarbonate) + phenol"),
    case("lactic acid, heated", [M("CC(O)C(=O)O", "lactic acid")], "heat", ["poly(lactic acid), PLA", PLUS, "H₂O"], "Biodegradable polyesters (PGA, PLA, PHB) are broken down by ester hydrolysis; PGA–PLA copolymers make dissolving sutures.", alt=["polyethylene"])]}

P4["ir"]["deriv"] = {"title": "IR: carbonyl bands of acid derivatives", "note": "C=O positions from Section 21.10 (Table 21.3), drawn schematically; C–H and other bands are typical values. Not measured spectra.", "spectra": [
    {"label": "acetyl chloride", "bands": [[2950, 40, 0.3, ""], [1810, 30, 0.95, "C=O 1810"], [1360, 30, 0.35, ""], [950, 40, 0.45, ""]],
     "text": "Acid chlorides absorb near 1810 cm⁻¹: chlorine withdraws electrons inductively, shortening and stiffening the C=O."},
    {"label": "acetic anhydride", "bands": [[2950, 40, 0.25, ""], [1820, 25, 0.8, "1820"], [1760, 25, 0.95, "1760"], [1120, 50, 0.7, ""]],
     "text": "Anhydrides show a pair of carbonyl bands, at 1820 and 1760 cm⁻¹."},
    {"label": "ethyl acetate", "bands": [[2980, 50, 0.35, ""], [1735, 30, 0.95, "C=O 1735"], [1240, 50, 0.8, "C–O"], [1050, 40, 0.5, ""]],
     "text": "Esters absorb at 1735 cm⁻¹, a little higher than aldehydes (1730 cm⁻¹) or ketones (1715 cm⁻¹)."},
    {"label": "acetamide", "bands": [[3350, 120, 0.55, "N–H"], [3180, 100, 0.5, ""], [1690, 35, 0.95, "C=O 1690"], [1600, 30, 0.6, ""]],
     "text": "Amides absorb at the low end: nitrogen's lone pair delocalizes into the C=O (resonance), lengthening the bond. N,N-Dimethylacetamide is at 1650 cm⁻¹."}]}
P4["nmr"]["etoac"] = {"title": "¹H NMR of ethyl acetate", "note": "Shifts from Figure 21.11, drawn schematically; areas are the proton counts.", "spectra": [
    {"label": "ethyl acetate", "max": 5, "mol": M("CCOC(C)=O", "ethyl acetate"), "signals": [[4.10, 4, 2, "–OCH₂–, q (2H)"], [2.01, 1, 3, "CH₃C=O, s (3H)"], [1.23, 3, 3, "–CH₃, t (3H)"]],
     "text": "Hydrogens on the carbon next to a C=O absorb near 2 δ (the acetyl CH₃ at 2.01 δ). The –OCH₂– protons are further deshielded by the neighboring oxygen (4.10 δ)."}]}
P4["bars"]["c13"] = {"title": "¹³C NMR: where carbonyl carbons absorb", "unit": "δ", "keyA": "carbonyl carbon", "keyB": "",
    "rows": [[n, v, "", 0] for n, v in [("acetone", 205.6), ("acetaldehyde", 201.0), ("acetic acid", 177.3), ("acetamide", 172.6), ("ethyl acetate", 170.7), ("acetyl chloride", 170.3), ("acetic anhydride", 166.9)]],
    "text": "Aldehydes and ketones absorb near 200 δ; acid derivatives all fall in 160–180 δ, too close together to tell them apart reliably.",
    "note": "Values from Section 21.10."}
P4["steps"]["lactam"] = {"title": "β-Lactam antibiotics", "note": "Structures from Chemistry Matters; the four-membered β-lactam ring is highlighted. Configurations checked with RDKit: penicillin G is (2S,5R,6R).", "steps": [
    {"d": [M(PENG, "benzylpenicillin (penicillin G)", hl=ring4(PENG))], "t": "<b>Penicillin G.</b> A four-membered lactam (cyclic amide) fused to a five-membered sulfur ring, with an acylamino side chain (RCONH–) next to the lactam carbonyl. Changing that side chain gives hundreds of analogs."},
    {"d": [M(AMP, "ampicillin", hl=ring4(AMP))], "t": "<b>Ampicillin</b> has an α-aminophenylacetamido side chain, PhCH(NH₂)CONH–."},
    {"d": [M(CEPH, "cephalexin", hl=ring4(CEPH))], "t": "<b>Cephalexin</b> (Keflex), a cephalosporin: the β-lactam is fused to an unsaturated six-membered sulfur ring. Cephalosporins generally have much greater antibacterial activity than penicillins, especially against resistant bacteria."},
    {"d": ["β-lactam + transpeptidase–OH", "→", "ring-opened acyl–enzyme (inactive)"], "t": "<b>How they work.</b> The strained β-lactam acylates the transpeptidase enzyme that builds and repairs bacterial cell walls: a nucleophilic acyl substitution. With the wall weakened, the cell ruptures."}]}
P4["bank"]["more"] = [
    ["The most common thioesters in nature are:", ["acyl CoA's", "acyl phosphates", "lactones", "nylons"], 0, "Such as acetyl CoA."],
    ["N-Acetylglucosamine is made from glucosamine and acetyl CoA by:", ["aminolysis of a thioester", "ester hydrolysis", "a Grignard reaction", "reduction"], 0, "Section 21.8."],
    ["Nylon 66 is made from:", ["adipic acid and hexamethylenediamine", "ethylene glycol and terephthalic acid", "ethylene", "lactic acid"], 0, "Six carbons each."],
    ["Nylons and polyesters are:", ["step-growth polymers", "chain-growth polymers", "addition polymers of alkenes", "natural rubbers"], 0, "Bonds form between difunctional monomers."],
    ["An acid anhydride shows how many C=O IR bands?", ["two (1820 and 1760 cm⁻¹)", "one at 1810 cm⁻¹", "one at 1690 cm⁻¹", "none"], 0, "Section 21.10."],
    ["Which absorbs at the lowest C=O wavenumber?", ["N,N-dimethylacetamide (1650 cm⁻¹)", "acetyl chloride (1810 cm⁻¹)", "ethyl acetate (1735 cm⁻¹)", "acetone (1715 cm⁻¹)"], 0, "Amide resonance lengthens the C=O."],
    ["The carbonyl carbons of acid derivatives absorb in ¹³C NMR at:", ["160–180 δ", "near 200 δ", "50–80 δ", "100–150 δ"], 0, "Aldehydes and ketones: near 200."],
    ["Penicillin was isolated in 1939 by:", ["Florey and Chain", "Fleming", "Pasteur", "Carothers"], 0, "Fleming, Florey and Chain shared the 1945 Nobel Prize."],
    ["β-Lactam antibiotics kill bacteria by:", ["acylating the transpeptidase that builds cell walls", "dissolving DNA", "blocking photosynthesis", "oxidizing membranes"], 0, "Chemistry Matters."]]

for name, data in (("learn-21-basics", P1), ("learn-21-acids", P2), ("learn-21-esters", P3), ("learn-21-more", P4)):
    d = os.path.join(HERE, name, "source"); os.makedirs(d, exist_ok=True)
    json.dump(data, open(os.path.join(d, "structures.json"), "w"), ensure_ascii=False)
    print(name, round(os.path.getsize(os.path.join(d, "structures.json")) / 1024), "KB")
