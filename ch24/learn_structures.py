"""Structures and tool data for the three Chapter 24 section pages (RDKit).

Writes learn-24-basicity (24.1-24.5), learn-24-synthesis (24.6-24.8) and
learn-24-hetero (24.9-24.10) structures.json. Reactions, conditions, yields and
spectrum values are the textbook's unless a note says an example was chosen only
to show a rule. Run: python3 learn_structures.py
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tools"))
from molsvg import entry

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

ANILINE = M("Nc1ccccc1", "aniline")
PYRIDINE = M("c1ccncc1", "pyridine")
PYRROLE = M("c1cc[nH]c1", "pyrrole")

# ================================================================ page 1: 24.1-24.5
P1 = {"names": {}, "bars": {}, "steps": {}, "rx": {}, "bank": {}}
P1["names"]["amines"] = {"title": "Name that amine", "note": "Names and compounds from Section 24.1.", "items": [
    {"mol": M("CC(C)(C)N", ""), "name": "tert-butylamine", "why": "A simple primary amine: the alkyl group's name plus <i>-amine</i>."},
    {"mol": M("NC1CCCCC1", ""), "name": "cyclohexylamine", "why": "Cyclohexyl + <i>-amine</i>."},
    {"mol": ANILINE, "name": "aniline", "why": "The common name for phenylamine, the simplest arylamine."},
    {"mol": M("CC1(C)CCC(N)CC1", ""), "name": "4,4-dimethylcyclohexanamine", "why": "The other way: replace the parent's final <i>-e</i> with <i>-amine</i>."},
    {"mol": M("NCCCCN", ""), "name": "1,4-butanediamine", "why": "Two amino groups on butane: <i>-diamine</i>."},
    {"mol": M("CCC(N)C(=O)O", ""), "name": "2-aminobutanoic acid", "why": "With a higher-priority group, –NH₂ is an <i>amino</i> substituent."},
    {"mol": M("Nc1ccc(C(=O)O)c(N)c1", ""), "name": "2,4-diaminobenzoic acid", "why": "Two amino substituents on benzoic acid."},
    {"mol": M("CC(=O)CCN", ""), "name": "4-amino-2-butanone", "why": "The ketone is the parent; –NH₂ is a substituent."},
    {"mol": M("c1ccc(Nc2ccccc2)cc1", ""), "name": "diphenylamine", "why": "A symmetrical secondary amine: <i>di-</i> prefix."},
    {"mol": M("CCN(CC)CC", ""), "name": "triethylamine", "why": "A symmetrical tertiary amine: <i>tri-</i> prefix."},
    {"mol": M("CCCN(C)C", ""), "name": "N,N-dimethylpropylamine", "why": "Unsymmetrical: the largest group (propyl) is the parent; the methyls are <i>N</i>-substituents."},
    {"mol": M("CCN(C)C1CCCCC1", ""), "name": "N-ethyl-N-methylcyclohexylamine", "why": "Cyclohexylamine is the parent, with an <i>N</i>-ethyl and an <i>N</i>-methyl group."}]}
P1["names"]["rings"] = {"title": "Name that heterocycle", "note": "The parent heterocycles of Section 24.1; the nitrogen is always position 1.", "items": [
    {"mol": PYRIDINE, "name": "pyridine", "why": "Six-membered, aromatic, one N."},
    {"mol": PYRROLE, "name": "pyrrole", "why": "Five-membered, aromatic, one N–H."},
    {"mol": M("c1ccc2ncccc2c1", ""), "name": "quinoline", "why": "Pyridine fused to benzene, with N next to the ring fusion."},
    {"mol": M("c1c[nH]cn1", ""), "name": "imidazole", "why": "Five-membered, aromatic, two nitrogens."},
    {"mol": M("c1ccc2[nH]ccc2c1", ""), "name": "indole", "why": "Pyrrole fused to benzene."},
    {"mol": M("c1cncnc1", ""), "name": "pyrimidine", "why": "Six-membered, aromatic, two nitrogens 1,3."},
    {"mol": M("C1CCNC1", ""), "name": "pyrrolidine", "why": "Saturated five-membered ring: a secondary alkylamine."},
    {"mol": M("C1CCNCC1", ""), "name": "piperidine", "why": "Saturated six-membered ring."}]}
P1["bars"]["t241"] = {"title": "Table 24.1: basicity of some common amines", "unit": "", "keyA": "pK<sub>a</sub> of the ammonium ion (higher = stronger base)", "keyB": "",
    "rows": [["ammonia", 9.26, "", 0], ["methylamine", 10.64, "", 0], ["ethylamine", 10.75, "", 0], ["diethylamine", 10.98, "", 0], ["pyrrolidine", 11.27, "", 0],
             ["triethylamine", 10.76, "", 0], ["aniline", 4.63, "", 0], ["pyridine", 5.25, "", 0], ["pyrimidine", 1.3, "", 0], ["pyrrole", 0.4, "", 0], ["imidazole", 6.95, "", 0]],
    "text": "Simple alkylamines all sit near 10–11. Arylamines and the aromatic heterocycles are far weaker bases, and pyrrole is hardly basic at all.",
    "note": "Values from Table 24.1."}
P1["bars"]["t242"] = {"title": "Table 24.2: base strength of p-substituted anilines", "unit": "", "keyA": "pK<sub>a</sub> of the p-Y-anilinium ion", "keyB": "",
    "rows": [["Y = –NH₂", 6.15, "", 0], ["Y = –OCH₃", 5.34, "", 0], ["Y = –CH₃", 5.08, "", 0], ["Y = –H", 4.63, "", 0], ["Y = –Cl", 3.98, "", 0], ["Y = –Br", 3.86, "", 0], ["Y = –CN", 1.74, "", 0], ["Y = –NO₂", 1.00, "", 0]],
    "text": "Activating (electron-donating) groups raise the basicity; deactivating (electron-withdrawing) groups lower it, the same order as their effect on electrophilic aromatic substitution.",
    "note": "Values from Table 24.2."}
P1["bars"]["bp"] = {"title": "Hydrogen bonding raises the boiling point", "unit": "°C", "keyA": "secondary amine", "keyB": "alkane of about the same molecular weight",
    "rows": [["diethylamine (73 amu)", 56.3, "pentane (72 amu)", 36.1]],
    "text": "Primary and secondary amines hydrogen-bond to one another, so they boil higher than alkanes of similar size. Amines with fewer than five carbons are generally water-soluble.",
    "note": "Values from Section 24.2."}
P1["steps"]["extract"] = {"title": "Figure 24.4, step by step: separating an amine from a neutral compound", "note": "Section 24.3. Drawn for cyclohexylamine, an amine chosen here only to show the method.", "steps": [
    {"d": [M("NC1CCCCC1", "amine"), PLUS, "neutral compound", "in ether"], "t": "<b>1.</b> Both compounds are dissolved in an organic solvent, such as ether."},
    {"d": [M("NC1CCCCC1", "amine"), "+ HCl(aq) →", M("[NH3+]C1CCCCC1.[Cl-]", "ammonium chloride")], "t": "<b>2.</b> Shaking with dilute aqueous HCl protonates the amine. The ammonium salt dissolves in the water layer; the neutral compound stays in the ether and is drawn off."},
    {"d": [M("[NH3+]C1CCCCC1.[Cl-]", "ammonium chloride"), "+ NaOH(aq) →", M("NC1CCCCC1", "amine"), "+ NaCl + H₂O"], "t": "<b>3.</b> Adding base to the water layer gives back the free amine, which is then extracted into fresh ether."}]}
P1["steps"]["hh"] = {"title": "Worked example, Section 24.5: methylamine at pH 7.3", "note": "Henderson–Hasselbalch equation; pK<sub>a</sub> of methylammonium ion 10.64 (Table 24.1).", "steps": [
    {"d": [M("CN", "methylamine"), "+ H₂O ⇌", M("C[NH3+]", "methylammonium ion"), "+ OH⁻"], "t": "<b>1.</b> A 0.0010 M solution of methylamine at pH 7.3, the pH inside cells. How much is protonated?"},
    {"d": ["log([RNH₂]/[RNH₃⁺]) = pH − pK<sub>a</sub> = 7.3 − 10.64 = −3.34"], "t": "<b>2.</b> The Henderson–Hasselbalch equation, written for the amine (A⁻) and the ammonium ion (HA)."},
    {"d": ["[RNH₂]/[RNH₃⁺] = 10<sup>−3.34</sup> = 4.6 × 10⁻⁴"], "t": "<b>3.</b> Take the antilog: there is one neutral amine for every 2200 or so ammonium ions."},
    {"d": ["[RNH₃⁺] ≈ 0.0010 M,  [RNH₂] ≈ 5 × 10⁻⁷ M"], "t": "<b>4.</b> With [RNH₂] + [RNH₃⁺] = 0.0010 M, essentially all of it is protonated. That's why amines in cells are written as ammonium ions, and amino acids as ammonium carboxylates."}]}
P1["rx"]["acidbase"] = {"title": "Amines as bases and as (very weak) acids", "q": "What forms from", "note": "Sections 24.3 and 24.5; the HCl salt is an example chosen here to show the reaction.", "cases": [
    case("triethylamine + HCl", [M("CCN(CC)CC", "triethylamine"), PLUS, "HCl"], "in water", [M("CC[NH+](CC)CC.[Cl-]", "triethylammonium chloride")], "The nitrogen lone pair takes the proton: an ammonium salt.", alt=["an amide"]),
    case("diisopropylamine + butyllithium", [M("CC(C)NC(C)C", "diisopropylamine"), PLUS, M("CCCC[Li]", "butyllithium")], "THF", [M("CC(C)[N-]C(C)C.[Li+]", "lithium diisopropylamide (LDA)"), PLUS, M("CCCC", "butane")], "Primary and secondary amines are very weak acids; only a very strong base such as butyllithium removes the N–H proton. LDA is a lab reagent, not a biological one.", alt=["an alkene"]),
    case("alanine at pH 7.3", [M("CC(N)C(=O)O", "alanine, neutral form")], "pH 7.3", [M("CC([NH3+])C(=O)[O-]", "alanine, as it exists in cells")], "At cellular pH the amino group is protonated and the carboxylic acid is dissociated (Section 24.5).", alt=["the neutral form"], drill="alanine")]}
P1["bank"]["bas"] = [
    ["Amines are classified as primary, secondary or tertiary by:", ["the number of organic groups on nitrogen", "the carbon bearing the nitrogen", "the number of hydrogens on the α carbon", "their pK<sub>a</sub>"], 0, "Section 24.1: unlike alcohols."],
    ["The C–N–C angle in trimethylamine is about:", ["108°", "120°", "90°", "180°"], 0, "sp³ nitrogen, Section 24.2."],
    ["An amine with three different groups on N can't be resolved into enantiomers because:", ["pyramidal inversion interconverts them rapidly", "it has no stereocenter", "nitrogen is planar", "it racemizes by protonation"], 0, "Barrier about 25 kJ/mol (Figure 24.2)."],
    ["A larger pK<sub>a</sub> for an ammonium ion means:", ["a stronger base", "a weaker base", "a stronger acid", "no change"], 0, "Section 24.3."],
    ["Which is the weakest base?", ["pyrrole", "pyridine", "triethylamine", "ammonia"], 0, "pK<sub>a</sub> 0.4 (Table 24.1)."],
    ["Amides are essentially nonbasic because:", ["the N lone pair is delocalized into the C=O", "nitrogen is sp³", "they have no lone pair", "they are acids"], 0, "Section 24.3."],
    ["Arylamines are less basic than alkylamines mainly because:", ["the lone pair is delocalized into the ring, stabilizing the amine", "the ammonium ion is stabilized", "the ring is electron-poor", "they are planar"], 0, "Figure 24.5."],
    ["Which p-substituted aniline is the strongest base?", ["p-methoxyaniline", "p-nitroaniline", "p-chloroaniline", "p-cyanoaniline"], 0, "Table 24.2: p-methoxyaniline, pKa 5.34; an electron-donating group makes the amine more basic."],
    ["At pH 7.3, methylamine (pK<sub>a</sub> 10.64) is:", ["essentially 100% protonated", "about 50% protonated", "mostly neutral", "fully deprotonated to an amide ion"], 0, "Section 24.5."],
    ["To separate an amine from a neutral compound, extract with:", ["dilute aqueous HCl, then basify the water layer", "aqueous NaOH", "pure water", "brine"], 0, "Figure 24.4."]]

# ================================================================ page 2: 24.6-24.8
P2 = {"rx": {}, "steps": {}, "plan": {}, "bank": {}}
P2["rx"]["make"] = {"title": "Making amines", "q": "What forms from", "note": "Reactions, conditions and yields from Section 24.6 and Worked Examples 24.1 and 24.2.", "cases": [
    case("p-tert-butylnitrobenzene", [M("CC(C)(C)c1ccc(cc1)[N+](=O)[O-]", "p-tert-butylnitrobenzene")], "H₂, Pt, ethanol", [M("CC(C)(C)c1ccc(N)cc1", "p-tert-butylaniline")], "Catalytic hydrogenation reduces a nitroarene cleanly (100%).", alt=["tert-butylcyclohexane"]),
    case("m-nitrobenzaldehyde", [M("O=Cc1cccc(c1)[N+](=O)[O-]", "m-nitrobenzaldehyde")], "1. SnCl₂, H₃O⁺  2. NaOH", [M("Nc1cccc(C=O)c1", "m-aminobenzaldehyde")], "SnCl₂ reduces the nitro group and leaves the aldehyde alone (90%).", alt=["m-nitrobenzyl alcohol"]),
    case("1-bromooctane + ammonia", [M("CCCCCCCCBr", "1-bromooctane")], "NH₃ (twofold excess)", [M("CCCCCCCCN", "octylamine"), PLUS, M("CCCCCCCCNCCCCCCCC", "dioctylamine")], "S<sub>N</sub>2 alkylation overshoots: the product amine is alkylated too, giving mixtures (45% octylamine, about 43% dioctylamine).", alt=["octanol"]),
    case("1-bromo-2-phenylethane (azide route)", [M("BrCCc1ccccc1", "1-bromo-2-phenylethane")], "1. NaN₃, ethanol  2. LiAlH₄, ether  3. H₂O", [M("NCCc1ccccc1", "2-phenylethylamine")], "Azide can't be alkylated twice, so the primary amine comes out cleanly (89%). Small organic azides are explosive.", alt=["bis(2-phenylethyl)amine"]),
    case("phenylacetaldehyde + methylamine (Worked Example 24.1)", [M("O=CCc1ccccc1", "phenylacetaldehyde"), PLUS, M("CN", "methylamine")], "NaBH₄ (excess methylamine)", [M("CNCCc1ccccc1", "N-methyl-2-phenylethylamine")], "Reductive amination: an imine forms and is reduced in the same pot.", alt=["2-phenylethanol"]),
    case("o-methylphenylacetic acid (Worked Example 24.2, Hofmann)", [M("Cc1ccccc1CC(=O)O", "o-methylphenylacetic acid")], "1. SOCl₂  2. NH₃  3. Br₂, NaOH, H₂O", [M("Cc1ccccc1CN", "o-methylbenzylamine"), PLUS, "CO₂"], "The amide loses its carbonyl carbon as CO₂: one carbon shorter.", alt=["o-methylphenylethylamine"]),
    case("trans-2-phenylcyclopropanecarbonyl chloride (Curtius)", [M("ClC(=O)[C@@H]1C[C@H]1c1ccccc1", "trans-2-phenylcyclopropanecarbonyl chloride")], "1. NaN₃  2. heat  3. H₂O", [M("N[C@@H]1C[C@H]1c1ccccc1", "tranylcypromine"), PLUS, "CO₂"], "Curtius rearrangement: acyl azide → isocyanate → amine with one carbon fewer. Tranylcypromine is an antidepressant.", alt=["the carboxylic acid"])]}
P2["steps"]["redam"] = {"title": "Figure 24.6, step by step: reductive amination", "note": "Drawn for Worked Example 24.1 (phenylacetaldehyde and methylamine, NaBH₄); formal charges circled.", "steps": [
    {"d": [M("O=CCc1ccccc1", "phenylacetaldehyde"), PLUS, M("CN", "methylamine"), "→", M("CNC(O)Cc1ccccc1", "carbinolamine")], "t": "<b>1.</b> The amine adds to the C=O, giving a carbinolamine (as in imine formation, Section 19.8)."},
    {"d": [M("CNC(O)Cc1ccccc1", "carbinolamine"), "→", M("C/N=C/Cc1ccccc1", "imine"), "+ H₂O"], "t": "<b>2.</b> Loss of water gives the imine."},
    {"d": [M("C/N=C/Cc1ccccc1", "imine"), "+ NaBH₄ →", M("CNCCc1ccccc1", "N-methyl-2-phenylethylamine")], "t": "<b>3.</b> Hydride reduces the C=N bond, as it would a C=O. All of this happens in one pot."}]}
P2["steps"]["hofmann"] = {"title": "Figure 24.7, step by step: the Hofmann rearrangement", "note": "Drawn for a simple primary amide, propanamide, chosen here only to show the steps; formal charges circled. The textbook's six steps are drawn as four: its steps 1–2 here as step 1, its step 3 as step 2, its step 4 (the rearrangement) as step 3, and its steps 5–6 as step 4.", "steps": [
    {"d": [M("CCC(N)=O", "amide"), "+ OH⁻, Br₂ →", M("CCC(=O)NBr", "N-bromoamide")], "t": "<b>1.</b> Base removes an N–H proton and the anion is brominated on nitrogen."},
    {"d": [M("CCC(=O)NBr", "N-bromoamide"), "+ OH⁻ →", M("CCC(=O)[N-]Br", "bromoamide anion")], "t": "<b>2.</b> Base removes the second, now more acidic, N–H proton."},
    {"d": [M("CCC(=O)[N-]Br", "bromoamide anion"), "→", M("CCN=C=O", "isocyanate"), "+ Br⁻"], "t": "<b>3. Rearrangement.</b> The ethyl group migrates from carbon to nitrogen as bromide leaves: an isocyanate."},
    {"d": [M("CCN=C=O", "isocyanate"), "+ H₂O →", M("CCNC(=O)O", "carbamic acid"), "→", M("CCN", "ethylamine"), "+ CO₂"], "t": "<b>4.</b> Water adds to the isocyanate; the carbamic acid loses CO₂ spontaneously. The amine has one carbon fewer than the amide."}]}
P2["rx"]["react"] = {"title": "Reactions of amines and arylamines", "q": "What forms from", "note": "Reactions, conditions and yields from Sections 24.7 and 24.8 and Worked Example 24.3. The Sandmeyer cases are drawn for p-toluidine, the textbook's starting arylamine for p-cresol, to show each reagent.", "cases": [
    case("1-methylpentylamine (Hofmann elimination)", [M("CCCCC(C)N", "1-methylpentylamine")], "1. CH₃I (excess)  2. Ag₂O, H₂O, heat", [M("C=CCCCC", "1-hexene"), PLUS, M("CN(C)C", "trimethylamine")], "Exhaustive methylation turns –NH₂ into a good leaving group; E2 then gives the <i>less</i> substituted alkene (60%).", alt=["2-hexene"]),
    case("1-cyclohexyl-N-ethyl-1-propanamine (Worked Example 24.3)", [M("CCNC(CC)C1CCCCC1", "1-cyclohexyl-N-ethyl-1-propanamine")], "1. CH₃I (excess)  2. Ag₂O, H₂O, heat", [M("C=C", "ethylene"), PLUS, M("CCC(N(C)C)C1CCCCC1", "1-cyclohexyl-N,N-dimethylpropan-1-amine")], "Of three kinds of β hydrogen, the primary ones on the ethyl group are the most accessible.", alt=["1-cyclohexylpropene"]),
    case("aniline + bromine", [ANILINE], "Br₂, H₂O", [M("Nc1c(Br)cc(Br)cc1Br", "2,4,6-tribromoaniline")], "–NH₂ activates the ring so strongly that monobromination can't be stopped (100% tribromination).", alt=["p-bromoaniline"]),
    case("p-toluidine, protected first", [M("Cc1ccc(N)cc1", "p-toluidine")], "1. (CH₃CO)₂O  2. Br₂  3. NaOH, H₂O", [M("Cc1ccc(N)c(Br)c1", "2-bromo-4-methylaniline")], "The acetamide is still ortho- and para-directing but less activating: one bromine only (79%).", alt=["2,6-dibromo-4-methylaniline"]),
    case("acetanilide + benzoyl chloride", [M("CC(=O)Nc1ccccc1", "acetanilide")], "1. C₆H₅COCl, AlCl₃  2. NaOH, H₂O", [M("Nc1ccc(C(=O)c2ccccc2)cc1", "4-aminobenzophenone")], "Aniline itself fails in Friedel–Crafts reactions (it complexes AlCl₃); the amide works (80%).", alt=["no reaction"]),
    case("p-toluidine → p-cresol", [M("Cc1ccc(N)cc1", "p-toluidine")], "1. HNO₂, H₂SO₄  2. Cu₂O, Cu(NO₃)₂, H₂O", [M("Cc1ccc(O)cc1", "p-cresol")], "Diazotization, then replacement of N₂ by –OH (93%).", alt=["p-methylbenzyl alcohol"], drill="p-toluidine"),
    case("p-toluidine → p-bromotoluene (Sandmeyer)", [M("Cc1ccc(N)cc1", "p-toluidine")], "1. HNO₂, H₂SO₄  2. CuBr", [M("Cc1ccc(Br)cc1", "p-bromotoluene")], "Copper(I) bromide replaces the diazonio group by Br (Sandmeyer yields are generally 60–80%).", alt=["o-bromotoluene"], drill="p-toluidine"),
    case("p-toluidine → p-iodotoluene", [M("Cc1ccc(N)cc1", "p-toluidine")], "1. HNO₂, H₂SO₄  2. NaI", [M("Cc1ccc(I)cc1", "p-iodotoluene")], "Iodide needs no copper.", alt=["toluene"], drill="p-toluidine"),
    case("o-methylbenzenediazonium ion", [M("Cc1ccccc1[N+]#N", "o-methylbenzenediazonium ion")], "1. CuCN  2. H₃O⁺, heat", [M("Cc1ccccc1C(=O)O", "o-methylbenzoic acid")], "CuCN gives the nitrile, which hydrolyzes to the acid; o-xylene can't be oxidized at just one methyl.", alt=["phthalic acid"]),
    case("p-toluidine → 3,5-dibromotoluene", [M("Cc1ccc(N)cc1", "p-toluidine")], "1. Br₂ (2 equiv)  2. HNO₂, H₂SO₄  3. H₃PO₂", [M("Cc1cc(Br)cc(Br)c1", "3,5-dibromotoluene")], "–NH₂ directs the bromines, then is removed: a pattern direct bromination of toluene can't give.", alt=["2,4-dibromotoluene"], drill="p-toluidine"),
    case("benzenediazonium ion + N,N-dimethylaniline", [M("[N+](#N)c1ccccc1", "benzenediazonium ion"), PLUS, M("CN(C)c1ccccc1", "N,N-dimethylaniline")], "diazonium coupling", [M("CN(C)c1ccc(/N=N/c2ccccc2)cc1", "p-(dimethylamino)azobenzene")], "Diazonium coupling at the para position: an azo dye (yellow, mp 127 °C).", alt=["N-phenyl-N,N-dimethylanilinium"])]}
P2["plan"]["arom"] = {"title": "Plan a synthesis on a benzene ring", "q": "Which route makes", "intro": "An –NH₂ group, introduced by nitration and reduction, can direct other groups and then be replaced through the diazonium ion.",
    "note": "Section 24.8 and Worked Example 24.4. The ✗ routes were added here to show common mistakes.", "targets": [
    {"label": "m-hydroxyacetophenone", "mol": M("CC(=O)c1cccc(O)c1", "m-hydroxyacetophenone"), "routes": [
        {"label": "acetylate first, then nitrate", "react": [M("c1ccccc1", "benzene")], "cond": "1. CH₃COCl, AlCl₃  2. HNO₃, H₂SO₄  3. SnCl₂, H₃O⁺, then NaOH  4. HNO₂, H₂SO₄  5. Cu₂O, Cu(NO₃)₂, H₂O", "prods": [M("CC(=O)c1cccc(O)c1", "m-hydroxyacetophenone")], "ok": True, "why": "The acetyl group is a meta director, so the nitro group (later –OH) goes meta. SnCl₂ reduces the nitro group and leaves the ketone alone (the textbook doesn't name the reagents)."},
        {"label": "nitrate first, then acetylate", "react": [M("c1ccccc1", "benzene")], "cond": "1. HNO₃, H₂SO₄  2. CH₃COCl, AlCl₃  …", "prods": ["no Friedel–Crafts reaction"], "ok": False, "why": "Nitrobenzene is too deactivated for a Friedel–Crafts acylation."},
        {"label": "hydroxylate first, then acetylate", "react": [M("Oc1ccccc1", "phenol")], "cond": "CH₃COCl, AlCl₃", "prods": [M("CC(=O)c1ccc(O)cc1", "p-hydroxyacetophenone")], "ok": False, "why": "–OH is an ortho and para director: the acetyl group goes para (or ortho), not meta."}]},
    {"label": "3,5-dibromotoluene", "mol": M("Cc1cc(Br)cc(Br)c1", "3,5-dibromotoluene"), "routes": [
        {"label": "from p-toluidine", "react": [M("Cc1ccc(N)cc1", "p-toluidine")], "cond": "1. Br₂ (2 equiv)  2. HNO₂, H₂SO₄  3. H₃PO₂", "prods": [M("Cc1cc(Br)cc(Br)c1", "3,5-dibromotoluene")], "ok": True, "why": "–NH₂ puts both bromines ortho to itself (meta to CH₃), then leaves."},
        {"label": "brominate toluene directly", "react": [M("Cc1ccccc1", "toluene")], "cond": "Br₂ (2 equiv), FeBr₃", "prods": [M("Cc1ccc(Br)cc1Br", "2,4-dibromotoluene")], "ok": False, "why": "The methyl group directs ortho and para, not meta."},
        {"label": "from p-toluidine, without removing –NH₂", "react": [M("Cc1ccc(N)cc1", "p-toluidine")], "cond": "Br₂ (2 equiv)", "prods": [M("Cc1cc(Br)c(N)c(Br)c1", "2,6-dibromo-4-methylaniline")], "ok": False, "why": "The bromines go to the right places, but the –NH₂ is still there: it must be removed through the diazonium ion (HNO₂, then H₃PO₂)."}]}]}
P2["bank"]["syn"] = [
    ["Reduction of a nitrile, RCN, with LiAlH₄ gives:", ["RCH₂NH₂", "RNH₂", "RCONH₂", "RCH₃"], 0, "One more carbon than the alkyl halide that gave the nitrile."],
    ["Why does S<sub>N</sub>2 alkylation of ammonia give mixtures?", ["the product amines are nucleophiles too and react further", "ammonia is a poor nucleophile", "the halide eliminates", "ammonia is a strong acid"], 0, "1-Bromooctane: 45% octylamine, 43% dioctylamine."],
    ["The azide synthesis and the Gabriel synthesis both make:", ["primary amines", "tertiary amines", "amides", "nitriles"], 0, "Section 24.6."],
    ["Reductive amination with NaBH₄ goes through:", ["an imine", "an enamine only", "a nitrile", "an azide"], 0, "Figure 24.6."],
    ["The Hofmann and Curtius rearrangements give an amine with:", ["one carbon fewer than the starting acid derivative", "one carbon more", "the same number of carbons", "two carbons fewer"], 0, "The carbonyl carbon leaves as CO₂."],
    ["Hofmann elimination gives mainly:", ["the less substituted alkene", "the more substituted alkene", "an alkyne", "an alcohol"], 0, "Bulky leaving group: the base takes the most accessible H."],
    ["Acylation of an amine stops after one acyl group because:", ["the amide nitrogen is much less nucleophilic", "the acid chloride is used up", "the amide is insoluble", "pyridine blocks it"], 0, "Section 24.7."],
    ["Aniline fails in Friedel–Crafts reactions because:", ["the amine complexes the AlCl₃ catalyst", "the ring is deactivated", "aniline is too acidic", "it polymerizes"], 0, "Protect it as an acetamide."],
    ["Diazonium replacement reactions with Cu(I) go by:", ["a radical mechanism", "S<sub>N</sub>2", "S<sub>N</sub>1 only", "electrophilic substitution"], 0, "Section 24.8."],
    ["Azo dyes form when a diazonium ion reacts with:", ["an activated ring such as a phenol or arylamine", "benzene", "an alkene", "water"], 0, "Diazonio coupling."]]

# ================================================================ page 3: 24.9-24.10
P3 = {"rx": {}, "steps": {}, "ir": {}, "bank": {}}
P3["rx"]["het"] = {"title": "Heterocycles: basic nitrogen and substitution", "q": "What forms from", "note": "Reactions, conditions and yields from Section 24.9 and Figure 24.8; the HCl case is an example chosen here to show which nitrogen is basic.", "cases": [
    case("pyrrole, bromination", [PYRROLE], "Br₂, 0 °C", [M("Brc1ccc[nH]1", "2-bromopyrrole"), PLUS, "HBr"], "Pyrrole is far more reactive than benzene: bromine alone, at 0 °C, substitutes at C2 (92%).", alt=["3-bromopyrrole"], drill="pyrrole"),
    case("pyrrole, nitration", [PYRROLE], "nitration (NO₂⁺)", [M("[O-][N+](=O)c1ccc[nH]1", "2-nitropyrrole")], "Substitution at C2: its intermediate has three resonance forms, C3's only two (Figure 24.8).", alt=["3-nitropyrrole"], drill="pyrrole"),
    case("pyridine, bromination", [PYRIDINE], "Br₂, 300 °C", [M("Brc1cccnc1", "3-bromopyridine")], "Pyridine is far less reactive than benzene: it needs 300 °C, and substitution goes to C3 (30%).", alt=["2-bromopyridine"], drill="pyridine"),
    case("quinoline, bromination", [M("c1ccc2ncccc2c1", "quinoline")], "Br₂, H₂SO₄", [M("Brc1cccc2ncccc12", "5-bromoquinoline"), PLUS, M("Brc1cccc2cccnc12", "8-bromoquinoline")], "Substitution goes into the benzene ring, the more reactive of the two.", alt=["3-bromoquinoline"], drill="quinoline"),
    case("indole, bromination", [M("c1ccc2[nH]ccc2c1", "indole")], "Br₂, dioxane, 0 °C", [M("Brc1c[nH]c2ccccc12", "3-bromoindole"), PLUS, "HBr"], "Indole reacts in its pyrrole ring, at C3.", alt=["2-bromoindole"], drill="indole"),
    case("furan → pyrrole", [M("c1ccoc1", "furan")], "NH₃, Al₂O₃, 400 °C", [PYRROLE, PLUS, "H₂O"], "The industrial preparation of pyrrole.", alt=["pyridine"], drill="furan"),
    case("imidazole + HCl", [M("c1c[nH]cn1", "imidazole"), PLUS, "HCl"], "in water", [M("c1c[nH]c[nH+]1.[Cl-]", "imidazolium chloride")], "The pyridine-like nitrogen is basic; the pyrrole-like N–H nitrogen's lone pair is part of the aromatic sextet. The cation's charge is shared by both nitrogens.", alt=["N-protonated at the N–H"])]}
P3["steps"]["pyrrole"] = {"title": "Figure 24.8: why pyrrole reacts at C2", "note": "Drawn for nitration; only the intermediates' resonance forms are shown. Formal charges circled.", "steps": [
    {"d": [M("[O-][N+](=O)C1[CH+]C=C[NH]1", "C2 attack, form 1"), M("[O-][N+](=O)C1C=C[CH+][NH]1", "form 2"), M("[O-][N+](=O)C1C=CC=[NH+]1", "form 3")], "t": "<b>Attack at C2.</b> The positive charge is shared by three atoms, one of them nitrogen, whose lone pair completes an octet in the third form."},
    {"d": [M("[O-][N+](=O)C1[CH+][NH]C=C1", "C3 attack, form 1"), M("[O-][N+](=O)C1C=[NH+]C=C1", "form 2")], "t": "<b>Attack at C3.</b> Only two resonance forms. The less delocalized intermediate is less stable, so its transition state is higher and C2 wins."}]}
P3["steps"]["ms"] = {"title": "Figure 24.11: α cleavage of N-ethylpropylamine", "note": "Section 24.10: M⁺ at m/z 87 (odd: one nitrogen).", "steps": [
    {"d": [M("CCCNCC", "N-ethylpropylamine"), "→ M⁺˙, m/z 87"], "t": "<b>1. Nitrogen rule.</b> One nitrogen, so an odd molecular weight: 87 amu."},
    {"d": ["M⁺˙ →", M("CC[NH+]=C", "m/z 58"), "+ ·CH₂CH₃"], "t": "<b>2.</b> α cleavage on the propyl side: the C–C bond next to the α carbon breaks, losing an ethyl radical and leaving a resonance-stabilized iminium ion."},
    {"d": ["M⁺˙ →", M("CCC[NH+]=C", "m/z 72"), "+ ·CH₃"], "t": "<b>3.</b> α cleavage on the ethyl side loses a methyl radical."}]}
P3["ir"]["nh"] = {"title": "IR: counting N–H bands", "note": "Band positions from Section 24.10, drawn schematically; the C–H bands are typical values. Not measured spectra.", "spectra": [
    {"label": "primary amine (RNH₂)", "bands": [[3450, 40, 0.45, ""], [3350, 40, 0.5, "two N–H, 3350 and 3450"], [2930, 50, 0.85, "C–H"], [1600, 40, 0.35, ""]],
     "text": "Two N–H bands, near 3350 and 3450 cm⁻¹: the symmetric and antisymmetric stretches of the NH₂ group. Cyclohexylamine (Figure 24.9) shows its amine band near 3400 cm⁻¹."},
    {"label": "secondary amine (R₂NH)", "bands": [[3350, 40, 0.45, "one N–H, 3350"], [2930, 50, 0.85, "C–H"]],
     "text": "One N–H band at 3350 cm⁻¹."},
    {"label": "tertiary amine (R₃N)", "bands": [[2930, 50, 0.85, "C–H"], [1460, 30, 0.35, ""]],
     "text": "No N–H bond, so nothing between 3300 and 3500 cm⁻¹."}]}
P3["bank"]["het"] = [
    ["Pyrrole is not basic because:", ["its N lone pair is part of the aromatic sextet", "nitrogen is sp³", "it has no lone pair", "it is a cation"], 0, "Pyrrolinium pK<sub>a</sub> 0.4."],
    ["Electrophilic substitution of pyrrole occurs mainly at:", ["C2", "C3", "N", "all positions equally"], 0, "Figure 24.8."],
    ["Pyridine is a weaker base than alkylamines because its lone pair is in an:", ["sp² orbital (33% s character)", "sp³ orbital", "p orbital", "sp orbital"], 0, "Held closer to the nucleus."],
    ["Pyrimidine (pK<sub>a</sub> 1.3) is less basic than pyridine because of:", ["the inductive effect of the second nitrogen", "aromaticity loss", "steric hindrance", "hydrogen bonding"], 0, "Section 24.9."],
    ["Electrophilic substitution on pyridine usually gives:", ["the 3-substituted product", "the 2-substituted product", "the 4-substituted product", "N-substitution"], 0, "And slowly."],
    ["Indole's nitrogen is:", ["nonbasic, pyrrole-like", "basic, pyridine-like", "an amide", "sp³"], 0, "Section 24.9."],
    ["Purine has:", ["three basic, pyridine-like N and one nonbasic, pyrrole-like N", "four basic N", "no basic N", "two of each"], 0, "Section 24.9."],
    ["A secondary amine shows how many N–H stretches?", ["one", "two", "none", "three"], 0, "At 3350 cm⁻¹."],
    ["An N-methyl group appears in ¹H NMR as:", ["a sharp three-proton singlet at 2.2–2.6 δ", "a broad peak at 1 δ", "a triplet at 3.5 δ", "a doublet at 0.9 δ"], 0, "N-Methylcyclohexylamine: 2.42 δ."],
    ["A molecular ion at m/z 87 suggests:", ["an odd number of nitrogens", "no nitrogen", "two nitrogens", "a halogen"], 0, "Nitrogen rule."],
    ["The N–H signal of an amine disappears from the ¹H NMR spectrum after adding:", ["D₂O", "CDCl₃", "TMS", "HCl"], 0, "N–H exchanges for N–D."]]

for name, data in (("learn-24-basicity", P1), ("learn-24-synthesis", P2), ("learn-24-hetero", P3)):
    d = os.path.join(HERE, name, "source"); os.makedirs(d, exist_ok=True)
    json.dump(data, open(os.path.join(d, "structures.json"), "w"), ensure_ascii=False)
    print(name, round(os.path.getsize(os.path.join(d, "structures.json")) / 1024), "KB")
