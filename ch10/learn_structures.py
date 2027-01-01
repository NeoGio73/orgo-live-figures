"""Structures and tool data for the Chapter 10 section pages built from tools/learn_tools.js (RDKit).

Writes learn-10-1 (10.1-10.3) and learn-10-5 (10.5-10.8 and Chemistry Matters) structures.json; the 10.4 page
(learn-10-4) is the project's original pilot page and keeps its own sources. Halomon, sucralose, valsartan and
halothane are ChEMBL's structures (CHEMBL136685, CHEMBL3185084, CHEMBL1069, CHEMBL931), with their CIP labels
checked against their names; double-bond geometries (trans-5-tridecene, muscalure) set and checked with RDKit.
Radicals are drawn with a dot; Gilman reagents as Li⁺ beside a cuprate anion, charges circled. Where the textbook
gives no stereochemistry (2-chlorobutane, 2-bromobutane, the 1-bromo-2-octene E/Z mixture), none is drawn.
Yields, ratios and bond energies are the textbook's (Sections 10.1-10.8).
Run: python3 learn_structures.py
"""
import json, os, sys
from itertools import product
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler
from rdkit.Chem.rdMolDescriptors import CalcMolFormula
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
    if ", " in label: c["drill"] = label.split(", ")[0]   # the practice question adds the conditions itself
    c.update(kw)
    return c
PLUS = "+"
def labels(s):
    m = real(s); rdCIPLabeler.AssignCIPLabels(m)
    return ([a.GetProp("_CIPCode") for a in m.GetAtoms() if a.HasProp("_CIPCode")], [b.GetProp("_CIPCode") for b in m.GetBonds() if b.HasProp("_CIPCode")])
def stereo_db(tmpl, want):
    for bc in product(["/", "\\"], repeat=tmpl.count("[]")):
        s = tmpl
        for b in bc: s = s.replace("[]", b, 1)
        try:
            if labels(s)[1] == want: return s
        except AssertionError: continue
    raise ValueError(tmpl)

# ---------------------------------------------------------------- checked structures
HALOMON = "C=C(Cl)[C@](Cl)(CBr)CC[C@@H](Br)C(C)(C)Cl"          # 6(R)-bromo-3(S)-(bromomethyl)-7-methyl-2,3,7-trichloro-1-octene
assert labels(HALOMON)[0] == ["S", "R"], labels(HALOMON)
SUCRALOSE = "OC[C@H]1O[C@H](O[C@]2(CCl)O[C@H](CCl)[C@@H](O)[C@@H]2O)[C@H](O)[C@@H](O)[C@H]1Cl"
assert CalcMolFormula(Chem.MolFromSmiles(SUCRALOSE)) == "C12H19Cl3O8"
VALSARTAN = "CCCCC(=O)N(Cc1ccc(-c2ccccc2-c2nnn[nH]2)cc1)[C@H](C(=O)O)C(C)C"
assert labels(VALSARTAN)[0] == ["S"]
TRIDECENE = stereo_db("CCCC[]C=C[]CCCCCCC", ["E"])            # trans-5-tridecene
IODONONENE = stereo_db("I[]C=C[]CCCCCCC", ["E"])              # trans-1-iodo-1-nonene
MUSCALURE = stereo_db("CCCCCCCC[]C=C[]CCCCCCCCCCCCC", ["Z"])  # (9Z)-tricosene
BROMOOCTADECENE = stereo_db("BrCCCCCCCC[]C=C[]CCCCCCCC", ["Z"])   # cis-1-bromo-9-octadecene
assert CalcMolFormula(Chem.MolFromSmiles(MUSCALURE)) == "C23H46"
GILMAN_ME = "C[Cu-]C"   # the cuprate anion; Li⁺ is written beside it as text (drawn together, RDKit puts Li⁺ on top of a methyl)

# ================================================================ page 1: 10.1-10.3
P1 = {"names": {}, "bars": {}, "steps": {}, "rx": {}, "bank": {}}
P1["names"]["haloalkanes"] = {"title": "Name that organohalide (Section 10.1 and the chapter opener)", "note": "Halogens are substituents on the parent chain, numbered like alkyl groups; ties go to alphabetical order.", "items": [
    {"mol": M("CC(C)CC(C)C(Br)CC", ""), "name": "5-bromo-2,4-dimethylheptane", "why": "Number from the end nearer the first substituent (a methyl at C2)."},
    {"mol": M("CC(Br)CC(C)C(C)CC", ""), "name": "2-bromo-4,5-dimethylheptane", "why": "Here the bromine is the first substituent from the left end."},
    {"mol": M("BrCCC(Cl)C(C)C", ""), "name": "1-bromo-3-chloro-4-methylpentane", "why": "Different halogens are each numbered and listed alphabetically."},
    {"mol": M("CC(Br)CCC(C)C", ""), "name": "2-bromo-5-methylhexane", "why": "Both ends tie at C2, so bromo (alphabetically first) gets the lower number."},
    {"mol": M("CI", ""), "name": "iodomethane (methyl iodide)", "why": "The common name gives the alkyl group, then the halide."},
    {"mol": M("CC(C)Cl", ""), "name": "2-chloropropane (isopropyl chloride)", "why": "Systematic name first; the common name is still widely used."},
    {"mol": M("BrC1CCCCC1", ""), "name": "bromocyclohexane (cyclohexyl bromide)", "why": "A ring is the parent; no number needed for one substituent."},
    {"mol": M("FC(F)(F)C(Cl)Br", ""), "name": "halothane (2-bromo-2-chloro-1,1,1-trifluoroethane)", "why": "An inhaled anesthetic (chapter opener)."},
    {"mol": M("ClC=C(Cl)Cl", ""), "name": "trichloroethylene", "why": "A solvent; the halogens are on a vinylic carbon."}]}
P1["bars"]["cxlen"] = {"title": "C–X bond length down the halogens (Table 10.1)", "unit": "pm", "keyA": "bond length", "keyB": "",
    "rows": [["CH₃F", 139, "", 0], ["CH₃Cl", 178, "", 0], ["CH₃Br", 193, "", 0], ["CH₃I", 214, "", 0]],
    "text": "The halogens grow larger down the group, so the C–X bond gets longer.", "note": "Table 10.1. The live figure draws these four molecules to scale."}
P1["bars"]["cxbde"] = {"title": "C–X bond strength down the halogens (Table 10.1)", "unit": "kJ/mol", "keyA": "bond strength", "keyB": "",
    "rows": [["CH₃F", 460, "", 0], ["CH₃Cl", 350, "", 0], ["CH₃Br", 294, "", 0], ["CH₃I", 239, "", 0]],
    "text": "Longer bonds are weaker: C–I is barely half as strong as C–F. Dipole moments: 1.85, 1.87, 1.81 and 1.62 D.", "note": "Table 10.1 (110, 84, 70 and 57 kcal/mol)."}
P1["steps"]["radical"] = {"title": "Radical chlorination of methane (Figure 10.2)", "note": "Radicals drawn with a dot for the unpaired electron; hν = light.", "steps": [
    {"d": [M("ClCl", "Cl₂"), "hν →", M("[Cl]", "2 Cl·")], "t": "<b>Initiation.</b> Light breaks the weak Cl–Cl bond into two chlorine radicals."},
    {"d": [M("[Cl]", "Cl·"), PLUS, M("C", "CH₄"), "→", M("Cl", "HCl"), PLUS, M("[CH3]", "·CH₃")], "t": "<b>Propagation 1.</b> A chlorine radical abstracts a hydrogen atom, giving HCl and a methyl radical."},
    {"d": [M("[CH3]", "·CH₃"), PLUS, M("ClCl", "Cl₂"), "→", M("CCl", "CH₃Cl"), PLUS, M("[Cl]", "Cl·")], "t": "<b>Propagation 2.</b> The methyl radical takes a chlorine atom from Cl₂, making product and a new Cl·, which goes back to step 1: a self-sustaining cycle."},
    {"d": [M("[Cl]", "Cl·"), "+ Cl· →", M("ClCl", "Cl₂"), ";", M("[CH3]", "·CH₃"), "+ Cl· →", M("CCl", "CH₃Cl"), ";", M("[CH3]", "·CH₃"), "+ ·CH₃ →", M("CC", "CH₃CH₃")], "t": "<b>Termination.</b> Occasionally two radicals meet and combine, ending a chain."},
    {"d": [M("C", "CH₄"), "Cl₂ →", M("CCl", "CH₃Cl"), "Cl₂ →", M("ClCCl", "CH₂Cl₂"), "Cl₂ →", M("ClC(Cl)Cl", "CHCl₃"), "Cl₂ →", M("ClC(Cl)(Cl)Cl", "CCl₄")], "t": "<b>The problem:</b> chlorination doesn't stop at one chlorine, so mixtures result. Radical halogenation is a poor way to make a single alkyl halide."}]}
P1["bars"]["react"] = {"title": "Reactivity of C–H bonds toward radical chlorination, per hydrogen (Section 10.2)", "unit": "×", "keyA": "reactivity relative to a primary H", "keyB": "",
    "rows": [["primary (–CH₃)", 1, "", 0], ["secondary (–CH₂–)", 3.5, "", 0], ["tertiary (R₃CH)", 5, "", 0]],
    "text": "Butane gives 30% 1-chlorobutane from six primary H (5% each) and 70% 2-chlorobutane from four secondary H (17.5% each): 17.5% ÷ 5% = 3.5. 2-Methylpropane: 65% from nine primary H (7.2% each), 35% from one tertiary H: 35% ÷ 7.2% = 5.",
    "note": "Calculated from the product ratios in Section 10.2."}
P1["bars"]["bde"] = {"title": "C–H bond strengths: the weaker the bond, the more stable the radical (Sections 10.2 and 10.3)", "unit": "kJ/mol", "keyA": "bond dissociation energy", "keyB": "",
    "rows": [["vinylic C–H", 465, "", 0], ["primary C–H", 421, "", 0], ["secondary C–H", 410, "", 0], ["tertiary C–H", 400, "", 0], ["allylic C–H", 370, "", 0]],
    "text": "Radical stability: vinylic < methyl < primary < secondary < tertiary < allylic. The allylic radical is about 40 kJ/mol (9 kcal/mol) more stable than an alkyl radical with the same substitution.",
    "note": "Values from Sections 10.2 and 10.3 (in kcal/mol: 111, 101, 98, 96 and 88)."}
CHX, BRCHX, SUCC, NBS = "C1=CCCCC1", "BrC1C=CCCC1", "O=C1CCC(=O)N1", "O=C1CCC(=O)N1Br"
P1["steps"]["nbs"] = {"title": "Allylic bromination with NBS (Figure 10.3)", "note": "Radicals drawn with a dot; NBS = N-bromosuccinimide.", "steps": [
    {"d": [M(CHX, "cyclohexene"), "NBS, hν, CCl₄ →", M(BRCHX, "3-bromocyclohexene (85%)"), PLUS, M(SUCC, "succinimide")], "t": "<b>The reaction.</b> Bromine replaces a hydrogen at the allylic position, next to the double bond (C3 or C6)."},
    {"d": [M("[Br]", "Br·"), PLUS, M(CHX, "cyclohexene"), "→", M("[CH]1C=CCCC1", "allylic radical"), PLUS, M("Br", "HBr")], "t": "<b>1.</b> A bromine radical abstracts an allylic hydrogen, the weakest C–H (370 kJ/mol)."},
    {"d": [M("Br", "HBr"), PLUS, M(NBS, "NBS"), "→", M("BrBr", "Br₂"), PLUS, M(SUCC, "succinimide")], "t": "<b>2.</b> HBr reacts with NBS to make Br₂, kept at a low concentration."},
    {"d": [M("[CH]1C=CCCC1", "allylic radical"), PLUS, M("BrBr", "Br₂"), "→", M(BRCHX, "3-bromocyclohexene"), PLUS, M("[Br]", "Br·")], "t": "<b>3.</b> The radical takes a bromine atom, giving product and a new Br· that carries on the chain."},
    {"d": [M(BRCHX, "3-bromocyclohexene"), "KOH →", M("C1=CC=CCC1", "1,3-cyclohexadiene")], "t": "<b>Using the product.</b> Elimination of HBr with base turns an allylic bromide into a diene (Section 10.4)."}]}
DMCH = "CC1(C)CC=CCC1"
P1["steps"]["worked"] = {"title": "Worked example: 4,4-dimethylcyclohexene + NBS (Section 10.4)", "note": "Each allylic radical can take Br at either end.", "steps": [
    {"d": [M(DMCH, "4,4-dimethylcyclohexene")], "t": "<b>1.</b> Find the allylic positions: C3, the CH₂ between the double bond and the CMe₂ carbon (call it A), and C6, the CH₂ at the other end of the double bond (B)."},
    {"d": [M(DMCH, "abstract H at A (C3)"), "→", M("BrC1C=CCCC1(C)C", "3-bromo-4,4-dimethylcyclohexene"), M("BrC1CCC(C)(C)C=C1", "6-bromo-3,3-dimethylcyclohexene")], "t": "<b>2.</b> The radical at A reacts at A or at the far end, A′: two different products."},
    {"d": [M(DMCH, "abstract H at B (C6)"), "→", M("BrC1CC(C)(C)CC=C1", "3-bromo-5,5-dimethylcyclohexene")], "t": "<b>3.</b> At B, both ends give the same compound, so three products in all."}]}
P1["rx"]["halo"] = {"title": "Radical halogenation and allylic bromination: what forms?", "q": "What forms from", "note": "Sections 10.2–10.4. Percentages are product ratios from the textbook.", "cases": [
    case("methane, Cl₂ and light", [M("C", "methane")], "Cl₂, hν", [M("CCl", "CH₃Cl"), PLUS, M("ClCCl", "CH₂Cl₂"), PLUS, M("ClC(Cl)Cl", "CHCl₃"), PLUS, M("ClC(Cl)(Cl)Cl", "CCl₄")], "A mixture: chlorination doesn't stop at one chlorine.", alt=["chloromethane only"]),
    case("butane, Cl₂ and light", [M("CCCC", "butane")], "Cl₂, hν", [M("ClCCCC", "1-chlorobutane (30%)"), PLUS, M("CC(Cl)CC", "2-chlorobutane (70%)")], "Secondary H react 3.5 times as fast as primary.", alt=["1-chlorobutane only"]),
    case("2-methylpropane, Cl₂ and light", [M("CC(C)C", "2-methylpropane")], "Cl₂, hν", [M("CC(C)(C)Cl", "2-chloro-2-methylpropane (35%)"), PLUS, M("CC(C)CCl", "1-chloro-2-methylpropane (65%)")], "One tertiary H reacts 5 times as fast as each of nine primary H.", alt=["2-chloro-2-methylpropane only"]),
    case("cyclohexene, NBS and light", [M(CHX, "cyclohexene")], "NBS, hν, CCl₄", [M(BRCHX, "3-bromocyclohexene (85%)")], "Substitution at the allylic position.", alt=["1,2-dibromocyclohexane"]),
    case("1-octene, NBS and light", [M("C=CCCCCCC", "1-octene")], "NBS, hν, CCl₄", [M("C=CC(Br)CCCCC", "3-bromo-1-octene (17%)"), PLUS, M("BrCC=CCCCCC", "1-bromo-2-octene (83%, E : Z 53 : 47)")], "The allylic radical reacts at either end; the less hindered end wins.", alt=["2-bromooctane"]),
    case("4,4-dimethylcyclohexene, NBS", [M(DMCH, "4,4-dimethylcyclohexene")], "NBS, hν", [M("BrC1C=CCCC1(C)C", "3-bromo-4,4-dimethylcyclohexene"), PLUS, M("BrC1CCC(C)(C)C=C1", "6-bromo-3,3-dimethylcyclohexene"), PLUS, M("BrC1CC(C)(C)CC=C1", "3-bromo-5,5-dimethylcyclohexene")], "Two allylic positions, each radical with two ends: three different products.", alt=["one product only"])]}
P1["bank"]["halo"] = [
    ["An alkyl halide has its halogen on a carbon that is:", ["sp³-hybridized", "sp²-hybridized", "sp-hybridized", "aromatic"], 0, "Chapter 10 introduction."],
    ["Name: CH₃CHBrCH₂CH₂CH(CH₃)₂", ["2-bromo-5-methylhexane", "5-bromo-2-methylhexane", "2-methyl-5-bromohexane", "1-bromo-4-isopropylbutane"], 0, "Ties go to the alphabetically first substituent."],
    ["Going from CH₃F to CH₃I, the C–X bond becomes:", ["longer and weaker", "shorter and stronger", "longer and stronger", "shorter and weaker"], 0, "Table 10.1."],
    ["The carbon of a C–X bond is:", ["δ+, an electrophile", "δ−, a nucleophile", "neutral", "a radical"], 0, "Halogens are more electronegative."],
    ["In radical chlorination, the step that makes Cl· from Cl₂ is:", ["initiation", "propagation", "termination", "rearrangement"], 0, "Figure 10.2."],
    ["Two radicals combining is:", ["termination", "initiation", "propagation", "abstraction"], 0, "Figure 10.2."],
    ["Radical halogenation is a poor synthetic method because:", ["it gives mixtures of products", "it needs a metal catalyst", "it doesn't work with alkanes", "it is too slow"], 0, "Section 10.2."],
    ["Toward chlorination, a tertiary H is about how many times as reactive as a primary H?", ["5 times", "3.5 times", "the same", "100 times"], 0, "Section 10.2."],
    ["Which C–H bond is weakest?", ["allylic", "tertiary", "primary", "vinylic"], 0, "370 kJ/mol."],
    ["NBS with light brominates an alkene:", ["at the allylic position", "across the double bond", "at the vinylic position", "at any carbon"], 0, "Section 10.3."],
    ["In NBS bromination, Br₂ is formed from:", ["HBr + NBS", "NBS + light only", "succinimide + Br·", "CCl₄"], 0, "Figure 10.3, step 2."],
    ["Bromination of 1-octene with NBS gives mostly:", ["1-bromo-2-octene", "3-bromo-1-octene", "2-bromooctane", "1,2-dibromooctane"], 0, "83 : 17."]]

# ================================================================ page 2: 10.5-10.8 + Chemistry Matters
P2 = {"steps": {}, "rx": {}, "names": {}, "bank": {}}
BENZOIN, BENZCL = "O=C(c1ccccc1)C(O)c1ccccc1", "O=C(c1ccccc1)C(Cl)c1ccccc1"
P2["steps"]["alcohols"] = {"title": "Alkyl halides from alcohols (Section 10.5)", "note": "No stereochemistry implied.", "steps": [
    {"d": [M("[Ra]O", "an alcohol"), "+ HCl →", M("[Ra]Cl", "an alkyl chloride"), "+ H₂O"], "t": "<b>HX</b> works best with tertiary alcohols; reactivity: methyl < primary < secondary < tertiary (the reason comes in Section 11.5)."},
    {"d": [M("CC1(O)CCCCC1", "1-methylcyclohexanol"), "HCl (gas), ether, 0 °C →", M("CC1(Cl)CCCCC1", "1-chloro-1-methylcyclohexane (90%)")], "t": "<b>Tertiary.</b> So fast that HCl gas is simply bubbled into a cold ether solution."},
    {"d": [M(BENZOIN, "benzoin"), "SOCl₂, pyridine →", M(BENZCL, "the alkyl chloride (86%)"), "+ SO₂ + HCl"], "t": "<b>SOCl₂</b> converts primary and secondary alcohols to chlorides, mildly, and is less likely than HX to cause acid-catalyzed rearrangements; the C=O and rings don't interfere."},
    {"d": [M("CC(O)CC", "2-butanol"), "PBr₃, ether, 35 °C →", M("CC(Br)CC", "2-bromobutane (86%)"), "+ H₃PO₃"], "t": "<b>PBr₃</b> does the same for bromides."},
    {"d": [M("OC1CCCCC1", "cyclohexanol"), "HF, pyridine →", M("FC1CCCCC1", "fluorocyclohexane (99%)")], "t": "<b>Fluorides</b> need special reagents: HF in pyridine, or diethylaminosulfur trifluoride."}]}
P2["steps"]["grignard"] = {"title": "Grignard reagents (Section 10.6)", "note": "Mg drawn bonded to both carbon and halogen, as RMgX.", "steps": [
    {"d": [M("[Ra]Br", "R–X"), "Mg, ether or THF →", M("[Ra][Mg]Br", "R–Mg–X")], "t": "<b>1.</b> Alkyl, alkenyl and aryl chlorides, bromides and iodides react with magnesium; fluorides rarely do (Grignard, Nobel Prize 1912)."},
    {"d": [M("CI", "iodomethane"), "Mg, ether →", M("C[Mg]I", "methylmagnesium iodide")], "t": "<b>2. The polarity flips.</b> Carbon goes from electrophilic (δ+, bonded to I) to nucleophilic and basic (δ−, bonded to Mg), as the live figure shows."},
    {"d": [M("BrCCCCCC", "1-bromohexane"), "Mg, ether →", M("Br[Mg]CCCCCC", "1-hexylmagnesium bromide"), "H₂O →", M("CCCCCC", "hexane"), "+ HOMgBr"], "t": "<b>3.</b> A Grignard reagent is a carbanion, the conjugate base of an alkane (pKₐ 44–60), so water destroys it: keep it dry."}]}
P2["steps"]["coupling"] = {"title": "Organometallic coupling (Section 10.7)", "note": "Gilman reagents drawn as Li⁺ beside the cuprate anion; E/Z geometry checked with RDKit.", "steps": [
    {"d": [M("BrCCCC", "1-bromobutane"), "2 Li, pentane →", M("CCCC[Li]", "butyllithium"), "+ LiBr"], "t": "<b>1. Alkyllithiums</b> form like Grignard reagents and behave much like them: nucleophilic and strongly basic."},
    {"d": ["2", M("C[Li]", "methyllithium"), "CuI, ether →", "Li⁺", M(GILMAN_ME, "lithium dimethylcopper (a Gilman reagent)"), "+ LiI"], "t": "<b>2. Gilman reagents</b>, lithium diorganocoppers, LiR₂Cu."},
    {"d": ["Li⁺", M(GILMAN_ME, "(CH₃)₂CuLi"), PLUS, M("ICCCCCCCCCC", "1-iododecane"), "ether, 0 °C →", M("CCCCCCCCCCC", "undecane (90%)"), "+ LiI + CH₃Cu"], "t": "<b>3. Coupling.</b> One alkyl group replaces the halogen, making a new C–C bond; it works with chlorides, bromides and iodides, not fluorides."},
    {"d": [M(IODONONENE, "trans-1-iodo-1-nonene"), "(CH₃CH₂CH₂CH₂)₂CuLi →", M(TRIDECENE, "trans-5-tridecene (71%)")], "t": "<b>4.</b> Vinylic halides couple too, keeping their double-bond geometry."},
    {"d": [M("Ic1ccccc1", "iodobenzene"), "(CH₃)₂CuLi →", M("Cc1ccccc1", "toluene (91%)")], "t": "<b>5.</b> So do aryl halides."},
    {"d": [M(BROMOOCTADECENE, "cis-1-bromo-9-octadecene"), "(CH₃(CH₂)₄)₂CuLi →", M(MUSCALURE, "muscalure, (9Z)-tricosene")], "t": "<b>6.</b> Made commercially this way: the housefly sex attractant, used in species-specific fly bait."},
    {"d": [M("Cc1ccc(B(O)O)cc1", "p-methylbenzeneboronic acid"), PLUS, M("N#Cc1ccccc1Cl", "o-chlorobenzonitrile"), "Pd catalyst, K₂CO₃ →", M("Cc1ccc(-c2ccccc2C#N)cc1", "a biaryl"), "→ … →", M(VALSARTAN, "valsartan (Diovan)")], "t": "<b>7. Suzuki–Miyaura.</b> Palladium-catalyzed coupling of an aryl or vinyl boronic acid with an aryl or vinyl halide; catalytic, less toxic than copper, but not for alkyl halides. Here, the first step toward the blood-pressure drug valsartan."}]}
P2["steps"]["suzuki"] = {"title": "How the Suzuki–Miyaura coupling works (Figure 10.6)", "note": "Simplified: Pd stands for the palladium catalyst with its ligands left off.", "steps": [
    {"d": [M("Ic1ccccc1", "Ar–X"), "+ Pd catalyst →", M("I[Pd]c1ccccc1", "Ar–Pd–X")], "t": "<b>1.</b> The aryl halide reacts with the catalyst to give an organopalladium intermediate."},
    {"d": [M("I[Pd]c1ccccc1", "Ar–Pd–X"), "+ Ar′B(OH)₂ →", M("Cc1ccc([Pd]c2ccccc2)cc1", "Ar–Pd–Ar′")], "t": "<b>2.</b> The boronic acid transfers its aryl group to palladium."},
    {"d": [M("Cc1ccc([Pd]c2ccccc2)cc1", "Ar–Pd–Ar′"), "→", M("Cc1ccc(-c2ccccc2)cc1", "Ar–Ar′, a biaryl"), "+ catalyst"], "t": "<b>3.</b> The diarylpalladium decomposes to the biaryl, regenerating the catalyst for the next cycle."}]}
P2["steps"]["redox"] = {"title": "Oxidation and reduction (Section 10.8)", "note": "Count bonds to carbon: C–O, C–N, C–X up = oxidation; C–H up = reduction.", "steps": [
    {"d": [M("C", "methane"), "Cl₂, hν →", M("CCl", "chloromethane"), "+ HCl"], "t": "<b>Oxidation:</b> a C–H bond is broken and a C–Cl bond formed."},
    {"d": [M("CCl", "chloromethane"), "1. Mg, ether 2. H₃O⁺ →", M("C", "methane")], "t": "<b>Reduction:</b> a C–Cl bond is broken and a C–H bond formed."},
    {"d": [M("C=C", "ethylene"), "Br₂ →", M("BrCCBr", "1,2-dibromoethane")], "t": "<b>Oxidation:</b> two C–Br bonds formed."},
    {"d": [M("C=C", "ethylene"), "HBr →", M("CCBr", "bromoethane")], "t": "<b>Neither:</b> one C–H and one C–Br bond formed."},
    {"d": [M("CCC", "propane, −8"), M("C=CC", "propene, −6"), M("CC(C)O", "2-propanol, −6"), M("CC(C)=O", "acetone, −4")], "t": "<b>Worked example.</b> Oxidation level = (C–O, C–N, C–X bonds) − (C–H bonds): propane < propene = 2-propanol < acetone."}]}
P2["rx"]["organomet"] = {"title": "From alcohols and to organometallics: what forms?", "q": "What forms from", "note": "Sections 10.5–10.7. Yields from the textbook.", "cases": [
    case("1-methylcyclohexanol, HCl", [M("CC1(O)CCCCC1", "1-methylcyclohexanol")], "HCl (gas), ether, 0 °C", [M("CC1(Cl)CCCCC1", "1-chloro-1-methylcyclohexane (90%)")], "Tertiary alcohols react fast with HX.", alt=["methylenecyclohexane"]),
    case("2-butanol, PBr₃", [M("CC(O)CC", "2-butanol")], "PBr₃, ether, 35 °C", [M("CC(Br)CC", "2-bromobutane (86%)")], "PBr₃ for secondary alcohols.", alt=["1-bromobutane"]),
    case("cyclohexanol, HF–pyridine", [M("OC1CCCCC1", "cyclohexanol")], "HF, pyridine", [M("FC1CCCCC1", "fluorocyclohexane (99%)")], "A route to alkyl fluorides.", alt=["cyclohexene"]),
    case("1-bromohexane, Mg, then water", [M("BrCCCCCC", "1-bromohexane")], "1. Mg, ether 2. H₂O", [M("CCCCCC", "hexane")], "The Grignard reagent is protonated: a reduction.", alt=["1-hexanol"]),
    case("1-iododecane, (CH₃)₂CuLi", [M("ICCCCCCCCCC", "1-iododecane")], "(CH₃)₂CuLi, ether, 0 °C", [M("CCCCCCCCCCC", "undecane (90%)")], "Gilman coupling makes a C–C bond.", alt=["decane"]),
    case("iodobenzene, (CH₃)₂CuLi", [M("Ic1ccccc1", "iodobenzene")], "(CH₃)₂CuLi", [M("Cc1ccccc1", "toluene (91%)")], "Aryl halides couple too.", alt=["benzene"]),
    case("trans-1-iodo-1-nonene, Bu₂CuLi", [M(IODONONENE, "trans-1-iodo-1-nonene")], "(CH₃CH₂CH₂CH₂)₂CuLi", [M(TRIDECENE, "trans-5-tridecene (71%)")], "Geometry kept.", alt=["cis-5-tridecene"]),
    case("o-chlorobenzonitrile + p-methylbenzeneboronic acid", [M("N#Cc1ccccc1Cl", "o-chlorobenzonitrile"), PLUS, M("Cc1ccc(B(O)O)cc1", "p-methylbenzeneboronic acid")], "Pd catalyst, K₂CO₃", [M("Cc1ccc(-c2ccccc2C#N)cc1", "4′-methylbiphenyl-2-carbonitrile")], "Suzuki–Miyaura: a biaryl, on the way to valsartan.", alt=["toluene + benzonitrile"])]}
P2["names"]["natural"] = {"title": "Organohalides in nature and in use (Chemistry Matters and Section 10.1)", "note": "Halomon, sucralose and halothane from ChEMBL, configurations checked against their names.", "items": [
    {"mol": M(HALOMON, ""), "name": "halomon", "why": "From the red alga Portieria hornemannii; anticancer activity against several human tumor cell lines."},
    {"mol": M("CCl", ""), "name": "chloromethane", "why": "Up to 5 million tons a year from forest fires, volcanoes and kelp; industry emits about 26,000 tons."},
    {"mol": M("ClC(Cl)Cl", ""), "name": "chloroform", "why": "Termites may release as much as 10⁸ kg a year."},
    {"mol": M(SUCRALOSE, ""), "name": "sucralose (Splenda)", "why": "About 600 times as sweet as sucrose; three chlorines."},
    {"mol": M("FC(F)(F)C(Cl)Br", ""), "name": "halothane", "why": "An inhaled anesthetic."},
    {"mol": M("CBr", ""), "name": "bromomethane", "why": "A fumigant."}]}
P2["bank"]["organomet"] = [
    ["The most generally useful way to make alkyl halides is from:", ["alcohols", "alkanes", "alkenes with NBS", "Grignard reagents"], 0, "Section 10.5."],
    ["HX converts which alcohols fastest?", ["tertiary", "secondary", "primary", "methanol"], 0, "Section 10.5."],
    ["Primary and secondary alcohols are best converted to bromides with:", ["PBr₃", "HBr gas", "NBS", "Br₂ and light"], 0, "Mild, and less likely to cause rearrangements."],
    ["SOCl₂ converts an alcohol to an:", ["alkyl chloride", "alkene", "ether", "aldehyde"], 0, "Section 10.5."],
    ["A Grignard reagent has the formula:", ["RMgX", "RLi", "R₂CuLi", "RB(OH)₂"], 0, "Section 10.6."],
    ["The carbon bonded to Mg in a Grignard reagent is:", ["nucleophilic and basic", "electrophilic", "a radical", "a carbocation"], 0, "Polarity reversed."],
    ["A Grignard reagent + water gives:", ["an alkane", "an alcohol", "an alkyl halide", "no reaction"], 0, "Protonation."],
    ["A Gilman reagent is:", ["a lithium diorganocopper, R₂CuLi", "an organomagnesium halide", "an organolithium", "a boronic acid"], 0, "Section 10.7."],
    ["(CH₃)₂CuLi + 1-iododecane gives:", ["undecane", "decane", "1-decanol", "dodecane"], 0, "Coupling, 90%."],
    ["The Suzuki–Miyaura reaction couples an aryl halide with:", ["an aryl boronic acid", "an alkyllithium", "a Grignard reagent", "an alcohol"], 0, "Palladium catalysis."],
    ["Converting CH₄ to CH₃Cl is:", ["an oxidation", "a reduction", "neither", "an elimination"], 0, "C–H broken, C–Cl formed."],
    ["Ethylene + HBr → bromoethane is:", ["neither oxidation nor reduction", "an oxidation", "a reduction", "a coupling"], 0, "One C–H and one C–Br formed."],
    ["Highest oxidation level: propane, propene, 2-propanol or acetone?", ["acetone", "propene", "2-propanol", "propane"], 0, "−4."],
    ["How many organohalides are now known in nature?", ["more than 5000", "about 30", "about 300", "none"], 0, "Chemistry Matters."]]

for name, data in (("learn-10-1", P1), ("learn-10-5", P2)):
    d = os.path.join(HERE, name, "source"); os.makedirs(d, exist_ok=True)
    json.dump(data, open(os.path.join(d, "structures.json"), "w"), ensure_ascii=False)
    print(name, round(os.path.getsize(os.path.join(d, "structures.json")) / 1024), "KB")
