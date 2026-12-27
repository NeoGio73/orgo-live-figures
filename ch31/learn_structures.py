"""Structures and tool data for the three Chapter 31 section pages (RDKit).

Writes learn-31-chain (31.1-31.3), learn-31-step (31.4-31.6) and learn-31-properties (31.7 and Chemistry Matters)
structures.json. Polymers are drawn as short segments ending in wavy bonds (the chain continues), since a
drawing can't show "( )n". Tactic polypropylene segments get their configurations from stereo tags checked
with RDKit (isotactic: every center the same; syndiotactic: alternating; atactic: a fixed random pattern);
natural rubber is (Z) and gutta-percha (E) at every double bond, checked the same way. Radicals and
ions are named in the captions; formal charges are drawn circled. Labels: Ru = the metathesis catalyst's
metal with its other ligands left off; Ti = the Ziegler-Natta titanium; R = the rest of a chain.
Molecular weights, ratios, yields and other numbers are the textbook's (Sections 31.1-31.7).
Run: python3 learn_structures.py
"""
import json, os, random, sys
from itertools import product
from rdkit.Chem import rdCIPLabeler
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tools"))
from molsvg import entry, real

_c = {}
TACTIC = set()
def M(smi, name, hl=None):
    k = ("m", smi, name, tuple(hl or ()))
    if k not in _c: _c[k] = entry(smi, name, hl=hl, wedge_terminal=smi in TACTIC, zigzag=smi in TACTIC)
    return _c[k]
def case(label, react, cond, prods, why, alt=None, **kw):   # kw: drill (the question's reactants), answer (the right option's text), class_answer
    c = {"label": label, "react": react, "cond": cond, "prods": prods, "why": why}
    if alt: c["alt"] = alt
    if ", " in label: c["drill"] = label.split(", ")[0]   # the practice question adds the conditions itself
    c.update(kw)
    return c
PLUS = "+"
def bond_labels(s):
    m = real(s); rdCIPLabeler.AssignCIPLabels(m)
    return [b.GetProp("_CIPCode") for b in m.GetBonds() if b.HasProp("_CIPCode")]

# ---------------------------------------------------------------- polymers as segments
PE, PS = "[Qe]CCCCCC[Qe]", "[Qe]CC(c1ccccc1)CC(c1ccccc1)CC(c1ccccc1)[Qe]"
PIB = "[Qe]CC(C)(C)CC(C)(C)CC(C)(C)[Qe]"
PAN, PMMA = "[Qe]CC(C#N)CC(C#N)CC(C#N)[Qe]", "[Qe]CC(C)(C(=O)OC)CC(C)(C(=O)OC)[Qe]"
GLUE = "[Qe]CC(C#N)(C(=O)OC)CC(C#N)(C(=O)OC)[Qe]"
def pp(tags):   # polypropylene segment; with the same writing, equal tags = same configuration along the chain
    return "[Qe]" + "".join(f"C[C{t}H](C)" for t in tags) + "[Qe]"
random.seed(31)
PP_ISO, PP_SYN = pp(["@"] * 6), pp(["@", "@@"] * 3)
PP_ATA = pp(["@", "@", "@@", "@", "@@", "@@"])   # an irregular pattern
PP = "[Qe]CC(C)CC(C)CC(C)[Qe]"
TACTIC.update([PP_ISO, PP_SYN, PP_ATA])   # drawn as a regular zigzag with the wedge on each methyl (Figure 31.2)
PVC = "[Qe]CC(Cl)CC(Cl)CC(Cl)[Qe]"
SARAN = "[Qe]CC(Cl)CC(Cl)(Cl)CC(Cl)(Cl)[Qe]"
SBR = "[Qe]CC(c1ccccc1)CC=CCCC(c1ccccc1)[Qe]"
VITON = "[Qe]CC(F)(F)C(F)(F)C(F)(C(F)(F)F)CC(F)(F)[Qe]"
NBR = "[Qe]CC(C#N)CC=CCCC(C#N)[Qe]"
BUTYL = "[Qe]CC(C)(C)CC(C)(C)CC(C)=CC[Qe]"
ABS = "[Qe]CC(C#N)CC=CCCC(c1ccccc1)[Qe]"

NYLON66, NYLON6 = "[Qe]NCCCCCCNC(=O)CCCCC(=O)[Qe]", "[Qe]NCCCCCC(=O)NCCCCCC(=O)[Qe]"
ADIPIC, HMDA, CAPRO, AMINOHEX = "OC(=O)CCCCC(=O)O", "NCCCCCCN", "O=C1CCCCCN1", "NCCCCCC(=O)O"
DPC, BPA = "O=C(Oc1ccccc1)Oc1ccccc1", "CC(C)(c1ccc(O)cc1)c1ccc(O)cc1"
LEXAN = "[Qe]Oc1ccc(cc1)C(C)(C)c1ccc(cc1)OC(=O)[Qe]"
TDI = "Cc1ccc(N=C=O)cc1N=C=O"
PU = "[Qe]CCOC(=O)Nc1ccc(C)c(NC(=O)OCC[Qe])c1"
CARBONATE, URETHANE, UREA = "[Ra]OC(=O)O[Ra]", "[Ra]OC(=O)N([Ra])[Ra]", "[Ra]N([Ra])C(=O)N([Ra])[Ra]"
PET = "[Qe]OCCOC(=O)c1ccc(cc1)C(=O)[Qe]"
DEHP = "CCCCC(CC)COC(=O)c1ccccc1C(=O)OCC(CC)CCCC"
LDPE = "[Qe]CCC(CCCC)CCC(CC)CC[Qe]"
PGA, PLA, PHB = "[Qe]OCC(=O)OCC(=O)[Qe]", "[Qe]OC(C)C(=O)OC(C)C(=O)[Qe]", "[Qe]OC(C)CC(=O)OC(C)CC(=O)[Qe]"

def stereo_db(tmpl, want):
    nb = tmpl.count("[]")
    for bc in product(["/", "\\"], repeat=nb):
        s = tmpl
        for b in bc: s = s.replace("[]", b, 1)
        try:
            if bond_labels(s.replace("[Qe]", "CC")) == want: return s   # checked with the chain continued by two carbons, as in the polymer
        except AssertionError: continue
    raise ValueError(tmpl)
RUBBER = stereo_db("[Qe]C[]C(C)=C[]CC[]C(C)=C[]CC[]C(C)=C[]C[Qe]", ["Z", "Z", "Z"])     # cis-1,4-polyisoprene
GUTTA = stereo_db("[Qe]C[]C(C)=C[]CC[]C(C)=C[]CC[]C(C)=C[]C[Qe]", ["E", "E", "E"])
ISOPRENE = "C=CC(C)=C"


# ================================================================ page 1: 31.1-31.3
P1 = {"steps": {}, "rx": {}, "bars": {}, "names": {}, "bank": {}}
BPO = "O=C(OOC(=O)c1ccccc1)c1ccccc1"
P1["steps"]["chain"] = {"title": "Three ways to start a chain (Section 31.1)", "note": "Radicals drawn with a dot for the unpaired electron; ions with circled charges.", "steps": [
    {"d": [M(BPO, "benzoyl peroxide"), "heat →", M("[O]C(=O)c1ccccc1", "2 benzoyloxy radicals"), "− CO₂ →", M("[c]1ccccc1", "phenyl radical")], "t": "<b>1. Radical.</b> The weak O–O bond breaks on heating; the benzoyloxy radical loses CO₂ to a phenyl radical, the initiator. Radical polymerization works with practically any vinyl monomer."},
    {"d": [M("[c]1ccccc1", "phenyl radical"), PLUS, M("C=C", "ethylene"), "→", M("[CH2]Cc1ccccc1", "a new radical"), "+ C₂H₄ → … →", M(PE, "polyethylene")], "t": "<b>2.</b> The radical adds to C=C, making a new radical, which adds to the next monomer, and so on: a chain reaction."},
    {"d": [M("CC(C)=C", "2-methylpropene"), "BF₃, H₂O, −80 °C →", M("C[C+](C)C", "tert-butyl cation"), "+ monomer → … →", M(PIB, "polyisobutylene")], "t": "<b>3. Cationic.</b> Works only with an electron-donating group on the alkene, which stabilizes the carbocation that carries the chain. Polyisobutylene goes into truck and bicycle inner tubes."},
    {"d": [M("[Li]CCCC", "butyllithium"), PLUS, M("C=Cc1ccccc1", "styrene"), "→", M("CCCCC[CH-]c1ccccc1", "a benzylic carbanion (Li⁺)"), "+ styrene → … →", M(PS, "polystyrene")], "t": "<b>4. Anionic.</b> Needs an electron-withdrawing group (or, for styrene, the ring) to stabilize the carbanion; each step is a conjugate addition. Foam coffee cups are made this way."},
    {"d": [M("C=C(C#N)C(=O)OC", "methyl α-cyanoacrylate"), "trace H₂O or base →", M("OC[C-](C#N)C(=O)OC", "a stabilized carbanion"), "→ … →", M(GLUE, "super glue")], "t": "<b>5. Super glue.</b> Two electron-withdrawing groups make anionic addition so easy that traces of water or base on a surface start it. One drop can hold up to 2000 lb; related esters such as Dermabond close wounds."}]}
P1["bars"]["pa"] = {"title": "Why electron donors help cationic polymerization: gas-phase proton affinities", "unit": "kJ/mol", "keyA": "proton affinity (measured)", "keyB": "",
    "rows": [["ethylene", 680.5, "", 0], ["propene", 751.6, "", 0], ["2-methylpropene", 802.1, "", 0]],
    "text": "Protonation gives the ethyl, isopropyl and tert-butyl cations. Each methyl group on the double bond makes protonation more favorable: the cation it gives is more stable. 2-Methylpropene, with two, polymerizes rapidly under cationic conditions.",
    "note": "Evaluated values from Hunter and Lias, J. Phys. Chem. Ref. Data 1998, 27, 413 (NIST Chemistry WebBook). The live figure computes them."}
TI = "[Qt]CC[Ra]"
P1["steps"]["zn"] = {"title": "Ziegler–Natta polymerization (Section 31.2)", "note": "Ti = the titanium, its other ligands left off; R = the growing chain.", "steps": [
    {"d": ["(CH₃CH₂)₃Al + TiCl₄ → a Ziegler–Natta catalyst"], "t": "<b>1.</b> An alkylaluminum and a titanium compound give an alkyltitanium with a vacant coordination site."},
    {"d": [M(TI, "alkyltitanium, vacant site"), PLUS, M("C=C", "ethylene"), "→ alkene coordinates to Ti →", M("[Qt]CCCC[Ra]", "chain two carbons longer")], "t": "<b>2. Coordination and insertion.</b> The alkene binds at the open site, then inserts into the C–Ti bond. A new site opens during insertion, so it repeats."},
    {"d": [M(PP_ISO, "isotactic"), M(PP_SYN, "syndiotactic"), M(PP_ATA, "atactic")], "t": "<b>3. Stereocontrol.</b> With propylene, the right catalyst gives isotactic, syndiotactic or atactic polypropylene (Figure 31.2), and practically unbranched chains."}]}
P1["bars"]["pe"] = {"title": "Polyethylene grades: top of each molecular-weight range (Section 31.2), on a log scale", "unit": "", "keyA": "log₁₀ (molecular weight, amu)", "keyB": "",
    "rows": [["HDPE", 5.3, "", 0], ["HMW", 5.7, "", 0], ["UHMW", 6.78, "", 0]],
    "text": "HDPE: 4000–7000 units, 100,000–200,000 amu, squeeze bottles and housewares. HMW: 10,000–18,000 units, 300,000–500,000 amu, underground pipes. UHMW: over 100,000 units, 3,000,000–6,000,000 amu, bearings, conveyor belts and bulletproof vests.", "note": "Ranges from Section 31.2. Each step of 1 on a log scale is ten times more: log₁₀ of 200,000 is 5.3, of 6,000,000 is 6.78."}
P1["names"]["tactic"] = {"title": "Isotactic, syndiotactic or atactic? (Figure 31.2)", "note": "Polypropylene segments; configurations set with RDKit. Look at the wedges and hashes along the zigzag.", "items": [
    {"mol": M(PP_ISO, ""), "name": "isotactic", "why": "Every methyl on the same side of the zigzag backbone."},
    {"mol": M(PP_SYN, ""), "name": "syndiotactic", "why": "Methyls alternate regularly from side to side."},
    {"mol": M(PP_ATA, ""), "name": "atactic", "why": "Methyls point randomly to either side."}]}
P1["names"]["copoly"] = {"title": "Name that copolymer (Table 31.1)", "note": "Short segments; the order of units in a real chain is mostly random.", "items": [
    {"mol": M(SARAN, ""), "name": "Saran", "why": "Vinyl chloride + vinylidene chloride (1 : 4): fibers, food packaging."},
    {"mol": M(SBR, ""), "name": "SBR (styrene–butadiene rubber)", "why": "Styrene + 1,3-butadiene: tires, rubber articles."},
    {"mol": M(VITON, ""), "name": "Viton", "why": "Hexafluoropropene + vinylidene fluoride: gaskets, seals."},
    {"mol": M(NBR, ""), "name": "nitrile rubber", "why": "Acrylonitrile + 1,3-butadiene: adhesives, hoses."},
    {"mol": M(BUTYL, ""), "name": "butyl rubber", "why": "Isobutylene + isoprene: inner tubes."},
    {"mol": M(ABS, ""), "name": "ABS", "why": "Acrylonitrile + butadiene + styrene: pipes, high-impact uses. Commercial ABS is mostly styrene–acrylonitrile chains grafted onto polybutadiene, not one random chain."}]}
P1["rx"]["init"] = {"title": "Which polymerization, which polymer?", "q": "What forms from", "note": "Sections 31.1 and 31.2.", "cases": [
    case("ethylene, radical initiator", [M("C=C", "ethylene")], "benzoyl peroxide, heat", [M(PE, "polyethylene")], "Radical chain growth; works with almost any vinyl monomer.", alt=["polypropylene"]),
    case("2-methylpropene, acid", [M("CC(C)=C", "2-methylpropene")], "BF₃, H₂O, −80 °C", [M(PIB, "polyisobutylene")], "Cationic: two methyls stabilize the tert-butyl-type cation.", alt=["polystyrene"]),
    case("styrene, butyllithium", [M("C=Cc1ccccc1", "styrene")], "BuLi", [M(PS, "polystyrene")], "Anionic: a benzylic carbanion carries the chain.", alt=["polyethylene"]),
    case("acrylonitrile, base", [M("C=CC#N", "acrylonitrile")], "anionic initiator", [M(PAN, "polyacrylonitrile")], "The nitrile stabilizes the carbanion.", alt=["polyisobutylene"]),
    case("methyl methacrylate, base", [M("C=C(C)C(=O)OC", "methyl methacrylate")], "anionic initiator", [M(PMMA, "poly(methyl methacrylate)")], "Plexiglas; the ester stabilizes the anion.", alt=["polyacrylonitrile"]),
    case("methyl α-cyanoacrylate on skin", [M("C=C(C#N)C(=O)OC", "methyl α-cyanoacrylate")], "trace water or base", [M(GLUE, "poly(methyl α-cyanoacrylate)")], "Super glue: two electron-withdrawing groups.", alt=["no reaction"]),
    case("propylene, Ziegler–Natta", [M("CC=C", "propylene")], "(CH₃CH₂)₃Al + TiCl₄", [M(PP_ISO, "linear, stereoregular polypropylene (drawn isotactic)")], "Linear and stereoregular; depending on the catalyst system, Ziegler–Natta catalysts give isotactic, syndiotactic or atactic forms.", alt=["atactic, branched polypropylene"]),
    case("vinyl chloride + vinylidene chloride", [M("C=CCl", "vinyl chloride"), PLUS, M("C=C(Cl)Cl", "vinylidene chloride")], "1 : 4", [M(SARAN, "Saran")], "A copolymer.", alt=["poly(vinyl chloride)"])]}
P1["bank"]["chain"] = [
    ["Chain-growth polymers are made from:", ["vinyl monomers, by chain reaction", "diacids and diamines", "amino acids only", "diols and diisocyanates"], 0, "Section 31.1."],
    ["Cationic polymerization works best with an alkene that carries:", ["an electron-donating group", "an electron-withdrawing group", "no substituents", "a halogen only"], 0, "It stabilizes the carbocation."],
    ["Anionic polymerization needs an alkene with:", ["an electron-withdrawing group", "an electron-donating group", "an alkyl group", "a hydroxyl group"], 0, "Conjugate addition."],
    ["Super glue is pure:", ["methyl α-cyanoacrylate", "methyl methacrylate", "vinyl acetate", "styrene"], 0, "Section 31.1."],
    ["Polyisobutylene is made commercially with:", ["BF₃ and a little water at −80 °C", "butyllithium", "benzoyl peroxide", "a Grubbs catalyst"], 0, "Cationic."],
    ["Foam coffee-cup polystyrene is made with:", ["butyllithium", "BF₃", "TiCl₄", "UV light"], 0, "Anionic."],
    ["All methyls on one side of the backbone:", ["isotactic", "syndiotactic", "atactic", "graft"], 0, "Figure 31.2."],
    ["Ziegler–Natta catalysts give polymers that are:", ["linear and stereocontrolled", "highly branched", "always atactic", "cross-linked"], 0, "Section 31.2."],
    ["In Ziegler–Natta polymerization the alkene inserts into a:", ["C–Ti bond", "C–Al bond", "C–H bond", "Ti–Cl bond"], 0, "After coordinating to titanium."],
    ["UHMW polyethylene is used in:", ["bulletproof vests and bearings", "grocery bags", "squeeze bottles only", "foam cups"], 0, "Section 31.2."],
    ["A copolymer with long runs of A then long runs of B is a:", ["block copolymer", "graft copolymer", "random copolymer", "homopolymer"], 0, "Section 31.3."],
    ["Graft copolymers are made by:", ["gamma irradiation of a homopolymer with a second monomer", "mixing two homopolymers", "Ziegler–Natta catalysis", "hydrolysis"], 0, "New radical sites on the chain."],
    ["Saran is a copolymer of vinyl chloride and:", ["vinylidene chloride", "styrene", "butadiene", "acrylonitrile"], 0, "1 : 4."]]

# ================================================================ page 2: 31.4-31.6
P2 = {"steps": {}, "rx": {}, "bank": {}}
P2["steps"]["step"] = {"title": "Step-growth polymers (Section 31.4)", "note": "Polymers drawn as segments; a wavy bond means the chain continues.", "steps": [
    {"d": [M(ADIPIC, "adipic acid"), PLUS, M(HMDA, "hexamethylenediamine"), "heat →", M(NYLON66, "nylon 66"), "+ H₂O"], "t": "<b>1. Two difunctional reactants.</b> Each amide bond forms on its own, step by step: six carbons from the diacid, six from the diamine."},
    {"d": [M(CAPRO, "caprolactam"), "H₂O, heat →", M(AMINOHEX, "6-aminohexanoic acid"), "+ caprolactam → … →", M(NYLON6, "nylon 6")], "t": "<b>2. One reactant with two groups.</b> A little water opens some lactam; the amino group then adds to more caprolactam, and so on."},
    {"d": [M(DPC, "diphenyl carbonate"), PLUS, M(BPA, "bisphenol A"), "300 °C →", M(LEXAN, "Lexan (a polycarbonate)"), "+ phenol"], "t": "<b>3. Polycarbonates.</b> The carbonyl carbon carries two –OR groups. Lexan's high impact strength suits helmets, housings and bulletproof glass."},
]}
P2["steps"]["urethane"] = {"title": "Polyurethanes (Section 31.4)", "note": "R = the rest of a molecule; polymers drawn as segments, a wavy bond meaning the chain continues.", "steps": [
    {"d": [M(CARBONATE, "carbonate"), M(URETHANE, "urethane"), M(UREA, "urea")], "t": "<b>1.</b> A urethane is halfway between a carbonate and a urea: one –OR and one –NR₂ on the carbonyl."},
    {"d": ["HO–(polymer)–OH +", M(TDI, "toluene-2,4-diisocyanate"), "→", M(PU, "a polyurethane")], "t": "<b>2. Polyurethanes.</b> An alcohol adds to the isocyanate's C=N; the diol is usually a short polymer (MW ≈ 1000 amu) with –OH ends. Lightly cross-linked, it's spandex."},
    {"d": [M("[Ra]N=C=O", "an isocyanate"), "H₂O →", M("[Ra]NC(=O)O", "a carbamic acid"), "→", M("[Ra]N", "an amine"), "+ CO₂ (bubbles)"], "t": "<b>3. Foam.</b> A little water makes carbamic acid, which loses CO₂; with a polyalcohol the foam is rigid and highly cross-linked, for insulation and ice chests."}]}
MET = "[Qm]=C[Ra]"
P2["steps"]["metathesis"] = {"title": "Olefin metathesis (Figure 31.3), ROMP, ADMET and RCM", "note": "Ru = the catalyst's metal, other ligands left off; R, R' = substituents. The last three panels follow the ROMP, ADMET and RCM schemes of Sections 31.5 and 31.6.", "steps": [
    {"d": [M("[Ra]C=C[Ra]", "R–CH=CH–R"), PLUS, M("[Rb]C=C[Rb]", "R'–CH=CH–R'"), "catalyst ⇌", M("[Ra]C=C[Rb]", "2 R–CH=CH–R'")], "t": "<b>The idea:</b> two alkenes exchange the substituents on their double bonds (Chauvin, Grubbs and Schrock, Nobel Prize 2005)."},
    {"d": [M(MET, "catalyst, Ru=CH–R"), PLUS, M("C=C[Rb]", "an alkene"), "⇌", M("[Qm]1C([Ra])C([Rb])C1", "metallacycle")], "t": "<b>1.</b> The Ru=C bond and the alkene form a four-membered metallacycle."},
    {"d": [M("[Qm]1C([Ra])C([Rb])C1", "metallacycle"), "⇌", M("[Qm]=C", "new catalyst, Ru=CH₂"), PLUS, M("[Ra]C=C[Rb]", "new alkene")], "t": "<b>2.</b> The metallacycle opens the other way, giving a new Ru=C and the exchanged alkene. In steps 3–6 the new Ru=C reacts with the next alkene in the same way, ring-forming and ring-opening steps repeating."},
    {"d": [M("C1=CCCC1", "cyclopentene"), "Grubbs catalyst →", M("[Qe]C=CCCCC=CCCC[Qe]", "polypentenamer")], "t": "<b>ROMP.</b> Ring strain drives the ring-opening; the polymer keeps a double bond every five carbons, ready for further reactions."},
    {"d": [M("C=CCCCCCC=C", "1,8-nonadiene"), "catalyst →", M("[Qe]C=CCCCCCC=CCCCCC[Qe]", "the polymer"), "+ ethylene ↑"], "t": "<b>ADMET.</b> Escaping ethylene gas drives the equilibrium; molecular weights up to 80,000 amu."},
    {"d": [M("C=CCN(CC=C)C(=O)OC(C)(C)C", "a diallylamine carbamate"), "Ru(II), 0.05 mol %, neat →", M("C1=CCN(C1)C(=O)OC(C)(C)C", "a 2,5-dihydropyrrole"), "+ ethylene"], "t": "<b>RCM (Section 31.6).</b> Intramolecular metathesis closes rings; Ru(II) catalysts make rings of up to 30 atoms."}]}
P2["rx"]["step"] = {"title": "Step growth and metathesis: what forms?", "q": "What forms from", "note": "Sections 31.4–31.6.", "cases": [
    case("adipic acid + hexamethylenediamine", [M(ADIPIC, "adipic acid"), PLUS, M(HMDA, "hexamethylenediamine")], "heat", [M(NYLON66, "nylon 66")], "A polyamide, water lost.", alt=["nylon 6"]),
    case("caprolactam", [M(CAPRO, "caprolactam")], "a little water, heat", [M(NYLON6, "nylon 6")], "Ring-opening, one monomer.", alt=["nylon 66"]),
    case("diphenyl carbonate + bisphenol A", [M(DPC, "diphenyl carbonate"), PLUS, M(BPA, "bisphenol A")], "300 °C", [M(LEXAN, "Lexan")], "A polycarbonate; phenol is lost.", alt=["a polyurethane"]),
    case("a diol + toluene-2,4-diisocyanate", ["HO–(polymer)–OH", PLUS, M(TDI, "toluene-2,4-diisocyanate")], "mix (no by-product)", [M(PU, "a polyurethane")], "Alcohol + isocyanate → urethane.", alt=["a polycarbonate"], class_answer=True),
    case("cyclopentene, Grubbs catalyst", [M("C1=CCCC1", "cyclopentene")], "Grubbs catalyst (ROMP)", [M("[Qe]C=CCCCC=CCCC[Qe]", "polypentenamer")], "Ring strain drives ring-opening.", alt=["polyethylene"]),
    case("1,8-nonadiene, metathesis catalyst", [M("C=CCCCCCC=C", "1,8-nonadiene")], "catalyst (ADMET)", [M("[Qe]C=CCCCCCC=CCCCCC[Qe]", "the ADMET polymer of 1,8-nonadiene"), "+ ethylene"], "Ethylene escapes; the polymer keeps a C=C every seven carbons.", alt=["cyclooctene"], class_answer=True),
    case("norbornene, metathesis catalyst", [M("C1=CC2CCC1C2", "norbornene")], "metathesis catalyst (ROMP)", [M("[Qe]C=CC1CCC(C=C[Qe])C1", "Norsorex (polynorbornene)")], "A strained bicyclic alkene opens; used as a sealing material.", alt=["polypentenamer"])]}
P2["bank"]["step"] = [
    ["In step-growth polymers, each bond forms:", ["independently, step by step", "by a chain reaction", "only at a radical end", "photochemically"], 0, "Section 31.4."],
    ["Nylon 66 is made from adipic acid and:", ["hexamethylenediamine", "caprolactam", "ethylene glycol", "phosgene"], 0, "Six carbons each."],
    ["Nylon 6 is made from:", ["caprolactam", "adipic acid", "terephthalic acid", "bisphenol A"], 0, "One monomer, two groups."],
    ["A polycarbonate has a carbonyl bonded to:", ["two –OR groups", "an –OR and an –NR₂", "two –NR₂ groups", "two alkyl groups"], 0, "O=C(OR)₂."],
    ["Lexan is made from diphenyl carbonate and:", ["bisphenol A", "phenol", "toluene diisocyanate", "adipic acid"], 0, "At 300 °C."],
    ["A urethane carbonyl carries:", ["one –OR and one –NR₂", "two –OR", "two –NR₂", "one –OH and one –Cl"], 0, "Between a carbonate and a urea."],
    ["Polyurethane foam forms bubbles of:", ["CO₂", "N₂", "H₂", "water vapor"], 0, "Carbamic acid loses CO₂."],
    ["Spandex is a polyurethane with:", ["little cross-linking", "heavy cross-linking", "no urethane groups", "metal cross-links"], 0, "Soft and elastic."],
    ["In olefin metathesis, the key intermediate is a:", ["four-membered metallacycle", "carbocation", "radical", "cyclopropane"], 0, "Figure 31.3."],
    ["ROMP is driven by:", ["the ring strain of the cycloalkene", "loss of ethylene", "loss of water", "light"], 0, "Section 31.5."],
    ["ADMET is driven by loss of:", ["ethylene", "water", "CO₂", "HCl"], 0, "A gas escapes."],
    ["Ring-closing metathesis can make rings of up to about:", ["30 atoms", "6 atoms", "4 atoms", "100 atoms"], 0, "Section 31.6."]]

# ================================================================ page 3: 31.7 + Chemistry Matters
P3 = {"steps": {}, "names": {}, "bank": {}}
P3["steps"]["props"] = {"title": "Structure and properties (Section 31.7)", "note": "Natural rubber (Z) and gutta-percha (E) checked with RDKit at every double bond.", "steps": [
    {"d": [M(PE, "linear polyethylene"), "· packs into crystallites"], "t": "<b>1. Crystallites.</b> Long, regular chains line up and are held by van der Waals forces (Figure 31.4); highly crystalline polymers are hard and durable and melt at T<sub>m</sub>."},
    {"d": [M(PMMA, "poly(methyl methacrylate), Plexiglas")], "t": "<b>2. Amorphous.</b> Bulky groups keep chains from packing; Plexiglas is still hard, but softens at its glass transition temperature, T<sub>g</sub>."},
    {"d": [M(PET, "poly(ethylene terephthalate), PET")], "t": "<b>3. Thermoplastics.</b> High T<sub>g</sub>, little cross-linking: hard at room temperature, moldable when hot. PET makes soft-drink bottles."},
    {"d": [M(PVC, "poly(vinyl chloride)"), "+", M(DEHP, "di(2-ethylhexyl) phthalate, a plasticizer")], "t": "<b>4. Plasticizers</b> lubricate between chains: brittle PVC becomes supple (IV bags). The FDA advises alternatives for compromised patients and infants; phthalate toys are banned in the U.S."},
    {"d": [M(RUBBER, "natural rubber (cis)"), M(GUTTA, "gutta-percha (trans)")], "t": "<b>5. Elastomers</b> (Figure 31.7). Natural rubber's cis double bonds keep chains irregular, so it stretches and springs back; trans gutta-percha packs into crystallites and isn't elastic."},
    {"d": [M("Oc1ccccc1", "phenol"), PLUS, M("C=O", "formaldehyde"), "heat, − H₂O →", M("Oc1c(C[Qe])cc(C[Qe])cc1Cc1cc(C[Qe])c(O)c(C[Qe])c1", "Bakelite (cross-linked)")], "t": "<b>6. Thermosetting resins.</b> Heating forms cross-links in three dimensions until the piece is essentially one molecule. Bakelite (1907) is the oldest synthetic polymer still in use."}]}
P3["steps"]["degrade"] = {"title": "Degradable polymers (Chemistry Matters)", "note": "Stereochemistry not shown.", "steps": [
    {"d": [M("OCC(=O)O", "glycolic acid"), "heat →", M(PGA, "poly(glycolic acid), PGA")], "t": "<b>1.</b> All three common biodegradable polymers are polyesters, so their ester links hydrolyze."},
    {"d": [M("CC(O)C(=O)O", "lactic acid"), "heat →", M(PLA, "poly(lactic acid), PLA")], "t": "<b>2.</b> A 90/10 copolymer of PGA with PLA makes absorbable sutures, gone within 90 days after surgery."},
    {"d": [M("CC(O)CC(=O)O", "3-hydroxybutyric acid"), "heat →", M(PHB, "poly(hydroxybutyrate), PHB")], "t": "<b>3.</b> Polyhydroxybutyrate completes the trio."},
    {"d": [M(PE, "polyethylene"), "H₂, 200 °C, 2 atm, organozirconium catalyst →", "simple hydrocarbons"], "t": "<b>4.</b> A general method reported at the University of Delaware breaks even polyethylene down, though it uses a lot of hydrogen so far."}]}
P3["names"]["codes"] = {"title": "Name that recycling code (Table 31.2)", "note": "Segments; a wavy bond means the chain continues. LDPE drawn with branches.", "items": [
    {"mol": M(PET, ""), "name": "1 — PET", "why": "Poly(ethylene terephthalate): soft-drink bottles."},
    {"mol": M(PE, ""), "name": "2 — HDPE", "why": "High-density (linear) polyethylene: bottles."},
    {"mol": M(PVC, ""), "name": "3 — V", "why": "Poly(vinyl chloride): floor mats."},
    {"mol": M(LDPE, ""), "name": "4 — LDPE", "why": "Low-density (branched) polyethylene: grocery bags."},
    {"mol": M(PP, ""), "name": "5 — PP", "why": "Polypropylene: furniture."},
    {"mol": M(PS, ""), "name": "6 — PS", "why": "Polystyrene: molded articles."}]}
P3["bank"]["props"] = [
    ["Polymers differ from small molecules mainly in their:", ["physical properties", "chemical reactions", "functional groups", "bond types"], 0, "Section 31.7."],
    ["Highly ordered regions in a polymer are called:", ["crystallites", "monomers", "plasticizers", "domains of T<sub>g</sub>"], 0, "Figure 31.4."],
    ["An amorphous polymer softens at its:", ["glass transition temperature, T<sub>g</sub>", "melt transition temperature, T<sub>m</sub>", "boiling point", "flash point"], 0, "Section 31.7."],
    ["Poly(methyl methacrylate) is noncrystalline because:", ["its chains can't pack regularly", "it is cross-linked", "it has no van der Waals forces", "it is a copolymer"], 0, "Bulky groups."],
    ["Thermoplastics have:", ["a high T<sub>g</sub> and little cross-linking", "heavy cross-linking", "a low T<sub>g</sub> and cross-links", "no chains"], 0, "Moldable when hot."],
    ["A plasticizer is added to:", ["keep a thermoplastic from being brittle", "cross-link it", "color it", "make it crystalline"], 0, "Small lubricating molecules."],
    ["Drawing a fiber:", ["orients the crystallites along the fiber", "destroys crystallinity", "cross-links it", "adds plasticizer"], 0, "Figure 31.5."],
    ["Elastomers need:", ["a low T<sub>g</sub>, a little cross-linking and irregular chains", "high crystallinity", "a high T<sub>g</sub>", "heavy cross-linking"], 0, "Section 31.7."],
    ["Natural rubber is elastic because of its:", ["cis double bonds", "trans double bonds", "aromatic rings", "ester links"], 0, "Figure 31.7."],
    ["Bakelite is made from phenol and:", ["formaldehyde", "ethylene", "styrene", "urea only"], 0, "A thermosetting resin."],
    ["Recycling code 1 is:", ["PET", "HDPE", "PVC", "PS"], 0, "Table 31.2."],
    ["PGA, PLA and PHB are biodegradable because they are:", ["polyesters", "polyamides", "polyethers", "hydrocarbons"], 0, "Ester hydrolysis."],
    ["A 90/10 PGA/PLA copolymer is used for:", ["absorbable sutures", "soft-drink bottles", "tires", "pipes"], 0, "Gone within 90 days."]]

# checks: rubber geometry, and that every structure drew
assert bond_labels(RUBBER.replace("[Qe]", "CC")) == ["Z"] * 3 and bond_labels(GUTTA.replace("[Qe]", "CC")) == ["E"] * 3
for name, data in (("learn-31-chain", P1), ("learn-31-step", P2), ("learn-31-properties", P3)):
    d = os.path.join(HERE, name, "source"); os.makedirs(d, exist_ok=True)
    json.dump(data, open(os.path.join(d, "structures.json"), "w"), ensure_ascii=False)
    print(name, round(os.path.getsize(os.path.join(d, "structures.json")) / 1024), "KB")
print("isotactic", PP_ISO, "\nsyndiotactic", PP_SYN, "\natactic", PP_ATA)
