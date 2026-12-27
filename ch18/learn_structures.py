"""Structures and tool data for the three Chapter 18 section pages (RDKit).

Writes learn-18-ethers/source/structures.json (Sections 18.1-18.3),
learn-18-epoxides/source/structures.json (18.4-18.6) and
learn-18-sulfur/source/structures.json (18.7-18.8 and Chemistry Matters).
Every reaction, yield and spectrum value is from the textbook unless its note
says otherwise. Ring products drawn trans are checked in 3D (tools/ringside.py).
Run: python3 learn_structures.py
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tools"))
from molsvg import entry
from ringside import ring_side

_cache = {}
def M(smi, name, **kw):
    k = (smi, name)
    if k not in _cache: _cache[k] = entry(smi, name, **kw)
    return _cache[k]

def case(label, react, cond, prods, why, alt=None, **kw):   # kw: drill (the question's reactants), answer (the right option's text), class_answer
    c = {"label": label, "react": react, "cond": cond, "prods": prods, "why": why}
    if alt: c["alt"] = alt
    c.update(kw)
    return c

PLUS = "+"
# ---------------------------------------------------------------- shared molecules
tBuOm = M("CC(C)(C)[O-]", "tert-butoxide"); MeI = M("CI", "iodomethane"); MeOm = M("C[O-]", "methoxide")
tBuCl = M("CC(C)(C)Cl", "2-chloro-2-methylpropane"); isob = M("C=C(C)C", "2-methylpropene"); MTBE = M("COC(C)(C)C", "tert-butyl methyl ether")
cpOH = M("OC1CCCC1", "cyclopentanol"); cpOMe = M("COC1CCCC1", "cyclopentyl methyl ether"); cpBr = M("BrC1CCCC1", "bromocyclopentane"); cpene = M("C1=CCCC1", "cyclopentene")
PhOH = M("Oc1ccccc1", "phenol"); EtBr = M("CCBr", "bromoethane"); EtOm = M("CC[O-]", "ethoxide"); PhBr = M("Brc1ccccc1", "bromobenzene"); PhOEt = M("CCOc1ccccc1", "ethyl phenyl ether")
ethylene = M("C=C", "ethylene"); iPrOm = M("CC(C)[O-]", "isopropoxide"); iPrBr = M("CC(C)Br", "2-bromopropane"); propene = M("C=CC", "propene"); MeOH = M("CO", "methanol")
iPrOMe = M("COC(C)C", "isopropyl methyl ether"); chene = M("C1=CCCCC1", "cyclohexene"); EtOH = M("CCO", "ethanol"); chOm = M("[O-]C1CCCCC1", "cyclohexoxide")
chBr = M("BrC1CCCCC1", "bromocyclohexane"); chOEt = M("CCOC1CCCCC1", "cyclohexyl ethyl ether"); tBuOH = M("CC(C)(C)O", "tert-butyl alcohol"); tBuBr = M("CC(C)(C)Br", "2-bromo-2-methylpropane")
dtb = M("CC(C)(C)OC(C)(C)C", "di-tert-butyl ether")

# ================================================================ page 1: 18.1-18.3
P1 = {"rx": {}, "plan": {}, "steps": {}, "names": {}, "bars": {}, "bank": {}}
P1["names"]["eth"] = {"title": "Name that ether", "note": "Names from Section 18.1; anisole, THF and 1,4-dioxane are the common names the textbook uses.", "items": [
    {"mol": M("COC(C)C", ""), "name": "isopropyl methyl ether", "why": "A simple ether: name the two groups on oxygen, alphabetically, then add <i>ether</i>."},
    {"mol": M("CCOc1ccccc1", ""), "name": "ethyl phenyl ether", "why": "Ethyl and phenyl on oxygen, in alphabetical order."},
    {"mol": M("COc1ccc(OC)cc1", ""), "name": "p-dimethoxybenzene", "why": "With other groups present the ether is an <i>alkoxy</i> substituent: two methoxy groups, para."},
    {"mol": M("CC(C)(C)OC1CC=CCC1", ""), "name": "4-tert-butoxy-1-cyclohexene", "why": "The ring is numbered from the double bond; the ether is a tert-butoxy substituent at C4."},
    {"mol": M("CCOCC", ""), "name": "diethyl ether", "why": "The long-used anesthetic and lab solvent."},
    {"mol": M("COc1ccccc1", ""), "name": "anisole (methyl phenyl ether)", "why": "A pleasant-smelling aromatic ether used in perfumery."},
    {"mol": M("C1CCOC1", ""), "name": "tetrahydrofuran (THF)", "why": "A cyclic ether often used as a solvent."},
    {"mol": M("C1COCCO1", ""), "name": "1,4-dioxane", "why": "A six-membered ring with oxygens at positions 1 and 4, used as a solvent."},
    {"mol": M("COC", ""), "name": "dimethyl ether", "why": "The simplest ether; its C–O–C angle is 112°."},
    {"mol": M("COC(C)(C)C", ""), "name": "tert-butyl methyl ether", "why": "Once used as an octane booster in gasoline."}]}
P1["bars"]["bp"] = {"title": "Table 18.1: ethers boil a little higher than comparable alkanes", "unit": "°C", "keyA": "ether", "keyB": "comparable hydrocarbon",
    "rows": [["dimethyl ether", -25, "propane", -45], ["diethyl ether", 34.6, "pentane", 36], ["tetrahydrofuran", 65, "cyclopentane", 49], ["anisole", 158, "ethylbenzene", 136]],
    "text": "The electronegative oxygen gives ethers a slight dipole moment, so they boil a little higher than hydrocarbons of similar size, but much lower than alcohols: an ether has no O–H to donate a hydrogen bond (diethyl ether's 34.6 °C against pentane's 36 °C is the exception in the table).",
    "note": "Boiling points from Table 18.1. Ethers also react slowly with air to form explosive peroxides; don't store them for long."}
P1["steps"]["acidcat"] = {"title": "Diethyl ether from ethanol and acid, step by step", "note": "Section 18.2. The industrial route works only for primary alcohols; secondary and tertiary alcohols dehydrate by E1 to alkenes instead.", "steps": [
    {"d": [M("CCO", "ethanol"), "+ H₃O⁺ →", M("CC[OH2+]", "protonated ethanol")], "t": "<b>1. Protonation.</b> Acid protonates the –OH oxygen, turning it into a good leaving group (water)."},
    {"d": [M("CCO", "ethanol"), "+", M("CC[OH2+]", "protonated ethanol"), "→", M("CC[OH+]CC", "protonated diethyl ether"), "+ H₂O"], "t": "<b>2. S<sub>N</sub>2.</b> The oxygen of a second ethanol attacks the CH₂ carbon from the back side and displaces water."},
    {"d": [M("CC[OH+]CC", "protonated diethyl ether"), "→", M("CCOCC", "diethyl ether"), "+ H₃O⁺"], "t": "<b>3. Deprotonation</b> gives the neutral ether and returns the acid catalyst."}]}
P1["plan"]["make"] = {"title": "Plan an ether synthesis: which way round?", "q": "Which route makes", "intro": "Pick a target. Each Williamson route puts one oxygen group on the alkoxide and the other on the alkyl halide; alkoxymercuration takes one group from an alkene.",
    "note": "Section 18.2: the Williamson synthesis is S<sub>N</sub>2, so the halide should be methyl or primary; alkoxymercuration gives Markovnikov addition. Yields from the textbook where it gives them.", "targets": [
    {"label": "tert-butyl methyl ether", "mol": MTBE, "routes": [
        {"label": "tert-butoxide + iodomethane", "react": [tBuOm, PLUS, MeI], "cond": "", "prods": [MTBE], "ok": True, "why": "The hindered group is on the alkoxide and the halide is methyl: clean S<sub>N</sub>2."},
        {"label": "methoxide + 2-chloro-2-methylpropane", "react": [MeOm, PLUS, tBuCl], "cond": "", "prods": [isob, PLUS, MeOH], "ok": False, "why": "A tertiary halide can't undergo S<sub>N</sub>2; methoxide acts as a base and E2 gives 2-methylpropene."}]},
    {"label": "cyclopentyl methyl ether", "mol": cpOMe, "routes": [
        {"label": "cyclopentanol + NaH, then iodomethane", "react": [cpOH], "cond": "1. NaH, THF  2. CH₃I", "prods": [cpOMe], "ok": True, "why": "NaH makes the alkoxide, which attacks methyl iodide: 74%."},
        {"label": "methoxide + bromocyclopentane", "react": [MeOm, PLUS, cpBr], "cond": "", "prods": [cpOMe, "and", cpene], "ok": False, "why": "The halide is secondary, so E2 competes with S<sub>N</sub>2; put the hindered group on the alkoxide instead."}]},
    {"label": "ethyl phenyl ether", "mol": PhOEt, "routes": [
        {"label": "phenol + NaOH, then bromoethane", "react": [PhOH], "cond": "1. NaOH  2. CH₃CH₂Br", "prods": [PhOEt], "ok": True, "why": "Phenoxide attacks a primary halide: a good Williamson synthesis (Worked Example 18.1)."},
        {"label": "phenol + ethylene by alkoxymercuration", "react": [PhOH, PLUS, ethylene], "cond": "1. (CF₃CO₂)₂Hg  2. NaBH₄", "prods": [PhOEt], "ok": True, "why": "The ethyl group can come from an alkene: the textbook shows this route too."},
        {"label": "ethoxide + bromobenzene", "react": [EtOm, PLUS, PhBr], "cond": "", "prods": ["no reaction"], "ok": False, "why": "S<sub>N</sub>2 can't take place at an aryl carbon: the back side is blocked by the ring."}]},
    {"label": "isopropyl methyl ether", "mol": iPrOMe, "routes": [
        {"label": "isopropoxide + iodomethane", "react": [iPrOm, PLUS, MeI], "cond": "", "prods": [iPrOMe], "ok": True, "why": "Methyl halide, secondary alkoxide: S<sub>N</sub>2 works."},
        {"label": "propene + methanol by alkoxymercuration", "react": [propene, PLUS, MeOH], "cond": "1. (CF₃CO₂)₂Hg  2. NaBH₄", "prods": [iPrOMe], "ok": True, "why": "Markovnikov addition puts the methoxy group on the more substituted carbon of propene."},
        {"label": "methoxide + 2-bromopropane", "react": [MeOm, PLUS, iPrBr], "cond": "", "prods": [iPrOMe, "and", propene], "ok": False, "why": "A secondary halide: E2 competes."}]},
    {"label": "cyclohexyl ethyl ether", "mol": chOEt, "routes": [
        {"label": "cyclohexene + ethanol by alkoxymercuration", "react": [chene, PLUS, EtOH], "cond": "1. (CF₃CO₂)₂Hg  2. NaBH₄", "prods": [chOEt], "ok": True, "why": "100% in the textbook's example."},
        {"label": "cyclohexoxide + bromoethane", "react": [chOm, PLUS, EtBr], "cond": "", "prods": [chOEt], "ok": True, "why": "Primary halide, secondary alkoxide: S<sub>N</sub>2 works."},
        {"label": "ethoxide + bromocyclohexane", "react": [EtOm, PLUS, chBr], "cond": "", "prods": [chOEt, "and", chene], "ok": False, "why": "Secondary halide: E2 competes."}]},
    {"label": "di-tert-butyl ether", "mol": dtb, "routes": [
        {"label": "tert-butoxide + 2-bromo-2-methylpropane", "react": [tBuOm, PLUS, tBuBr], "cond": "", "prods": [isob, PLUS, tBuOH], "ok": False, "why": "Tertiary halide: elimination, not substitution."},
        {"label": "2-methylpropene + tert-butyl alcohol by alkoxymercuration", "react": [isob, PLUS, tBuOH], "cond": "1. (CF₃CO₂)₂Hg  2. NaBH₄", "prods": ["no ether"], "ok": False, "why": "Ditertiary ethers can't be made this way because of steric hindrance (Section 18.2)."}]}]}
P1["rx"]["cleave"] = {"title": "Cleave an ether with strong acid", "q": "What forms from", "intro": "HBr and HI cleave ethers; HCl does not. Primary and secondary groups: S<sub>N</sub>2 at the less hindered carbon. Tertiary, benzylic or allylic: S<sub>N</sub>1 or E1.",
    "note": "Examples from Section 18.3 and Worked Example 18.2; anisole + HI follows the same pattern as ethyl phenyl ether.", "cases": [
    case("ethyl phenyl ether", [PhOEt], "HBr, H₂O, reflux", [PhOH, PLUS, EtBr], "Bromide attacks the ethyl carbon (S<sub>N</sub>2). The aryl C–O bond is never broken: S<sub>N</sub>2 can't happen at a ring carbon, so phenol is formed, not bromobenzene.", alt=["bromobenzene + ethanol"]),
    case("ethyl isopropyl ether", [M("CCOC(C)C", "ethyl isopropyl ether")], "HI, H₂O", [M("CC(C)O", "isopropyl alcohol"), PLUS, M("CCI", "iodoethane")], "Iodide attacks the protonated ether at the less hindered, primary carbon (S<sub>N</sub>2), so the only products are isopropyl alcohol and iodoethane.", alt=["2-iodopropane + ethanol"]),
    case("tert-butyl propyl ether", [M("CCCOC(C)(C)C", "tert-butyl propyl ether")], "HBr", [tBuBr, PLUS, M("CCCO", "1-propanol")], "The tertiary C–O bond breaks (S<sub>N</sub>1): the tert-butyl cation is captured by bromide. Some E1 alkene may also form.", alt=["1-bromopropane + tert-butyl alcohol"]),
    case("tert-butyl cyclohexyl ether", [M("CC(C)(C)OC1CCCCC1", "tert-butyl cyclohexyl ether")], "CF₃CO₂H, 0 °C", [M("OC1CCCCC1", "cyclohexanol"), PLUS, isob], "E1: the tert-butyl cation loses H⁺ to give 2-methylpropene; cyclohexanol forms in 90% yield. This mild cleavage is used in peptide synthesis.", alt=["cyclohexene + tert-butyl alcohol"]),
    case("anisole (methyl phenyl ether)", [M("COc1ccccc1", "anisole")], "HI", [PhOH, PLUS, MeI], "As with ethyl phenyl ether: iodide attacks the methyl carbon, and phenol is left.", alt=["iodobenzene + methanol"])]}
P1["bank"]["eth"] = [
    ["The C–O–C bond angle in dimethyl ether is about:", ["112°", "90°", "120°", "180°"], 0, "Nearly tetrahedral; the oxygen is sp³-hybridized."],
    ["Why do ethers boil much lower than alcohols of similar size?", ["they have no O–H to donate hydrogen bonds", "they have no dipole moment", "they are much lighter", "oxygen is sp² in ethers"], 0, "Ethers have a small dipole but can't hydrogen-bond to each other."],
    ["Which acid does NOT cleave ethers?", ["HCl", "HBr", "HI", "all three cleave ethers"], 0, "Aqueous HBr and HI work; HCl does not."],
    ["Old bottles of THF or diisopropyl ether are dangerous because they can contain:", ["explosive peroxides", "carbon monoxide", "hydrogen gas", "sodium metal"], 0, "Ethers react slowly with O₂ to form peroxides."],
    ["In a Williamson synthesis the alkyl halide should be:", ["methyl or primary", "tertiary", "an aryl halide", "any halide works equally"], 0, "It is an S<sub>N</sub>2 reaction."],
    ["Alkoxymercuration adds an alcohol to an alkene with which regiochemistry?", ["Markovnikov", "anti-Markovnikov", "no preference", "always syn"], 0, "The –OR ends up on the more substituted carbon."],
    ["The mild base used in the Williamson variation that works well with sugars is:", ["Ag₂O", "NaH", "LDA", "NaOH"], 0, "With Ag₂O the free alcohol reacts directly with the alkyl halide."]]

# ================================================================ page 2: 18.4-18.6
P2 = {"rx": {}, "steps": {}, "bank": {}}
epch = M("C1CCC2OC2C1", "1,2-epoxycyclohexane")
tdiol = M("O[C@@H]1CCCC[C@H]1O", "trans-1,2-cyclohexanediol"); assert ring_side("O[C@@H]1CCCC[C@H]1O", 0, 7) == "trans"
tbrol = M("Br[C@@H]1CCCC[C@H]1O", "trans-2-bromocyclohexanol"); assert ring_side("Br[C@@H]1CCCC[C@H]1O", 0, 7) == "trans"
tclol = M("Cl[C@@H]1CCCC[C@H]1O", "trans-2-chlorocyclohexanol"); assert ring_side("Cl[C@@H]1CCCC[C@H]1O", 0, 7) == "trans"
mepch = M("CC12CCCCC1O2", "1,2-epoxy-1-methylcyclohexane")
tbrme = M("C[C@]1(Br)CCCC[C@@H]1O", "trans-2-bromo-2-methylcyclohexanol"); assert ring_side("C[C@]1(Br)CCCC[C@@H]1O", 2, 8) == "trans"
P2["rx"]["prep"] = {"title": "Three ways to an epoxide", "open": True, "q": "What forms from", "cases": [
    case("industrial: ethylene + O₂", [ethylene], "O₂, Ag₂O, 300 °C", [M("C1CO1", "ethylene oxide")], "Air oxidation over a silver oxide catalyst: about 37 million tons a year, mostly for ethylene glycol (antifreeze) and polyesters. It doesn't work for other epoxides.", drill="ethylene"),
    case("peroxyacid: cycloheptene + mCPBA", [M("C1=CCCCCC1", "cycloheptene")], "mCPBA, CH₂Cl₂", [M("C1CCC2OC2CC1", "1,2-epoxycycloheptane"), PLUS, M("OC(=O)c1cccc(Cl)c1", "m-chlorobenzoic acid")], "The usual laboratory route: a peroxyacid delivers one oxygen to the double bond.", drill="cycloheptene", alt=["cycloheptanone"]),
    case("from a halohydrin: base", [tclol], "NaOH, H₂O", [epch], "Base removes the –OH proton, and the alkoxide displaces chloride from the neighboring carbon: an intramolecular Williamson ether synthesis.", drill="trans-2-chlorocyclohexanol")]}
P2["rx"]["open"] = {"title": "Open the ring: where does the nucleophile go?", "q": "What forms from", "intro": "Acid: attack at the less substituted carbon, unless one carbon is tertiary; then at the tertiary carbon. Base: always at the less hindered carbon. Either way, attack is from the back side.",
    "note": "Reactions and yields from Section 18.5 and Worked Example 18.3. Ring products are drawn trans, as the back-side attack requires (checked in 3D).", "cases": [
    case("1,2-epoxycyclohexane", [epch], "H₃O⁺", [tdiol], "Water attacks the protonated epoxide from the back side, so the two –OH groups end up trans (86%).", alt=["cis-1,2-cyclohexanediol"]),
    case("1,2-epoxycyclohexane", [epch], "HBr, ether", [tbrol], "Anhydrous HX gives a trans halohydrin.", alt=["cis-2-bromocyclohexanol", "trans-1,2-dibromocyclohexane"]),
    case("1,2-epoxypropane", [M("CC1CO1", "1,2-epoxypropane")], "HCl, ether", [M("CC(O)CCl", "1-chloro-2-propanol")], "Both epoxide carbons are primary or secondary, so attack is mainly at the less substituted carbon: an S<sub>N</sub>2-like result.", alt=["2-chloro-1-propanol"]),
    case("2-methyl-1,2-epoxypropane", [M("CC1(C)CO1", "2-methyl-1,2-epoxypropane")], "HCl, ether", [M("CC(C)(Cl)CO", "2-chloro-2-methyl-1-propanol")], "One carbon is tertiary: chloride attacks there, an S<sub>N</sub>1-like result. The positive charge of the protonated epoxide is shared most by the tertiary carbon.", alt=["1-chloro-2-methyl-2-propanol"]),
    case("1,2-epoxy-1-methylcyclohexane", [mepch], "HBr", [tbrme], "Attack at the more hindered tertiary carbon (S<sub>N</sub>1-like) but from the back side, giving Br and OH trans (S<sub>N</sub>2-like): a mechanism between the two extremes.", alt=["cis-2-bromo-2-methylcyclohexanol", "2-bromo-1-methylcyclohexanol"]),
    case("cyclohexyloxirane", [M("C1CCC(CC1)C1CO1", "cyclohexyloxirane")], "HCl, ether", [M("OC(CCl)C1CCCCC1", "2-chloro-1-cyclohexylethanol")], "One carbon secondary, one primary, none tertiary: S<sub>N</sub>2-like attack at the primary carbon (Worked Example 18.3).", alt=["2-chloro-2-cyclohexylethanol"]),
    case("1,2-epoxypropane", [M("CC1CO1", "1,2-epoxypropane")], "CH₃CH₂O⁻, CH₃CH₂OH", [M("CCOCC(C)O", "1-ethoxy-2-propanol")], "Base-catalyzed opening is a plain S<sub>N</sub>2: ethoxide attacks only the less substituted, primary carbon (83%).", alt=["2-ethoxy-1-propanol"]),
    case("methylenecyclohexane oxide", [M("C1CCC2(CC1)CO2", "methylenecyclohexane oxide")], "⁻OH, H₂O, 100 °C", [M("OCC1(O)CCCCC1", "1-(hydroxymethyl)cyclohexanol")], "Ring strain lets even hydroxide open an epoxide, at elevated temperature; attack at the CH₂ (70%).", alt=["cyclohexanol"]),
    case("ethylene oxide + a Grignard reagent", [M("C1CO1", "ethylene oxide"), PLUS, M("CCCC[Mg]Br", "butylmagnesium bromide")], "ether, then H₃O⁺", [M("CCCCCCO", "1-hexanol")], "The Grignard carbon attacks the ring: a primary alcohol two carbons longer than the starting halide (62%).", alt=["1-butanol"])]}
P2["steps"]["mech"] = {"title": "Figure 18.2, step by step: 1,2-epoxy-1-methylcyclohexane + HBr", "note": "The drawings show bonds, not the partial positive charge; the computed figure shows how unevenly the two C–O bonds share it.", "steps": [
    {"d": [mepch, "+ HBr →", M("CC12CCCCC1[OH+]2", "protonated epoxide"), "+ Br⁻"], "t": "<b>1. Protonation.</b> The epoxide oxygen takes H⁺. The ring is now primed to open, and the positive charge is spread over both ring carbons, more on the tertiary one."},
    {"d": [M("CC12CCCCC1[OH+]2", "protonated epoxide"), "+ Br⁻ →", tbrme], "t": "<b>2. Back-side attack at the tertiary carbon.</b> Bromide attacks the carbon that carries more of the positive charge (S<sub>N</sub>1-like), but from the side opposite the C–O bond (S<sub>N</sub>2-like), so Br and OH come out trans."},
    {"d": [tbrme], "t": "Only this one stereoisomer forms. No free secondary carbocation is involved, and attack at the secondary carbon is not seen."}]}
crowns = {"12": M("C1COCCOCCOCCO1", "12-crown-4"), "15": M("C1COCCOCCOCCOCCO1", "15-crown-5"), "18": M("C1COCCOCCOCCOCCOCCO1", "18-crown-6")}
P2["crowns"] = crowns
P2["bank"]["epox"] = [
    ["Why do epoxides open under much milder conditions than other ethers?", ["ring strain", "the oxygen is more basic", "epoxides are more polar", "they have an O–H"], 0, "The three-membered ring is strained."],
    ["Base-catalyzed epoxide opening takes place at:", ["the less hindered carbon", "the more substituted carbon", "the oxygen", "either carbon equally"], 0, "It is a typical S<sub>N</sub>2 reaction."],
    ["Acid-catalyzed opening of an epoxide with one tertiary carbon occurs mainly at:", ["the tertiary carbon", "the less substituted carbon", "the oxygen", "neither carbon"], 0, "The tertiary carbon carries more of the positive charge (S<sub>N</sub>1-like)."],
    ["Acid hydrolysis of 1,2-epoxycyclohexane gives the 1,2-diol as:", ["the trans isomer", "the cis isomer", "a 1:1 cis/trans mix", "no diol"], 0, "Back-side attack gives trans."],
    ["18-Crown-6 has:", ["18 ring atoms, 6 of them oxygen", "18 oxygens", "6 rings", "18 carbons and 6 oxygens"], 0, "x-crown-y: x atoms in the ring, y oxygens."],
    ["18-Crown-6 binds strongly to:", ["K⁺", "Cl⁻", "H⁺", "Mg²⁺"], 0, "Its cavity fits the potassium ion; KMnO₄ then dissolves in toluene."],
    ["Why does a crown ether speed up S<sub>N</sub>2 reactions of salts in nonpolar solvents?", ["the cation is held, leaving the anion bare", "it activates the alkyl halide", "it is a strong acid", "it lowers the solvent's boiling point"], 0, "As in a polar aprotic solvent, the anion is unsolvated and more reactive."],
    ["The ionophore valinomycin binds K⁺ over Na⁺ with a selectivity of about:", ["ten thousandfold", "twofold", "tenfold", "it binds Na⁺ better"], 0, "Section 18.6."],
    ["The usual laboratory route to an epoxide from an alkene uses:", ["a peroxyacid such as mCPBA", "H₃O⁺", "NaBH₄", "O₂ over silver"], 0, "O₂ over silver works only for ethylene, industrially."]]

# ================================================================ page 3: 18.7-18.8
P3 = {"rx": {}, "names": {}, "nmr": {}, "ir": {}, "steps": {}, "bank": {}}
P3["names"]["sulf"] = {"title": "Name that sulfur compound", "note": "Names and examples from Section 18.7.", "items": [
    {"mol": M("CCS", ""), "name": "ethanethiol", "why": "Thiols take the suffix -thiol. Added to natural gas so leaks can be smelled."},
    {"mol": M("SC1CCCCC1", ""), "name": "cyclohexanethiol", "why": "–SH on a cyclohexane ring."},
    {"mol": M("OC(=O)c1cccc(S)c1", ""), "name": "m-mercaptobenzoic acid", "why": "With a higher-priority group present, –SH is a <i>mercapto</i> substituent."},
    {"mol": M("CSC", ""), "name": "dimethyl sulfide", "why": "Sulfides are named like ethers, with <i>sulfide</i> in place of <i>ether</i>."},
    {"mol": M("CSc1ccccc1", ""), "name": "methyl phenyl sulfide", "why": "Two groups on sulfur, alphabetically."},
    {"mol": M("CSC1C=CCCC1", ""), "name": "3-(methylthio)cyclohexene", "why": "In larger molecules –SR is an <i>alkylthio</i> substituent."},
    {"mol": M("CC(C)CCS", ""), "name": "3-methyl-1-butanethiol", "why": "One of the two main thiols in skunk scent."},
    {"mol": M("C/C=C/CS", ""), "name": "(E)-2-butene-1-thiol", "why": "The other main thiol in skunk scent."},
    {"mol": M("CS(C)=O", ""), "name": "dimethyl sulfoxide (DMSO)", "why": "A polar aprotic solvent; handle with care, it carries dissolved substances through skin."}]}
octBr = M("CCCCCCCCBr", "1-bromooctane"); octSH = M("CCCCCCCCS", "1-octanethiol"); PhSMe = M("CSc1ccccc1", "methyl phenyl sulfide")
P3["rx"]["sulfur"] = {"title": "Reactions of thiols and sulfides", "q": "What forms from", "note": "Reactions and yields from Section 18.7. Formal charges are circled.", "cases": [
    case("1-bromooctane + hydrosulfide", [octBr, PLUS, M("[SH-]", "hydrosulfide ion")], "excess ⁻SH", [octSH, PLUS, M("[Br-]", "bromide")], "S<sub>N</sub>2 gives the thiol (83%), but it works well only with excess ⁻SH: the product thiol can react with more alkyl halide to give a sulfide.", alt=["dioctyl ether"]),
    case("1-bromooctane + thiourea", [octBr, PLUS, M("NC(N)=S", "thiourea")], "then NaOH, H₂O", [octSH, PLUS, M("NC(N)=O", "urea")], "Thiourea's sulfur displaces bromide to give an alkyl isothiourea salt, which aqueous base hydrolyzes to the thiol (83%). No sulfide by-product.", alt=["1-octanol"]),
    case("two thiols + I₂", [M("CCS", "ethanethiol"), "(two)"], "I₂", [M("CCSSCC", "diethyl disulfide"), "+ 2 HI"], "Mild oxidation joins two thiols by an S–S bond: a disulfide. In proteins, disulfide bridges link cysteine units.", alt=["diethyl sulfide"], drill="ethanethiol (two)"),
    case("a disulfide + Zn, H⁺", [M("CCSSCC", "diethyl disulfide")], "Zn, H⁺", [M("CCS", "ethanethiol"), "(two)"], "The reaction is easily reversed: reduction gives back the thiols. Cells use the same thiol–disulfide pair in glutathione, reduced back by FADH₂.", alt=["ethanol"], drill="diethyl disulfide"),
    case("sodium benzenethiolate + iodomethane", [M("[S-]c1ccccc1", "benzenethiolate ion"), PLUS, MeI], "no other reagent", [PhSMe, PLUS, "I<span class=\"fc\">−</span>"], "Thiolate ions are excellent nucleophiles: methyl phenyl sulfide (96%), the sulfur version of a Williamson synthesis.", alt=["methyl phenyl sulfoxide"]),
    case("dimethyl sulfide + iodomethane", [M("CSC", "dimethyl sulfide"), PLUS, MeI], "THF", [M("C[S+](C)C", "trimethylsulfonium ion"), PLUS, "I<span class=\"fc\">−</span>"], "Sulfides are much more nucleophilic than ethers (3p electrons are held less tightly than 2p), so they are alkylated to sulfonium ions. S-Adenosylmethionine is a biological sulfonium ion.", alt=["no reaction (sulfides are unreactive)"]),
    case("methyl phenyl sulfide + H₂O₂", [PhSMe], "H₂O₂, H₂O, 25 °C", [M("CS(=O)c1ccccc1", "methyl phenyl sulfoxide")], "Sulfides are easily oxidized: H₂O₂ at room temperature gives the sulfoxide.", alt=["methyl phenyl sulfone"]),
    case("methyl phenyl sulfoxide + a peroxyacid", [M("CS(=O)c1ccccc1", "methyl phenyl sulfoxide")], "CH₃CO₃H", [M("CS(=O)(=O)c1ccccc1", "methyl phenyl sulfone")], "Further oxidation with a peroxyacid gives the sulfone.", alt=["methyl phenyl sulfide"])]}
P3["nmr"]["eth"] = {"title": "¹H NMR of ethers and epoxides", "note": "Shifts, splitting and areas from Figures 18.5 and 18.6, drawn schematically (Pascal's-triangle lines, scaled to the number of H). The epoxide's 2.97 δ multiplet is drawn as a simple five-line pattern.", "spectra": [
    {"label": "dipropyl ether", "mol": M("CCCOCCC", "dipropyl ether"), "signals": [[3.36, 3, 4, "–CH₂O–, t (4H)"], [1.58, 6, 4, "–CH₂–, sextet (4H)"], [0.92, 3, 6, "–CH₃, t (6H)"]],
     "text": "Protons on carbon next to an ether oxygen are shifted downfield to 3.4–4.5 δ: here 3.36 δ, a triplet split by the neighboring CH₂. Areas 1.50 : 1.00 : 1.00 are 6H : 4H : 4H."},
    {"label": "1,2-epoxypropane", "mol": M("CC1CO1", "1,2-epoxypropane"), "signals": [[2.97, 5, 1, "CH, m", 0, "start"], [2.75, 2, 1, "CHH, d", 12, "middle"], [2.42, 2, 1, "CHH, d", 0, "middle"], [1.32, 2, 3, "CH₃, d (3H)"]],
     "text": "Epoxide protons absorb a little upfield of other ethers, at 2.5–3.5 δ. The two CH₂ protons are diastereotopic, so they appear separately (2.42 and 2.75 δ) with complex splitting."}]}
P3["ir"]["eth"] = {"title": "IR: ethers are hard to spot", "note": "Schematic spectra built from Section 18.8's band positions (C–O 1050–1150 cm⁻¹; phenyl alkyl ethers 1050 and 1250 cm⁻¹); the C–H and aromatic C=C bands are typical values, not measured.", "spectra": [
    {"label": "diethyl ether", "bands": [[2970, 60, 0.85, "C–H"], [2870, 40, 0.6, ""], [1450, 30, 0.35, ""], [1380, 20, 0.3, ""], [1120, 50, 0.95, "C–O"]],
     "text": "The C–O stretch near 1050–1150 cm⁻¹ is strong, but many other bonds absorb in the same range, so IR alone rarely proves an ether. Note there's no O–H band."},
    {"label": "anisole", "bands": [[3050, 40, 0.35, "sp² C–H"], [2950, 40, 0.4, "sp³ C–H"], [1600, 25, 0.55, "C=C"], [1500, 25, 0.65, ""], [1250, 35, 0.9, "C–O"], [1050, 30, 0.75, "C–O"], [750, 20, 0.7, ""], [690, 20, 0.7, ""]],
     "text": "Phenyl alkyl ethers show two strong C–O stretches, at 1050 and 1250 cm⁻¹, plus aromatic C–H just above 3000 and ring C=C bands at 1500–1600 cm⁻¹."}]}
bpa = M("CC(C)(c1ccc(O)cc1)c1ccc(O)cc1", "bisphenol A"); epi = M("ClCC1CO1", "epichlorohydrin")
P3["steps"]["epoxy"] = {"title": "Chemistry Matters: how epoxy glue is made and cured", "note": "Chemistry Matters at the end of Chapter 18 (Epoxy Resins and Adhesives). The prepolymer is drawn as its smallest unit, bisphenol A with an epoxide at each end; real prepolymer chains repeat the middle unit n times.", "steps": [
    {"d": [bpa, "+ base →", M("CC(C)(c1ccc([O-])cc1)c1ccc(O)cc1", "bisphenoxide")], "t": "<b>1.</b> Base removes a phenol proton from bisphenol A, giving a phenoxide nucleophile."},
    {"d": [M("CC(C)(c1ccc([O-])cc1)c1ccc(O)cc1", "bisphenoxide"), "+", epi, "→", M("CC(C)(c1ccc(OCC2CO2)cc1)c1ccc(O)cc1", "a glycidyl ether"), "+ Cl⁻"], "t": "<b>2. S<sub>N</sub>2.</b> The phenoxide displaces chloride from epichlorohydrin, leaving the epoxide ring in place."},
    {"d": [M("CC(C)(c1ccc(OCC2CO2)cc1)c1ccc(OCC2CO2)cc1", "prepolymer (n = 0)")], "t": "<b>3. Chains grow.</b> Each epichlorohydrin can react twice (chloride displaced, epoxide opened) and each bisphenol A twice, so chains build up. Each end keeps an unreacted epoxide; the middle carries secondary –OH groups."},
    {"d": ["chain 1: –CH(OH)–  +  chain 2: epoxide end  —(R₃N, curing agent)→  cross-linked –CH(O–CH₂CH(OH)–)–"], "t": "<b>4. Curing.</b> A tertiary amine catalyzes base S<sub>N</sub>2 opening of one chain's end epoxide by an –OH in the middle of another. The result is a strong, chemically resistant three-dimensional network: epoxy glue, and the adhesive in much of the Boeing 787."}]}
P3["bank"]["sulf"] = [
    ["The pKa of CH₃SH is about:", ["10.3", "15.5", "4.8", "25"], 0, "Thiols are weakly acidic, more so than alcohols."],
    ["Why don't thiols form strong hydrogen bonds?", ["sulfur is not electronegative enough", "they have no lone pairs", "S–H bonds are too short", "they are always ionized"], 0, "Section 18.7."],
    ["Thiourea is used to make thiols from alkyl halides because:", ["it avoids the sulfide by-product", "it is a stronger base", "it gives Markovnikov products", "it oxidizes the thiol"], 0, "Excess ⁻SH would otherwise be needed."],
    ["Oxidizing a sulfide with H₂O₂ at room temperature gives a:", ["sulfoxide", "sulfone", "thiol", "disulfide"], 0, "A peroxyacid takes it on to the sulfone."],
    ["Sulfides are more nucleophilic than ethers because:", ["sulfur's 3p electrons are held less tightly", "sulfur is more electronegative", "sulfides are charged", "sulfur is smaller"], 0, "So R₂S + RX → R₃S⁺."],
    ["Protons on carbon next to an ether oxygen absorb at:", ["3.4–4.5 δ", "0.9–1.5 δ", "6.5–8 δ", "9–10 δ"], 0, "Epoxide protons: 2.5–3.5 δ."],
    ["Ether carbons absorb in the ¹³C NMR spectrum at about:", ["50–80 δ", "10–30 δ", "120–150 δ", "170–210 δ"], 0, "Methyl propyl ether: 58.5 and 74.8 δ; anisole's CH₃: 54.8 δ."],
    ["Phenyl alkyl ethers show two strong IR C–O bands at:", ["1050 and 1250 cm⁻¹", "1700 and 1750 cm⁻¹", "2200 and 2250 cm⁻¹", "3300 and 3500 cm⁻¹"], 0, "Section 18.8."],
    ["Epoxy glue cures when the prepolymer chains are cross-linked by:", ["base-catalyzed S<sub>N</sub>2 opening of end epoxides by –OH groups", "radical polymerization of alkenes", "acid-catalyzed dehydration", "disulfide bridges"], 0, "A tertiary amine curing agent catalyzes the ring opening."]]

for name, data in (("learn-18-ethers", P1), ("learn-18-epoxides", P2), ("learn-18-sulfur", P3)):
    d = os.path.join(HERE, name, "source"); os.makedirs(d, exist_ok=True)
    json.dump(data, open(os.path.join(d, "structures.json"), "w"), ensure_ascii=False)
    print(name, round(os.path.getsize(os.path.join(d, "structures.json")) / 1024), "KB")
