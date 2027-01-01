"""Structures and tool data for the three Chapter 23 section pages (RDKit).

Writes learn-23-aldol (23.1-23.4), learn-23-claisen (23.5-23.9) and
learn-23-michael (23.10-23.13) structures.json. Reactions, conditions and
yields are the textbook's unless a note says an example was chosen only to
show a rule. Run: python3 learn_structures.py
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

MeCHO = M("CC=O", "acetaldehyde")
ALD = M("CC(O)CC=O", "3-hydroxybutanal (aldol)")
CHX = M("O=C1CCCCC1", "cyclohexanone")
EtOAc = M("CCOC(C)=O", "ethyl acetate")
EAA = M("CCOC(=O)CC(C)=O", "ethyl acetoacetate")
MVK = M("C=CC(C)=O", "3-buten-2-one")

# ================================================================ page 1: 23.1-23.4
P1 = {"steps": {}, "rx": {}, "plan": {}, "bank": {}}
P1["steps"]["aldol"] = {"title": "Figure 23.2, step by step: the aldol reaction", "note": "Drawn for acetaldehyde; formal charges circled.", "steps": [
    {"d": [MeCHO, "+ OH⁻ →", M("[CH2-]C=O", "enolate"), "+ H₂O"], "t": "<b>1. Enolate formation.</b> Base removes an α hydrogen, turning one partner into a nucleophilic <i>donor</i>. Only a small amount of enolate forms, beside plenty of unreacted aldehyde."},
    {"d": [M("[CH2-]C=O", "enolate"), "+", MeCHO, "→", M("CC([O-])CC=O", "alkoxide")], "t": "<b>2. Nucleophilic addition.</b> The enolate adds to the C=O of a second molecule, the electrophilic <i>acceptor</i>, forming a C–C bond and a tetrahedral alkoxide."},
    {"d": [M("CC([O-])CC=O", "alkoxide"), "+ H₂O →", ALD, "+ OH⁻"], "t": "<b>3. Protonation</b> gives the β-hydroxy aldehyde and regenerates the base: a catalytic amount is enough. The donor has undergone an α substitution, the acceptor a nucleophilic addition."}]}
P1["steps"]["dehyd"] = {"title": "Dehydration of an aldol product (base, E1cB)", "note": "Drawn for 3-hydroxybutanal (Worked Example 23.2); formal charges circled.", "steps": [
    {"d": [ALD, "+ OH⁻ →", M("CC(O)[CH-]C=O", "enolate"), "+ H₂O"], "t": "<b>1.</b> Base removes the acidic α hydrogen, between the C=O and the carbon bearing –OH."},
    {"d": [M("CC(O)[CH-]C=O", "enolate"), "→", M("C/C=C/C=O", "(E)-2-butenal"), "+ OH⁻"], "t": "<b>2.</b> The enolate expels the neighboring ⁻OH in an E1cB reaction. Ordinary alcohols don't lose ⁻OH, a poor leaving group, but aldol products dehydrate easily because of their carbonyl group: it makes the α hydrogen acidic, so the enolate forms first and then expels ⁻OH, giving the conjugated enone."}]}
P1["rx"]["aldol"] = {"title": "Aldol reactions and aldol condensations", "q": "What forms from", "note": "Reactions and yields from Sections 23.1, 23.3 and 23.4 and Worked Examples 23.1 and 23.2.", "cases": [
    case("acetaldehyde", [MeCHO, "(2 equiv)"], "NaOH, ethanol", [ALD], "The α carbon of one molecule bonds to the carbonyl carbon of the other: a β-hydroxy aldehyde.", alt=["2-butanone"]),
    case("phenylacetaldehyde", [M("O=CCc1ccccc1", "phenylacetaldehyde"), "(2 equiv)"], "NaOH, ethanol", [M("O=CC(c1ccccc1)C(O)Cc1ccccc1", "3-hydroxy-2,4-diphenylbutanal")], "An aldehyde with no α substituent: the equilibrium favors the aldol (90%).", alt=["benzyl alcohol"]),
    case("cyclohexanone", [CHX, "(2 equiv)"], "NaOH, ethanol (at equilibrium, water not removed)", [M("O=C1CCCCC1C1(O)CCCCC1", "2-(1-hydroxycyclohexyl)cyclohexanone")], "For most ketones the aldol equilibrium is unfavorable: only 22% here.", alt=["cyclohexanol"], drill="cyclohexanone"),
    case("propanal", [M("CCC=O", "propanal"), "(2 equiv)"], "NaOH", [M("CCC(O)C(C)C=O", "3-hydroxy-2-methylpentanal")], "Worked Example 23.1: the two oxygens end up 1,3.", alt=["3-hydroxyhexanal"]),
    case("acetaldehyde, heated", [MeCHO, "(2 equiv)"], "NaOH, heat", [M("C/C=C/C=O", "2-butenal"), PLUS, "H₂O"], "Worked Example 23.2: the aldol loses water to give the conjugated enone (an enal).", alt=["3-butenal"], drill="acetaldehyde"),
    case("cyclohexanone, with dehydration", [CHX, "(2 equiv)"], "NaOH, ethanol, water removed", [M("O=C1CCCCC1=C1CCCCC1", "cyclohexylidenecyclohexanone"), PLUS, "H₂O"], "Removing water drives the unfavorable aldol step: 92%.", alt=["2-(1-hydroxycyclohexyl)cyclohexanone only"], drill="cyclohexanone"),
    case("butanal (the 2-ethyl-1-hexanol route)", [M("CCCC=O", "butanal"), "(2 equiv)"], "KOH, ethanol", [M("CCC/C=C(\\CC)C=O", "2-ethyl-2-hexenal"), PLUS, "H₂O"], "The industrial route to the plasticizer alcohol: aldol condensation, then reduction of the C=C (H₂, Pt) and of the C=O.", alt=["octanal"], drill="butanal")]}
P1["plan"]["back"] = {"title": "Work backward: is it an aldol product?", "q": "Which route makes", "intro": "A β-hydroxy carbonyl compound or a conjugated enone may come from an aldol reaction: break the bond between the α carbon and the carbon that carries (or carried) the –OH.",
    "note": "Section 23.4 and Worked Example 23.1. The ✗ routes were added here to show common mistakes; the mixed case is from Section 23.5.", "targets": [
    {"label": "2-ethyl-2-hexenal", "mol": M("CCC/C=C(\\CC)C=O", "2-ethyl-2-hexenal"), "routes": [
        {"label": "butanal, base", "react": [M("CCCC=O", "butanal"), "(2 equiv)"], "cond": "KOH, ethanol", "prods": [M("CCC/C=C(\\CC)C=O", "2-ethyl-2-hexenal")], "ok": True, "why": "Break C2=C3: two four-carbon pieces, each from butanal."},
        {"label": "propanal, base", "react": [M("CCC=O", "propanal"), "(2 equiv)"], "cond": "NaOH, heat", "prods": [M("CC/C=C(\\C)C=O", "2-methyl-2-pentenal")], "ok": False, "why": "Two three-carbon pieces give a six-carbon enal, not eight."}]},
    {"label": "3-hydroxy-2-methylpentanal", "mol": M("CCC(O)C(C)C=O", "3-hydroxy-2-methylpentanal"), "routes": [
        {"label": "propanal, base", "react": [M("CCC=O", "propanal"), "(2 equiv)"], "cond": "NaOH", "prods": [M("CCC(O)C(C)C=O", "3-hydroxy-2-methylpentanal")], "ok": True, "why": "Both halves are propanal."},
        {"label": "acetaldehyde + propanal, base", "react": [MeCHO, PLUS, M("CCC=O", "propanal")], "cond": "NaOH", "prods": ["a mixture of four aldols"], "ok": False, "why": "Two similar partners give two symmetrical and two mixed products (Section 23.5)."}]}]}
P1["bank"]["ald"] = [
    ["In a carbonyl condensation, the carbonyl compound acts as:", ["both a nucleophile and an electrophile", "only a nucleophile", "only an electrophile", "a radical"], 0, "One partner is the donor, the other the acceptor."],
    ["The aldol product of an aldehyde is a:", ["β-hydroxy aldehyde", "α-hydroxy aldehyde", "γ-hydroxy aldehyde", "carboxylic acid"], 0, "Oxygens 1,3."],
    ["Aldol equilibria generally favor the product for:", ["aldehydes with no α substituent (RCH₂CHO)", "most ketones", "R₂CHCHO aldehydes", "esters"], 0, "Steric congestion grows with substitution."],
    ["An aldol reaction needs only a catalytic amount of base because:", ["the base is regenerated in the protonation step", "the enolate is not needed", "the product is a base", "water is the base"], 0, "Section 23.2."],
    ["An α alkylation, unlike an aldol, uses:", ["a full equivalent of strong base, such as LDA at −78 °C", "a catalytic amount of NaOH", "acid", "no base"], 0, "So no unreacted ketone is left to condense."],
    ["Aldol products dehydrate easily because:", ["the enolate expels ⁻OH to form a conjugated enone (E1cB)", "the –OH is a great leaving group", "they are tertiary alcohols", "they are unstable"], 0, "Section 23.3."],
    ["Cyclohexanone gives cyclohexylidenecyclohexanone in 92% yield because:", ["dehydration pulls the unfavorable aldol equilibrium forward", "the aldol step is favorable", "the base is strong", "the product is aromatic"], 0, "Section 23.3."],
    ["The aldol condensation product of acetaldehyde is:", ["2-butenal", "3-butenal", "butanal", "2-butanone"], 0, "Worked Example 23.2."],
    ["2-Ethyl-1-hexanol is made commercially from:", ["butanal", "hexanal", "ethanol", "2-ethylhexanoic acid"], 0, "Aldol, then reductions."]]

# ================================================================ page 2: 23.5-23.9
P2 = {"rx": {}, "steps": {}, "plan": {}, "bank": {}}
P2["rx"]["mixed"] = {"title": "Mixed and intramolecular aldol reactions", "q": "What forms from", "note": "Reactions and yields from Sections 23.5 and 23.6.", "cases": [
    case("2-methylcyclohexanone + benzaldehyde", [M("CC1CCCCC1=O", "2-methylcyclohexanone"), PLUS, M("O=Cc1ccccc1", "benzaldehyde")], "NaOEt, ethanol", [M("CC1CCC/C(=C\\c2ccccc2)C1=O", "2-benzylidene-6-methylcyclohexanone"), PLUS, "H₂O"], "Benzaldehyde has no α hydrogens, so it can only be the acceptor (78%).", alt=["benzyl alcohol"]),
    case("cyclohexanone + ethyl acetoacetate", [CHX, PLUS, EAA], "NaOEt, ethanol", [M("CCOC(=O)C(=C1CCCCC1)C(C)=O", "ethyl 2-cyclohexylidene-3-oxobutanoate"), PLUS, "H₂O"], "Ethyl acetoacetate is far more acidic, so it is the only donor (80%).", alt=["cyclohexylidenecyclohexanone"]),
    case("2,5-hexanedione", [M("CC(=O)CCC(C)=O", "2,5-hexanedione")], "NaOH, ethanol", [M("CC1=CC(=O)CC1", "3-methyl-2-cyclopentenone"), PLUS, "H₂O"], "A 1,4-diketone closes a five-membered ring. The cyclopropene alternative is not formed (Figure 23.4).", alt=["(2-methylcyclopropenyl)ethanone"]),
    case("2,6-heptanedione", [M("CC(=O)CCCC(C)=O", "2,6-heptanedione")], "NaOH, ethanol", [M("CC1=CC(=O)CCC1", "3-methyl-2-cyclohexenone"), PLUS, "H₂O"], "A 1,5-diketone closes a six-membered ring, not a strained acylcyclobutene.", alt=["an acylcyclobutene"])]}
P2["rx"]["claisen"] = {"title": "Claisen, mixed Claisen and Dieckmann reactions", "q": "What forms from", "note": "Reactions and yields from Sections 23.7–23.9 and Worked Examples 23.3 and 23.4.", "cases": [
    case("ethyl acetate", [EtOAc, "(2 equiv)"], "1. NaOEt, ethanol  2. H₃O⁺", [EAA, PLUS, M("CCO", "ethanol")], "The Claisen condensation: a β-keto ester (75%).", alt=["ethyl butanoate"]),
    case("ethyl propanoate", [M("CCOC(=O)CC", "ethyl propanoate"), "(2 equiv)"], "1. NaOEt  2. H₃O⁺", [M("CCOC(=O)C(C)C(=O)CC", "ethyl 2-methyl-3-oxopentanoate"), PLUS, M("CCO", "ethanol")], "Worked Example 23.3: the acyl group of one ester bonds to the α carbon of the other.", alt=["ethyl 3-oxohexanoate"]),
    case("ethyl benzoate + ethyl acetate", [M("CCOC(=O)c1ccccc1", "ethyl benzoate"), PLUS, EtOAc], "1. NaH, THF  2. H₃O⁺", [M("CCOC(=O)CC(=O)c1ccccc1", "ethyl benzoylacetate"), PLUS, M("CCO", "ethanol")], "Ethyl benzoate has no α hydrogens: it can only be the acceptor.", alt=["ethyl acetoacetate only"]),
    case("2,2-dimethylcyclohexanone + ethyl formate", [M("CC1(C)CCCCC1=O", "2,2-dimethylcyclohexanone"), PLUS, M("CCOC=O", "ethyl formate")], "1. NaOEt  2. H₃O⁺", [M("CC1(C)CCCC(C=O)C1=O", "3,3-dimethyl-2-oxocyclohexanecarbaldehyde")], "A mixed Claisen-like reaction of a ketone with an ester that has no α hydrogens gives a β-dicarbonyl compound.", alt=["an aldol"]),
    case("diethyl oxalate + ethyl acetate", [M("CCOC(=O)C(=O)OCC", "diethyl oxalate"), PLUS, EtOAc], "NaOEt, ethanol", [M("CCOC(=O)CC(=O)C(=O)OCC", "diethyl 2-oxosuccinate"), PLUS, M("CCO", "ethanol")], "Worked Example 23.4: diethyl oxalate is the acceptor.", alt=["diethyl succinate"]),
    case("diethyl hexanedioate (Dieckmann)", [M("CCOC(=O)CCCCC(=O)OCC", "diethyl hexanedioate")], "1. NaOEt, ethanol  2. H₃O⁺", [M("CCOC(=O)C1CCCC1=O", "ethyl 2-oxocyclopentanecarboxylate"), PLUS, M("CCO", "ethanol")], "A 1,6-diester gives a five-membered cyclic β-keto ester (82%).", alt=["a six-membered ring"], drill="diethyl hexanedioate"),
    case("ethyl 2-oxocyclohexanecarboxylate + allyl bromide", [M("CCOC(=O)C1CCCCC1=O", "ethyl 2-oxocyclohexanecarboxylate")], "1. NaOEt, CH₂=CHCH₂Br  2. H₃O⁺, heat", [M("C=CCC1CCCCC1=O", "2-allylcyclohexanone")], "Dieckmann product, then alkylation and decarboxylation: a 2-substituted cyclohexanone (83%).", alt=["allylcyclohexane"])]}
P2["steps"]["claisen"] = {"title": "Figure 23.5, step by step: the Claisen condensation", "note": "Drawn for ethyl acetate; formal charges circled.", "steps": [
    {"d": [EtOAc, "+ EtO⁻ →", M("[CH2-]C(=O)OCC", "ester enolate"), "+ EtOH"], "t": "<b>1.</b> Ethoxide removes an α hydrogen (reversibly; ethyl acetate's pKa is 25)."},
    {"d": [M("[CH2-]C(=O)OCC", "ester enolate"), "+", EtOAc, "→", M("CCOC(C)([O-])CC(=O)OCC", "tetrahedral intermediate")], "t": "<b>2.</b> The enolate adds to the C=O of a second ester."},
    {"d": [M("CCOC(C)([O-])CC(=O)OCC", "tetrahedral intermediate"), "→", EAA, "+ EtO⁻"], "t": "<b>3.</b> Unlike the aldol, the intermediate expels ethoxide: a nucleophilic acyl substitution."},
    {"d": [EAA, "+ EtO⁻ →", M("CCOC(=O)[CH-]C(C)=O", "the product's enolate"), "+ EtOH"], "t": "<b>4. The driving force.</b> The β-keto ester (pKa 11) is deprotonated by ethoxide, pulling the whole equilibrium to the right. That's why a full equivalent of base is needed."},
    {"d": [M("CCOC(=O)[CH-]C(C)=O", "the product's enolate"), "+ H₃O⁺ →", EAA], "t": "<b>5.</b> Acid in the workup gives the neutral β-keto ester."}]}
P2["plan"]["mixed"] = {"title": "Will a mixed reaction give one product?", "q": "Which route makes", "intro": "A mixed aldol gives one product if one partner has no α hydrogens (but an unhindered C=O), or if one partner is much more acidic than the other. A mixed Claisen works best when one ester has no α hydrogens and can only act as the acceptor.",
    "note": "Sections 23.5 and 23.8. The ✗ routes were added here to show the rule; the mixture of four aldols from two similar aldehydes is the textbook's example.", "targets": [
    {"label": "2-benzylidene-6-methylcyclohexanone", "mol": M("CC1CCC/C(=C\\c2ccccc2)C1=O", "2-benzylidene-6-methylcyclohexanone"), "routes": [
        {"label": "2-methylcyclohexanone + benzaldehyde", "react": [M("CC1CCCCC1=O", "2-methylcyclohexanone"), PLUS, M("O=Cc1ccccc1", "benzaldehyde")], "cond": "NaOEt, ethanol", "prods": [M("CC1CCC/C(=C\\c2ccccc2)C1=O", "the enone")], "ok": True, "why": "Benzaldehyde can't be a donor, and it is the better acceptor (78%)."},
        {"label": "2-methylcyclohexanone + phenylacetaldehyde", "react": [M("CC1CCCCC1=O", "2-methylcyclohexanone"), PLUS, M("O=CCc1ccccc1", "phenylacetaldehyde")], "cond": "NaOEt, ethanol", "prods": ["a mixture"], "ok": False, "why": "Phenylacetaldehyde has α hydrogens, so it can be a donor too, and it adds an extra CH₂: the wrong product, in a mixture."}]},
    {"label": "ethyl benzoylacetate", "mol": M("CCOC(=O)CC(=O)c1ccccc1", "ethyl benzoylacetate"), "routes": [
        {"label": "ethyl benzoate + ethyl acetate", "react": [M("CCOC(=O)c1ccccc1", "ethyl benzoate"), PLUS, EtOAc], "cond": "1. NaH, THF  2. H₃O⁺", "prods": [M("CCOC(=O)CC(=O)c1ccccc1", "ethyl benzoylacetate")], "ok": True, "why": "Ethyl benzoate has no α hydrogens: it can only be the acceptor."},
        {"label": "ethyl phenylacetate + ethyl acetate", "react": [M("CCOC(=O)Cc1ccccc1", "ethyl phenylacetate"), PLUS, EtOAc], "cond": "1. NaOEt  2. H₃O⁺", "prods": ["a mixture of four β-keto esters"], "ok": False, "why": "Both esters have α hydrogens, so both can be donors and acceptors."}]},
    {"label": "ethyl 2-cyclohexylidene-3-oxobutanoate", "mol": M("CCOC(=O)C(=C1CCCCC1)C(C)=O", "ethyl 2-cyclohexylidene-3-oxobutanoate"), "routes": [
        {"label": "cyclohexanone + ethyl acetoacetate", "react": [CHX, PLUS, EAA], "cond": "NaOEt, ethanol", "prods": [M("CCOC(=O)C(=C1CCCCC1)C(C)=O", "the product")], "ok": True, "why": "Ethyl acetoacetate (pKa 11) is far more acidic than cyclohexanone, so it is the only donor (80%)."},
        {"label": "cyclohexanone, base only", "react": [CHX, "(2 equiv)"], "cond": "NaOEt, ethanol", "prods": [M("O=C1CCCCC1=C1CCCCC1", "cyclohexylidenecyclohexanone")], "ok": False, "why": "Without the acidic partner, cyclohexanone condenses with itself."}]}]}
P2["bank"]["cl"] = [
    ["A mixed aldol gives one main product when one partner:", ["has no α hydrogens but an unhindered C=O", "is a ketone", "is in excess", "is an ester"], 0, "Benzaldehyde, formaldehyde."],
    ["2,5-Hexanedione with base gives:", ["3-methyl-2-cyclopentenone", "a cyclopropene", "a cyclohexenone", "hexanoic acid"], 0, "Figure 23.4."],
    ["Intramolecular aldol reactions give the strain-free ring because:", ["every step is reversible, so the most stable product wins", "the small ring forms faster", "the enolate is planar", "base is in excess"], 0, "Section 23.6."],
    ["The Claisen condensation of an ester gives a:", ["β-keto ester", "β-hydroxy ester", "α,β-unsaturated ester", "diester"], 0, "Section 23.7."],
    ["The Claisen tetrahedral intermediate differs from the aldol's in that it:", ["expels an alkoxide", "is protonated", "loses water", "rearranges"], 0, "Acyl substitution."],
    ["A Claisen condensation needs a full equivalent of base because:", ["the β-keto ester product is deprotonated, driving the equilibrium", "the base is destroyed", "esters are weak acids", "water forms"], 0, "Figure 23.5."],
    ["Mixed Claisen reactions work when one ester:", ["has no α hydrogens", "is a methyl ester", "is cyclic", "is in excess"], 0, "Ethyl benzoate, ethyl formate, diethyl oxalate."],
    ["The Dieckmann cyclization of a 1,7-diester gives:", ["a six-membered cyclic β-keto ester", "a five-membered ring", "a seven-membered ring", "a lactone"], 0, "Section 23.9."],
    ["Dieckmann, alkylation and decarboxylation together make:", ["2-substituted cyclopentanones and cyclohexanones", "cyclic esters", "diols", "alkenes"], 0, "2-allylcyclohexanone, 83%."]]

# ================================================================ page 3: 23.10-23.13
P3 = {"rx": {}, "steps": {}, "names": {}, "bank": {}}
P3["names"]["mich"] = {"title": "Table 23.1: Michael acceptors and donors", "note": "The compounds of Table 23.1; the β-keto nitrile and nitro compound are drawn as simple examples.", "items": [
    {"mol": M("C=CC=O", ""), "name": "propenal", "why": "Acceptor: an α,β-unsaturated aldehyde."},
    {"mol": MVK, "name": "3-buten-2-one", "why": "Acceptor: an α,β-unsaturated ketone."},
    {"mol": M("C=CC(=O)OCC", ""), "name": "ethyl propenoate", "why": "Acceptor: an α,β-unsaturated ester."},
    {"mol": M("C=CC(N)=O", ""), "name": "propenamide", "why": "Acceptor: an α,β-unsaturated amide."},
    {"mol": M("C=CC#N", ""), "name": "propenenitrile", "why": "Acceptor: an α,β-unsaturated nitrile."},
    {"mol": M("C=C[Nh]", ""), "name": "nitroethylene", "why": "Acceptor: a nitroalkene."},
    {"mol": M("CC(=O)CC(C)=O", ""), "name": "2,4-pentanedione", "why": "Donor: a β-diketone."},
    {"mol": EAA, "name": "ethyl acetoacetate", "why": "Donor: a β-keto ester."},
    {"mol": M("CCOC(=O)CC(=O)OCC", ""), "name": "diethyl malonate", "why": "Donor: a malonic ester."},
    {"mol": M("CC(=O)CC#N", ""), "name": "3-oxobutanenitrile", "why": "Donor: a β-keto nitrile."},
    {"mol": M("CC[Nh]", ""), "name": "nitroethane", "why": "Donor: a nitro compound."}]}
P3["steps"]["michael"] = {"title": "Figure 23.7, step by step: the Michael reaction", "note": "Drawn for ethyl acetoacetate and 3-buten-2-one; formal charges circled.", "steps": [
    {"d": [EAA, "+ EtO⁻ →", M("CCOC(=O)[CH-]C(C)=O", "stable enolate"), "+ EtOH"], "t": "<b>1.</b> Base removes the acidic hydrogen between the two carbonyls, giving a stabilized enolate: the donor."},
    {"d": [M("CCOC(=O)[CH-]C(C)=O", "stable enolate"), "+", MVK, "→", M("CCOC(=O)C(CC=C(C)[O-])C(C)=O", "new enolate")], "t": "<b>2. Conjugate addition.</b> The enolate adds to the β carbon of the unsaturated ketone, the acceptor, forming a C–C bond and a new enolate."},
    {"d": [M("CCOC(=O)C(CC=C(C)[O-])C(C)=O", "new enolate"), "+ EtOH →", M("CCOC(=O)C(CCC(C)=O)C(C)=O", "Michael product"), "+ EtO⁻"], "t": "<b>3. Protonation</b> on carbon gives the 1,5-dicarbonyl product and regenerates the base."}]}
P3["rx"]["michael"] = {"title": "Michael, Stork enamine and Robinson annulation reactions", "q": "What forms from", "note": "Reactions and yields from Sections 23.10–23.12 and Worked Examples 23.5 and 23.6.", "cases": [
    case("ethyl acetoacetate + 3-buten-2-one", [EAA, PLUS, MVK], "1. NaOEt, ethanol  2. H₃O⁺", [M("CCOC(=O)C(CCC(C)=O)C(C)=O", "ethyl 2-acetyl-5-oxohexanoate")], "A stable 1,3-dicarbonyl enolate adds to the β carbon: a 1,5-dicarbonyl product.", alt=["a 1,2-addition alcohol"]),
    case("ethyl 2-oxocyclohexanecarboxylate + ethyl propenoate", [M("CCOC(=O)C1CCCCC1=O", "ethyl 2-oxocyclohexanecarboxylate"), PLUS, M("C=CC(=O)OCC", "ethyl propenoate")], "NaOEt, ethanol", [M("CCOC(=O)CCC1(C(=O)OCC)CCCCC1=O", "ethyl 1-(3-ethoxy-3-oxopropyl)-2-oxocyclohexanecarboxylate")], "Worked Example 23.5: the new bond joins the donor's α carbon and the acceptor's β carbon.", alt=["an amide"]),
    case("cyclohexanone + pyrrolidine", [CHX, PLUS, M("C1CCNC1", "pyrrolidine")], "acid catalyst, −H₂O", [M("C1CCN(C1)C1=CCCCC1", "1-pyrrolidinocyclohexene"), PLUS, "H₂O"], "A ketone and a secondary amine give an enamine (87%).", alt=["an imine"]),
    case("1-pyrrolidinocyclohexene + 3-buten-2-one (Stork)", [M("C1CCN(C1)C1=CCCCC1", "the enamine"), PLUS, MVK], "1. Michael addition  2. H₃O⁺", [M("CC(=O)CCC1CCCCC1=O", "2-(3-oxobutyl)cyclohexanone"), PLUS, M("C1CCNC1", "pyrrolidine")], "Stork enamine reaction (Figure 23.8): net Michael addition of a ketone (71%).", alt=["cyclohexanone only"], drill="1-pyrrolidinocyclohexene + 3-buten-2-one"),
    case("α-tetralone + 3-penten-2-one (Stork)", [M("O=C1CCCc2ccccc21", "α-tetralone"), PLUS, M("C/C=C/C(C)=O", "3-penten-2-one")], "1. pyrrolidine  2. Michael addition  3. H₃O⁺", [M("CC(CC(C)=O)C1CCc2ccccc2C1=O", "2-(4-oxopentan-2-yl)-1-tetralone")], "Worked Example 23.6.", alt=["a 1,4-diketone"], drill="α-tetralone + 3-penten-2-one"),
    case("ethyl acetoacetate + 3-buten-2-one (Robinson)", [EAA, PLUS, MVK], "NaOEt, ethanol (Michael, then aldol)", [M("CCOC(=O)C1CCC(=O)C=C1C", "ethyl 2-methyl-4-oxocyclohex-2-enecarboxylate"), PLUS, "H₂O"], "Robinson annulation: a Michael reaction, then an intramolecular aldol condensation, builds a new cyclohexenone ring.", alt=["the open-chain Michael product only"], drill="ethyl acetoacetate + 3-buten-2-one")]}
P3["rx"]["bio"] = {"title": "Biological carbonyl condensations", "q": "What forms from", "note": "Section 23.13; biological molecules are written as text.", "cases": [
    case("dihydroxyacetone phosphate + glyceraldehyde 3-phosphate", ["dihydroxyacetone phosphate", PLUS, "glyceraldehyde 3-phosphate"], "aldolase", ["fructose 1,6-bisphosphate"], "A mixed aldol, made selective by the enzyme. Type I aldolases work through an enamine; type II use Zn²⁺ and an enolate.", alt=["glucose"]),
    case("malonyl ACP + acetyl synthase", ["malonyl ACP", PLUS, "acetyl–S–synthase"], "enzyme", ["acetoacetyl ACP", PLUS, "CO₂ + synthase–SH"], "A Claisen condensation in fatty-acid biosynthesis; decarboxylation of malonyl ACP gives the enolate.", alt=["acetyl CoA"]),
    case("fructose 1,6-bisphosphate, in glycolysis", ["fructose 1,6-bisphosphate (a β-hydroxy ketone)"], "aldolase (the reverse direction)", ["dihydroxyacetone phosphate + glyceraldehyde 3-phosphate"], "A retro-aldol reaction: the reverse of a carbonyl condensation, run by the same enzyme as the first case. In glycolysis the cleavage direction is the one used.", alt=["glucose"], drill="fructose 1,6-bisphosphate")]}
P3["bank"]["mb"] = [
    ["A Michael reaction is a:", ["conjugate addition of an enolate to an α,β-unsaturated carbonyl", "direct addition to C=O", "substitution at the α carbon by R–X", "Claisen condensation"], 0, "Section 23.10."],
    ["The best Michael donors are enolates of:", ["β-dicarbonyl compounds", "simple ketones with NaOH", "aldehydes", "amides"], 0, "Stable enolates."],
    ["The Michael product of a β-keto ester and an enone is a:", ["1,5-dicarbonyl compound", "1,3-dicarbonyl compound", "β-hydroxy ketone", "cyclopropane"], 0, "Worked Example 23.5."],
    ["Which is NOT a Michael acceptor in Table 23.1?", ["diethyl malonate", "propenenitrile", "3-buten-2-one", "nitroethylene"], 0, "Diethyl malonate is a donor."],
    ["Enamines are made from a ketone and a:", ["secondary amine", "primary amine", "tertiary amine", "amide"], 0, "Pyrrolidine, for example."],
    ["An advantage of the Stork enamine reaction is that:", ["enamines of simple monoketones can be used as donors", "it needs no acid", "it gives 1,3-dicarbonyls", "it works with tertiary amines"], 0, "Only β-dicarbonyl enolates work well otherwise."],
    ["The Robinson annulation combines:", ["a Michael reaction and an intramolecular aldol condensation", "two Claisen condensations", "an alkylation and a reduction", "a Diels–Alder and a Michael"], 0, "Section 23.12."],
    ["Type II aldolases, in fungi and bacteria, use:", ["Zn²⁺ and an enolate", "an enamine from lysine", "no catalyst", "acetyl CoA"], 0, "Section 23.13."],
    ["In fatty-acid biosynthesis, malonyl ACP takes part in a:", ["Claisen condensation", "Michael reaction", "Robinson annulation", "Wittig reaction"], 0, "Giving acetoacetyl ACP."],
    ["Fructose is split in glycolysis by a:", ["retro-aldol reaction", "Claisen condensation", "Michael reaction", "hydrolysis"], 0, "A Prologue to Metabolism."]]

for name, data in (("learn-23-aldol", P1), ("learn-23-claisen", P2), ("learn-23-michael", P3)):
    d = os.path.join(HERE, name, "source"); os.makedirs(d, exist_ok=True)
    json.dump(data, open(os.path.join(d, "structures.json"), "w"), ensure_ascii=False)
    print(name, round(os.path.getsize(os.path.join(d, "structures.json")) / 1024), "KB")
