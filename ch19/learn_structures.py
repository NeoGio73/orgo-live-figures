"""Structures and tool data for the four Chapter 19 section pages (RDKit).

Writes learn-19-basics (19.1-19.3), learn-19-addition (19.4-19.7),
learn-19-nitrogen (19.8-19.10) and learn-19-more (19.11-19.14) structures.json.
Reactions, yields and spectrum values are the textbook's unless a note says the
example was chosen only to show a rule. Stereocenters drawn are checked with
RDKit's CIP labeler.  Run: python3 learn_structures.py
"""
import json, os, sys
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tools"))
from molsvg import entry

_c = {}
def M(smi, name):
    if (smi, name) not in _c: _c[(smi, name)] = entry(smi, name)
    return _c[(smi, name)]
def case(label, react, cond, prods, why, alt=None, **kw):   # kw: drill (the question's reactants), answer (the right option's text), class_answer
    c = {"label": label, "react": react, "cond": cond, "prods": prods, "why": why}
    if alt: c["alt"] = alt
    c.update(kw)
    return c
def cip(smi):
    m = Chem.MolFromSmiles(smi); rdCIPLabeler.AssignCIPLabels(m)
    return [a.GetProp("_CIPCode") for a in m.GetAtoms() if a.HasProp("_CIPCode")]
PLUS = "+"
PhCHO = M("O=Cc1ccccc1", "benzaldehyde"); chone = M("O=C1CCCCC1", "cyclohexanone"); acetone = M("CC(C)=O", "acetone"); pent3 = M("CCC(=O)CC", "3-pentanone")

# ================================================================ page 1: 19.1-19.3
P1 = {"names": {}, "rx": {}, "bank": {}}
P1["names"]["ald"] = {"title": "Name that aldehyde or ketone", "note": "Names from Section 19.1 and Table 19.1; where IUPAC keeps a common name, both are given.", "items": [
    {"mol": M("CC=O", ""), "name": "ethanal (acetaldehyde)", "why": "Alkane name, -e replaced by -al; the CHO carbon is C1."},
    {"mol": M("CCC=O", ""), "name": "propanal (propionaldehyde)", "why": "Three carbons including the CHO carbon."},
    {"mol": M("CCC(C=O)CC(C)C", ""), "name": "2-ethyl-4-methylpentanal", "why": "The longest chain is a hexane, but the parent must contain the –CHO group: a pentanal."},
    {"mol": M("O=CC1CCCCC1", ""), "name": "cyclohexanecarbaldehyde", "why": "–CHO on a ring: ring name + carbaldehyde."},
    {"mol": M("O=Cc1ccc2ccccc2c1", ""), "name": "2-naphthalenecarbaldehyde", "why": "–CHO at C2 of naphthalene."},
    {"mol": M("C=CC=O", ""), "name": "propenal (acrolein)", "why": "A common name IUPAC keeps (Table 19.1)."},
    {"mol": M("C/C=C/C=O", ""), "name": "2-butenal (crotonaldehyde)", "why": "Table 19.1."},
    {"mol": M("CCCC(=O)CC", ""), "name": "3-hexanone (hexan-3-one)", "why": "Ketones: -e becomes -one, numbered from the end nearer the C=O."},
    {"mol": M("CC(=O)CC=CC", ""), "name": "4-hexen-2-one (hex-4-en-2-one)", "why": "The chain must include the C=O; numbering starts nearer it."},
    {"mol": M("CCC(=O)CC(C)=O", ""), "name": "2,4-hexanedione (hexane-2,4-dione)", "why": "Two ketone groups: -dione."},
    {"mol": M("CC(=O)c1ccccc1", ""), "name": "acetophenone", "why": "A common name IUPAC keeps: methyl phenyl ketone."},
    {"mol": M("O=C(c1ccccc1)c1ccccc1", ""), "name": "benzophenone", "why": "Diphenyl ketone."},
    {"mol": M("CCCC(=O)CC=O", ""), "name": "3-oxohexanal", "why": "With an aldehyde as the parent, the ketone oxygen is an <i>oxo</i> substituent."}]}
P1["rx"]["prep"] = {"title": "Making aldehydes and ketones", "q": "What forms from", "note": "Reactions and yields from Section 19.2.", "cases": [
    case("geraniol (a primary alcohol)", [M("CC(C)=CCC/C(C)=C/CO", "geraniol")], "Dess–Martin periodinane, CH₂Cl₂", [M("CC(C)=CCC/C(C)=C/C=O", "geranial")], "Oxidizing a primary alcohol is perhaps the best route to an aldehyde (84%); the Dess–Martin reagent stops at the aldehyde.", alt=["geranic acid"]),
    case("methyl dodecanoate (an ester)", [M("CCCCCCCCCCCC(=O)OC", "methyl dodecanoate")], "1. DIBAH, toluene, −78 °C  2. H₃O⁺", [M("CCCCCCCCCCCC=O", "dodecanal")], "Diisobutylaluminum hydride partially reduces the ester and stops at the aldehyde (88%) at dry-ice temperature (Section 21.6).", alt=["1-dodecanol"]),
    case("cyclohexanol (a secondary alcohol)", [M("OC1CCCCC1", "cyclohexanol")], "Dess–Martin periodinane", [chone], "Secondary alcohols oxidize to ketones; older work often used chromic acid.", alt=["cyclohexene"]),
    case("an alkene with a disubstituted carbon", [M("O=C1CCCCC1CC(C)=C", "2-(2-methylallyl)cyclohexanone")], "1. O₃  2. Zn, H₃O⁺", [M("CC(=O)CC1CCCCC1=O", "2-(2-oxopropyl)cyclohexanone"), PLUS, M("C=O", "formaldehyde")], "Ozonolysis cuts the C=C; the disubstituted alkene carbon becomes a ketone C=O, the CH₂ becomes formaldehyde.", alt=["a dialdehyde"], drill="2-(2-methylallyl)cyclohexanone"),
    case("benzene + acetyl chloride", [M("c1ccccc1", "benzene"), PLUS, M("CC(Cl)=O", "acetyl chloride")], "AlCl₃, heat", [M("CC(=O)c1ccccc1", "acetophenone")], "Friedel–Crafts acylation gives an aryl ketone (95%).", alt=["ethylbenzene"]),
    case("hexanoyl chloride + a Gilman reagent", [M("CCCCCC(Cl)=O", "hexanoyl chloride")], "(CH₃)₂CuLi, ether", [M("CCCCCC(C)=O", "2-heptanone")], "Lithium diorganocopper reagents turn acid chlorides into ketones (81%; Section 21.4).", alt=["2-heptanol"])]}
P1["rx"]["ox"] = {"title": "Oxidizing aldehydes, and why ketones resist", "q": "What forms from", "note": "Section 19.3. Aldehyde oxidation goes through the small amount of hydrate (gem diol) present at equilibrium.", "cases": [
    case("hexanal", [M("CCCCCC=O", "hexanal")], "CrO₃, H₃O⁺, acetone, 0 °C", [M("CCCCCC(=O)O", "hexanoic acid")], "Aldehydes have a –CHO hydrogen that can be removed during oxidation: the acid forms quickly at low temperature (85%).", alt=["1-hexanol"]),
    case("cyclohexanone", [chone], "CrO₃, H₃O⁺", ["no reaction"], "A ketone has no H on its carbonyl carbon, so most oxidizing agents leave it alone.", alt=["hexanedioic acid"]),
    case("cyclohexanone, forcing conditions", [chone], "1. hot KMnO₄, H₂O, NaOH  2. H₃O⁺", [M("OC(=O)CCCCC(=O)O", "hexanedioic acid")], "Hot alkaline KMnO₄ slowly cleaves the C–C bond next to the carbonyl (79%), a reaction mentioned only for completeness.", alt=["no reaction"])]}
P1["bank"]["ald1"] = [
    ["About how much formaldehyde is made worldwide each year?", ["more than 50 million tons", "about 8 thousand tons", "about 1 ton", "none; it's only made in labs"], 0, "Section 19.1's introduction; acetone is about 8 million tons."],
    ["The –COCH₃ group is called:", ["acetyl", "formyl", "benzoyl", "methoxy"], 0, "R–C=O substituents are acyl groups."],
    ["The –CHO group as a substituent is:", ["formyl", "acetyl", "carbonyl", "oxo"], 0, "Section 19.1."],
    ["Why are ketones inert to most oxidizing agents?", ["no H on the carbonyl carbon", "they are too polar", "they have no lone pairs", "they are already acids"], 0, "Aldehydes have the –CHO hydrogen."],
    ["Which reagent reduces an ester only as far as an aldehyde?", ["DIBAH at −78 °C", "LiAlH₄", "NaBH₄ in water", "H₂, Pd"], 0, "Diisobutylaluminum hydride, toluene, dry-ice temperature."],
    ["Aldehyde oxidation goes through which intermediate?", ["the hydrate (1,1-diol)", "an enol", "a carbocation", "a radical"], 0, "The hydrate is oxidized like an alcohol."]]

# ================================================================ page 2: 19.4-19.7
P2 = {"rx": {}, "steps": {}, "bank": {}}
P2["steps"]["hyd"] = {"title": "Hydration under basic and acidic conditions (Figure 19.5)", "note": "Formal charges circled. Base makes a better nucleophile (OH⁻); acid makes a better electrophile (protonated C=O).", "steps": [
    {"d": [acetone, "+ OH⁻ →", M("CC(C)(O)[O-]", "alkoxide intermediate")], "t": "<b>Base, step 1.</b> Hydroxide adds to the carbonyl carbon, which rehybridizes from sp² to sp³; the π electrons move onto oxygen."},
    {"d": [M("CC(C)(O)[O-]", "alkoxide intermediate"), "+ H₂O →", M("CC(C)(O)O", "hydrate (gem diol)"), "+ OH⁻"], "t": "<b>Base, step 2.</b> Water protonates the alkoxide, giving the gem diol and regenerating hydroxide."},
    {"d": [acetone, "+ H₃O⁺ →", M("CC(C)=[OH+]", "protonated ketone")], "t": "<b>Acid, step 1.</b> Protonating the carbonyl oxygen makes the carbon a much stronger electrophile."},
    {"d": [M("CC(C)=[OH+]", "protonated ketone"), "+ H₂O →", M("CC(C)(O)[OH2+]", "addition product")], "t": "<b>Acid, step 2.</b> Neutral water adds; the positive charge moves to the new O."},
    {"d": [M("CC(C)(O)[OH2+]", "addition product"), "+ H₂O →", M("CC(C)(O)O", "hydrate (gem diol)"), "+ H₃O⁺"], "t": "<b>Acid, step 3.</b> Loss of a proton gives the gem diol and returns the catalyst. For acetone the equilibrium lies far to the left: only about 0.1% hydrate."}]}
P2["rx"]["add"] = {"title": "Nucleophilic additions: water, HCN, hydride and Grignard reagents", "q": "What forms from", "note": "Hydration percentages, cyanohydrin chemistry and yields from Sections 19.5–19.7. The NaBH₄ and Grignard pairs (propanal, cyclohexanone, benzaldehyde) were chosen here to show the rules; the textbook states them for aldehydes and ketones in general.", "cases": [
    case("formaldehyde + water", [M("C=O", "formaldehyde")], "H₂O", [M("OCO", "formaldehyde hydrate (99.9%)")], "Equilibrium favors the gem diol for a few simple aldehydes: 99.9% hydrate.", alt=["methanol"]),
    case("acetone + water", [acetone], "H₂O", [acetone, "(99.9%) ⇌", M("CC(C)(O)O", "acetone hydrate (0.1%)")], "With two alkyl groups, equilibrium favors the ketone, for steric reasons: only about 0.1% hydrate.", alt=["2-propanol"], answer="mostly unchanged acetone, with about 0.1% acetone hydrate"),
    case("pyruvic acid + water", [M("CC(=O)C(=O)O", "pyruvic acid")], "H₂O", [M("CC(O)(O)C(=O)O", "pyruvic acid hydrate (60%)")], "The neighboring carboxyl carbon is positively polarized and destabilizes the keto form: 60% hydrate.", alt=["lactic acid"]),
    case("benzaldehyde + HCN", [PhCHO], "HCN, ⁻CN (cat.)", [M("N#CC(O)c1ccccc1", "mandelonitrile")], "A little base makes ⁻CN, which adds; HCN protonates the alkoxide. Unusually for an H–Y acid, the equilibrium favors the cyanohydrin (88%).", alt=["benzyl cyanide"]),
    case("mandelonitrile, reduced", [M("N#CC(O)c1ccccc1", "mandelonitrile")], "1. LiAlH₄, THF  2. H₃O⁺", [M("NCC(O)c1ccccc1", "2-amino-1-phenylethanol")], "LiAlH₄ reduces the nitrile to a primary amine.", alt=["mandelic acid"]),
    case("mandelonitrile, hydrolyzed", [M("N#CC(O)c1ccccc1", "mandelonitrile")], "H₃O⁺, heat", [M("OC(=O)C(O)c1ccccc1", "mandelic acid")], "Hot aqueous acid hydrolyzes the nitrile to a carboxylic acid (90%).", alt=["2-amino-1-phenylethanol"]),
    case("propanal + NaBH₄", [M("CCC=O", "propanal")], "1. NaBH₄, ethanol  2. H₃O⁺", [M("CCCO", "1-propanol")], "Aldehydes are reduced to primary alcohols; NaBH₄ acts as a hydride donor, and the reaction is effectively irreversible.", alt=["propanoic acid"]),
    case("cyclohexanone + NaBH₄", [chone], "1. NaBH₄, ethanol  2. H₃O⁺", [M("OC1CCCCC1", "cyclohexanol")], "Ketones are reduced to secondary alcohols.", alt=["cyclohexene"]),
    case("benzaldehyde + CH₃MgBr", [PhCHO], "1. CH₃MgBr, ether  2. H₃O⁺", [M("CC(O)c1ccccc1", "1-phenylethanol")], "Aldehydes give secondary alcohols with Grignard reagents. Mg²⁺ first complexes the carbonyl oxygen, making the carbon a better electrophile.", alt=["acetophenone"]),
    case("cyclohexanone + CH₃MgBr", [chone], "1. CH₃MgBr, ether  2. H₃O⁺", [M("CC1(O)CCCCC1", "1-methylcyclohexanol")], "Ketones give tertiary alcohols. A carbanion is too poor a leaving group for the reverse reaction.", alt=["methylcyclohexane"])]}
P2["bank"]["add"] = [
    ["A nucleophile approaches a C=O group at an angle of about:", ["105° from the oxygen", "90°", "180°", "60°"], 0, "About 75° to the plane of the sp² orbitals (Figure 19.4)."],
    ["Aldehydes are more reactive than ketones because:", ["they are less hindered and more polarized", "they are more stable", "they have more alkyl groups", "they are aromatic"], 0, "Both steric and electronic reasons."],
    ["Benzaldehyde is less reactive than aliphatic aldehydes because:", ["the ring donates electrons by resonance", "it is more hindered than a ketone", "it has no carbonyl", "it is more acidic"], 0, "The carbonyl carbon is less positive (less blue in the charge map)."],
    ["Base speeds up hydration by:", ["making a better nucleophile (OH⁻)", "making a better electrophile", "removing water", "protonating the oxygen"], 0, "Acid instead makes the carbonyl a better electrophile."],
    ["Aqueous formaldehyde at equilibrium is about:", ["99.9% hydrate", "0.1% hydrate", "50% hydrate", "no hydrate at all"], 0, "Acetone is the opposite: 0.1% hydrate."],
    ["HCN addition to an aldehyde is catalyzed by:", ["a small amount of base", "strong acid", "light", "metal catalysts"], 0, "Base makes ⁻CN, the real nucleophile."],
    ["A Grignard reagent + a ketone, then H₃O⁺, gives:", ["a tertiary alcohol", "a primary alcohol", "an aldehyde", "an alkane"], 0, "Aldehydes give secondary alcohols."]]

# ================================================================ page 3: 19.8-19.10
P3 = {"rx": {}, "steps": {}, "plan": {}, "bank": {}}
P3["rx"]["amine"] = {"title": "Nitrogen and oxygen nucleophiles: imines, enamines, Wolff–Kishner, acetals", "q": "What forms from", "note": "Reactions and yields from Sections 19.8–19.10 and Worked Examples 19.1 and 19.2. The enamine is drawn without E/Z.", "cases": [
    case("3-pentanone + methylamine", [pent3, PLUS, M("CN", "methylamine")], "H⁺ (cat.)", [M("CCC(CC)=NC", "an imine"), PLUS, M("O", "water")], "A primary amine gives an imine: the C=O oxygen is replaced by =N–CH₃.", alt=["an enamine + water"], class_answer=True),
    case("3-pentanone + dimethylamine", [pent3, PLUS, M("CNC", "dimethylamine")], "H⁺ (cat.)", [M("CC=C(CC)N(C)C", "an enamine"), PLUS, M("O", "water")], "A secondary amine gives an enamine: the iminium ion has no H on nitrogen, so it loses H⁺ from the α carbon instead.", alt=["an imine + water"], class_answer=True),
    case("cyclohexanone + hydroxylamine", [chone, PLUS, M("NO", "hydroxylamine")], "H⁺ (cat.)", [M("ON=C1CCCCC1", "cyclohexanone oxime")], "An oxime: often crystalline, occasionally prepared to purify and identify liquid ketones.", alt=["cyclohexylamine"]),
    case("acetone + 2,4-dinitrophenylhydrazine", [acetone, PLUS, M("NNc1ccc(cc1[Nh])[Nh]", "2,4-dinitrophenylhydrazine")], "H⁺ (cat.)", [M("CC(C)=NNc1ccc(cc1[Nh])[Nh]", "acetone 2,4-DNP")], "A crystalline 2,4-dinitrophenylhydrazone.", alt=["an enamine"]),
    case("propiophenone + hydrazine", [M("CCC(=O)c1ccccc1", "propiophenone")], "H₂NNH₂, KOH", [M("CCCc1ccccc1", "propylbenzene"), PLUS, "N₂ + H₂O"], "Wolff–Kishner: the hydrazone loses N₂ under base, and C=O becomes CH₂. Works for alkyl and aryl ketones alike.", alt=["1-phenyl-1-propanol"]),
    case("cyclopropanecarbaldehyde + hydrazine", [M("O=CC1CC1", "cyclopropanecarbaldehyde")], "H₂NNH₂, KOH", [M("CC1CC1", "methylcyclopropane")], "Wolff–Kishner on an aldehyde: –CHO becomes –CH₃.", alt=["cyclopropylmethanol"]),
    case("cyclohexanone + methanol", [chone, PLUS, M("CO", "methanol (2 equiv)")], "HCl", [M("COC1(OC)CCCCC1", "cyclohexanone dimethyl acetal"), PLUS, M("O", "water")], "Two alcohols add, with loss of water: an acetal. Every step is reversible; removing water drives it forward.", alt=["a hemiacetal"]),
    case("2-pentanone + 1,3-propanediol", [M("CCCC(C)=O", "2-pentanone"), PLUS, M("OCCCO", "1,3-propanediol")], "H⁺ (cat.)", [M("CCCC1(C)OCCCO1", "2-methyl-2-propyl-1,3-dioxane, a cyclic acetal")], "One diol supplies both –OR groups, giving a six-membered ring with two oxygens on the old carbonyl carbon (Worked Example 19.2).", alt=["an ether"])]}
P3["steps"]["imine"] = {"title": "Figure 19.7, step by step: an imine from cyclohexanone and methylamine", "note": "The textbook draws the mechanism for a general aldehyde or ketone and primary amine; cyclohexanone and methylamine are used here as the example. Formal charges circled.", "steps": [
    {"d": [chone, "+", M("CN", "methylamine"), "→", M("C[NH2+]C1([O-])CCCCC1", "dipolar intermediate")], "t": "<b>1. Nucleophilic addition.</b> The amine's nitrogen adds to the carbonyl carbon."},
    {"d": [M("C[NH2+]C1([O-])CCCCC1", "dipolar intermediate"), "→", M("CNC1(O)CCCCC1", "carbinolamine")], "t": "<b>2. Proton transfer</b> from N to O gives a neutral amino alcohol, a carbinolamine."},
    {"d": [M("CNC1(O)CCCCC1", "carbinolamine"), "+ H₃O⁺ →", M("CNC1([OH2+])CCCCC1", "protonated carbinolamine")], "t": "<b>3. Acid catalyst</b> protonates the –OH, making it a good leaving group. This is why some acid is needed."},
    {"d": [M("CNC1([OH2+])CCCCC1", "protonated carbinolamine"), "→", M("C[NH+]=C1CCCCC1", "iminium ion"), "+ H₂O"], "t": "<b>4. E1-like loss of water</b> gives an iminium ion; the nitrogen lone pair pushes it out."},
    {"d": [M("C[NH+]=C1CCCCC1", "iminium ion"), "+ H₂O →", M("CN=C1CCCCC1", "imine"), "+ H₃O⁺"], "t": "<b>5. Loss of H⁺ from nitrogen</b> gives the imine and regenerates the catalyst. With a secondary amine there is no N–H here, so H⁺ leaves from the α carbon: an enamine."}]}
P3["plan"]["protect"] = {"title": "Acetals as protecting groups: reduce only the ester", "q": "Which route gives", "intro": "Target: reduce the ester of ethyl 4-oxopentanoate but keep the ketone.", "note": "Section 19.10. Acetals, like other ethers, survive bases, hydride reagents, Grignard reagents and hydrogenation, but acid removes them.", "targets": [
    {"label": "5-hydroxy-2-pentanone", "mol": M("CC(=O)CCCO", "5-hydroxy-2-pentanone"), "routes": [
        {"label": "protect, reduce, deprotect", "react": [M("CCOC(=O)CCC(C)=O", "ethyl 4-oxopentanoate")], "cond": "1. HOCH₂CH₂OH, H⁺  2. LiAlH₄  3. H₃O⁺", "prods": [M("CC(=O)CCCO", "5-hydroxy-2-pentanone")], "ok": True, "why": "Ethylene glycol turns the ketone into a cyclic acetal, LiAlH₄ then reduces only the ester, and aqueous acid restores the ketone."},
        {"label": "LiAlH₄ directly", "react": [M("CCOC(=O)CCC(C)=O", "ethyl 4-oxopentanoate")], "cond": "1. LiAlH₄  2. H₃O⁺", "prods": [M("CC(O)CCCO", "1,4-pentanediol")], "ok": False, "why": "LiAlH₄ reduces both the ester and the ketone: a diol."}]}]}
P3["bank"]["nit"] = [
    ["A primary amine + a ketone gives:", ["an imine", "an enamine", "an acetal", "an alkane"], 0, "A secondary amine gives an enamine."],
    ["Imine formation is fastest near pH:", ["4.5", "1", "7", "12"], 0, "Some acid is needed to protonate the carbinolamine OH, but too much protonates the amine."],
    ["Imines in biological pathways are often called:", ["Schiff bases", "ylides", "acetals", "enolates"], 0, "Alanine and pyridoxal phosphate form one."],
    ["The Wolff–Kishner reaction converts a ketone into:", ["an alkane (C=O → CH₂)", "an alcohol", "an alkene", "an amine"], 0, "Hydrazine and KOH; N₂ is lost."],
    ["An acetal is formed from a ketone and:", ["two equivalents of an alcohol, with acid", "one equivalent of water", "an amine", "hydrazine"], 0, "Or one diol."],
    ["Acetals are stable to:", ["bases and hydride reagents, but not aqueous acid", "aqueous acid", "nothing", "only light"], 0, "That's what makes them protecting groups."],
    ["Glucose exists mainly as:", ["a cyclic hemiacetal", "an open-chain aldehyde", "an acetal", "a ketone"], 0, "An internal nucleophilic addition."]]

# ================================================================ page 4: 19.11-19.14
P4 = {"rx": {}, "plan": {}, "ir": {}, "nmr": {}, "bank": {}}
ylide = M("C=P(c1ccccc1)(c1ccccc1)c1ccccc1", "methylenetriphenylphosphorane"); Ph3PO = M("O=P(c1ccccc1)(c1ccccc1)c1ccccc1", "triphenylphosphine oxide")
P4["rx"]["wittig"] = {"title": "The Wittig reaction", "q": "What forms from", "note": "Section 19.11 and Worked Example 19.3. The ylide is drawn in its C=P resonance form.", "cases": [
    case("triphenylphosphine + bromomethane", [M("c1ccc(P(c2ccccc2)c2ccccc2)cc1", "triphenylphosphine"), PLUS, M("CBr", "bromomethane")], "S<sub>N</sub>2", [M("C[P+](c1ccccc1)(c1ccccc1)c1ccccc1", "methyltriphenylphosphonium ion"), PLUS, M("[Br-]", "bromide")], "Triphenylphosphine is a good S<sub>N</sub>2 nucleophile; yields of phosphonium salts are high.", alt=["an ylide"]),
    case("methyltriphenylphosphonium ion + butyllithium", [M("C[P+](c1ccccc1)(c1ccccc1)c1ccccc1", "methyltriphenylphosphonium ion")], "BuLi, THF", [ylide], "The positive phosphorus makes the neighboring C–H weakly acidic; a strong base removes it to give the ylide.", alt=["triphenylphosphine"]),
    case("cyclohexanone + the ylide", [chone, PLUS, ylide], "THF", [M("C=C1CCCCC1", "methylenecyclohexane"), PLUS, Ph3PO], "The C=O oxygen and the ylide's CH₂ swap places, through a four-membered oxaphosphetane. The new C=C is exactly where the C=O was: one alkene only.", alt=["1-methylcyclohexene"]),
    case("3-pentanone + ethylidenetriphenylphosphorane", [pent3, PLUS, M("CC=P(c1ccccc1)(c1ccccc1)c1ccccc1", "ethylidenetriphenylphosphorane")], "THF", [M("CC=C(CC)CC", "3-ethyl-2-pentene"), PLUS, Ph3PO], "The disubstituted alkene carbon comes from the ketone, the monosubstituted one from a primary ylide (Worked Example 19.3).", alt=["2-ethyl-1-pentene"])]}
P4["plan"]["alkene"] = {"title": "Why chemists use the Wittig reaction", "q": "Which route gives", "note": "Section 19.11: the Grignard-then-dehydration route gives about a 9 : 1 mixture of the two alkenes.", "targets": [
    {"label": "methylenecyclohexane", "mol": M("C=C1CCCCC1", "methylenecyclohexane"), "routes": [
        {"label": "Wittig with Ph₃P=CH₂", "react": [chone], "cond": "Ph₃P=CH₂, THF", "prods": [M("C=C1CCCCC1", "methylenecyclohexane")], "ok": True, "why": "Only the single alkene, with the C=C where the C=O was."},
        {"label": "CH₃MgBr, then dehydration with POCl₃", "react": [chone], "cond": "1. CH₃MgBr  2. POCl₃", "prods": [M("CC1=CCCCC1", "1-methylcyclohexene (9)"), PLUS, M("C=C1CCCCC1", "methylenecyclohexane (1)")], "ok": False, "why": "Dehydration of the tertiary alcohol gives mostly the more substituted alkene: a roughly 9 : 1 mixture, with the target as the minor product."}]}]}
P4["rx"]["conj"] = {"title": "Conjugate (1,4) addition, and biological reduction", "q": "What forms from", "note": "Reactions from Sections 19.12 and 19.13 and Worked Example 19.4. Formal charges circled; stereochemistry as the textbook names it, checked with RDKit's CIP labeler.", "cases": [
    case("2-cyclohexenone + methylamine", [M("O=C1C=CCCC1", "2-cyclohexenone"), PLUS, M("CN", "methylamine")], "", [M("CNC1CCCC(=O)C1", "3-(methylamino)cyclohexanone")], "Amines add both ways quickly, but the additions are reversible, so the more stable conjugate (β-amino ketone) product is often the only one obtained.", alt=["an unsaturated imine"]),
    case("2-cyclohexenone + CH₃MgBr", [M("O=C1C=CCCC1", "2-cyclohexenone")], "1. CH₃MgBr  2. H₃O⁺", [M("CC1(O)C=CCCC1", "1-methyl-2-cyclohexen-1-ol")], "Grignard and organolithium reagents add directly to the C=O (1,2-addition).", alt=["3-methylcyclohexanone"]),
    case("2-cyclohexenone + (CH₃)₂CuLi", [M("O=C1C=CCCC1", "2-cyclohexenone")], "1. (CH₃)₂CuLi, ether  2. H₃O⁺", [M("CC1CCCC(=O)C1", "3-methylcyclohexanone")], "Diorganocopper (Gilman) reagents are unique: they add the alkyl group to the β carbon (1,4-addition).", alt=["1-methyl-2-cyclohexen-1-ol"]),
    case("2-methyl-2-cyclopentenone + lithium dipropylcopper", [M("CC1=CCCC1=O", "2-methyl-2-cyclopentenone")], "1. (CH₃CH₂CH₂)₂CuLi  2. H₃O⁺", [M("CCCC1CCC(=O)C1C", "2-methyl-3-propylcyclopentanone")], "A group in the β position can be put there by conjugate addition (Worked Example 19.4).", alt=["2-methyl-2-propylcyclopentanone"]),
    case("cis-aconitate + water", [M("[O-]C(=O)C/C(C(=O)[O-])=C/C(=O)[O-]", "cis-aconitate")], "aconitase (citric acid cycle)", [M("[O-]C(=O)C[C@H](C(=O)[O-])[C@@H](O)C(=O)[O-]", "isocitrate")], "A biological conjugate addition of water to the double bond of an α,β-unsaturated acid.", alt=["citrate"]),
    case("benzaldehyde + hot aqueous NaOH", [PhCHO], "1. NaOH, H₂O, heat  2. H₃O⁺", [M("OC(=O)c1ccccc1", "benzoic acid"), PLUS, M("OCc1ccccc1", "benzyl alcohol")], "The Cannizzaro reaction: the tetrahedral intermediate from OH⁻ addition expels H⁻ to a second aldehyde. One molecule is oxidized, one reduced.", alt=["mandelic acid"]),
    case("pyruvate + NADH", [M("CC(=O)C(=O)[O-]", "pyruvate")], "NADH, H⁺ (lactate dehydrogenase)", [M("C[C@H](O)C(=O)[O-]", "(S)-lactate")], "NADH's nitrogen lone pair pushes out H⁻, which adds to the ketone C=O: the biological version of the Cannizzaro hydride transfer.", alt=["(R)-lactate"])]}
assert cip("C[C@H](O)C(=O)[O-]") == ["S"] and cip("[O-]C(=O)C[C@H](C(=O)[O-])[C@@H](O)C(=O)[O-]") == ["S", "R"]
P4["ir"]["co"] = {"title": "IR: where does the C=O absorb?", "note": "Positions from Table 19.2 and Section 19.14; spectra drawn schematically, with only the C=O band, the aldehyde C–H bands near 2720 and 2820 cm⁻¹, and typical C–H bands. Not measured spectra.", "spectra": [
    {"label": "CH₃CHO, 1730", "bands": [[2950, 50, 0.5, "C–H"], [2820, 20, 0.35, ""], [2720, 20, 0.45, "CHO"], [1730, 25, 0.95, "C=O 1730"]], "text": "Saturated aldehyde: C=O near 1730 cm⁻¹, plus the two aldehyde C–H bands (2700–2760 and 2800–2860 cm⁻¹) that tell aldehydes from ketones."},
    {"label": "PhCHO, 1705", "bands": [[3060, 30, 0.3, ""], [2820, 20, 0.35, ""], [2730, 20, 0.45, "CHO"], [1705, 25, 0.95, "C=O 1705"], [1600, 15, 0.4, ""]], "text": "Conjugation with the ring lowers the C=O by about 25 cm⁻¹, to 1705 cm⁻¹."},
    {"label": "acetone, 1715", "bands": [[2960, 40, 0.4, "C–H"], [1715, 25, 0.95, "C=O 1715"], [1360, 20, 0.4, ""]], "text": "Saturated ketones and cyclohexanone absorb near 1715 cm⁻¹; no aldehyde C–H bands."},
    {"label": "cyclopentanone, 1750", "bands": [[2960, 40, 0.4, "C–H"], [1750, 25, 0.95, "C=O 1750"]], "text": "Ring strain raises the C=O: cyclopentanone 1750, cyclobutanone 1785 cm⁻¹."},
    {"label": "PhCOCH₃, 1690", "bands": [[3060, 30, 0.3, ""], [1690, 25, 0.95, "C=O 1690"], [1600, 15, 0.4, ""]], "text": "Aromatic and α,β-unsaturated ketones: about 30 cm⁻¹ lower, 1685–1690 cm⁻¹."}]}
P4["nmr"]["ald"] = {"title": "¹H NMR of acetaldehyde", "note": "Shifts and areas from Figure 19.16 (the text gives the CH₃ as 2.20 δ, the figure 2.23 δ), drawn schematically.", "spectra": [
    {"label": "acetaldehyde", "max": 10.5, "mol": M("CC=O", "acetaldehyde"), "signals": [[9.79, 4, 1, "–CHO, q (1H)"], [2.20, 2, 3, "–CH₃, d (3H)"]],
     "text": "The aldehyde proton absorbs near 10 δ, where nothing else does: a quartet, split by the three CH₃ protons (J ≈ 3 Hz). Protons next to a C=O absorb near 2.0–2.3 δ; methyl ketones show a sharp 3H singlet near 2.1 δ. In ¹³C NMR, carbonyl carbons absorb at 190–215 δ."}]}
P4["bank"]["more"] = [
    ["The Wittig reaction converts a ketone into:", ["an alkene", "an alcohol", "an alkane", "an ether"], 0, "Ph₃P=O is the by-product."],
    ["Which alkenes can't be made by a Wittig reaction?", ["tetrasubstituted", "monosubstituted", "disubstituted", "trisubstituted"], 0, "Steric hindrance."],
    ["Which reagent adds to the β carbon of an α,β-unsaturated ketone?", ["R₂CuLi", "RMgX", "RLi", "NaBH₄"], 0, "Gilman reagents give 1,4-addition."],
    ["In the Cannizzaro reaction the leaving group is:", ["hydride ion", "hydroxide", "water", "an alkoxide"], 0, "A model for NADH reductions."],
    ["A strong IR band at 1750 cm⁻¹ suggests:", ["a cyclopentanone", "an aromatic ketone", "an aldehyde", "an alcohol"], 0, "Table 19.2."],
    ["Aldehyde protons absorb in ¹H NMR near:", ["10 δ", "2 δ", "5 δ", "7 δ"], 0, "Nothing else absorbs there."],
    ["Carbonyl carbons absorb in ¹³C NMR at:", ["190–215 δ", "50–80 δ", "120–150 δ", "0–30 δ"], 0, "A peak near 200 δ is clear evidence of C=O."],
    ["The McLafferty rearrangement needs a hydrogen on the:", ["γ carbon", "α carbon", "carbonyl carbon", "oxygen"], 0, "Section 19.14."],
    ["In the Sharpless epoxidation, (R,R)-diethyl tartrate converts geraniol to its 2S,3S epoxide with an enantiomeric excess of:", ["96%", "50%", "100%", "4%"], 0, "98% selectivity: 96% ee."]]

for name, data in (("learn-19-basics", P1), ("learn-19-addition", P2), ("learn-19-nitrogen", P3), ("learn-19-more", P4)):
    d = os.path.join(HERE, name, "source"); os.makedirs(d, exist_ok=True)
    json.dump(data, open(os.path.join(d, "structures.json"), "w"), ensure_ascii=False)
    print(name, round(os.path.getsize(os.path.join(d, "structures.json")) / 1024), "KB")
