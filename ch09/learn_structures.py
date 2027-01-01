"""Structures and tool data for the three Chapter 9 section pages (RDKit).

Writes learn-9-1 (9.1-9.4), learn-9-5 (9.5-9.8) and learn-9-9 (9.9 and Chemistry Matters) structures.json.
pKa values (Table 9.1) and bond data are the textbook's. Every E/Z label is checked with RDKit's CIP labeler.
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
def EZ(smi, name, want):
    m = Chem.MolFromSmiles(smi); rdCIPLabeler.AssignCIPLabels(m)
    labs = [b.GetProp("_CIPCode") for b in m.GetBonds() if b.HasProp("_CIPCode")]
    assert labs == [want], (smi, labs, want); return M(smi, name)

# ================================================================ page 1: 9.1-9.4
P1 = {"steps": {}, "names": {}, "bank": {}}
P1["steps"]["intro"] = {"title": "Alkynes (Chapter 9 introduction)", "note": "C≡C: less common than C=C, but a good vehicle for learning synthesis.", "steps": [
    {"d": [M("C#C", "acetylene, H–C≡C–H")], "t": "<b>Acetylene,</b> the simplest alkyne, was once a major industrial starting material (acetaldehyde, acetic acid, vinyl chloride); ethylene routes have largely replaced it. It is still used for acrylic polymers and is best known as the fuel of oxy–acetylene welding torches."},
    {"d": [M("C#CC#CC#CC#C", "a polyyne (octatetrayne)")], "t": "<b>Polyynes</b>, chains of alternating single and triple bonds, with up to eight triple bonds, are thought to exist in interstellar space; <i>carbyne</i>, an indefinitely long chain, has been reported. Their electronic properties are studied for nanotechnology."}]}
P1["steps"]["name"] = {"title": "Naming alkynes (Section 9.1)", "note": "Suffix -yne; number from the end nearer the triple bond.", "steps": [
    {"d": [M("CC(C)C#CC(C)CC", "2,5-dimethyl-3-heptyne")], "t": "<b>The rules</b> are those for alkanes and alkenes, with the suffix -yne and the locant of the first alkyne carbon. Number from the end nearer the triple bond."},
    {"d": [M("C#CCCC#C", "1,5-hexadiyne")], "t": "<b>More than one triple bond:</b> -diyne, -triyne, and so on."},
    {"d": [M("C#CCC(C)CCC=CC", "4-methyl-7-nonen-1-yne"), M("C=CCCC#C", "1-hexen-5-yne")], "t": "<b>Enynes</b> (not ynenes) have both. Number from the end nearer the first multiple bond of either kind: in 4-methyl-7-nonen-1-yne the triple bond is nearer an end, so it gets 1. Only on a tie, as in 1-hexen-5-yne, does the double bond get the lower number."},
    {"d": ["CH₃CH₂CH₂C≡C– 1-pentynyl", "HC≡CCH₂– 2-propynyl"], "t": "<b>Alkynyl groups</b> are named like alkyl and alkenyl groups."}]}
NAMES = [("CC#C", "propyne"), ("CCC#C", "1-butyne"), ("CC#CC", "2-butyne"), ("CCCCC#C", "1-hexyne"), ("CCCC#CC", "2-hexyne"),
         ("CCC#CCC", "3-hexyne"), ("CC(C)C#C", "3-methyl-1-butyne"), ("CC(C)C#CC", "4-methyl-2-pentyne"), ("CCC(C)C#CC", "4-methyl-2-hexyne"),
         ("CC(C)(C)C#C", "3,3-dimethyl-1-butyne"), ("C#CCCC#C", "1,5-hexadiyne"), ("C=CCCC#C", "1-hexen-5-yne"), ("C#CCC=C", "1-penten-4-yne"),
         ("C=CC#C", "1-buten-3-yne"), ("C#CCC(C)CCC=CC", "4-methyl-7-nonen-1-yne"), ("C#CC1CCCCC1", "ethynylcyclohexane"), ("CCCCC#CCCCC", "5-decyne")]
P1["names"]["alkynes"] = {"title": "Name the alkyne", "note": "Number from the end nearer the first multiple bond, double or triple; only on a tie does the double bond get the lower number.", "items": [{"mol": M(s, ""), "name": n, "why": "Section 9.1."} for s, n in NAMES]}
P1["steps"]["prep"] = {"title": "Preparing alkynes: double elimination (Section 9.2)", "note": "Lose two HX from a vicinal dihalide.", "steps": [
    {"d": [M("BrC(c1ccccc1)C(Br)c1ccccc1", "1,2-dibromo-1,2-diphenylethane"), "+ 2 KOH, ethanol →", M("C(#Cc1ccccc1)c1ccccc1", "diphenylacetylene")], "t": "<b>Double dehydrohalogenation.</b> A vicinal (1,2-) dihalide with excess strong base, KOH or NaNH₂, loses HX twice. Chapter 11 covers the mechanism."},
    {"d": [M("C(=C/c1ccccc1)\\c1ccccc1", "diphenylethylene"), "+ Br₂ →", "dibromide", "→ 2 KOH →", "diphenylacetylene"], "t": "<b>Alkene to alkyne:</b> add Br₂, then eliminate twice."},
    {"d": ["vicinal dihalide → (−HX) → vinylic halide → (−HX) → alkyne"], "t": "<b>Through a vinylic halide</b> (halogen on a double-bond carbon), so vinylic halides also give alkynes with strong base."}]}
P1["steps"]["addx"] = {"title": "Structure, and addition of HX and X₂ (Section 9.3)", "note": "Markovnikov; usually trans.", "steps": [
    {"d": [M("C#C", "acetylene: linear, 180°")], "t": "<b>The triple bond:</b> one sp–sp σ bond and two p–p π bonds. C≡C is 120 pm long and about 965 kJ/mol strong, the shortest and strongest carbon–carbon bond. The π electrons form a negative belt around the axis."},
    {"d": [M("CCCCC#C", "1-hexyne"), "+ 2 HBr →", M("CCCCC(C)(Br)Br", "2,2-dibromohexane")], "t": "<b>HX adds like it does to alkenes,</b> with Markovnikov regiochemistry; one equivalent often stops at the vinylic halide, two give the dihalide."},
    {"d": [M("CCCC#CCCC", "4-octyne"), "+ HCl →", EZ("CCC/C(Cl)=C/CCC", "(Z)-4-chloro-4-octene", "Z")], "t": "<b>Stereochemistry:</b> H and X usually, though not always, add trans. Here the H and Cl are trans; by the sequence rules that makes the alkene Z."},
    {"d": [M("CC#CC", "2-butyne"), "+ Br₂ →", EZ("C/C(Br)=C(/C)Br", "(E)-2,3-dibromo-2-butene", "E"), "+ Br₂ →", M("CC(Br)(Br)C(C)(Br)Br", "2,2,3,3-tetrabromobutane")], "t": "<b>X₂ adds</b> trans to give the dihalide, then again to give a tetrahalide."},
    {"d": [M("C=[C+]C", "a secondary vinylic cation")], "t": "<b>The catch:</b> HBr addition by the alkene mechanism would form a <b>vinylic carbocation</b>, sp-hybridized, with only one R group on the cationic carbon. A secondary vinylic cation forms about as readily as a primary alkyl cation; a primary vinylic cation so poorly that there's no clear evidence it exists. Many alkyne additions take more complex paths. The figure computes how hard these cations are to make."}]}
P1["steps"]["hyd"] = {"title": "Hydration of alkynes (Section 9.4)", "note": "Enols tautomerize to carbonyl compounds.", "steps": [
    {"d": [M("CCCCC#C", "1-hexyne"), "+ H₂O, H₂SO₄, HgSO₄ →", M("CCCCC(O)=C", "an enol"), "→", M("CCCCC(C)=O", "2-hexanone")], "t": "<b>Mercury(II)-catalyzed hydration:</b> Markovnikov. The first product is an <b>enol</b> (ene + ol), which rearranges at once to the ketone."},
    {"d": [M("CC(O)=C", "enol"), "⇌", M("CC(C)=O", "keto form")], "t": "<b>Keto–enol tautomerism.</b> <b>Tautomers</b> interconvert by moving a hydrogen. The equilibrium almost always lies on the keto side; enols are almost never isolated (Section 22.1)."},
    {"d": ["Hg²⁺ adds → vinylic cation → + H₂O, −H⁺ → mercury enol → H₃O⁺ replaces Hg → enol → ketone"], "t": "<b>Mechanism,</b> like oxymercuration, but the acid alone removes the mercury: no NaBH₄."},
    {"d": [M("CCC#CCC", "3-hexyne"), "→ 1. BH₃  2. H₂O₂, OH⁻ →", M("CCCC(=O)CC", "3-hexanone")], "t": "<b>Hydroboration–oxidation</b> gives an enol that tautomerizes. A symmetrical internal alkyne gives one ketone; an unsymmetrical one gives a mixture. Terminal alkynes are more complex, because a second borane can add; the bulky Sia₂BH stops at one and gives an aldehyde (next step)."},
    {"d": [M("CCCCCCC#C", "1-octyne"), "→ HgSO₄, H₃O⁺ →", M("CCCCCCC(C)=O", "2-octanone"), "| → 1. Sia₂BH  2. H₂O₂ →", M("CCCCCCCC=O", "octanal")], "t": "<b>Complementary:</b> Hg²⁺ gives a methyl ketone; hydroboration with bulky disiamylborane (Sia₂BH), which adds only once, gives an aldehyde. (The book's example here, \"a terminal alkyne such as 1-butene\", means 1-butyne.)"}]}
P1["bank"]["alk1"] = [
    ["The C≡C bond length is about:", ["120 pm", "134 pm", "154 pm", "100 pm"], 0, "Section 9.3."],
    ["The C≡C bond strength is about:", ["965 kJ/mol", "728 kJ/mol", "370 kJ/mol", "1500 kJ/mol"], 0, "Section 9.3."],
    ["Acetylene's H–C≡C angle is:", ["180°", "120°", "109.5°", "90°"], 0, "Section 9.3."],
    ["A triple bond contains:", ["one σ and two π bonds", "three σ bonds", "two σ and one π", "three π bonds"], 0, "Section 9.3."],
    ["A vicinal dihalide + excess NaNH₂ gives:", ["an alkyne", "an alkene", "an alcohol", "an alkane"], 0, "Section 9.2."],
    ["1-Hexyne + 2 HBr gives:", ["2,2-dibromohexane", "1,2-dibromohexane", "1,1-dibromohexane", "2-bromohexane"], 0, "Markovnikov, twice."],
    ["HX usually adds to an alkyne:", ["trans", "cis", "randomly", "through a free radical"], 0, "Section 9.3."],
    ["A primary vinylic carbocation:", ["may not exist", "is very stable", "forms easily", "is the usual intermediate"], 0, "Section 9.3."],
    ["HgSO₄-catalyzed hydration of 1-hexyne gives:", ["2-hexanone", "hexanal", "1-hexanol", "2-hexanol"], 0, "Section 9.4."],
    ["The first product of alkyne hydration is a(n):", ["enol", "ketone", "epoxide", "diol"], 0, "Section 9.4."],
    ["Keto–enol tautomers differ in the position of:", ["a hydrogen", "a carbon", "an oxygen", "a double bond only"], 0, "Section 9.4."],
    ["Hydroboration–oxidation of a terminal alkyne with Sia₂BH gives:", ["an aldehyde", "a methyl ketone", "a carboxylic acid", "an alkene"], 0, "Section 9.4."],
    ["Why use disiamylborane instead of BH₃ on a terminal alkyne?", ["its bulk stops a second addition", "it is cheaper", "it adds Markovnikov", "it adds trans"], 0, "Section 9.4."],
    ["CH₂=CH–C≡CH is named:", ["1-buten-3-yne", "3-buten-1-yne", "1-butyn-3-ene", "butenyne"], 0, "On a tie, the double bond gets the lower number."],
    ["Hydration of 3-hexyne by either method gives:", ["3-hexanone", "hexanal", "2-hexanone", "3-hexanol"], 0, "A symmetrical internal alkyne."]]

# ================================================================ page 2: 9.5-9.8
P2 = {"steps": {}, "bars": {}, "bank": {}}
P2["steps"]["red"] = {"title": "Reduction of alkynes (Section 9.5)", "note": "Lindlar: cis. Li/NH₃: trans. Pd/C: all the way.", "steps": [
    {"d": [M("CCCCC#CCCCC", "5-decyne"), "→ 2 H₂, Pd/C →", M("CCCCCCCCCC", "decane")], "t": "<b>Complete hydrogenation,</b> through an alkene. Measurements show the first step is more exothermic than the second; the figure computes both steps."},
    {"d": [M("CCCCC#CCCCC", "5-decyne"), "→ H₂, Lindlar →", EZ("CCCC/C=C\\CCCC", "cis-5-decene", "Z")], "t": "<b>Lindlar catalyst:</b> palladium on CaCO₃, deactivated with lead acetate and quinoline. It stops at the alkene, adding H₂ syn: a <b>cis</b> alkene. Hoffmann–La Roche uses it in the commercial synthesis of vitamin A (the cis isomer is then isomerized to trans by heating)."},
    {"d": [M("CCCCC#CCCCC", "5-decyne"), "→ Li, NH₃ →", EZ("CCCC/C=C/CCCC", "trans-5-decene", "E")], "t": "<b>Li or Na in liquid ammonia</b> gives the <b>trans</b> alkene, complementary to Lindlar."},
    {"d": ["e⁻ → anion radical → (H⁺ from NH₃) → vinylic radical → e⁻ → vinylic anion → (H⁺) → trans alkene"], "t": "<b>Mechanism.</b> At −33 °C, alkali metals dissolve in ammonia to give a deep blue solution of solvated electrons. The trans geometry is set when the vinylic radical takes a second electron: vinylic radicals flip between cis and trans quickly, vinylic anions much more slowly, so the less hindered trans anion forms and is protonated as is."}]}
P2["steps"]["cleave"] = {"title": "Oxidative cleavage (Section 9.6)", "note": "Mentioned for completeness.", "steps": [
    {"d": [M("CCCCC#CCCC", "an internal alkyne"), "→ O₃ or KMnO₄ →", M("CCCCC(=O)O", "acid"), "+", M("CCCC(=O)O", "acid")], "t": "<b>Internal alkynes</b> give two carboxylic acids; <b>terminal alkynes</b> give a carboxylic acid and CO₂. Triple bonds are generally less reactive than double bonds, and yields can be low."}]}
P2["steps"]["acid"] = {"title": "Alkyne acidity: acetylide anions (Section 9.7)", "note": "Terminal alkynes are relatively acidic: pKa 25.", "steps": [
    {"d": [M("CCCC#C", "1-pentyne"), "+ NaNH₂ →", M("CCCC#[C-]", "an acetylide anion"), "+ NH₃"], "t": "<b>Acetylide anions.</b> A strong base such as sodium amide removes the terminal hydrogen."},
    {"d": ["CH₄ pKa ≈ 60", "H₂C=CH₂ pKa 44", "NH₃ pKa 35", "HC≡CH pKa 25"], "t": "<b>The acidity scale.</b> Methane and ethylene don't react with common bases. Acetylene can be deprotonated by the conjugate base of any acid with pKa above 25, such as amide ion (ammonia's pKa is 35). The figure computes the same order in the gas phase."},
    {"d": [M("[CH3-]", "alkyl: sp³, 25% s"), M("C=[CH-]", "vinylic: sp², 33% s"), M("C#[C-]", "acetylide: sp, 50% s")], "t": "<b>Why:</b> hybridization. The more s character in the orbital holding the lone pair, the closer it is to the nucleus and the more stable the anion. On charge maps the acetylide carbon looks less red, its charge held more tightly."}]}
P2["bars"]["pka"] = {"title": "Hydrocarbon acidity (Table 9.1)", "unit": "pKa", "keyA": "pKa", "keyB": "",
    "rows": [["acetylene, HC≡CH", 25, "", 0], ["ammonia, NH₃ (for comparison)", 35, "", 0], ["ethylene, H₂C=CH₂", 44, "", 0], ["methane, CH₄", 60, "", 0]],
    "text": "Lower pKa, stronger acid. Each step of 10 is a factor of 10¹⁰ in Ka. Amide ion, from ammonia, can deprotonate acetylene but not ethylene.", "note": "Table 9.1, with ammonia from Section 9.7."}
P2["steps"]["alkyl"] = {"title": "Alkylation of acetylide anions (Section 9.8)", "note": "Primary alkyl bromides and iodides only.", "steps": [
    {"d": [M("C#[C-]", "acetylide"), "+", M("CBr", "bromomethane"), "→", M("CC#C", "propyne"), "+ Br⁻"], "t": "<b>Alkylation.</b> The acetylide's lone pair bonds to the δ+ carbon of the alkyl halide as Br⁻ leaves (Chapter 11)."},
    {"d": [M("CCCCC#C", "1-hexyne"), "→ 1. NaNH₂  2. CH₃CH₂CH₂CH₂Br →", M("CCCCC#CCCCC", "5-decyne")], "t": "<b>General:</b> acetylene gives terminal alkynes; terminal alkynes give internal alkynes."},
    {"d": [M("CC#[C-]", "propynide"), "+", M("BrC1CCCCC1", "bromocyclohexane"), "→", M("C1=CCCCC1", "cyclohexene"), "(not substitution)"], "t": "<b>The limit:</b> acetylides are strong bases, so with secondary and tertiary halides they cause elimination instead."}]}
P2["bank"]["alk2"] = [
    ["5-Decyne + H₂, Lindlar catalyst gives:", ["cis-5-decene", "trans-5-decene", "decane", "5-decanone"], 0, "Syn addition."],
    ["5-Decyne + Li in NH₃ gives:", ["trans-5-decene", "cis-5-decene", "decane", "5-decanol"], 0, "Section 9.5."],
    ["5-Decyne + excess H₂, Pd/C gives:", ["decane", "cis-5-decene", "trans-5-decene", "no reaction"], 0, "Section 9.5."],
    ["The Lindlar catalyst is deactivated with:", ["lead acetate and quinoline", "sulfuric acid", "NaBH₄", "mercury"], 0, "Section 9.5."],
    ["Li in liquid ammonia supplies:", ["solvated electrons", "H₂", "hydride ions", "protons only"], 0, "Section 9.5."],
    ["In Li/NH₃ reduction, trans geometry is set at the:", ["vinylic anion", "anion radical", "alkyne", "product"], 0, "Section 9.5."],
    ["Ozonolysis of an internal alkyne gives:", ["two carboxylic acids", "two ketones", "two aldehydes", "an enol"], 0, "Section 9.6."],
    ["Acetylene's pKa is about:", ["25", "44", "60", "15"], 0, "Table 9.1."],
    ["Which base can deprotonate acetylene?", ["NH₂⁻", "OH⁻", "H₂O", "Cl⁻"], 0, "Ammonia's pKa (35) is above 25."],
    ["An acetylide carbon is:", ["sp, 50% s character", "sp², 33% s", "sp³, 25% s", "unhybridized"], 0, "Section 9.7."],
    ["Acetylide + 1-bromobutane gives:", ["substitution: an internal or terminal alkyne", "elimination", "no reaction", "an alkene"], 0, "Primary halide."],
    ["Acetylide + bromocyclohexane gives mainly:", ["cyclohexene", "cyclohexylacetylene", "cyclohexane", "bromoacetylene"], 0, "Elimination."],
    ["1-Hexyne → NaNH₂, then 1-bromobutane gives:", ["5-decyne", "1-decyne", "4-decyne", "decane"], 0, "Section 9.8."],
    ["Terminal alkynes are more acidic than alkenes because:", ["the anion's lone pair is in an orbital with more s character", "they have more hydrogens", "they are linear", "they have π bonds"], 0, "Section 9.7."]]

# ================================================================ page 3: 9.9 and Chemistry Matters
P3 = {"steps": {}, "bank": {}}
P3["steps"]["synth"] = {"title": "An introduction to organic synthesis (Section 9.9)", "note": "Work backward: retrosynthesis.", "steps": [
    {"d": ["target ⇐ immediate precursor ⇐ its precursor ⇐ starting material"], "t": "<b>Retrosynthesis.</b> Don't ask what a starting material can do; look at the product and ask what it was made from, one step at a time. A cis alkene, for instance, could come from an alkyne by Lindlar hydrogenation."},
    {"d": [EZ("CCC/C=C\\C", "target: cis-2-hexene", "Z"), "⇐", M("CCCC#CC", "2-hexyne"), "⇐", M("CCCC#C", "1-pentyne"), "+ CH₃I"], "t": "<b>Worked example 1.</b> cis-2-Hexene from 1-pentyne: NaNH₂, then CH₃I gives 2-hexyne; H₂ with the Lindlar catalyst gives the cis alkene. Three steps."},
    {"d": [M("CCCC(C)Br", "target: 2-bromopentane"), "⇐", M("C=CCCC", "1-pentene"), "⇐", M("C#CCCC", "1-pentyne"), "⇐ HC≡CH +", M("CCCBr", "1-bromopropane")], "t": "<b>Worked example 2.</b> 2-Bromopentane: Markovnikov HBr on 1-pentene (2-pentene would give a mixture); 1-pentene from Lindlar reduction of 1-pentyne; 1-pentyne from acetylide and 1-bromopropane. Four steps."},
    {"d": [M("CC(C)CCCCO", "target: 5-methyl-1-hexanol"), "⇐", M("C=CCCC(C)C", "5-methyl-1-hexene"), "⇐", M("C#CCCC(C)C", "5-methyl-1-hexyne"), "⇐ HC≡CH +", M("CC(C)CCBr", "1-bromo-3-methylbutane")], "t": "<b>Worked example 3.</b> A primary alcohol: non-Markovnikov hydration (BH₃, then H₂O₂) of a terminal alkene; the alkene from Lindlar reduction; the alkyne from acetylide and 1-bromo-3-methylbutane. Four steps."}]}
P3["steps"]["art"] = {"title": "The art of organic synthesis (Chemistry Matters)", "note": "Why make what nature already makes?", "steps": [
    {"d": ["vitamin B₁₂: Woodward (Harvard) and Eschenmoser (ETH Zürich), reported 1973"], "t": "<b>A landmark.</b> More than 100 graduate students and postdocs, over more than a decade, made vitamin B₁₂ from simple purchasable chemicals. Bacteria growing on sewage-plant sludge make it far more easily."},
    {"d": ["the challenge", "new standards", "supply (paclitaxel, Taxol)", "new chemistry"], "t": "<b>Why do it?</b> The challenge, like a hard climb; raising the field's standards; making substances scarce in nature, such as the anticancer drug paclitaxel; and, most of all, discovering new reactions when a planned route fails."},
    {"d": ["B₁₂ synthesis → pericyclic reactions (Chapter 30)"], "t": "<b>The unexpected payoff.</b> Surprises in the B₁₂ work led to understanding a whole new class of reactions, the pericyclic reactions. No one could have predicted that link at the start."}]}
P3["bank"]["synth"] = [
    ["In retrosynthesis you start from:", ["the target molecule", "the cheapest starting material", "the reagents", "the solvent"], 0, "Section 9.9."],
    ["A cis alkene's immediate precursor could be:", ["an alkyne + H₂, Lindlar", "an alkyne + Li/NH₃", "an alkane", "an alcohol + H₂"], 0, "Section 9.9."],
    ["A trans alkene's immediate precursor could be:", ["an alkyne + Li/NH₃", "an alkyne + H₂, Lindlar", "an alkyne + H₂O", "an alkyl halide + H₂"], 0, "Section 9.5."],
    ["To make 2-hexyne from 1-pentyne you need:", ["NaNH₂, then CH₃I", "H₂, Lindlar", "HBr", "BH₃"], 0, "Worked example 1."],
    ["Why make 2-bromopentane from 1-pentene rather than 2-pentene?", ["2-pentene would give a mixture", "1-pentene is cheaper", "2-pentene doesn't react", "1-pentene gives anti addition"], 0, "Worked example 2."],
    ["A primary alcohol can come from a terminal alkene by:", ["hydroboration–oxidation", "oxymercuration", "H₃O⁺", "HBr"], 0, "Worked example 3."],
    ["5-Methyl-1-hexyne comes from acetylide and:", ["1-bromo-3-methylbutane", "2-bromo-3-methylbutane", "1-bromobutane", "bromomethane"], 0, "Worked example 3."],
    ["Which halide can't be used to alkylate an acetylide?", ["2-bromo-2-methylpropane", "1-bromobutane", "bromomethane", "1-iodopropane"], 0, "Tertiary: elimination."],
    ["Vitamin B₁₂'s total synthesis was reported in:", ["1973", "1937", "1959", "2001"], 0, "Chemistry Matters."],
    ["The B₁₂ work led to understanding:", ["pericyclic reactions", "radical chains", "hydroboration", "Markovnikov's rule"], 0, "Chemistry Matters."],
    ["Paclitaxel (Taxol) is made in the lab because:", ["it's scarce in nature", "it's simple", "it's cheap to extract", "nature can't make it"], 0, "Chemistry Matters."]]

for name, data in (("learn-9-1", P1), ("learn-9-5", P2), ("learn-9-9", P3)):
    d = os.path.join(HERE, name, "source"); os.makedirs(d, exist_ok=True)
    json.dump(data, open(os.path.join(d, "structures.json"), "w"), ensure_ascii=False)
    print(name, round(os.path.getsize(os.path.join(d, "structures.json")) / 1024), "KB")
