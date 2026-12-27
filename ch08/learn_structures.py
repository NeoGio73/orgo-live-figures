"""Structures and tool data for the three Chapter 8 section pages (RDKit).

Writes learn-8-1 (8.1-8.5), learn-8-6 (8.6-8.9) and learn-8-10 (8.10-8.13 and Chemistry Matters) structures.json.
Production figures and reaction examples are the textbook's. Every ring drawn as cis or trans is checked in 3D (RDKit embedding:
the two substituents on the same or opposite sides of the ring's mean plane); every R/S label is checked with RDKit's CIP labeler.
Periodic acid (HIO4) cleavage of diols is left out, as it isn't covered in the course.
Run: python3 learn_structures.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tools"))
from molsvg import entry
from rdkit import Chem
from rdkit.Chem import AllChem, rdCIPLabeler

_c = {}
def M(smi, name, hl=None):
    k = (smi, name, tuple(hl or ()))
    if k not in _c: _c[k] = entry(smi, name, hl=hl)
    return _c[k]

def ring_rel(smi):
    """'cis' or 'trans' for the two stereocentres of a ring: substituent atoms on the same or opposite side of the ring's mean plane"""
    m = Chem.AddHs(Chem.MolFromSmiles(smi)); AllChem.EmbedMolecule(m, randomSeed=7); X = m.GetConformer().GetPositions()
    ri = m.GetRingInfo().AtomRings()[0]; P = X[list(ri)]; c = P.mean(0); n = np.linalg.svd(P - c)[2][-1]
    sc = [a.GetIdx() for a in m.GetAtoms() if a.GetChiralTag() != Chem.ChiralType.CHI_UNSPECIFIED]
    assert len(sc) == 2, smi
    side = []
    for i in sc:
        a = m.GetAtomWithIdx(i)
        sub = [nb.GetIdx() for nb in a.GetNeighbors() if nb.GetIdx() not in ri and nb.GetSymbol() != "H"]
        hs = [nb.GetIdx() for nb in a.GetNeighbors() if nb.GetSymbol() == "H"]
        side.append(np.sign((X[sub[0]] - X[hs[0]]) @ n))   # substituent above or below its own hydrogen
    return "cis" if side[0] == side[1] else "trans"
def RING(smi, name, want):
    assert ring_rel(smi) == want, (smi, ring_rel(smi), want); return M(smi, name)
def cip(smi):
    m = Chem.MolFromSmiles(smi); rdCIPLabeler.AssignCIPLabels(m)
    return {a.GetIdx(): a.GetProp("_CIPCode") for a in m.GetAtoms() if a.HasProp("_CIPCode")}

# ================================================================ page 1: 8.1-8.5
P1 = {"steps": {}, "bank": {}}
P1["steps"]["prep"] = {"title": "Preparing alkenes: eliminations (Section 8.1)", "note": "Addition and elimination are two sides of the same coin.", "steps": [
    {"d": [M("BrC1CCCCC1", "bromocyclohexane"), "→ KOH, ethanol →", M("C1=CCCCC1", "cyclohexene"), "+ KBr + H₂O"], "t": "<b>Dehydrohalogenation:</b> loss of HX from an alkyl halide, usually with a strong base."},
    {"d": [M("CC1(O)CCCCC1", "1-methylcyclohexanol"), "→ H₃O⁺, THF, 50 °C →", M("CC1=CCCCC1", "1-methylcyclohexene"), "+ H₂O"], "t": "<b>Dehydration:</b> loss of water from an alcohol, with a strong acid."},
    {"d": ["β-hydroxybutyryl ACP → trans-crotonyl ACP + H₂O"], "t": "<b>In biology</b>, dehydrations need the −OH two carbons away from a C=O group, as in fatty-acid biosynthesis (ACP: acyl carrier protein). Chapter 11 returns to eliminations in detail."}]}
P1["steps"]["halo"] = {"title": "Halogenation: addition of X₂ (Section 8.2)", "note": "Anti addition through a bromonium ion.", "steps": [
    {"d": [M("C=C", "ethylene"), "+ Cl₂ →", M("ClCCCl", "1,2-dichloroethane")], "t": "<b>Halogenation</b> gives 1,2-dihalides. About 50 million tons of 1,2-dichloroethane a year, a solvent and the starting material for PVC. F₂ is too reactive; I₂ doesn't react with most alkenes."},
    {"d": [M("C1=CCCC1", "cyclopentene"), "+ Br₂ →", RING("Br[C@@H]1CCC[C@H]1Br", "trans-1,2-dibromocyclopentane (racemic; one enantiomer drawn)", "trans"), "(no cis)"], "t": "<b>The stereochemistry.</b> Only the trans product forms. A planar carbocation would allow attack from either face and give both. The Br atoms come from opposite faces: <b>anti</b> addition."},
    {"d": [M("C1CC2[Br+]C2C1", "cyclic bromonium ion")], "t": "<b>The bromonium ion</b> (Kimball and Roberts, 1937): Br⁺ bridges both carbons in one step as Br⁻ leaves. The large bromine blocks one face, so Br⁻ attacks from the other, giving the trans product."},
    {"d": ["stable bromonium ions in liquid SO₂ (George Olah)"], "t": "<b>Evidence.</b> Olah made and studied solutions of cyclic bromonium ions: there's no question they exist."},
    {"d": ["H₂O₂ + Br⁻ → (haloperoxidase) → \"Br⁺\""], "t": "<b>In nature</b>, mostly in marine organisms: haloperoxidases make an equivalent of Br⁺ or Cl⁺. Halomon, an antitumor pentahalide from red algae, probably forms by two additions of BrCl."}]}
P1["steps"]["hydrin"] = {"title": "Halohydrins: addition of HO–X (Section 8.3)", "note": "Water intercepts the bromonium ion.", "steps": [
    {"d": [M("C=C(C)C", "2-methylpropene"), "+ Br₂, H₂O →", M("CC(C)(O)CBr", "a bromohydrin"), "+ HBr"], "t": "<b>The reaction.</b> In water, H₂O competes with Br⁻ for the bromonium ion and wins by sheer numbers: the product is a 1,2-halo alcohol, a <b>halohydrin</b>."},
    {"d": ["step 1: alkene + Br₂ → bromonium ion + Br⁻", "step 2: H₂O attacks a carbon of the ring; loss of H⁺"], "t": "<b>Mechanism.</b> The OH ends up on the more substituted carbon: that carbon carries more of the positive charge in the bromonium ion. The figure computes how lopsided the ring is."},
    {"d": ["NBS (N-bromosuccinimide) in aqueous DMSO"], "t": "<b>In practice:</b> few alkenes dissolve in water, so NBS, a safe solid that releases Br₂ slowly in water, is used in aqueous DMSO. An aromatic ring present doesn't react (Section 15.2)."},
    {"d": ["marine haloperoxidases also make halohydrins"], "t": "<b>In biology,</b> the same enzymes that halogenate alkenes also make halohydrins."}]}
P1["steps"]["hg"] = {"title": "Hydration by acid and by oxymercuration (Section 8.4)", "note": "Both put the OH on the more substituted carbon (Markovnikov).", "steps": [
    {"d": [M("C=C", "ethylene"), "+ H₂O → (acid catalyst, 250 °C) →", M("CCO", "ethanol")], "t": "<b>Acid-catalyzed hydration:</b> protonation gives a carbocation, water adds, and H⁺ is lost. Industrial (about 90,000 tons of ethanol a year in the US), but too harsh for the lab. The figure computes why the temperature matters."},
    {"d": ["fumarate + H₂O → (fumarase) → malate"], "t": "<b>In biology</b>, hydrations need a C=O next to the C=C and go through an anion, not a carbocation (Section 19.13)."},
    {"d": [M("CC1=CCCC1", "1-methylcyclopentene"), "→ 1. Hg(OAc)₂, H₂O/THF  2. NaBH₄ →", M("CC1(O)CCCC1", "1-methylcyclopentanol (92%)")], "t": "<b>Oxymercuration–demercuration.</b> Hg²⁺ adds to give a mercurinium ion (like a bromonium ion); water attacks; a proton is lost; then NaBH₄ replaces the mercury with H (a radical process)."},
    {"d": ["OH → more substituted carbon"], "t": "<b>Markovnikov regiochemistry,</b> with no carbocation, so no rearrangements. The H that replaces mercury can come from either face."}]}
P1["steps"]["hb"] = {"title": "Hydration by hydroboration (Section 8.5)", "note": "Syn, non-Markovnikov, one step.", "steps": [
    {"d": ["BH₃ + THF → BH₃–THF"], "t": "<b>Borane</b> has only six valence electrons, a strong Lewis acid; in THF it is stabilized as a complex. H. C. Brown, Purdue, 1959."},
    {"d": ["3", M("C1=CCCCC1", "cyclohexene"), "+ BH₃ → (C₆H₁₁)₃B → H₂O₂, OH⁻ → 3", M("OC1CCCCC1", "cyclohexanol")], "t": "<b>Three additions</b> give a trialkylborane; basic H₂O₂ replaces each C–B bond with C–OH."},
    {"d": [M("CC1=CCCC1", "1-methylcyclopentene"), "→ 1. BH₃  2. H₂O₂, OH⁻ →", RING("C[C@@H]1CCC[C@H]1O", "trans-2-methylcyclopentanol (racemic; one enantiomer drawn)", "trans")], "t": "<b>Regio and stereo.</b> B and H add to the same face (<b>syn</b>), boron to the less substituted carbon. The OH replaces boron with the same stereochemistry: overall syn, non-Markovnikov addition of water, so the OH is trans to the methyl."},
    {"d": ["four-center transition state: C–H and C–B form together"], "t": "<b>Why.</b> One step, no carbocation, both new bonds on the same face. Boron goes to the less crowded carbon. The figure locates both possible transition states for propene."},
    {"d": [M("CC(C)=CCC", "2-methyl-2-pentene"), "(a) BH₃; H₂O₂ →", M("CCC(O)C(C)C", "2-methyl-3-pentanol"), "(b) Hg(OAc)₂; NaBH₄ →", M("CCCC(C)(C)O", "2-methyl-2-pentanol")], "t": "<b>Worked example: predict.</b> The two methods give complementary products."},
    {"d": [M("CCC(C)C(O)CC", "target: 4-methyl-3-hexanol"), "←", M("CCC(C)=CCC", "3-methyl-3-hexene"), "(BH₃; H₂O₂)"], "t": "<b>Worked example: work backward.</b> 4-Methyl-2-hexene would give a mixture (its C=C carbons are equally substituted); 3-methyl-3-hexene by hydroboration gives only the target."}]}
P1["bank"]["add1"] = [
    ["Bromocyclohexane + KOH in ethanol gives:", ["cyclohexene", "cyclohexanol", "cyclohexane", "dibromocyclohexane"], 0, "Section 8.1."],
    ["Loss of water from an alcohol is a:", ["dehydration", "dehydrohalogenation", "hydration", "hydroboration"], 0, "Section 8.1."],
    ["Cyclopentene + Br₂ gives:", ["trans-1,2-dibromocyclopentane only", "cis-1,2-dibromocyclopentane only", "a cis/trans mixture", "bromocyclopentane"], 0, "Anti addition."],
    ["The intermediate in Br₂ addition is a:", ["bromonium ion", "free carbocation", "radical", "carbanion"], 0, "Section 8.2."],
    ["Who first studied stable bromonium ions in solution?", ["George Olah", "H. C. Brown", "Markovnikov", "Roger Adams"], 0, "Section 8.2."],
    ["Which halogen does not react with most alkenes?", ["I₂", "Br₂", "Cl₂", "F₂"], 0, "Section 8.2."],
    ["2-Methylpropene + Br₂ in water gives:", ["1-bromo-2-methyl-2-propanol", "2-bromo-2-methyl-1-propanol", "1,2-dibromo-2-methylpropane only", "2-methyl-2-propanol"], 0, "OH on the more substituted carbon."],
    ["NBS is used in halohydrin formation because it:", ["releases Br₂ slowly and safely", "is a strong acid", "adds OH", "is a radical initiator"], 0, "Section 8.3."],
    ["1-Methylcyclohexene + Hg(OAc)₂, H₂O, then NaBH₄ gives:", ["1-methylcyclohexanol", "trans-2-methylcyclohexanol", "methylcyclohexane", "cyclohexanol"], 0, "Markovnikov."],
    ["1-Methylcyclopentene + BH₃, then H₂O₂/OH⁻ gives:", ["trans-2-methylcyclopentanol", "cis-2-methylcyclopentanol", "1-methylcyclopentanol", "cyclopentanol"], 0, "Syn, non-Markovnikov."],
    ["Hydroboration adds H and B:", ["to the same face (syn)", "to opposite faces (anti)", "randomly", "through a carbocation"], 0, "Section 8.5."],
    ["In hydroboration, boron goes to the:", ["less substituted carbon", "more substituted carbon", "carbon with the methyl", "oxygen"], 0, "Section 8.5."],
    ["2-Methyl-2-pentene + BH₃, then H₂O₂/OH⁻ gives:", ["2-methyl-3-pentanol", "2-methyl-2-pentanol", "2-methylpentane", "3-methyl-2-pentanol"], 0, "Worked example."],
    ["2-Methyl-2-pentene + Hg(OAc)₂, H₂O, then NaBH₄ gives:", ["2-methyl-2-pentanol", "2-methyl-3-pentanol", "2-methylpentane", "1-pentanol"], 0, "Worked example."],
    ["Biological hydrations need the C=C to be next to a:", ["C=O group", "halogen", "benzene ring", "metal"], 0, "Section 8.4."],
    ["One BH₃ reacts with how many cyclohexenes?", ["three", "one", "two", "six"], 0, "Section 8.5."]]

# ================================================================ page 2: 8.6-8.9
P2 = {"steps": {}, "bank": {}}
P2["steps"]["h2"] = {"title": "Hydrogenation (Section 8.6)", "note": "Syn addition of H₂ on a metal surface.", "steps": [
    {"d": ["Reduction: forms C–H, or breaks C–O, C–N, C–X", "Oxidation: forms C–O, C–N, C–X, or breaks C–H"], "t": "<b>Organic reduction and oxidation</b> are defined by electron density on carbon, not by electrons gained or lost."},
    {"d": [M("CC1=C(C)CCCC1", "1,2-dimethylcyclohexene"), "+ H₂ → PtO₂, ethanol →", RING("C[C@@H]1CCCC[C@@H]1C", "cis-1,2-dimethylcyclohexane (82%)", "cis")], "t": "<b>Catalysts:</b> palladium on charcoal (Pd/C), or PtO₂ (Adams' catalyst, Roger Adams, University of Illinois). Both hydrogens add to the same face: the product is cis."},
    {"d": ["H₂ adsorbs → alkene complexes → H, H inserted → product leaves"], "t": "<b>Heterogeneous:</b> the reaction happens on the surface of solid catalyst particles, so both H atoms add from the same face (<b>syn</b>)."},
    {"d": [M("CC1=CCC2CC1C2(C)C", "α-pinene"), "+ H₂ →", "one face only"], "t": "<b>Sterically sensitive.</b> In α-pinene one methyl hangs over the top face, so the catalyst approaches only from the bottom."},
    {"d": [M("COC(=O)/C=C/c1ccccc1", "methyl 3-phenylpropenoate"), "+ H₂ →", M("COC(=O)CCc1ccccc1", "methyl 3-phenylpropanoate")], "t": "<b>Selective.</b> Ketones, aldehydes, esters, nitriles and aromatic rings usually survive."},
    {"d": ["cis-unsaturated oils + H₂ → saturated fats (+ some trans fats)"], "t": "<b>Food industry.</b> Partial hydrogenation of vegetable oils can isomerize a cis C=C to trans; trans fatty acids raise blood cholesterol."},
    {"d": ["trans-crotonyl ACP + NADPH (H:⁻), then HA (H⁺) → butyryl ACP"], "t": "<b>In biology,</b> two steps: hydride from NADPH, then a proton. Again the C=C must be next to a C=O."}]}
P2["steps"]["epox"] = {"title": "Epoxidation and hydroxylation (Section 8.7)", "note": "Syn oxygen transfer; epoxide opening is anti.", "steps": [
    {"d": [M("C1=CCCCCC1", "cycloheptene"), "+ RCO₃H →", M("C1CCC2OC2CC1", "1,2-epoxycycloheptane")], "t": "<b>Epoxidation</b> with a peroxyacid such as meta-chloroperoxybenzoic acid (mCPBA): one step, both C–O bonds on the same face (syn). The oxygen farthest from the C=O is transferred. An <b>epoxide</b> (oxirane) is a three-membered cyclic ether."},
    {"d": ["halohydrin + NaOH → epoxide + NaX + H₂O"], "t": "<b>A second route:</b> a halohydrin treated with base loses HX and closes the ring."},
    {"d": [M("C1CCC2OC2C1", "1,2-epoxycyclohexane"), "+ H₃O⁺ →", RING("O[C@@H]1CCCC[C@H]1O", "trans-1,2-cyclohexanediol (racemic; one enantiomer drawn)", "trans")], "t": "<b>Acid-catalyzed opening:</b> protonate the oxygen, then water attacks from the back, like Br⁻ opening a bromonium ion. A <b>trans</b> diol (glycol) results. Net: <b>hydroxylation</b>."},
    {"d": [M("C=C", "ethylene"), "→ epoxide → H₃O⁺ →", M("OCCO", "ethylene glycol")], "t": "<b>Industry:</b> ethylene glycol for antifreeze is made this way, epoxidation of ethylene and hydrolysis (about 40 million tonnes a year in recent market data; the book's 204 million appears to be a slip)."},
    {"d": [M("C1=CCCCC1", "cyclohexene"), "→ OsO₄ (cat.), NMO →", RING("O[C@@H]1CCCC[C@@H]1O", "cis-1,2-cyclohexanediol", "cis")], "t": "<b>Direct hydroxylation</b> with OsO₄: a cyclic osmate forms in one step, so both OH groups add to the same face (<b>syn</b>, a cis diol). OsO₄ is expensive and very toxic, so a catalytic amount is used with NMO to reoxidize it."}]}
P2["steps"]["oz"] = {"title": "Cleavage to carbonyl compounds (Section 8.8)", "note": "The C=C becomes two C=O.", "steps": [
    {"d": ["alkene + O₃ → molozonide → ozonide → Zn, CH₃CO₂H → two C=O"], "t": "<b>Ozonolysis.</b> Ozone, made by electric discharge in O₂, adds at low temperature; the molozonide falls apart and recombines as an ozonide (explosive, so not isolated); zinc reduces it."},
    {"d": [M("CC(C)=C1CCCCC1", "isopropylidenecyclohexane"), "→ 1. O₃  2. Zn →", M("O=C1CCCCC1", "cyclohexanone"), "+", M("CC(C)=O", "acetone")], "t": "<b>Pattern:</b> tetrasubstituted C=C → two ketones; trisubstituted → a ketone and an aldehyde; and so on."},
    {"d": ["KMnO₄: C–H on the C=C → carboxylic acid; =CH₂ → CO₂"], "t": "<b>Permanganate</b> also cleaves alkenes, but oxidizes further."},
    {"d": [M("O=C1CCCC1", "cyclopentanone"), "+", M("CCC=O", "propanal"), "←", M("CCC=C1CCCC1", "propylidenecyclopentane")], "t": "<b>Worked example: work backward.</b> Remove the two oxygens and join the two carbons with a double bond."}]}
P2["steps"]["carbene"] = {"title": "Carbenes and cyclopropanes (Section 8.9)", "note": "A carbene, R₂C:, has six valence electrons.", "steps": [
    {"d": ["CHCl₃ + KOH → ⁻:CCl₃ + H₂O → :CCl₂ + Cl⁻"], "t": "<b>Dichlorocarbene</b> from chloroform and a strong base."},
    {"d": ["sp² carbon: empty p orbital + lone pair"], "t": "<b>Structure.</b> Like a carbocation, an empty p orbital (electrophilic); unlike one, a lone pair in the third sp² lobe. The figure computes the two charge maps side by side, as the book shows."},
    {"d": [M("CC/C=C\\C", "cis-2-pentene"), "+ :CCl₂ →", RING("CC[C@@H]1[C@H](C)C1(Cl)Cl", "cis-1,1-dichloro-2-ethyl-3-methylcyclopropane (racemic; one enantiomer drawn)", "cis")], "t": "<b>Stereospecific:</b> one step, so a cis alkene gives only the cis cyclopropane, a trans alkene only the trans."},
    {"d": [M("C1=CCCCC1", "cyclohexene"), "+ CH₂I₂, Zn(Cu) →", M("C1CCC2CC2C1", "bicyclo[4.1.0]heptane")], "t": "<b>Simmons–Smith</b> (DuPont): ICH₂ZnI, a carbenoid, transfers CH₂ without a free carbene."}]}
P2["bank"]["add2"] = [
    ["In organic chemistry, a reduction:", ["forms C–H or breaks C–O, C–N, C–X", "always loses electrons", "forms C–O", "breaks C–H"], 0, "Section 8.6."],
    ["Adams' catalyst is:", ["PtO₂", "Pd/C", "OsO₄", "Zn(Cu)"], 0, "Section 8.6."],
    ["Catalytic hydrogenation adds the two H atoms:", ["syn", "anti", "randomly", "to one carbon"], 0, "Section 8.6."],
    ["Which survives Pd/C hydrogenation of a C=C?", ["an ester", "a cis C=C", "a trans C=C", "a terminal C=C"], 0, "Section 8.6."],
    ["Partial hydrogenation of vegetable oils can make:", ["trans fats", "epoxides", "ozonides", "carbenes"], 0, "Section 8.6."],
    ["mCPBA converts an alkene into:", ["an epoxide", "a diol directly", "two ketones", "a cyclopropane"], 0, "Section 8.7."],
    ["Acid hydrolysis of 1,2-epoxycyclohexane gives:", ["trans-1,2-cyclohexanediol", "cis-1,2-cyclohexanediol", "cyclohexanone", "cyclohexene"], 0, "Anti opening."],
    ["OsO₄ with NMO gives a:", ["cis-1,2-diol", "trans-1,2-diol", "epoxide", "ketone"], 0, "Syn hydroxylation."],
    ["Why is OsO₄ used in catalytic amounts?", ["it's expensive and very toxic", "it explodes", "it's a gas", "it's too slow"], 0, "Section 8.7."],
    ["Ozonolysis of 2,3-dimethyl-2-butene (then Zn) gives:", ["two molecules of acetone", "acetaldehyde + acetone", "two molecules of acetaldehyde", "formaldehyde"], 0, "Tetrasubstituted: two ketones."],
    ["Ozonolysis of 2-methyl-2-butene (then Zn) gives:", ["acetone + acetaldehyde", "two molecules of acetone", "two molecules of acetaldehyde", "butanone"], 0, "Trisubstituted: a ketone and an aldehyde."],
    ["Which alkene gives cyclopentanone + propanal on ozonolysis?", ["propylidenecyclopentane", "1-propylcyclopentene", "cyclopentene", "1-pentene"], 0, "Worked example."],
    ["KMnO₄ cleaves a terminal =CH₂ to:", ["CO₂", "formaldehyde", "methanol", "methane"], 0, "Section 8.8."],
    ["CHCl₃ + KOH gives:", ["dichlorocarbene", "chloroform anion only", "methylene", "CCl₄"], 0, "Section 8.9."],
    ["Dichlorocarbene's carbon has:", ["an empty p orbital and a lone pair", "four bonds", "an unpaired electron", "a negative charge"], 0, "Section 8.9."],
    ["Trans-2-pentene + :CCl₂ gives:", ["only the trans cyclopropane", "only the cis cyclopropane", "a cis/trans mixture", "no reaction"], 0, "Stereospecific."],
    ["The Simmons–Smith reagent is:", ["ICH₂ZnI", "CH₂N₂", "CHCl₃/KOH", "BH₃"], 0, "Section 8.9."]]

# ================================================================ page 3: 8.10-8.13 and Chemistry Matters
P3 = {"steps": {}, "bars": {}, "bank": {}}
P3["steps"]["poly"] = {"title": "Radical additions: chain-growth polymers (Section 8.10)", "note": "Initiation, propagation, termination.", "steps": [
    {"d": ["monomers → polymer"], "t": "<b>Polymers</b>: very large molecules built from repeating <b>monomers</b>. Nature's include cellulose (glucose), proteins (amino acids) and nucleic acids (nucleotides). Polyethylene can reach 6 million u, about 200,000 monomer units; about 88 million tons are made a year."},
    {"d": ["(PhCO₂)₂ → 2 PhCO₂· → 2 Ph· + 2 CO₂", "Ph· + H₂C=CH₂ → PhCH₂CH₂·"], "t": "<b>Initiation.</b> Benzoyl peroxide's weak O–O bond breaks on heating; the radical adds to ethylene. Historically at 1000–3000 atm and 100–250 °C."},
    {"d": ["R–CH₂CH₂· + H₂C=CH₂ → R–CH₂CH₂CH₂CH₂·  (repeat)"], "t": "<b>Propagation.</b> Each step adds a monomer and makes a new radical. The figure computes the energy released per monomer."},
    {"d": ["2 R–CH₂CH₂· → R–CH₂CH₂CH₂CH₂–R"], "t": "<b>Termination.</b> Two radicals combine and the chain stops."},
    {"d": [M("C=CC", "propylene"), "→", M("CC(C)CC(C)CCC", "three propylene units, capped with H")], "t": "<b>Vinyl monomers</b> give substituents on alternating carbons, because each addition forms the more substituted (secondary) radical, as electrophilic additions form the more substituted cation."},
    {"d": [M("C=CCl", "vinyl chloride"), "→", M("CC(Cl)CC(Cl)CCCl", "three vinyl chloride units, capped with H")], "t": "<b>Worked example.</b> Break the C=C and join the units with single bonds: –CH₂CHCl– repeats."}]}
P3["steps"]["biorad"] = {"title": "Biological radical additions (Section 8.11)", "note": "Enzymes control radicals that the lab can't.", "steps": [
    {"d": ["lab: radical reacts again and again, uncontrolled", "enzyme: one substrate, held in place"], "t": "<b>Control.</b> A radical intermediate isn't quenched like a carbocation, so lab radical additions are hard to control. In an enzyme's active site only one substrate is present, held in a precise position."},
    {"d": ["arachidonic acid → (4 radical additions) → PGH₂"], "t": "<b>Prostaglandin biosynthesis.</b> An iron–oxy radical removes H from C13; the radical adds O₂ at C11; that oxygen radical adds to C8=C9; the C8 radical adds to C12=C13; a second O₂ adds at C15. Two additions to O₂ and two to C=C, all by one enzyme."}]}
P3["steps"]["stereo"] = {"title": "Stereochemistry of additions (Sections 8.12 and 8.13)", "note": "Achiral in, racemic out.", "steps": [
    {"d": [M("C=CCC", "1-butene"), "+ H₂O (H⁺) →", M("C[C@@H](O)CC", "(R)-2-butanol"), "+", M("C[C@H](O)CC", "(S)-2-butanol"), "50 : 50"], "t": "<b>Achiral alkene.</b> The secondary carbocation is planar and achiral; water attacks the top and bottom through mirror-image transition states of identical energy: a racemic product."},
    {"d": ["optical activity can't appear from nowhere"], "t": "<b>General rule.</b> A new chirality center formed from achiral reactants gives a racemate; only a chiral reactant, catalyst or environment can give one enantiomer."},
    {"d": ["cis-aconitate + H₂O → (aconitase) → (2R,3S)-isocitrate only"], "t": "<b>Enzymes are chiral.</b> cis-Aconitate is achiral (prochiral), but aconitase holds it so that water adds only to the Re face at C2."},
    {"d": [M("C=CC[C@H](C)CC", "(R)-4-methyl-1-hexene"), "→ H₂O, H₃O⁺ →", M("C[C@@H](O)C[C@H](C)CC", "(2R,4R)-4-methyl-2-hexanol"), "+", M("C[C@H](O)C[C@H](C)CC", "(2S,4R)-4-methyl-2-hexanol"), "unequal"], "t": "<b>Chiral alkene.</b> C4 is untouched and stays R. The cation at C2 is chiral, so its two faces aren't equally accessible: two diastereomers in unequal amounts, and an optically active mixture."}]}
assert cip("C=CC[C@H](C)CC") == {3: "R"}, cip("C=CC[C@H](C)CC")
assert cip("C[C@@H](O)C[C@H](C)CC") == {1: "R", 4: "R"} and cip("C[C@H](O)C[C@H](C)CC") == {1: "S", 4: "R"}
assert cip("C[C@@H](O)CC") == {1: "R"} and cip("C[C@H](O)CC") == {1: "S"}
P3["steps"]["terp"] = {"title": "Terpenes (Chemistry Matters)", "note": "Built from five-carbon isoprene units.", "steps": [
    {"d": ["steam distillation (Persia, around 1000 A.D.) → essential oils"], "t": "<b>Essential oils</b> have long been used as medicines, spices and perfumes. They are mostly <b>terpenoids</b>: more than 60,000 are known; the hydrocarbons among them, all with C=C bonds, are <b>terpenes</b>."},
    {"d": [M("C=C(C)C=C", "isoprene: C1 head, C4 tail"), M("C=CC(=C)CCC=C(C)C", "myrcene (bay laurel)")], "t": "<b>The isoprene rule.</b> Terpenoids can be seen as head-to-tail joined 2-methyl-1,3-butadiene units. Myrcene: two units, an 8-carbon chain with two 1-carbon branches."},
    {"d": [M("CC1=CCC2CC1C2(C)C", "α-pinene (C₁₀)"), M("C/C1=C\\CC(C)(C)/C=C/C/C(C)=C/CC1", "α-humulene (C₁₅)")], "t": "<b>Classes:</b> monoterpenes C₁₀ (two units), sesquiterpenes C₁₅ (three), diterpenes C₂₀ (four), and so on. Lanosterol, a triterpenoid, is the precursor of all steroid hormones."},
    {"d": [M("C=C(C)CCOP(=O)([O-])OP(=O)([O-])[O-]", "isopentenyl diphosphate (IPP)"), M("CC(C)=CCOP(=O)([O-])OP(=O)([O-])[O-]", "dimethylallyl diphosphate (DMAPP)")], "t": "<b>Nature's isoprene equivalents.</b> Isoprene itself isn't the real precursor; organisms use these two, made by two different routes (Sections 27.5 and 27.7)."}]}
P3["bars"]["terp"] = {"title": "Terpene classes (Chemistry Matters)", "unit": "carbons", "keyA": "carbons", "keyB": "",
    "rows": [["monoterpene (2 isoprene units)", 10, "", 0], ["sesquiterpene (3)", 15, "", 0], ["diterpene (4)", 20, "", 0], ["sesterterpene (5)", 25, "", 0], ["triterpene (6)", 30, "", 0]],
    "text": "Each isoprene unit adds five carbons. Monoterpenes and sesquiterpenes are mostly plant products; the larger ones occur in plants and animals.", "note": "Chemistry Matters; sesterterpene added for completeness of the series."}
P3["bank"]["poly"] = [
    ["Polyethylene can contain about how many monomer units?", ["200,000", "200", "2,000", "2 billion"], 0, "Section 8.10."],
    ["Benzoyl peroxide works as an initiator because:", ["its O–O bond is weak", "it is a strong acid", "it is a carbene", "it has a C=C"], 0, "Section 8.10."],
    ["Polymerization of propylene goes through:", ["secondary radicals", "primary radicals", "carbocations", "carbanions"], 0, "Section 8.10."],
    ["Teflon is made from:", ["tetrafluoroethylene", "vinyl chloride", "styrene", "acrylonitrile"], 0, "Table 8.1."],
    ["Plexiglas is made from:", ["methyl methacrylate", "vinyl acetate", "propylene", "ethylene"], 0, "Table 8.1."],
    ["PVC's repeating unit is:", ["–CH₂CHCl–", "–CHClCHCl–", "–CH₂CH₂–", "–CCl₂CH₂–"], 0, "Worked example."],
    ["Termination happens when:", ["two radicals combine", "a monomer adds", "the initiator breaks", "a cation forms"], 0, "Section 8.10."],
    ["Biological radical reactions are better controlled because:", ["the enzyme holds one substrate in place", "they are faster", "they have no radicals", "they run hot"], 0, "Section 8.11."],
    ["Prostaglandin biosynthesis involves how many radical additions?", ["four", "one", "two", "ten"], 0, "Section 8.11."],
    ["Acid-catalyzed hydration of 1-butene gives 2-butanol that is:", ["racemic", "pure R", "pure S", "meso"], 0, "Section 8.12."],
    ["Aconitase adds water to cis-aconitate on its:", ["Re face", "Si face", "both faces equally", "no face"], 0, "Section 8.12."],
    ["Hydration of (R)-4-methyl-1-hexene gives:", ["two diastereomers in unequal amounts", "a racemate", "one product", "a meso compound"], 0, "Section 8.13."],
    ["A sesquiterpene has how many carbons?", ["15", "10", "20", "30"], 0, "Chemistry Matters."],
    ["Isoprene is:", ["2-methyl-1,3-butadiene", "1,3-butadiene", "2-methyl-2-butene", "1,3-pentadiene"], 0, "Chemistry Matters."],
    ["The steroid precursor lanosterol is a:", ["triterpenoid", "monoterpene", "sesquiterpene", "diterpene"], 0, "Chemistry Matters."]]

for name, data in (("learn-8-1", P1), ("learn-8-6", P2), ("learn-8-10", P3)):
    d = os.path.join(HERE, name, "source"); os.makedirs(d, exist_ok=True)
    json.dump(data, open(os.path.join(d, "structures.json"), "w"), ensure_ascii=False)
    print(name, round(os.path.getsize(os.path.join(d, "structures.json")) / 1024), "KB")
