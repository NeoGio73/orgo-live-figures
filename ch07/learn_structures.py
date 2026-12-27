"""Structures and tool data for the three Chapter 7 section pages (RDKit).

Writes learn-7-1 (7.1-7.5), learn-7-6 (7.6-7.8) and learn-7-9 (7.9-7.11 and Chemistry Matters) structures.json.
Heats of hydrogenation (Table 7.2), production figures and the 2-butene equilibrium are the textbook's.
Every E/Z label in the drill is checked with RDKit's CIP labeler before it is written.
Run: python3 learn_structures.py
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tools"))
from molsvg import entry, draw
from rdkit import Chem
from rdkit.Chem import rdCIPLabeler, rdMolDescriptors

_c = {}
def M(smi, name, hl=None):
    k = (smi, name, tuple(hl or ()))
    if k not in _c: _c[k] = entry(smi, name, hl=hl)
    return _c[k]

def ez(smi):
    m = Chem.MolFromSmiles(smi); rdCIPLabeler.AssignCIPLabels(m)
    labs = [b.GetProp("_CIPCode") for b in m.GetBonds() if b.HasProp("_CIPCode")]
    assert len(labs) == 1, (smi, labs); return labs[0]

def dou(formula):
    import re
    n = {e: int(c or 1) for e, c in re.findall(r"([A-Z][a-z]?)(\d*)", formula)}
    h = n.get("H", 0) + sum(n.get(x, 0) for x in ("F", "Cl", "Br", "I")) - n.get("N", 0)
    return (2 * n.get("C", 0) + 2 - h) // 2

# ================================================================ page 1: 7.1-7.5
P1 = {"steps": {}, "names": {}, "bank": {}}
P1["steps"]["make"] = {"title": "Alkenes in industry and nature (Sections 7.0 and 7.1)", "note": "Ethylene and propylene: the two most important industrial organic chemicals.", "steps": [
    {"d": [M("C=C", "ethylene: ripens fruit"), M("CC1=CCC2CC1C2(C)C", "α-pinene: turpentine")], "t": "<b>Alkenes (olefins)</b> contain a C=C double bond; <b>alkynes</b> a C≡C triple bond. Alkenes are abundant in nature (ethylene is a plant hormone, and tomatoes are red from lycopene, with 13 double bonds); triple bonds are much less common."},
    {"d": ["about 220 million tons of ethylene and 138 million tons of propylene a year"], "t": "<b>Scale.</b> They go into polyethylene, polypropylene, ethylene glycol, acetic acid, acetaldehyde and much more."},
    {"d": [M("CCCC", "butane"), "→ 900 °C →", "2", M("[CH2]C", "ethyl radical"), "→ 2", M("C=C", "ethylene"), "+ H₂"], "t": "<b>Steam cracking</b> of C₂–C₈ alkanes at up to 900 °C breaks C–C and C–H bonds by radical reactions."},
    {"d": ["ΔG° = ΔH° − TΔS°", "ΔH° > 0 (C–C bond about 370 kJ/mol)", "ΔS° ≫ 0, and T is high"], "t": "<b>Entropy wins.</b> Cracking is endothermic, but one large molecule becomes several small ones, and at high temperature the TΔS° term outweighs ΔH°."}]}
P1["steps"]["dou"] = {"title": "Degree of unsaturation (Section 7.2)", "note": "Each ring or π bond removes two hydrogens from CₙH₂ₙ₊₂.", "steps": [
    {"d": ["C₆H₁₄ (hexane, saturated) vs C₆H₁₀ (unknown)", "H₁₄ − H₁₀ = 4 H = 2 pairs → 2 degrees"], "t": "<b>The idea.</b> A molecular weight of 82 amu gives C₆H₁₀. Two degrees of unsaturation: two double bonds, a ring and a double bond, two rings, or one triple bond."},
    {"d": ["C₄H₆Br₂ → like C₄H₈ → 1 degree"], "t": "<b>Halogens: add</b> them to the hydrogens. A halogen replaces a hydrogen."},
    {"d": ["C₅H₈O → like C₅H₈ → 2 degrees"], "t": "<b>Oxygen: ignore it.</b> Inserting O into C–C or C–H changes no hydrogen count."},
    {"d": ["C₅H₉N → like C₅H₈ → 2 degrees"], "t": "<b>Nitrogen: subtract</b> one hydrogen per N. Inserting NH into a bond adds a hydrogen."},
    {"d": [M("C1=CCCCC1", "cyclohexene, C₆H₁₀: 2"), M("C=CC=CCC", "1,3-hexadiene, C₆H₁₀: 2"), M("C#CCCCC", "1-hexyne, C₆H₁₀: 2")], "t": "<b>Same formula, same degree.</b> The count says how many rings plus π bonds, not which."}]}
P1["steps"]["name"] = {"title": "Naming alkenes (Section 7.3)", "note": "Suffix -ene; number from the end nearer the double bond.", "steps": [
    {"d": [M("CCCC(CCC)=CC", "parent: hexene (6 C with the C=C), not heptane")], "t": "<b>Step 1. Parent.</b> The longest chain <i>that contains the double bond</i>, with the suffix -ene."},
    {"d": [M("CC=CCCC", "2-hexene, not 4-hexene")], "t": "<b>Step 2. Number</b> from the end nearer the double bond; if it is in the middle, from the end nearer the first branch."},
    {"d": [M("C=C(C)C=C", "2-methyl-1,3-butadiene (isoprene)")], "t": "<b>Step 3. Full name.</b> Substituents alphabetical, the locant of the first alkene carbon before the parent; -diene, -triene for more. The 1993 IUPAC style puts the locant before -ene (but-2-ene), but 2-butene is still the common US usage."},
    {"d": [M("CC1=CCCC1", "1-methylcyclopentene"), M("CC1CCC=C1", "3-methylcyclopentene")], "t": "<b>Cycloalkenes:</b> the double bond is C1–C2, numbered to give the first substituent the lowest number; no locant needed for the double bond."},
    {"d": ["H₂C= methylene", "H₂C=CH– vinyl", "H₂C=CHCH₂– allyl"], "t": "<b>Common names</b> accepted by IUPAC: ethylene, propylene, isobutylene, isoprene, and these three substituent names."}]}
NAMES = [("CC=CC", "2-butene"), ("C=CCC", "1-butene"), ("C=C(C)C", "2-methylpropene"), ("CC=C(C)C", "2-methyl-2-butene"),
         ("CC(C)=C(C)C", "2,3-dimethyl-2-butene"), ("C=CC(C)C", "3-methyl-1-butene"), ("C=CC(C)(C)C", "3,3-dimethyl-1-butene"),
         ("CCC=CCC", "3-hexene"), ("C=CC=C", "1,3-butadiene"), ("C=C(C)C=C", "2-methyl-1,3-butadiene"),
         ("C1=CCCCC1", "cyclohexene"), ("CC1=CCCCC1", "1-methylcyclohexene"), ("CC1CCCC=C1", "3-methylcyclohexene"),
         ("CCC1=CCCC1", "1-ethylcyclopentene"), ("C=CCCC=C", "1,5-hexadiene"), ("CC(C)C=CC(C)C", "2,5-dimethyl-3-hexene")]
P1["names"]["alkenes"] = {"title": "Name the alkene", "note": "Longest chain with the C=C; lowest number to the double bond. Cis/trans is left out of these names, though the drawings show it.", "items": [{"mol": M(s, ""), "name": n, "why": "Section 7.3."} for s, n in NAMES]}
P1["steps"]["cistrans"] = {"title": "Cis–trans isomerism (Section 7.4)", "note": "Turning a double bond means breaking its π bond.", "steps": [
    {"d": ["sp² carbons: σ bond from sp² overlap, π bond from sideways p overlap"], "t": "<b>The double bond.</b> The π bonding MO has no node between the nuclei; the π* antibonding MO does."},
    {"d": ["rotation barrier ≥ π bond strength ≈ 350 kJ/mol", "ethane: 12 kJ/mol"], "t": "<b>No free rotation.</b> To turn one end, the p orbitals must stop overlapping, so the π bond breaks. The figure computes this twist."},
    {"d": [M("C/C=C\\C", "cis-2-butene"), M("C/C=C/C", "trans-2-butene")], "t": "<b>Cis</b>: substituents on the same side. <b>Trans</b>: opposite sides. They are separate, isolable compounds."},
    {"d": [M("CC=C(C)C", "2-methyl-2-butene: no isomers"), M("C/C(Cl)=C/C", "2-chloro-2-butene: has isomers")], "t": "<b>The requirement:</b> both double-bond carbons need two different groups. A carbon with two identical groups gives no cis–trans isomers."}]}
EZ = [("C/C=C/C", "2-butene"), ("C/C=C\\C", "2-butene"), ("C/C(Cl)=C/C", "2-chloro-2-butene"), ("C/C(Cl)=C\\C", "2-chloro-2-butene"),
      ("C/C=C(\\CO)C(C)C", "the worked example"), ("C/C=C(/CO)C(C)C", "the worked example"), ("OC/C=C/C", "2-buten-1-ol"),
      ("OC/C=C\\C", "2-buten-1-ol"), ("C/C(Br)=C(/C)Cl", "2-bromo-3-chloro-2-butene"), ("C/C(Br)=C(\\C)Cl", "2-bromo-3-chloro-2-butene"),
      ("C/C=C/C(=O)O", "2-butenoic acid"), ("C/C=C\\C(=O)O", "2-butenoic acid"), ("CC/C(C)=C/C", "3-methyl-2-pentene"),
      ("CC/C(C)=C\\C", "3-methyl-2-pentene"), ("C=C/C=C/C", "1,3-pentadiene"), ("FC/C=C/CCl", "1-chloro-4-fluoro-2-butene")]
def ezq(s, n):
    lab = ez(s); assert lab in "EZ"
    return [f"Assign E or Z to the {'C3=C4 ' if n == '1,3-pentadiene' else ''}double bond of {n}:<br><span class=\"mol\">{draw(s, n)}</span>", ["E", "Z"], 0 if lab == "E" else 1,
            f"Rank the two groups on each double-bond carbon, then compare: the higher-ranked groups are on {'opposite sides, so this is E' if lab == 'E' else 'the same side, so this is Z'}."]
P1["steps"]["ez"] = {"title": "The E,Z designation (Section 7.5)", "note": "Rank each carbon's two groups by the sequence rules, then compare.", "steps": [
    {"d": ["Rule 1: higher atomic number first (O > C > H)", "Rule 2: if tied, look further out", "Rule 3: a multiple bond counts as duplicated atoms"], "t": "<b>The sequence rules</b> of Chapter 5, applied to each double-bond carbon separately."},
    {"d": [M("C/C(Cl)=C\\C", "(E)-2-chloro-2-butene"), M("C/C(Cl)=C/C", "(Z)-2-chloro-2-butene")], "t": "<b>Z</b> (zusammen, together): higher-ranked groups on the same side, \"ze zame zide\". <b>E</b> (entgegen, opposite): on opposite sides. Cl outranks CH₃; CH₃ outranks H."},
    {"d": [M("C/C=C(\\CO)C(C)C", "(Z): −CH₂OH outranks −CH(CH₃)₂")], "t": "<b>Worked example.</b> Left carbon: CH₃ beats H. Right carbon: both groups start with C, so look further out: CH₂OH has (O, H, H), CH(CH₃)₂ has (C, C, H), and O beats C. The winners are on the same side: <b>Z</b>."}]}
P1["bank"]["ez"] = [ezq(s, n) for s, n in EZ] + [
    [f"Degree of unsaturation of {f.translate(str.maketrans('0123456789', '₀₁₂₃₄₅₆₇₈₉'))}?", ["0", "1", "2", "3", "4"], dou(f), "Add halogens, ignore O, subtract N."] for f in ("C6H10", "C4H6Br2", "C5H8O", "C5H9N", "C8H10", "C6H6", "C4H9Cl", "C7H11N")] + [
    ["Steam cracking is favored mainly by:", ["the large positive TΔS° at high temperature", "a negative ΔH°", "a catalyst", "low temperature"], 0, "Section 7.1."],
    ["A double bond shows cis–trans isomerism when:", ["each double-bond carbon has two different groups", "one carbon has two identical groups", "it is conjugated", "it is part of an alkyne"], 0, "Section 7.4."],
    ["The barrier to turning a C=C bond is at least:", ["the π bond strength, ~350 kJ/mol", "12 kJ/mol", "about 2.8 kJ/mol", "zero"], 0, "Section 7.4."],
    ["H₂C=CH– is the:", ["vinyl group", "allyl group", "methylene group", "ethyl group"], 0, "Section 7.3."]]
for q in P1["bank"]["ez"]: assert 0 <= q[2] < len(q[1]), q

# ================================================================ page 2: 7.6-7.8
P2 = {"steps": {}, "bars": {}, "bank": {}}
P2["steps"]["stab"] = {"title": "Stability of alkenes (Section 7.6)", "note": "More substituted alkenes, and trans alkenes, are more stable.", "steps": [
    {"d": [M("C/C=C\\C", "cis: 24%"), "⇌ (acid)", M("C/C=C/C", "trans: 76%")], "t": "<b>Equilibrium.</b> With a strong acid catalyst the 2-butenes interconvert. Trans is 2.8 kJ/mol more stable at room temperature, a 76 : 24 ratio."},
    {"d": ["cis: two methyls crowd each other on one side"], "t": "<b>Why:</b> steric strain between the two larger groups on the same side, the same kind of crowding as axial methylcyclohexane."},
    {"d": [M("C/C=C\\C", "cis"), "+ H₂ → (Pd or Pt) →", M("CCCC", "butane"), "ΔH° = −119 kJ/mol"], "t": "<b>Hydrogenation</b> gives one alkane from both isomers. The less stable alkene starts higher, so it releases more heat."},
    {"d": ["cis −119 kJ/mol, trans −115 kJ/mol: difference 4 kJ/mol", "equilibrium: 2.8 kJ/mol"], "t": "<b>Two measures that differ a little.</b> Heats of hydrogenation are hard to measure, and they are enthalpies (ΔH°), while an equilibrium gives a free energy (ΔG°)."},
    {"d": ["tetrasubstituted > trisubstituted > disubstituted > monosubstituted > ethylene"], "t": "<b>The stability order</b> from Table 7.2."},
    {"d": ["C=C π orbital ↔ neighboring C–H σ bonds", "sp³–sp² bonds stronger than sp³–sp³"], "t": "<b>Two reasons.</b> <b>Hyperconjugation</b>: a bonding MO spreads over the C=C–C–H unit, more with more substituents. And bond strength: 2-butene has two sp³–sp² bonds where 1-butene has one sp³–sp² and one sp³–sp³."}]}
HYD = [("ethylene, H₂C=CH₂", -136), ("propene (mono)", -125), ("cis-2-butene (di)", -119), ("2-methylpropene (di)", -118),
       ("trans-2-butene (di)", -115), ("2-methyl-2-butene (tri)", -112), ("2,3-dimethyl-2-butene (tetra)", -110)]
P2["bars"]["hydrog"] = {"title": "Heats of hydrogenation (Table 7.2)", "unit": "kJ/mol", "keyA": "ΔH°hydrog", "keyB": "",
    "rows": [[n, v, "", 0] for n, v in HYD],
    "text": "The more substituted the double bond, the less heat it gives off when hydrogenated, because it started out more stable. The figure computes all seven.", "note": "Table 7.2."}
P2["steps"]["add"] = {"title": "Electrophilic addition (Section 7.7)", "note": "Two steps: protonation, then addition of the anion.", "steps": [
    {"d": [M("C=C(C)C", "2-methylpropene"), "+ HBr →", M("CC(C)(C)Br", "2-bromo-2-methylpropane")], "t": "<b>The reaction</b>, studied by Christopher Ingold and others in the 1930s."},
    {"d": [M("C=C(C)C", "2-methylpropene"), "+ H–Br →", M("C[C+](C)C", "tert-butyl cation"), "+ Br⁻"], "t": "<b>Step 1 (slow).</b> The π electrons attack the H of HBr, forming a C–H σ bond and leaving a carbocation."},
    {"d": [M("C[C+](C)C", "carbocation"), "+ Br⁻ →", M("CC(C)(C)Br", "product")], "t": "<b>Step 2 (fast).</b> Bromide donates an electron pair to the carbocation."},
    {"d": ["two transition states, one intermediate; ΔG‡₁ > ΔG‡₂; ΔG° < 0"], "t": "<b>Energy diagram.</b> The intermediate lies above the alkene, but the overall reaction is exergonic."},
    {"d": ["HCl, HBr, HI (KI + H₃PO₄), H₂O (acid catalyst)"], "t": "<b>Scope</b>: hydrogen halides and, with a strong acid catalyst, water."},
    {"d": ["A + B → C", "A —(B, solvent)→ C", "biological: curved arrow for ATP → ADP"], "t": "<b>Writing reactions.</b> Reagents and conditions can go above the arrow; biological equations show only the main reactant and product, with coenzymes on a curved arrow."}]}
P2["steps"]["mark"] = {"title": "Markovnikov's rule (Section 7.8)", "note": "H goes to the carbon with fewer alkyl groups.", "steps": [
    {"d": [M("C=C(C)C", "2-methylpropene"), "+ HCl →", M("CC(C)(C)Cl", "only 2-chloro-2-methylpropane"), "not", M("CC(C)CCl", "1-chloro-2-methylpropane")], "t": "<b>Regiospecific:</b> only one of the two possible orientations occurs."},
    {"d": ["H → carbon with fewer alkyl groups", "X → carbon with more alkyl groups"], "t": "<b>Markovnikov's rule</b> (Vladimir Markovnikov, 1869). When both carbons are equally substituted, a mixture forms."},
    {"d": [M("C=C(C)C", "2-methylpropene"), "→", M("C[C+](C)C", "3° cation: formed"), "not", M("[CH2+]C(C)C", "1° cation")], "t": "<b>Restated:</b> the more substituted carbocation is the intermediate. The figure computes how much more stable it is."},
    {"d": [M("CCC1=CCCC1", "1-ethylcyclopentene"), "+ HCl →", M("CCC1(Cl)CCCC1", "1-chloro-1-ethylcyclopentane")], "t": "<b>Worked example: predict the product.</b> The H goes to ring C2 (one alkyl group), the Cl to C1 (two)."},
    {"d": [M("CCC(C)(Cl)CCC", "target: 3-chloro-3-methylhexane"), "from", M("CC=C(C)CCC", "3-methyl-2-hexene"), M("CCC(=C)CCC", "2-ethyl-1-pentene"), M("CCC(C)=CCC", "3-methyl-3-hexene")], "t": "<b>Worked example: work backward.</b> The carbon bearing Cl must have been one of the double-bond carbons: each alkene whose C=C includes that carbon is a candidate."}]}
P2["bank"]["mark"] = [
    ["Which is most stable?", ["2,3-dimethyl-2-butene", "2-methyl-2-butene", "propene", "ethylene"], 0, "Table 7.2."],
    ["Which releases the most heat on hydrogenation?", ["ethylene", "propene", "trans-2-butene", "2,3-dimethyl-2-butene"], 0, "Table 7.2: −136 kJ/mol."],
    ["Trans-2-butene is more stable than cis because:", ["the cis methyls crowd each other", "trans has more hyperconjugation", "cis has a ring", "trans has stronger σ bonds"], 0, "Section 7.6."],
    ["At equilibrium the 2-butenes are about:", ["76 : 24 trans : cis", "50 : 50", "24 : 76 trans : cis", "99 : 1"], 0, "Section 7.6."],
    ["Heats of hydrogenation measure:", ["ΔH°", "ΔG°", "ΔS°", "ΔG‡"], 0, "Section 7.6."],
    ["Hyperconjugation is overlap of the C=C π orbital with:", ["neighboring C–H σ bonds", "a lone pair", "another π bond", "a d orbital"], 0, "Section 7.6."],
    ["In HBr addition, the slow step is:", ["protonation of the alkene", "bromide attack", "both equally", "product release"], 0, "Section 7.7."],
    ["Adding water to an alkene needs:", ["a strong acid catalyst", "light", "a base", "a radical initiator"], 0, "Section 7.7."],
    ["HCl + 2-methylpropene gives:", ["2-chloro-2-methylpropane", "1-chloro-2-methylpropane", "a 50 : 50 mixture", "no reaction"], 0, "Section 7.8."],
    ["HCl + 1-ethylcyclopentene gives:", ["1-chloro-1-ethylcyclopentane", "1-chloro-2-ethylcyclopentane", "chloroethylcyclopentene", "ethylcyclopentane"], 0, "Worked example."],
    ["Markovnikov's rule restated: the intermediate is:", ["the more substituted carbocation", "the less substituted carbocation", "a radical", "a carbanion"], 0, "Section 7.8."],
    ["HBr + 2-pentene gives:", ["a mixture of 2- and 3-bromopentane", "only 2-bromopentane", "only 3-bromopentane", "1-bromopentane"], 0, "Each double-bond carbon of 2-pentene carries one alkyl group, so neither cation is favored."],
    ["A regiospecific reaction gives:", ["only one of two possible orientations", "one stereoisomer", "a racemate", "a rearranged product"], 0, "Section 7.8."]]

# ================================================================ page 3: 7.9-7.11 and Chemistry Matters
P3 = {"steps": {}, "bars": {}, "bank": {}}
P3["steps"]["cation"] = {"title": "Carbocation structure and stability (Section 7.9)", "note": "Tertiary > secondary > primary > methyl.", "steps": [
    {"d": [M("[CH3+]", "methyl cation")], "t": "<b>Planar, sp².</b> Three σ bonds at 120°; the six valence electrons are all in them, so the p orbital above and below the plane is empty."},
    {"d": ["R–Cl → R⁺ + Cl⁻ (gas phase)"], "t": "<b>Measuring stability.</b> The energy to dissociate an alkyl chloride into ions falls with substitution. In polar solvents the values are much lower, but the order is the same. The figure computes these four dissociations."},
    {"d": [M("[CH3+]", "methyl"), M("C[CH2+]", "primary"), M("C[CH+]C", "secondary"), M("C[C+](C)C", "tertiary")], "t": "<b>The order:</b> R₃C⁺ > R₂CH⁺ > RCH₂⁺ > CH₃⁺."},
    {"d": ["alkyl groups push electron density toward C⁺"], "t": "<b>Reason 1: inductive effect.</b> An alkyl group is larger and more polarizable than H, so its electrons shift toward the positive charge. On the charge maps, the cation carbon gets less blue as alkyl groups are added."},
    {"d": [M("C[CH2+]", "ethyl cation")], "t": "<b>Reason 2: hyperconjugation.</b> C–H bonds on the next carbon that lie roughly parallel to the empty p orbital donate into it. In CH₃CH₂⁺, two of the three C–H bonds are oriented well; the perpendicular one isn't."}]}
P3["steps"]["hammond"] = {"title": "The Hammond postulate (Section 7.10)", "note": "A transition state resembles the nearest stable species.", "steps": [
    {"d": ["ΔG° (stability) and ΔG‡ (rate) are different quantities"], "t": "<b>The puzzle.</b> Why should a more stable intermediate form faster? There is no simple equation, but there is an intuitive link: for two similar reactions, the curves usually don't cross."},
    {"d": ["endergonic step: TS close in energy to the product", "exergonic step: TS close in energy to the reactant"], "t": "<b>Hammond postulate.</b> The transition state is closer in energy, and so in structure, to the nearer species: products for an endergonic step, reactants for an exergonic one."},
    {"d": ["alkene + H⁺ → carbocation (endergonic)"], "t": "<b>Applied.</b> Protonation is endergonic, so its transition state looks like the carbocation; whatever stabilizes the cation stabilizes the transition state too."},
    {"d": ["3° TS lower → 3° cation forms faster → Markovnikov product"], "t": "<b>The result.</b> In the transition state one alkene carbon is nearly sp³ and the other carries much of the positive charge, stabilized by the same inductive and hyperconjugation effects."}]}
P3["steps"]["shift"] = {"title": "Carbocation rearrangements (Section 7.11)", "note": "A group moves to the next carbon with its electron pair, giving a more stable cation.", "steps": [
    {"d": ["a mechanism can be disproved, but never entirely proved"], "t": "<b>Evidence.</b> The best we can do is show that a mechanism fits all the known facts. F. C. Whitmore found a fact that the carbocation mechanism explains well: rearrangements."},
    {"d": [M("C=CC(C)C", "3-methyl-1-butene"), "+ HCl →", M("CC(Cl)C(C)C", "2-chloro-3-methylbutane"), "+", M("CCC(C)(C)Cl", "2-chloro-2-methylbutane")], "t": "<b>A surprising second product.</b> A one-step mechanism can't explain where the Cl ends up."},
    {"d": [M("C[CH+]C(C)C", "2° cation"), "→ :H⁻ shift →", M("CC[C+](C)C", "3° cation")], "t": "<b>Hydride shift.</b> A hydrogen with its electron pair (:H⁻) moves to the neighboring positive carbon, making a tertiary cation from a secondary one."},
    {"d": [M("C=CC(C)(C)C", "3,3-dimethyl-1-butene"), "→", M("C[CH+]C(C)(C)C", "2° cation"), "→ :CH₃⁻ shift →", M("CC(C)[C+](C)C", "3° cation")], "t": "<b>Alkyl shift.</b> With HCl this gives a 50 : 50 mixture of unrearranged 3-chloro-2,2-dimethylbutane and rearranged 2-chloro-2,3-dimethylbutane."},
    {"d": ["steroid biosynthesis: hydride shifts on the way to cholesterol"], "t": "<b>In biology.</b> Rearrangements are central in the pathways to steroids. In a large molecule, focus only on the part that changes."}]}
P3["steps"]["bio"] = {"title": "Bioprospecting (Chemistry Matters)", "note": "Natural products: small molecules not essential to the organism's growth.", "steps": [
    {"d": ["more than 300,000 secondary metabolites"], "t": "<b>Natural products</b> probably help an organism survive by repelling or attracting others: alkaloids such as morphine, antibiotics such as erythromycin and penicillin, immunosuppressants such as rapamycin."},
    {"d": ["rapamycin (sirolimus): a Streptomyces from a Rapa Nui (Easter Island) soil sample"], "t": "<b>Where they come from.</b> Bioprospectors dive, trek and sample soil. More than half of new drug candidates come directly or indirectly from natural products."},
    {"d": ["less than 1% of living organisms investigated"], "t": "<b>A race.</b> Rainforests are being destroyed, and species vanish before they are examined."}]}
P3["bank"]["cation"] = [
    ["A carbocation's carbon is:", ["sp², planar", "sp³, tetrahedral", "sp, linear", "sp³, pyramidal"], 0, "Section 7.9."],
    ["The empty orbital of a carbocation is:", ["a p orbital", "an sp² orbital", "an s orbital", "an sp³ orbital"], 0, "Section 7.9."],
    ["Which carbocation is most stable?", ["(CH₃)₃C⁺", "(CH₃)₂CH⁺", "CH₃CH₂⁺", "CH₃⁺"], 0, "Section 7.9."],
    ["Alkyl chlorides dissociate most easily when they are:", ["tertiary", "secondary", "primary", "methyl"], 0, "Section 7.9."],
    ["Alkyl groups stabilize a cation by:", ["induction and hyperconjugation", "resonance only", "hydrogen bonding", "steric crowding"], 0, "Section 7.9."],
    ["In CH₃CH₂⁺, how many C–H bonds lie well for hyperconjugation?", ["two", "one", "three", "five"], 0, "Section 7.9."],
    ["For an endergonic step, the transition state resembles the:", ["product", "reactant", "solvent", "catalyst"], 0, "Section 7.10."],
    ["For an exergonic step, the transition state resembles the:", ["reactant", "product", "intermediate after it", "catalyst"], 0, "Section 7.10."],
    ["Alkene protonation is:", ["endergonic", "exergonic", "thermoneutral", "a radical step"], 0, "Section 7.10."],
    ["A hydride shift moves:", ["H with its electron pair", "a proton", "a hydrogen atom", "a methyl group"], 0, "Section 7.11."],
    ["3-methyl-1-butene + HCl gives a rearranged product because:", ["a 2° cation shifts to a 3° cation", "a 3° cation shifts to a 2°", "Cl⁻ migrates", "a radical forms"], 0, "Section 7.11."],
    ["3,3-dimethyl-1-butene + HCl rearranges by:", ["a methyl shift", "a hydride shift", "an ethyl shift", "no shift"], 0, "Section 7.11."],
    ["Rearrangements support the carbocation mechanism because:", ["a one-step addition can't explain them", "they prove it", "they are rare", "they need light"], 0, "Section 7.11."],
    ["Rapamycin was first isolated from a soil sample from:", ["Rapa Nui (Easter Island)", "the Philippines", "Brazil", "Borneo"], 0, "Chemistry Matters."],
    ["About what share of living organisms have been investigated?", ["less than 1%", "about 10%", "about half", "nearly all"], 0, "Chemistry Matters."]]

for name, data in (("learn-7-1", P1), ("learn-7-6", P2), ("learn-7-9", P3)):
    d = os.path.join(HERE, name, "source"); os.makedirs(d, exist_ok=True)
    json.dump(data, open(os.path.join(d, "structures.json"), "w"), ensure_ascii=False)
    print(name, round(os.path.getsize(os.path.join(d, "structures.json")) / 1024), "KB")
