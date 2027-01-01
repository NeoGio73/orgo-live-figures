"""Structures and tool data for the three Chapter 11 section pages (RDKit).

Writes learn-11-sn2 (11.1-11.3), learn-11-sn1 (11.4-11.6) and learn-11-elim
(11.7-11.12) structures.json. Reactions, conditions, rates and yields are the
textbook's unless a note says an example was chosen only to show a rule.
Stereo SMILES were checked with RDKit's CIP labeler (R/S, E/Z) against the names.
Run: python3 learn_structures.py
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

S_BB = M("CC[C@H](C)Br", "(S)-2-bromobutane")
R_BOH = M("CC[C@@H](C)O", "(R)-2-butanol")
MEBR = M("CBr", "bromomethane")
MEOH = M("CO", "methanol")
TBUBR = M("CC(C)(C)Br", "2-bromo-2-methylpropane")
TBUOH = M("CC(C)(C)O", "2-methyl-2-propanol")
TBU_P = M("C[C+](C)C", "tert-butyl carbocation")
TBUCL = M("CC(C)(C)Cl", "2-chloro-2-methylpropane")

# ================================================================ page 1: 11.1-11.3
P1 = {"steps": {}, "rx": {}, "plan": {}, "bank": {}}
P1["steps"]["sn2"] = {"title": "Figure 11.4, step by step: the S<sub>N</sub>2 reaction", "note": "Drawn for (S)-2-bromobutane and hydroxide, as in Figure 11.4; formal charges circled.", "steps": [
    {"d": [M("[OH-]", "hydroxide"), "+", S_BB], "t": "<b>1. Backside approach.</b> The nucleophile's electron pair comes in on the side of the carbon opposite the bromine, 180° away from it."},
    {"d": ["[HO···C···Br]⁻ (transition state)"], "t": "<b>2. One step, one transition state.</b> The new C–O bond is partly formed while the old C–Br bond is partly broken; the negative charge is shared by both. The carbon and its three other groups are flat (Figure 11.5)."},
    {"d": [R_BOH, "+", M("[Br-]", "bromide")], "t": "<b>3. Inversion.</b> Bromide leaves with the C–Br electron pair; the three other groups have flipped like an umbrella in the wind. (S)-2-Bromobutane gives (R)-2-butanol."}]}
P1["rx"]["sn2"] = {"title": "S<sub>N</sub>2 reactions", "q": "What forms from", "note": "Reactions from Sections 11.1–11.3, Worked Example 11.1 and Figures 11.3 and 11.4.", "cases": [
    case("bromomethane + hydroxide", [MEBR, "+ HO⁻"], "water", [MEOH, PLUS, "Br⁻"], "Section 11.2: the reaction whose second-order kinetics led to the S<sub>N</sub>2 mechanism.", alt=["CH₃O⁻ + HBr"]),
    case("(S)-2-bromobutane + hydroxide", [S_BB, "+ HO⁻"], "", [R_BOH, PLUS, "Br⁻"], "Backside attack inverts the chirality center: S becomes R (Figure 11.4).", alt=["(S)-2-butanol"]),
    case("(R)-1-bromo-1-phenylethane + cyanide", [M("C[C@@H](Br)c1ccccc1", "(R)-1-bromo-1-phenylethane"), "+ NaCN"], "", [M("C[C@H](C#N)c1ccccc1", "(S)-2-phenylpropanenitrile")], "Worked Example 11.1: draw the R reactant, then change the configuration as –CN replaces –Br.", alt=["(R)-2-phenylpropanenitrile"]),
    case("1-phenyl-2-propyl tosylate + acetate", [M("C[C@H](OS(=O)(=O)c1ccc(C)cc1)Cc1ccccc1", "1-phenyl-2-propyl tosylate"), "+ CH₃CO₂⁻"], "", [M("C[C@@H](OC(C)=O)Cc1ccccc1", "1-phenyl-2-propyl acetate")], "Figure 11.3, step 2: the only step of the Walden cycle that breaks a bond to the chirality center, so the step where inversion happens.", alt=["retention"]),
    case("bromomethane + an acetylide", [MEBR, "+", M("[C-]#CCCC", "1-pentynide anion")], "", [M("CC#CCCC", "2-hexyne"), PLUS, "Br⁻"], "An acetylide anion is a carbon nucleophile: this alkylation (Section 9.8) is an S<sub>N</sub>2 reaction. The pentynide was chosen here to show the rule.", alt=["an alkene"]),
    case("1-bromobutane + azide", [M("CCCCBr", "1-bromobutane"), "+ N₃⁻"], "polar aprotic solvent (DMSO, DMF, CH₃CN)", [M("CCCCN=[N+]=[N-]", "1-azidobutane"), PLUS, "Br⁻"], "Polar aprotic solvents leave the anion unsolvated and reactive: 200,000 times faster in HMPA than in methanol (Section 11.3).", alt=["butane"]),
    case("propene oxide + HCl", [M("CC1CO1", "propene oxide"), "+ HCl"], "", [M("CC(O)CCl", "1-chloro-2-propanol")], "The strained epoxide is the exception among ethers: protonated, it is opened by backside attack at the less hindered primary carbon.", alt=["2-chloro-1-propanol"]),
    case("1-butanol + PBr₃", [M("CCCCO", "1-butanol"), "+ PBr₃"], "", [M("CCCCBr", "1-bromobutane")], "–OH is a poor leaving group; PBr₃ (or SOCl₂ for the chloride) first turns it into a good one, then bromide displaces it. 1-Butanol was chosen here to show the rule.", alt=["no reaction"])]}
P1["plan"]["sn2pick"] = {"title": "Will this S<sub>N</sub>2 work?", "q": "Which route makes", "intro": "Check the four variables of Section 11.3: an unhindered substrate, a good nucleophile, a good leaving group, and a polar aprotic solvent.",
    "note": "Section 11.3 and Worked Example 11.1. The targets and the ✗ routes were chosen here to show the rules.", "targets": [
    {"label": "1-azidobutane", "mol": M("CCCCN=[N+]=[N-]", "1-azidobutane"), "routes": [
        {"label": "1-bromobutane + NaN₃ in DMSO", "react": [M("CCCCBr", "1-bromobutane"), "+ NaN₃"], "cond": "DMSO", "prods": [M("CCCCN=[N+]=[N-]", "1-azidobutane")], "ok": True, "why": "Primary substrate, good leaving group, anion nucleophile, polar aprotic solvent: everything favors S<sub>N</sub>2."},
        {"label": "1-butanol + NaN₃", "react": [M("CCCCO", "1-butanol"), "+ NaN₃"], "cond": "DMSO", "prods": ["no reaction"], "ok": False, "why": "HO⁻ is a poor leaving group: alcohols don't undergo S<sub>N</sub>2 until –OH is made into a better one (tosylate, or PBr₃)."}]},
    {"label": "(S)-2-phenylpropanenitrile", "mol": M("C[C@H](C#N)c1ccccc1", "(S)-2-phenylpropanenitrile"), "routes": [
        {"label": "(R)-1-bromo-1-phenylethane + NaCN", "react": [M("C[C@@H](Br)c1ccccc1", "(R)-1-bromo-1-phenylethane"), "+ NaCN"], "cond": "", "prods": [M("C[C@H](C#N)c1ccccc1", "(S)-2-phenylpropanenitrile")], "ok": True, "why": "Inversion turns R into S."},
        {"label": "(S)-1-bromo-1-phenylethane + NaCN", "react": [M("C[C@H](Br)c1ccccc1", "(S)-1-bromo-1-phenylethane"), "+ NaCN"], "cond": "", "prods": [M("C[C@@H](C#N)c1ccccc1", "(R)-2-phenylpropanenitrile")], "ok": False, "why": "S<sub>N</sub>2 inverts: the S bromide gives the R nitrile."}]},
    {"label": "a nitrile from 1-butanol", "mol": M("CCCCC#N", "pentanenitrile"), "routes": [
        {"label": "1-butanol → TsCl, pyridine; then NaCN", "react": [M("CCCCO", "1-butanol"), "→ TsCl, pyridine →", M("CCCCOS(=O)(=O)c1ccc(C)cc1", "butyl tosylate"), "+ NaCN"], "cond": "", "prods": [M("CCCCC#N", "pentanenitrile")], "ok": True, "why": "Tosylate is a good leaving group on a primary carbon: a clean S<sub>N</sub>2."},
        {"label": "1-butanol + NaCN", "react": [M("CCCCO", "1-butanol"), "+ NaCN"], "cond": "", "prods": ["no reaction"], "ok": False, "why": "HO⁻ is a poor leaving group; convert the alcohol to a tosylate or halide first."},
        {"label": "2-bromobutane + NaCN", "react": [M("CCC(C)Br", "2-bromobutane"), "+ NaCN"], "cond": "", "prods": [M("CCC(C)C#N", "2-methylbutanenitrile")], "ok": False, "why": "The cyanide ends up on C2: the wrong carbon skeleton, and a slower secondary substitution."}]}]}
P1["bank"]["sn2"] = [
    ["An S<sub>N</sub>2 reaction's rate depends on:", ["both the substrate and the nucleophile", "only the substrate", "only the nucleophile", "neither"], 0, "Second order: rate = k[RX][Nu]."],
    ["S<sub>N</sub>2 reactions occur with:", ["inversion of configuration", "retention", "racemization", "no change at the carbon"], 0, "Backside attack (Figure 11.4)."],
    ["The S<sub>N</sub>2 transition state has the carbon and its three other groups:", ["in a plane", "in a tetrahedron", "in a line", "at 90°"], 0, "Figure 11.5."],
    ["Fastest S<sub>N</sub>2 substrate:", ["CH₃Br", "(CH₃)₃CBr", "(CH₃)₂CHBr", "(CH₃)₃CCH₂Br"], 0, "Methyl > 1° > 2° > neopentyl > 3°."],
    ["Neopentyl halides react slowly by S<sub>N</sub>2 because:", ["branching one carbon away still blocks backside attack", "they are tertiary", "they have no leaving group", "they form carbocations"], 0, "Section 11.3."],
    ["Most reactive nucleophile toward CH₃Br in Table 11.1:", ["HS⁻ (125,000)", "H₂O (1)", "Cl⁻ (1,000)", "acetate (500)"], 0, "Table 11.1 (cyanide ties at 125,000)."],
    ["Down a column of the periodic table, nucleophilicity usually:", ["increases (I⁻ > Br⁻ > Cl⁻)", "decreases", "stays the same", "drops to zero"], 0, "Section 11.3."],
    ["Best leaving group:", ["TsO⁻", "HO⁻", "F⁻", "H₂N⁻"], 0, "Weak bases are good leaving groups."],
    ["Alcohols don't undergo S<sub>N</sub>2 directly because:", ["HO⁻ is a poor leaving group", "they are too hindered", "they have no lone pairs", "they are acids"], 0, "Make a tosylate, or use PBr₃ or SOCl₂."],
    ["Which solvent speeds an S<sub>N</sub>2 reaction of an anion most?", ["DMSO", "methanol", "water", "ethanol"], 0, "Polar aprotic solvents don't cage the anion."],
    ["Vinylic and aryl halides don't react by S<sub>N</sub>2 because:", ["the backside of the carbon is blocked", "they are too reactive", "they are ionic", "they have no halogen"], 0, "Section 11.3."],
    ["Protic solvents slow S<sub>N</sub>2 reactions mainly by:", ["lowering the nucleophile's ground-state energy", "raising the transition state", "breaking the C–X bond", "forming carbocations"], 0, "Figure 11.8d."]]

# ================================================================ page 2: 11.4-11.6
P2 = {"steps": {}, "rx": {}, "plan": {}, "bank": {}}
P2["steps"]["sn1"] = {"title": "Figure 11.9, step by step: the S<sub>N</sub>1 reaction", "note": "Drawn for 2-bromo-2-methylpropane and water, as in Figure 11.9; formal charges circled.", "steps": [
    {"d": [TBUBR, "→", TBU_P, "+", M("[Br-]", "bromide")], "t": "<b>1. Dissociation (rate-limiting).</b> The C–Br bond breaks by itself, and bromide leaves with the electron pair. This slow step involves one molecule: first-order kinetics, rate = k[RX]."},
    {"d": [TBU_P, "+ H₂O →", M("CC(C)(C)[OH2+]", "protonated alcohol")], "t": "<b>2. Nucleophile adds (fast).</b> Water's lone pair bonds to the flat, empty-orbital carbocation, from either face."},
    {"d": [M("CC(C)(C)[OH2+]", "protonated alcohol"), "+ H₂O →", TBUOH, "+", M("[OH3+]", "hydronium")], "t": "<b>3. Proton transfer (fast).</b> A second water removes H⁺: the neutral alcohol."}]}
P2["steps"]["alcohol"] = {"title": "Figure 11.14, step by step: a tertiary alcohol + HBr", "note": "Drawn for 2-methyl-2-propanol; formal charges circled.", "steps": [
    {"d": [TBUOH, "+ HBr →", M("CC(C)(C)[OH2+]", "protonated alcohol"), "+", M("[Br-]", "bromide")], "t": "<b>1. Protonation.</b> The acid turns –OH, a poor leaving group, into –OH₂⁺."},
    {"d": [M("CC(C)(C)[OH2+]", "protonated alcohol"), "→", TBU_P, "+ H₂O"], "t": "<b>2. Neutral water leaves</b> (rate-limiting), giving the tertiary carbocation."},
    {"d": [TBU_P, "+", M("[Br-]", "bromide"), "→", TBUBR], "t": "<b>3. Bromide adds</b> to the carbocation. The rate is the same for HCl, HBr and HI: the nucleophile isn't in the slow step."}]}
P2["rx"]["sn1"] = {"title": "S<sub>N</sub>1 reactions", "q": "What forms from", "note": "Reactions and percentages from Sections 11.4–11.6, Worked Example 11.3 and Figures 11.9, 11.14, 11.16 and 11.17.", "cases": [
    case("2-bromo-2-methylpropane + water", [TBUBR, "+ H₂O"], "", [TBUOH, PLUS, "HBr"], "More than a million times faster than CH₃Br with water: a tertiary carbocation forms in the slow step.", alt=["2-methylpropane"]),
    case("(R)-6-chloro-2,6-dimethyloctane + water", [M("CC[C@@](C)(Cl)CCCC(C)C", "(R)-6-chloro-2,6-dimethyloctane"), "+ H₂O"], "ethanol", [M("CC[C@](C)(O)CCCC(C)C", "(S)-alcohol, 60%"), PLUS, M("CC[C@@](C)(O)CCCC(C)C", "(R)-alcohol, 40%")], "About 80% racemized and 20% inverted: ion pairs shield one face before the ions drift apart (Figure 11.12).", alt=["only the S alcohol"]),
    case("2-methyl-2-propanol + HBr", [TBUOH, "+ HBr"], "", [TBUBR, PLUS, "H₂O"], "Water is the leaving group after protonation; this works well only for tertiary alcohols.", alt=["no reaction"]),
    case("2-chloro-2-methylpropane + ethanol", [TBUCL, "+ CH₃CH₂OH"], "ethanol as the solvent", [M("CCOC(C)(C)C", "tert-butyl ethyl ether"), PLUS, "HCl"], "The solvent is the nucleophile. Going from ethanol to water speeds the rate-limiting ionization 100,000 times (Section 11.5).", alt=["no reaction"]),
    case("1-chloro-1-phenylpropane + acetate", [M("CCC(Cl)c1ccccc1", "1-chloro-1-phenylpropane"), "+ NaOAc"], "acetic acid, water", [M("CCC(OC(C)=O)c1ccccc1", "1-phenylpropyl acetate")], "Worked Example 11.3a: a secondary benzylic substrate, a weakly basic nucleophile, a protic solvent: S<sub>N</sub>1.", alt=["S<sub>N</sub>2 only"]),
    case("(3-bromopropyl)benzene + methoxide", [M("BrCCCc1ccccc1", "(3-bromopropyl)benzene"), "+ NaOCH₃"], "DMF", [M("COCCCc1ccccc1", "(3-methoxypropyl)benzene")], "Worked Example 11.3b, the contrast: a primary substrate, a good nucleophile, a polar aprotic solvent: S<sub>N</sub>2.", alt=["S<sub>N</sub>1"]),
    case("norepinephrine + SAM", [M("NC[C@H](O)c1ccc(O)c(O)c1", "norepinephrine"), "+ S-adenosylmethionine"], "enzyme", [M("CNC[C@H](O)c1ccc(O)c(O)c1", "epinephrine (adrenaline)"), PLUS, "S-adenosylhomocysteine"], "Figure 11.17: a biological S<sub>N</sub>2 methylation. SAM is the cell's version of CH₃Cl.", alt=["a carbocation"])]}
P2["plan"]["mech"] = {"title": "S<sub>N</sub>1 or S<sub>N</sub>2?", "q": "Which mechanism for", "intro": "Look at the substrate, the leaving group, the nucleophile and the solvent (Worked Example 11.3). S<sub>N</sub>1: tertiary, allylic or benzylic substrates, nonbasic nucleophiles, protic solvents. S<sub>N</sub>2: methyl and primary substrates, good nucleophiles, polar aprotic solvents.",
    "note": "Worked Example 11.3 and Sections 11.4–11.5. The third target was chosen here to show the rules.", "targets": [
    {"label": "1-chloro-1-phenylpropane, NaOAc, acetic acid and water", "mol": M("CCC(OC(C)=O)c1ccccc1", "1-phenylpropyl acetate"), "routes": [
        {"label": "S<sub>N</sub>1", "react": [M("CCC(Cl)c1ccccc1", "1-chloro-1-phenylpropane")], "cond": "acetate, protic solvent", "prods": ["benzylic carbocation, then acetate"], "ok": True, "why": "Secondary and benzylic, weakly basic nucleophile, protic solvent."},
        {"label": "S<sub>N</sub>2", "react": [M("CCC(Cl)c1ccccc1", "1-chloro-1-phenylpropane")], "cond": "acetate, protic solvent", "prods": ["backside attack"], "ok": False, "why": "A secondary carbon with a weak nucleophile in a protic solvent favors the carbocation path."}]},
    {"label": "(3-bromopropyl)benzene, NaOCH₃, DMF", "mol": M("COCCCc1ccccc1", "(3-methoxypropyl)benzene"), "routes": [
        {"label": "S<sub>N</sub>2", "react": [M("BrCCCc1ccccc1", "(3-bromopropyl)benzene")], "cond": "CH₃O⁻, DMF", "prods": ["backside attack"], "ok": True, "why": "Primary, good nucleophile, polar aprotic solvent."},
        {"label": "S<sub>N</sub>1", "react": [M("BrCCCc1ccccc1", "(3-bromopropyl)benzene")], "cond": "CH₃O⁻, DMF", "prods": ["primary carbocation"], "ok": False, "why": "Primary carbocations are too unstable, and the ring is too far away to help."}]},
    {"label": "2-bromo-2-methylpropane in water", "mol": TBUOH, "routes": [
        {"label": "S<sub>N</sub>1", "react": [TBUBR], "cond": "water", "prods": ["tert-butyl carbocation, then water"], "ok": True, "why": "Tertiary: a stable carbocation, a neutral nucleophile, a polar protic solvent."},
        {"label": "S<sub>N</sub>2", "react": [TBUBR], "cond": "water", "prods": ["backside attack"], "ok": False, "why": "The tertiary carbon is too hindered for backside attack."}]}]}
P2["bank"]["sn1"] = [
    ["The S<sub>N</sub>1 rate law is:", ["rate = k[RX]", "rate = k[RX][Nu]", "rate = k[Nu]", "rate = k"], 0, "First order: the nucleophile isn't in the slow step."],
    ["The rate-limiting step of an S<sub>N</sub>1 reaction is:", ["dissociation to a carbocation", "nucleophile addition", "proton transfer", "backside attack"], 0, "Figure 11.10."],
    ["An enantiomerically pure substrate reacting by S<sub>N</sub>1 gives:", ["mostly racemic product, often with a little extra inversion", "pure inversion", "pure retention", "no product"], 0, "Ion pairs (Figure 11.12)."],
    ["S<sub>N</sub>1 reactivity order:", ["3° > 2° > 1° > methyl", "methyl > 1° > 2° > 3°", "1° > 2° > 3°", "all the same"], 0, "Carbocation stability."],
    ["A primary allylic carbocation is about as stable as:", ["a secondary alkyl carbocation", "a methyl cation", "a tertiary alkyl carbocation", "a carbanion"], 0, "Resonance (Figure 11.13)."],
    ["The benzyl cation has how many resonance forms?", ["five", "two", "one", "three"], 0, "Figure 11.13."],
    ["Changing HCl to HI in the reaction of 2-methyl-2-propanol:", ["doesn't change the rate", "speeds it up a lot", "stops it", "makes it S<sub>N</sub>2"], 0, "The nucleophile isn't in the rate-limiting step."],
    ["2-Chloro-2-methylpropane reacts how much faster in water than in ethanol?", ["100,000 times", "10 times", "2 times", "the same"], 0, "Section 11.5."],
    ["Protic solvents favor S<sub>N</sub>1 because they:", ["stabilize the carbocation-like transition state", "cage the nucleophile", "are bases", "remove the leaving group"], 0, "Solvation, Figure 11.15."],
    ["In biological substitutions, the usual leaving group is:", ["diphosphate (PPᵢ)", "bromide", "hydroxide", "fluoride"], 0, "Section 11.6."],
    ["S-Adenosylmethionine is the biological equivalent of:", ["CH₃Cl", "HCl", "CH₃OH", "Cl₂"], 0, "It transfers –CH₃ by S<sub>N</sub>2."],
    ["Geraniol biosynthesis involves:", ["two S<sub>N</sub>1 reactions", "two S<sub>N</sub>2 reactions", "an E2 reaction", "no substitution"], 0, "Figure 11.16."]]

# ================================================================ page 3: 11.7-11.12
P3 = {"steps": {}, "rx": {}, "plan": {}, "bank": {}}
P3["steps"]["e2"] = {"title": "Figure 11.18, step by step: the E2 reaction", "note": "Drawn for 2-bromopropane and ethoxide (the computed path in the figure); formal charges circled.", "steps": [
    {"d": [M("CC[O-]", "ethoxide"), "+", M("CC(C)Br", "2-bromopropane")], "t": "<b>1. Anti periplanar.</b> The base approaches an H on the carbon next to the C–Br carbon; that H and the Br are on opposite sides, in one plane."},
    {"d": ["[CH₃CH₂O···H···C⋯C···Br]⁻ (transition state; the C⋯C π bond only partly formed)"], "t": "<b>2. One step.</b> The base takes the proton, the C–H electrons swing in to make the C=C π bond, and the C–Br bond breaks, all at once."},
    {"d": [M("C=CC", "propene"), "+ CH₃CH₂OH +", M("[Br-]", "bromide")], "t": "<b>3. Products.</b> An alkene, the protonated base and the halide ion. Rate = k[RX][Base]: second order, like S<sub>N</sub>2."}]}
P3["steps"]["e1"] = {"title": "Figure 11.22, step by step: the E1 reaction", "note": "Drawn for 2-chloro-2-methylpropane, as in Figure 11.22; formal charges circled.", "steps": [
    {"d": [TBUCL, "→", TBU_P, "+", M("[Cl-]", "chloride")], "t": "<b>1. Dissociation (slow).</b> The same first step as S<sub>N</sub>1: a carbocation forms, and the rate is first order."},
    {"d": [TBU_P, "+ H₂O →", M("C=C(C)C", "2-methylpropene"), "+", M("[OH3+]", "hydronium")], "t": "<b>2. Loss of H⁺ (fast).</b> A neighboring C–H gives its electrons to the empty orbital: the C=C bond. No isotope effect: the C–H bond breaks after the slow step."}]}
P3["rx"]["elim"] = {"title": "Elimination reactions", "q": "What forms from", "note": "Reactions and percentages from Sections 11.7–11.12, Worked Examples 11.4–11.6 and Figures 11.21 and 11.23.", "cases": [
    case("2-bromobutane + ethoxide", [M("CCC(C)Br", "2-bromobutane"), "+ NaOEt"], "ethanol", [M("CC=CC", "2-butene, 81%"), PLUS, M("C=CCC", "1-butene, 19%")], "Zaitsev's rule: the more substituted alkene is the major product.", alt=["only 1-butene"]),
    case("2-bromo-2-methylbutane + ethoxide", [M("CCC(C)(C)Br", "2-bromo-2-methylbutane"), "+ NaOEt"], "ethanol", [M("CC=C(C)C", "2-methyl-2-butene, 70%"), PLUS, M("C=C(C)CC", "2-methyl-1-butene, 30%")], "The trisubstituted alkene wins over the disubstituted one.", alt=["only 2-methyl-1-butene"]),
    case("1-chloro-1-methylcyclohexane + KOH", [M("CC1(Cl)CCCCC1", "1-chloro-1-methylcyclohexane"), "+ KOH"], "ethanol", [M("CC1=CCCCC1", "1-methylcyclohexene (major)"), PLUS, M("C=C1CCCCC1", "methylenecyclohexane (minor)")], "Worked Example 11.4: remove HCl every way possible; the most substituted alkene is major.", alt=["cyclohexene"]),
    case("meso-1,2-dibromo-1,2-diphenylethane + KOH", [M("Br[C@@H](c1ccccc1)[C@H](Br)c1ccccc1", "meso-1,2-dibromo-1,2-diphenylethane"), "+ KOH"], "ethanol", [M("Br/C(c1ccccc1)=C/c1ccccc1", "(E)-1-bromo-1,2-diphenylethylene")], "Anti periplanar elimination gives only the E alkene; the Z isomer would need syn geometry.", alt=["the Z alkene"]),
    case("(1S,2S)-1,2-dibromo-1,2-diphenylethane + base", [M("Br[C@@H](c1ccccc1)[C@@H](Br)c1ccccc1", "(1S,2S)-1,2-dibromo-1,2-diphenylethane"), "+ base"], "", [M("Br/C(c1ccccc1)=C\\c1ccccc1", "(Z)-1-bromo-1,2-diphenylethylene")], "Worked Example 11.5: line up H and Br anti, eliminate, and keep the other groups where they are.", alt=["the E alkene"]),
    case("neomenthyl chloride + ethoxide", [M("CC(C)[C@@H]1CC[C@@H](C)C[C@@H]1Cl", "neomenthyl chloride"), "+ NaOEt"], "ethanol (fast)", [M("CC(C)C1=CCC(C)CC1", "1-menthene (major; the 3-menthene of Section 11.10)")], "Cl is already axial in the stable chair, with a trans-diaxial H on each neighboring carbon; the H on the isopropyl-bearing carbon is lost, giving the more substituted alkene (Zaitsev), 200 times faster than menthyl chloride.", alt=["no reaction"]),
    case("menthyl chloride + ethoxide", [M("CC(C)[C@@H]1CC[C@@H](C)C[C@H]1Cl", "menthyl chloride"), "+ NaOEt"], "ethanol (slow)", [M("CC(C)C1C=CC(C)CC1", "2-menthene, 100%")], "Menthyl chloride must first ring-flip so that all three groups are axial; only one H is then trans-diaxial: the non-Zaitsev 2-menthene (Figure 11.21b).", alt=["1-menthene"]),
    case("2-chloro-2-methylpropane, 80% aqueous ethanol, 65 °C", [TBUCL], "80% aqueous ethanol, 65 °C", [TBUOH, "(S<sub>N</sub>1, 64%)", PLUS, M("C=C(C)C", "2-methylpropene"), "(E1, 36%)"], "S<sub>N</sub>1 and E1 share the carbocation, so they happen together.", alt=["only the alkene"]),
    case("chlorocyclopentane + methoxide", [M("ClC1CCCC1", "chlorocyclopentane"), "+ NaOCH₃"], "methanol", [M("C1=CCCC1", "cyclopentene")], "Worked Example 11.6a: a secondary substrate with a strong base: E2.", alt=["methoxycyclopentane"]),
    case("(1-bromoethyl)benzene, aqueous formic acid", [M("CC(Br)c1ccccc1", "(1-bromoethyl)benzene")], "HCO₂H, H₂O", [M("CC(OC=O)c1ccccc1", "1-phenylethyl formate (S<sub>N</sub>1)"), PLUS, M("C=Cc1ccccc1", "styrene (E1)")], "Worked Example 11.6b: secondary benzylic in a protic solvent with no strong base: S<sub>N</sub>1 with some E1.", alt=["only E2"])]}
P3["plan"]["which"] = {"title": "Which reaction: S<sub>N</sub>1, S<sub>N</sub>2, E1, E1cB or E2?", "q": "Which mechanism makes", "intro": "The summary in Section 11.12: primary halides give S<sub>N</sub>2 with good nucleophiles and E2 with strong hindered bases; secondary halides give E2 with strong bases; tertiary halides give E2 with base, and S<sub>N</sub>1 + E1 under neutral conditions.",
    "note": "Section 11.12 and Worked Example 11.6. The third target was chosen here to show the rules.", "targets": [
    {"label": "cyclopentene, from chlorocyclopentane + NaOCH₃ in methanol", "mol": M("C1=CCCC1", "cyclopentene"), "routes": [
        {"label": "E2 → cyclopentene", "react": [M("ClC1CCCC1", "chlorocyclopentane")], "cond": "CH₃O⁻, CH₃OH", "prods": [M("C1=CCCC1", "cyclopentene")], "ok": True, "why": "Secondary, strong base, protic solvent: E2 predominates."},
        {"label": "S<sub>N</sub>1 → methyl ether", "react": [M("ClC1CCCC1", "chlorocyclopentane")], "cond": "CH₃O⁻, CH₃OH", "prods": [M("COC1CCCC1", "methoxycyclopentane")], "ok": False, "why": "A nonallylic secondary carbocation isn't stable enough, and a strong base is present."}]},
    {"label": "1-phenylethyl formate, from (1-bromoethyl)benzene in aqueous formic acid", "mol": M("CC(OC=O)c1ccccc1", "1-phenylethyl formate"), "routes": [
        {"label": "S<sub>N</sub>1 (+ some E1)", "react": [M("CC(Br)c1ccccc1", "(1-bromoethyl)benzene")], "cond": "HCO₂H, H₂O", "prods": [M("CC(OC=O)c1ccccc1", "formate ester"), PLUS, M("C=Cc1ccccc1", "styrene")], "ok": True, "why": "Secondary benzylic, protic, no strong base."},
        {"label": "E2 only", "react": [M("CC(Br)c1ccccc1", "(1-bromoethyl)benzene")], "cond": "HCO₂H, H₂O", "prods": [M("C=Cc1ccccc1", "styrene")], "ok": False, "why": "E2 needs a strong base; formic acid and water aren't."}]},
    {"label": "2-methylpropene, from 2-bromo-2-methylpropane + NaOEt in ethanol", "mol": M("C=C(C)C", "2-methylpropene"), "routes": [
        {"label": "E2 → 2-methylpropene", "react": [TBUBR], "cond": "EtO⁻, ethanol", "prods": [M("C=C(C)C", "2-methylpropene")], "ok": True, "why": "Tertiary with a strong base: E2."},
        {"label": "S<sub>N</sub>2 → ether", "react": [TBUBR], "cond": "EtO⁻, ethanol", "prods": [M("CCOC(C)(C)C", "tert-butyl ethyl ether")], "ok": False, "why": "No backside attack at a tertiary carbon."}]}]}
P3["bank"]["elim"] = [
    ["Zaitsev's rule predicts the major alkene is the:", ["more highly substituted one", "less substituted one", "cis one", "terminal one"], 0, "Section 11.7."],
    ["2-Bromobutane + NaOEt gives 2-butene in:", ["81%", "19%", "50%", "100%"], 0, "Section 11.7."],
    ["The E2 rate law is:", ["rate = k[RX][Base]", "rate = k[RX]", "rate = k[Base]", "rate = k"], 0, "One step, two molecules."],
    ["1-Bromo-2-phenylethane eliminates how much faster than its C–D analog?", ["7.11 times", "1.0 times", "200 times", "100,000 times"], 0, "The deuterium isotope effect (Section 11.8)."],
    ["The isotope effect shows that in E2 the C–H bond breaks:", ["in the rate-limiting step", "after the slow step", "before the base arrives", "never"], 0, "Section 11.8."],
    ["E2 eliminations usually need the H and the leaving group:", ["anti periplanar", "syn periplanar", "at 90°", "on the same carbon"], 0, "Figure 11.19."],
    ["meso-1,2-Dibromo-1,2-diphenylethane + base gives:", ["only the E alkene", "only the Z alkene", "a 1:1 mixture", "no alkene"], 0, "Anti periplanar."],
    ["In a cyclohexane, E2 needs the H and the leaving group to be:", ["trans-diaxial", "both equatorial", "cis", "one axial, one equatorial"], 0, "Figure 11.20."],
    ["Neomenthyl chloride reacts with ethoxide how much faster than menthyl chloride?", ["200 times", "7 times", "2 times", "the same"], 0, "Section 11.9."],
    ["E1 reactions show:", ["no deuterium isotope effect", "a large isotope effect", "second-order kinetics", "anti periplanar geometry"], 0, "C–H breaks after the slow step."],
    ["E1cB goes through:", ["a carbanion", "a carbocation", "a radical", "a single transition state"], 0, "Section 11.10."],
    ["E1cB is common when the leaving group is:", ["–OH two carbons from a C=O", "–Br on a tertiary carbon", "–I on a methyl", "a tosylate on a primary carbon"], 0, "Section 11.10."],
    ["A tertiary halide in pure water or ethanol, no base:", ["S<sub>N</sub>1 + E1", "S<sub>N</sub>2", "E2 only", "no reaction"], 0, "Section 11.12."],
    ["A primary halide with a strong, hindered base:", ["E2", "S<sub>N</sub>1", "E1", "no reaction"], 0, "Section 11.12."]]

OUT = {"learn-11-sn2": P1, "learn-11-sn1": P2, "learn-11-elim": P3}
for name, data in OUT.items():
    d = os.path.join(HERE, name, "source"); os.makedirs(d, exist_ok=True)
    json.dump(data, open(os.path.join(d, "structures.json"), "w"), ensure_ascii=False)
    print(name, "ok", len(json.dumps(data)) // 1024, "KB")
