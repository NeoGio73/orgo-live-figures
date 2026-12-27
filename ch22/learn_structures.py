"""Structures and tool data for the three Chapter 22 section pages (RDKit).

Writes learn-22-enols (22.1-22.4), learn-22-enolates (22.5-22.6) and
learn-22-alkylation (22.7 and Chemistry Matters) structures.json.
Reactions, conditions, yields and pKa values are the textbook's unless a note
says an example was chosen only to show a rule. Run: python3 learn_structures.py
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

ACE = M("CC(C)=O", "acetone")
ENOL = M("C=C(C)O", "enol")
ENOLATE_C = M("[CH2-]C(C)=O", "enolate (charge on C)")
ENOLATE_O = M("C=C(C)[O-]", "enolate (charge on O)")
CHX = M("O=C1CCCCC1", "cyclohexanone")
MCHX = M("CC1CCCCC1=O", "2-methylcyclohexanone")
DEM = M("CCOC(=O)CC(=O)OCC", "diethyl malonate")
EAA = M("CCOC(=O)CC(C)=O", "ethyl acetoacetate")

# ================================================================ page 1: 22.1-22.4
P1 = {"steps": {}, "rx": {}, "bank": {}}
P1["steps"]["enol"] = {"title": "Figure 22.2, step by step: making the enol", "note": "Drawn for acetone; formal charges circled.", "steps": [
    {"d": [ACE, "+ H⁺ →", M("CC(C)=[OH+]", "protonated acetone")], "t": "<b>(a) Acid, step 1.</b> The carbonyl oxygen is protonated, giving a cation."},
    {"d": [M("CC(C)=[OH+]", "protonated acetone"), "→", ENOL, "+ H⁺"], "t": "<b>(a) Acid, step 2.</b> The cation loses H⁺ from the α carbon, much as a carbocation loses H⁺ in an E1 reaction, giving the neutral enol."},
    {"d": [ACE, "+ OH⁻ →", ENOLATE_C, "↔", ENOLATE_O], "t": "<b>(b) Base, step 1.</b> Base removes an α hydrogen. The anion, an <i>enolate ion</i>, is stabilized by resonance: the charge is shared by the α carbon and the oxygen."},
    {"d": [ENOLATE_O, "+ H₂O →", ENOL, "+ OH⁻"], "t": "<b>(b) Base, step 2.</b> Protonation on oxygen gives the enol. (Protonation on carbon just gives back the ketone.)"}]}
P1["steps"]["brom"] = {"title": "Figure 22.4, step by step: acid-catalyzed bromination of acetone", "note": "Formal charges circled.", "steps": [
    {"d": [ACE, "+ H⁺ →", M("CC(C)=[OH+]", "protonated acetone")], "t": "<b>1. Protonation</b> of the carbonyl oxygen by the acid catalyst."},
    {"d": [M("CC(C)=[OH+]", "protonated acetone"), "→", ENOL, "+ H⁺"], "t": "<b>2. Enol formation:</b> loss of an α hydrogen. This is the slow step: the rate is <i>k</i>[ketone][H⁺], with no halogen in the rate law."},
    {"d": [ENOL, "+ Br₂ →", M("CC(=[OH+])CBr", "cation"), "+ Br⁻"], "t": "<b>3. Attack on bromine.</b> The electron-rich C=C of the enol, made more so by the oxygen's lone pair, attacks Br₂ at the α carbon."},
    {"d": [M("CC(=[OH+])CBr", "cation"), "→", M("CC(=O)CBr", "bromoacetone"), "+ H⁺"], "t": "<b>4. Loss of the –OH proton</b> gives the α-bromo ketone. An alkene's cation would add the nucleophile instead; the enol's cation loses H⁺."}]}
P1["rx"]["halo"] = {"title": "α Halogenation and the HVZ reaction", "q": "What forms from", "note": "Reactions and yields from Sections 22.3 and 22.4. The deuterium exchange is drawn for cyclohexanone; the textbook states it as a general reaction.", "cases": [
    case("acetophenone + Br₂", [M("CC(=O)c1ccccc1", "acetophenone")], "Br₂, acetic acid", [M("BrCC(=O)c1ccccc1", "α-bromoacetophenone"), PLUS, "HBr"], "Acid-catalyzed α bromination through the enol (72%).", alt=["p-bromoacetophenone"]),
    case("2-methylcyclohexanone + Br₂", [MCHX], "Br₂, acetic acid", [M("CC1(Br)CCCCC1=O", "2-bromo-2-methylcyclohexanone")], "Bromination occurs mainly at the more substituted α position, because the more substituted enol is favored.", alt=["6-bromo-2-methylcyclohexanone"]),
    case("2-bromo-2-methylcyclohexanone + pyridine", [M("CC1(Br)CCCCC1=O", "2-bromo-2-methylcyclohexanone")], "pyridine, heat", [M("CC1=CCCCC1=O", "2-methyl-2-cyclohexenone")], "E2 elimination of HBr gives the α,β-unsaturated ketone (63%): a way to put in a C=C.", alt=["2-methylcyclohexanone"]),
    case("cyclohexanone + D₃O⁺", [CHX], "D₃O⁺ (excess)", [M("[2H]C1([2H])CCCC([2H])([2H])C1=O", "2,2,6,6-tetradeuteriocyclohexanone")], "All four α hydrogens exchange for deuterium, at the same rate as halogenation: a common intermediate, the enol.", alt=["cyclohexanol-d"]),
    case("heptanoic acid (HVZ)", [M("CCCCCCC(=O)O", "heptanoic acid")], "1. Br₂, PBr₃  2. H₂O", [M("CCCCCC(Br)C(=O)O", "2-bromoheptanoic acid")], "Hell–Volhard–Zelinskii: acids don't enolize enough for Br₂ alone, so PBr₃ first makes the acid bromide, whose enol is brominated (90%).", alt=["7-bromoheptanoic acid"], drill="heptanoic acid")]}
P1["steps"]["hvz"] = {"title": "The HVZ reaction, step by step", "note": "Drawn for heptanoic acid (Section 22.4).", "steps": [
    {"d": [M("CCCCCCC(=O)O", "heptanoic acid"), "+ PBr₃ →", M("CCCCCCC(=O)Br", "heptanoyl bromide"), "+ HBr"], "t": "<b>1.</b> PBr₃ turns the acid into an acid bromide."},
    {"d": [M("CCCCCCC(=O)Br", "heptanoyl bromide"), "⇌", M("CCCCCC=C(O)Br", "acid bromide enol")], "t": "<b>2.</b> HBr catalyzes enolization of the acid bromide, which enolizes far more than the acid does."},
    {"d": [M("CCCCCC=C(O)Br", "acid bromide enol"), "+ Br₂ →", M("CCCCCC(Br)C(=O)Br", "α-bromo acid bromide"), "+ HBr"], "t": "<b>3.</b> An α-substitution reaction of the enol with Br₂."},
    {"d": [M("CCCCCC(Br)C(=O)Br", "α-bromo acid bromide"), "+ H₂O →", M("CCCCCC(Br)C(=O)O", "2-bromoheptanoic acid"), "+ HBr"], "t": "<b>4.</b> Water hydrolyzes the acid bromide by nucleophilic acyl substitution (Chapter 21)."}]}
P1["bank"]["enol"] = [
    ["Keto and enol tautomers are:", ["constitutional isomers that interconvert", "resonance forms of one compound", "stereoisomers", "identical"], 0, "Their atoms are arranged differently."],
    ["Cyclohexanone at room temperature contains about this much enol:", ["0.0001%", "76%", "50%", "10%"], 0, "Section 22.1."],
    ["2,4-Pentanedione is about 76% enol because the enol is stabilized by:", ["conjugation and an intramolecular hydrogen bond", "steric strain", "an aromatic ring", "a negative charge"], 0, "Section 22.1."],
    ["Only α hydrogens are acidic because:", ["only the anion they leave is resonance-stabilized by the C=O", "they are closest to oxygen", "they are tertiary", "they are on sp carbons"], 0, "β, γ, δ anions can't share charge with the oxygen."],
    ["The rate of acid-catalyzed ketone halogenation depends on:", ["[ketone] and [H⁺], not [halogen]", "[halogen] only", "[ketone], [H⁺] and [halogen]", "nothing"], 0, "Enol formation is rate-limiting."],
    ["Chlorination, bromination and iodination of a ketone in acid occur:", ["at the same rate", "fastest for iodine", "fastest for chlorine", "only for bromine"], 0, "The halogen isn't in the rate-limiting step."],
    ["Enols are more reactive toward electrophiles than alkenes because:", ["the oxygen donates a lone pair into the C=C", "they are charged", "they are less substituted", "they have no π bond"], 0, "Section 22.2."],
    ["α Bromination of a carboxylic acid uses:", ["Br₂ and PBr₃ (the HVZ reaction)", "Br₂ in acetic acid", "NBS and light", "HBr alone"], 0, "Acids don't enolize enough by themselves."],
    ["2-Bromo-2-methylcyclohexanone heated in pyridine gives:", ["2-methyl-2-cyclohexenone", "2-methylcyclohexanol", "cyclohexanone", "a bromohydrin"], 0, "E2 elimination (63%)."]]

# ================================================================ page 2: 22.5-22.6
P2 = {"bars": {}, "rx": {}, "steps": {}, "bank": {}}
P2["bars"]["pka"] = {"title": "Table 22.1: acidity constants of some compounds", "unit": "", "keyA": "approximate pKa (lower: more acidic)", "keyB": "",
    "rows": [[n, v, "", 0] for n, v in [("carboxylic acid", 5), ("1,3-diketone", 9), ("3-keto ester", 11), ("1,3-diester", 13), ("alcohol (CH₃OH)", 16), ("acid chloride", 16),
                                        ("aldehyde", 17), ("ketone", 19), ("thioester", 21), ("ester", 25), ("nitrile (CH₃C≡N)", 25), ("N,N-dialkylamide", 30), ("dialkylamine (HN(i-C₃H₇)₂)", 36)]],
    "text": "Hydrogens between two carbonyl groups are the most acidic carbon acids (pKa 9–13): their enolates share the charge with two oxygens. Acid chlorides (16), aldehydes (17) and ketones (19) come next, and ester (25), nitrile (25) and amide (30) α hydrogens are among the least acidic carbon acids in the table (the textbook gives no reason; a common explanation is that the ester O and amide N already donate electrons to their own C=O). LDA, the conjugate base of diisopropylamine (36), is strong enough to deprotonate them all.",
    "note": "pKa values from Table 22.1; ethane's pKa of about 60 is from Section 22.5."}
P2["steps"]["enolate"] = {"title": "Figure 22.5: forming an enolate ion", "note": "Drawn for acetone; formal charges circled.", "steps": [
    {"d": [ACE, "+ base →", ENOLATE_C, "↔", ENOLATE_O], "t": "<b>Deprotonation.</b> The α C–H bond is removed when it lies roughly parallel to the carbonyl p orbitals. The α carbon becomes sp², its p orbital overlaps the C=O π system, and the negative charge is shared with the electronegative oxygen."},
    {"d": [ACE, "+ LDA →", M("C=C(C)O[Li]", "lithium enolate"), "+", M("CC(C)NC(C)C", "diisopropylamine")], "t": "<b>With LDA</b> (pKa of diisopropylamine 36) the conversion to the enolate is complete. With ethoxide (ethanol, pKa 16) only about 0.1% of acetone (pKa 19.3) is deprotonated."}]}
P2["rx"]["enolate"] = {"title": "Making and using enolate ions", "q": "What forms from", "note": "Section 22.5 and 22.6. The haloform reaction is drawn for acetophenone and iodine to show the general reaction the textbook gives; the base-promoted bromination is drawn for acetone.", "cases": [
    case("diisopropylamine + butyllithium", [M("CC(C)NC(C)C", "diisopropylamine")], "BuLi, THF", [M("CC(C)N([Li])C(C)C", "LDA"), PLUS, M("CCCC", "butane")], "LDA, lithium diisopropylamide: a strong base, soluble in organic solvents because of its alkyl groups.", alt=["diisopropylamine hydrochloride"]),
    case("cyclohexanone + LDA", [CHX], "LDA, THF", [M("[O-]C1=CCCCC1", "cyclohexanone enolate"), PLUS, M("CC(C)NC(C)C", "diisopropylamine")], "Complete conversion to the enolate ion.", alt=["cyclohexanol"]),
    case("acetone + Br₂ in base", [ACE], "Br₂, NaOH, H₂O", [M("CC(=O)CBr", "bromoacetone"), "and more highly brominated products"], "Base-promoted halogenation is hard to stop: each α-halo ketone is more acidic than the last, so it is halogenated again.", alt=["2-bromopropane", "bromoacetone only"], answer="a mixture: bromoacetone and more highly brominated products", class_answer=True),
    case("acetophenone + excess I₂ and NaOH", [M("CC(=O)c1ccccc1", "acetophenone")], "excess I₂, NaOH", [M("[O-]C(=O)c1ccccc1", "benzoate"), PLUS, "CHI₃ (iodoform)"], "The haloform reaction: the methyl group is triply halogenated, then ⁻CI₃ is expelled by hydroxide in an acyl substitution.", alt=["iodobenzene"], drill="acetophenone")]}
P2["bank"]["acid"] = [
    ["The carbonyl group makes acetone more acidic than ethane by a factor of about:", ["10⁴⁰", "10", "10⁴", "10¹⁰⁰"], 0, "pKa 19.3 against about 60."],
    ["Which is the most acidic?", ["2,4-pentanedione (pKa 9)", "acetone (pKa 19)", "ethyl acetate (pKa 25)", "acetonitrile (pKa 25)"], 0, "Flanked by two C=O groups."],
    ["Sodium ethoxide deprotonates acetone only to about 0.1% because:", ["ethanol (pKa 16) is a stronger acid than acetone (19.3)", "ethoxide is too bulky", "acetone has no α hydrogens", "the enolate is unstable"], 0, "Section 22.5."],
    ["LDA is the conjugate base of an acid with pKa:", ["36", "16", "19", "60"], 0, "Diisopropylamine."],
    ["An enolate ion's negative charge is shared by:", ["the α carbon and the oxygen", "the carbonyl carbon only", "the β carbon", "the counterion"], 0, "Figure 22.6."],
    ["Enolate ions usually react with electrophiles at:", ["carbon", "oxygen", "the carbonyl carbon", "hydrogen"], 0, "Reaction on carbon is more common."],
    ["Base-promoted α halogenation is hard to stop at one halogen because:", ["each halogen makes the remaining α H more acidic", "the halogen leaves", "base destroys the product", "the reaction is slow"], 0, "Inductive withdrawal."],
    ["The haloform reaction of a methyl ketone gives:", ["a carboxylate and CHX₃", "an α-halo ketone only", "an alcohol", "an alkene"], 0, "⁻CX₃ is the leaving group."],
    ["Which hydrogens are most acidic in 1-phenyl-1,3-butanedione?", ["the CH₂ between the two C=O groups", "the CH₃ hydrogens", "the ring hydrogens", "none"], 0, "Worked Example 22.1."]]

# ================================================================ page 3: 22.7, Chemistry Matters
P3 = {"rx": {}, "plan": {}, "steps": {}, "bank": {}}
P3["rx"]["mal"] = {"title": "Malonic ester, acetoacetic ester and direct alkylations", "q": "What forms from", "note": "Reactions and yields from Section 22.7 and Worked Examples 22.2–22.4.", "cases": [
    case("diethyl malonate + 1-bromobutane", [DEM, PLUS, M("CCCCBr", "1-bromobutane")], "1. NaOEt, ethanol  2. H₃O⁺, heat", [M("CCCCCC(=O)O", "hexanoic acid"), PLUS, "CO₂ + 2 EtOH"], "Malonic ester synthesis: RX → RCH₂CO₂H, two carbons longer.", alt=["butanoic acid"]),
    case("diethyl malonate + 1-bromobutane, then CH₃I", [DEM], "1. NaOEt, CH₃(CH₂)₃Br  2. NaOEt, CH₃I  3. H₃O⁺, heat", [M("CCCCC(C)C(=O)O", "2-methylhexanoic acid")], "One α hydrogen is left after the first alkylation, so a second alkyl group can be added.", alt=["heptanoic acid"]),
    case("diethyl malonate + 1,4-dibromobutane", [DEM, PLUS, M("BrCCCCBr", "1,4-dibromobutane")], "1. 2 NaOEt  2. H₃O⁺, heat", [M("OC(=O)C1CCCC1", "cyclopentanecarboxylic acid")], "The second alkylation is intramolecular: a ring forms.", alt=["hexanedioic acid"]),
    case("ethyl acetoacetate + bromoethane", [EAA, PLUS, M("CCBr", "bromoethane")], "1. NaOEt  2. H₃O⁺, heat", [M("CCCC(C)=O", "2-pentanone")], "Acetoacetic ester synthesis: RX → RCH₂COCH₃, three carbons longer (Worked Example 22.3).", alt=["butanoic acid"]),
    case("ethyl 2-oxocyclohexanecarboxylate + benzyl bromide", [M("CCOC(=O)C1CCCCC1=O", "ethyl 2-oxocyclohexanecarboxylate")], "1. NaOEt, PhCH₂Br  2. H₃O⁺, heat", [M("O=C1CCCCC1Cc1ccccc1", "2-benzylcyclohexanone")], "Any β-keto ester with an α hydrogen works: alkylate, then hydrolyze and decarboxylate.", alt=["benzylcyclohexane"]),
    case("butyrolactone + LDA, then CH₃I", [M("O=C1CCCO1", "butyrolactone")], "1. LDA, THF  2. CH₃I", [M("CC1CCOC1=O", "2-methylbutyrolactone")], "Direct alkylation of an ester enolate (88%).", alt=["4-methylbutyrolactone"]),
    case("ethyl 2-methylpropanoate + LDA, then CH₃I", [M("CCOC(=O)C(C)C", "ethyl 2-methylpropanoate")], "1. LDA, THF  2. CH₃I", [M("CCOC(=O)C(C)(C)C", "ethyl 2,2-dimethylpropanoate")], "87%.", alt=["methyl 2-methylpropanoate"]),
    case("2-methylcyclohexanone + LDA, then CH₃I", [MCHX], "1. LDA, THF  2. CH₃I", [M("CC1CCCC(C)C1=O", "2,6-dimethylcyclohexanone (56%)"), PLUS, M("CC1(C)CCCCC1=O", "2,2-dimethylcyclohexanone (6%)")], "Both enolates form; alkylation happens mainly at the less hindered C6.", alt=["3-methylcyclohexanone"])]}
P3["plan"]["make"] = {"title": "Plan an alkylation", "q": "Which route makes", "intro": "Malonic ester: RX → RCH₂CO₂H. Acetoacetic ester: RX → RCH₂COCH₃. The alkyl halide must work in S<sub>N</sub>2: methyl or primary (best allylic or benzylic); secondary poorly; tertiary not at all.",
    "note": "Worked Examples 22.2–22.4. The ✗ routes were added here to show common mistakes.", "targets": [
    {"label": "heptanoic acid", "mol": M("CCCCCCC(=O)O", "heptanoic acid"), "routes": [
        {"label": "malonic ester + 1-bromopentane", "react": [DEM, PLUS, M("CCCCCBr", "1-bromopentane")], "cond": "1. NaOEt, ethanol  2. H₃O⁺, heat", "prods": [M("CCCCCCC(=O)O", "heptanoic acid")], "ok": True, "why": "Five carbons from the halide plus two from malonic ester."},
        {"label": "malonic ester + 1-bromoheptane", "react": [DEM, PLUS, M("CCCCCCCBr", "1-bromoheptane")], "cond": "1. NaOEt  2. H₃O⁺, heat", "prods": [M("CCCCCCCCC(=O)O", "nonanoic acid")], "ok": False, "why": "Two carbons too many: the malonic ester adds two."},
        {"label": "acetoacetic ester + 1-bromopentane", "react": [EAA, PLUS, M("CCCCCBr", "1-bromopentane")], "cond": "1. NaOEt  2. H₃O⁺, heat", "prods": [M("CCCCCCC(C)=O", "2-octanone")], "ok": False, "why": "Acetoacetic ester gives a methyl ketone, not an acid."}]},
    {"label": "2-pentanone", "mol": M("CCCC(C)=O", "2-pentanone"), "routes": [
        {"label": "acetoacetic ester + bromoethane", "react": [EAA, PLUS, M("CCBr", "bromoethane")], "cond": "1. NaOEt  2. H₃O⁺, heat", "prods": [M("CCCC(C)=O", "2-pentanone")], "ok": True, "why": "Two carbons from the halide plus three from acetoacetic ester."},
        {"label": "acetoacetic ester + 1-bromopropane", "react": [EAA, PLUS, M("CCCBr", "1-bromopropane")], "cond": "1. NaOEt  2. H₃O⁺, heat", "prods": [M("CCCCC(C)=O", "2-hexanone")], "ok": False, "why": "One carbon too many."}]},
    {"label": "ethyl 1-methylcyclohexanecarboxylate", "mol": M("CCOC(=O)C1(C)CCCCC1", "ethyl 1-methylcyclohexanecarboxylate"), "routes": [
        {"label": "ethyl cyclohexanecarboxylate + LDA, then CH₃I", "react": [M("CCOC(=O)C1CCCCC1", "ethyl cyclohexanecarboxylate")], "cond": "1. LDA, THF  2. CH₃I", "prods": [M("CCOC(=O)C1(C)CCCCC1", "ethyl 1-methylcyclohexanecarboxylate")], "ok": True, "why": "The α methyl group comes from iodomethane (Worked Example 22.4)."},
        {"label": "ethyl acetate + LDA, then a tertiary halide", "react": [M("CCOC(C)=O", "ethyl acetate"), PLUS, M("CC1(Br)CCCCC1", "1-bromo-1-methylcyclohexane")], "cond": "1. LDA, THF  2. the halide", "prods": ["elimination, no alkylation"], "ok": False, "why": "Two problems: a tertiary halide gives E2 elimination, not S<sub>N</sub>2; and even if it reacted, it would put a CH₂ between the ring and the ester (ethyl (1-methylcyclohexyl)acetate), not the target."}]}]}
P3["steps"]["decarb"] = {"title": "Hydrolysis and decarboxylation, step by step", "note": "Drawn for butylmalonic ester, the hexanoic acid example of Section 22.7. The textbook gives the cyclic mechanism in outline.", "steps": [
    {"d": [M("CCCCC(C(=O)OCC)C(=O)OCC", "diethyl butylmalonate"), "+ H₃O⁺, heat →", M("CCCCC(C(=O)O)C(=O)O", "butylmalonic acid"), "+ 2 EtOH"], "t": "<b>1. Hydrolysis</b> of both ester groups gives a substituted malonic acid."},
    {"d": [M("CCCCC(C(=O)O)C(=O)O", "butylmalonic acid"), "→", M("CCCCC=C(O)O", "enol of the acid"), "+ CO₂"], "t": "<b>2. Decarboxylation</b> by a cyclic mechanism: the second carbonyl two atoms away accepts the proton, CO₂ leaves, and an enol forms. Only malonic acids and β-keto acids do this."},
    {"d": [M("CCCCC=C(O)O", "enol of the acid"), "→", M("CCCCCC(=O)O", "hexanoic acid")], "t": "<b>3. Tautomerization</b> of the enol gives the carboxylic acid: RX → RCH₂CO₂H overall."}]}
P3["bank"]["alk"] = [
    ["Enolate alkylation is an example of:", ["an S<sub>N</sub>2 reaction", "an S<sub>N</sub>1 reaction", "an E2 reaction", "an acyl substitution"], 0, "Backside attack on R–X."],
    ["Which alkyl halide alkylates an enolate best?", ["benzyl bromide", "tert-butyl bromide", "bromobenzene", "2-bromopropane"], 0, "Allylic and benzylic halides react fastest."],
    ["Tertiary halides fail in enolate alkylation because:", ["E2 elimination occurs instead", "they are too acidic", "they don't ionize", "they are aromatic"], 0, "Section 22.7."],
    ["The malonic ester synthesis turns RX into:", ["RCH₂CO₂H", "RCH₂COCH₃", "RCO₂H", "RCH₂OH"], 0, "Two carbons longer."],
    ["The acetoacetic ester synthesis turns RX into:", ["RCH₂COCH₃", "RCH₂CO₂H", "RCHO", "R–CH₃"], 0, "A methyl ketone, three carbons longer."],
    ["Which compounds lose CO₂ on heating?", ["malonic acids and β-keto acids", "all carboxylic acids", "esters", "α-hydroxy acids"], 0, "A second carbonyl two atoms away."],
    ["Diethyl malonate is easily deprotonated by sodium ethoxide because its pKa is:", ["13", "25", "36", "60"], 0, "Below ethanol's 16."],
    ["2-Methylcyclohexanone + LDA, then CH₃I, gives mainly:", ["2,6-dimethylcyclohexanone", "2,2-dimethylcyclohexanone", "3-methylcyclohexanone", "methylcyclohexane"], 0, "56% versus 6%: the less hindered side."],
    ["Aldehydes rarely give clean direct alkylations because their enolates:", ["undergo carbonyl condensations instead", "can't form", "are too stable", "react on oxygen only"], 0, "Chapter 23."],
    ["Barbital, the first barbiturate drug, was marketed in:", ["1904", "1945", "1828", "1970"], 0, "Chemistry Matters."]]

for name, data in (("learn-22-enols", P1), ("learn-22-enolates", P2), ("learn-22-alkylation", P3)):
    d = os.path.join(HERE, name, "source"); os.makedirs(d, exist_ok=True)
    json.dump(data, open(os.path.join(d, "structures.json"), "w"), ensure_ascii=False)
    print(name, round(os.path.getsize(os.path.join(d, "structures.json")) / 1024), "KB")
