"""Structures and tool data for the three Chapter 29 section pages (RDKit).

Writes learn-29-fats (29.1-29.4), learn-29-glycolysis (29.5-29.6) and learn-29-cycle (29.7-29.10)
structures.json. Every chirality center is set by stereo(), which picks the tags whose RDKit CIP labels
match the known ones (D sugars, sn-glycerol 3-phosphate R, (S)-3-hydroxyacyl CoA, (R)-3-hydroxybutyryl ACP,
(S)-citryl CoA, (2R,3S)-isocitrate, (S)-malate, L amino acids, (R)-lipoamide), and cis-aconitate's Z double
bond the same way; no tag is typed by hand. Statins are ChEMBL's structures (PubChem was unreachable).
Phosphates and carboxylates are drawn as the ions present at pH 7, as in the textbook. Labels: SCoA
coenzyme A, SACP acyl carrier protein, Enz the enzyme, OPP the diphosphate group.
Free-energy values, yields and other numbers are the textbook's (Sections 29.1-29.10).
Run: python3 learn_structures.py
"""
import json, os, sys
from itertools import product
from rdkit.Chem import rdCIPLabeler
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
    c.update(kw)
    return c
PLUS = "+"

def stereo(tmpl, want, bonds=None):
    """tmpl has {} after each chirality center's C (filled with @ or @@) and [] for each double-bond mark (/ or \\);
    returns the SMILES whose atom CIP labels, in order, are want and whose bond labels are bonds"""
    n, nb = tmpl.count("{}"), tmpl.count("[]")
    t = tmpl.replace("[]", "<>")
    for combo in product(["@", "@@"], repeat=n):
        for bc in product(["/", "\\"], repeat=nb):
            s = t.format(*combo) if n else t
            for b in bc: s = s.replace("<>", b, 1)
            try: m = real(s)
            except AssertionError: continue
            rdCIPLabeler.AssignCIPLabels(m)
            if [a.GetProp("_CIPCode") for a in m.GetAtoms() if a.HasProp("_CIPCode")] != want: continue
            if bonds is not None and [b.GetProp("_CIPCode") for b in m.GetBonds() if b.HasProp("_CIPCode")] != bonds: continue
            return s
    raise ValueError(tmpl)

PO = "P(=O)([O-])[O-]"
ADE = "n2cnc3c(N)ncnc32"
def nucleotide(n):   # adenosine 5'-mono-, di- or triphosphate, as the ion at pH 7
    head = "[O-]" + "P(=O)([O-])O" * n
    return stereo(head + "C[C{}H]1O[C{}H](" + ADE + ")[C{}H](O)[C{}H]1O", ["R", "R", "R", "S"])
ATP, ADP = nucleotide(3), nucleotide(2)
PI = "OP(=O)([O-])[O-]"
GLC = stereo("OC[C{}H]1O[C{}H](O)[C{}H](O)[C{}H](O)[C{}H]1O", ["R", "S", "R", "S", "S"])   # alpha-D-glucopyranose
G6P = stereo("[O-]" + "P(=O)([O-])O" + "C[C{}H]1O[C{}H](O)[C{}H](O)[C{}H](O)[C{}H]1O", ["R", "S", "R", "S", "S"])
AF6P = stereo("[O-]P(=O)([O-])OC[C{}H]1O[C{}](O)(CO)[C{}H](O)[C{}H]1O", ["R", "S", "S", "S"])   # alpha-D-fructofuranose 6-phosphate
BF6P = stereo("[O-]P(=O)([O-])OC[C{}H]1O[C{}](O)(CO)[C{}H](O)[C{}H]1O", ["R", "R", "S", "S"])
FBP = stereo("[O-]P(=O)([O-])OC[C{}H]1O[C{}](O)(COP(=O)([O-])[O-])[C{}H](O)[C{}H]1O", ["R", "R", "S", "S"])
DHAP = "OCC(=O)COP(=O)([O-])[O-]"
GAP = stereo("O=C[C{}H](O)COP(=O)([O-])[O-]", ["R"])
BPG = stereo("[O-]P(=O)([O-])OC(=O)[C{}H](O)COP(=O)([O-])[O-]", ["R"])
PG3 = stereo("[O-]C(=O)[C{}H](O)COP(=O)([O-])[O-]", ["R"])
PG2 = stereo("[O-]C(=O)[C{}H](OP(=O)([O-])[O-])CO", ["R"])
PEP, PYR, ENOLPYR = "[O-]C(=O)C(=C)OP(=O)([O-])[O-]", "CC(=O)C(=O)[O-]", "C=C(O)C(=O)[O-]"
LACTATE = stereo("C[C{}H](O)C(=O)[O-]", ["S"])
ACCOA, ACACP = "CC(=O)[Qs]", "CC(=O)[Qa]"

# ================================================================ page 1: 29.1-29.4
P1 = {"bars": {}, "steps": {}, "rx": {}, "bank": {}}
P1["steps"]["atp"] = {"title": "ATP, the energy currency (Section 29.1)", "note": "Drawn as the ions present at pH 7; formal charges circled; ribose configuration checked with RDKit.", "steps": [
    {"d": [M(ADP, "ADP"), PLUS, M(PI, "HOPO₃²⁻ (Pᵢ)"), "+ H⁺ ⇌", M(ATP, "ATP"), "+ H₂O"], "t": "<b>1.</b> The final result of food catabolism is ATP, made from ADP and hydrogen phosphate. Both are <i>phosphoric acid anhydrides</i>, P–O–P, like the C–O–C of a carboxylic acid anhydride."},
    {"d": [M("CCO", "an alcohol, ROH"), PLUS, M(ATP, "ATP"), "Mg²⁺ →", M("CCO" + PO, "a phosphate ester, ROPO₃²⁻"), PLUS, M(ADP, "ADP"), "+ H⁺"], "t": "<b>2.</b> An alcohol attacks the terminal phosphorus and ADP leaves: a nucleophilic acyl substitution at phosphorus. Mg²⁺ binds the phosphate oxygens and neutralizes their charge (the live figure computes this)."},
    {"d": [M(GLC, "glucose"), PLUS, M(PI, "Pᵢ"), "→", M(G6P, "glucose 6-phosphate"), "+ H₂O · ΔG°′ = +13.8 kJ/mol"], "t": "<b>3.</b> Some reactions are unfavorable on their own: glucose and hydrogen phosphate don't give glucose 6-phosphate."},
    {"d": [M(GLC, "glucose"), PLUS, M(ATP, "ATP"), "→", M(G6P, "glucose 6-phosphate"), PLUS, M(ADP, "ADP"), "+ H⁺ · ΔG°′ ≈ −16.7 kJ/mol"], "t": "<b>4.</b> Coupled with ATP hydrolysis (ΔG°′ = −30.5 kJ/mol) through a shared intermediate, the overall reaction is favorable by about 16.7 kJ/mol: ATP drives the phosphorylation."}]}
P1["bars"]["coupling"] = {"title": "Coupled reactions (Section 29.1)", "unit": "kJ/mol", "keyA": "ΔG°′", "keyB": "",
    "rows": [["glucose + Pᵢ → glucose 6-phosphate + H₂O", 13.8, "", 0], ["ATP + H₂O → ADP + Pᵢ", -30.5, "", 0], ["glucose + ATP → glucose 6-phosphate + ADP", round(13.8 - 30.5, 1), "", 0]],
    "text": "Add the two ΔG°′ values: +13.8 + (−30.5) = −16.7 kJ/mol. The favorable reaction pulls the unfavorable one along.", "note": "Values from Section 29.1 (ΔG°′: 1.0 M, pH 7)."}
TAG_R = "[Ra]C(=O)OCC(OC(=O)[Ra])COC(=O)[Ra]"
P1["steps"]["lipase"] = {"title": "Lipase: two nucleophilic acyl substitutions (Figure 29.3)", "note": "Section 29.2. R = fatty-acid chain; Enz = the enzyme; the catalytic triad (Asp, His, Ser) is described in the text.", "steps": [
    {"d": [M(TAG_R, "a triacylglycerol"), PLUS, M("OC[Qz]", "serine –OH of the enzyme")], "t": "<b>1.</b> Histidine, made more basic by a nearby aspartate, deprotonates the serine –OH, which adds to an ester carbonyl: a tetrahedral intermediate."},
    {"d": ["→", M("[Ra]C(=O)OC[Qz]", "an acyl enzyme"), PLUS, M("OCC(OC(=O)[Ra])COC(=O)[Ra]", "a diacylglycerol")], "t": "<b>2.</b> The intermediate expels the diacylglycerol, protonated by histidine so it leaves as a neutral alcohol: an acyl enzyme."},
    {"d": [M("[Ra]C(=O)OC[Qz]", "acyl enzyme"), "+ H₂O →", M("[Ra]C(=O)O", "a fatty acid"), PLUS, M("OC[Qz]", "enzyme, ready again")], "t": "<b>3–4.</b> Histidine deprotonates water, which adds to the acyl enzyme; the intermediate expels serine and frees the fatty acid."}]}
SNG3P = stereo("OC[C{}H](O)COP(=O)([O-])[O-]", ["R"])
P1["steps"]["glycerol"] = {"title": "The fate of glycerol (Section 29.2)", "note": "sn-Glycerol 3-phosphate is R, checked with RDKit.", "steps": [
    {"d": [M("OCC(O)CO", "glycerol"), "ATP →", M(SNG3P, "sn-glycerol 3-phosphate")], "t": "<b>1.</b> In the liver, glycerol is phosphorylated by ATP. C2 of glycerol is prochiral, and only its pro-<i>R</i> arm reacts. <i>sn</i> means stereospecific numbering: a Fischer projection with the C2 –OH to the left, numbered from the top."},
    {"d": [M(SNG3P, "sn-glycerol 3-phosphate"), "NAD⁺ →", M(DHAP, "dihydroxyacetone phosphate (DHAP)"), "+ NADH/H⁺"], "t": "<b>2.</b> NAD⁺ oxidizes the secondary alcohol to a ketone. DHAP enters glycolysis (Section 29.5)."}]}
HEX = "CCCCCC(=O)[Qs]"; ENOYL = stereo("CCC/C=C[]C(=O)[Qs]".replace("/", "[]", 1), [], ["E"]); HYD = stereo("CCC[C{}H](O)CC(=O)[Qs]", ["S"]); KETO = "CCCC(=O)CC(=O)[Qs]"; BUT = "CCCC(=O)[Qs]"
P1["steps"]["betaox"] = {"title": "β-Oxidation, one turn (Figure 29.4)", "note": "Section 29.3. Shown for hexanoyl CoA; SCoA = coenzyme A. The 3-hydroxy intermediate is S, the double bond trans; both checked with RDKit.", "steps": [
    {"d": [M(HEX, "a fatty acyl CoA"), "FAD →", M(ENOYL, "trans α,β-unsaturated acyl CoA"), "+ FADH₂"], "t": "<b>1. Double bond.</b> Acyl-CoA dehydrogenase removes the pro-<i>R</i> hydrogens at C2 and C3: the pro-<i>R</i> β hydrogen goes to FAD. One suggested mechanism: first the acidic α one comes off, as a thioester enolate, then a β hydride goes to FAD. The new double bond is trans."},
    {"d": [M(ENOYL, "α,β-unsaturated acyl CoA"), "H₂O →", M(HYD, "(S)-β-hydroxyacyl CoA")], "t": "<b>2. Conjugate addition of water</b> (enoyl CoA hydratase): water adds to the β carbon and the enolate is protonated on the α carbon."},
    {"d": [M(HYD, "(S)-β-hydroxyacyl CoA"), "NAD⁺ →", M(KETO, "β-ketoacyl CoA"), "+ NADH/H⁺"], "t": "<b>3. Alcohol oxidation</b> by NAD⁺ (L-3-hydroxyacyl-CoA dehydrogenase); a histidine removes the –OH proton."},
    {"d": [M(KETO, "β-ketoacyl CoA"), "HSCoA →", M(BUT, "acyl CoA, two carbons shorter"), PLUS, M(ACCOA, "acetyl CoA")], "t": "<b>4. Retro-Claisen.</b> A cysteine –SH of thiolase adds to the ketone, the C2–C3 bond breaks and acetyl CoA's enolate leaves; coenzyme A then frees the shortened chain, which goes around again."}]}
FA = [("lauric", 12), ("myristic", 14), ("palmitic", 16), ("stearic", 18)]
P1["bars"]["passes"] = {"title": "β-Oxidation of saturated fatty acids", "unit": "", "keyA": "acetyl CoA formed", "keyB": "passages through the pathway",
    "rows": [[f"{n} acid (C{c}): acetyl CoA", c // 2, "passages", c // 2 - 1] for n, c in FA],
    "text": "Each passage removes two carbons as acetyl CoA, and the last one splits a C4 chain into two, so a C<sub>n</sub> acid gives n/2 acetyl CoA in n/2 − 1 passages: myristic acid, 7 in 6 (Figure 29.5).", "note": "Counted from Section 29.3; odd-numbered chains end as propionyl CoA instead."}
MAL = "[O-]C(=O)CC(=O)[Qs]"; MALACP = "[O-]C(=O)CC(=O)[Qa]"; AAACP = "CC(=O)CC(=O)[Qa]"; HBACP = stereo("C[C{}H](O)CC(=O)[Qa]", ["R"]); CROT = stereo("C/C=C[]C(=O)[Qa]".replace("/", "[]", 1), [], ["E"]); BUTACP = "CCCC(=O)[Qa]"
P1["steps"]["fasynth"] = {"title": "Fatty-acid biosynthesis (Figure 29.6)", "note": "Section 29.4. SACP = acyl carrier protein; the 3-hydroxy intermediate is R (in β-oxidation it is S), checked with RDKit.", "steps": [
    {"d": [M(ACCOA, "acetyl CoA"), "HS–ACP →", M(ACACP, "acetyl ACP"), "→ acetyl synthase (Cys–S)"], "t": "<b>1–2. Priming.</b> Two thioester exchanges move the acetyl group from CoA to ACP and then to a cysteine of the synthase."},
    {"d": [M(ACCOA, "acetyl CoA"), "HCO₃⁻, ATP, biotin →", M(MAL, "malonyl CoA"), "→", M(MALACP, "malonyl ACP")], "t": "<b>3–4. Carboxylation.</b> Biotin carries CO₂: <i>N</i>-carboxybiotin releases CO₂ to acetyl CoA's thioester enolate (Figure 29.7). The malonyl group then moves to ACP."},
    {"d": ["acetyl synthase +", M(MALACP, "malonyl ACP"), "− CO₂ →", M(AAACP, "acetoacetyl ACP")], "t": "<b>5. Claisen condensation.</b> Malonyl ACP loses CO₂ to give an enolate, which adds to the acetyl thioester."},
    {"d": [M(AAACP, "acetoacetyl ACP"), "NADPH →", M(HBACP, "(R)-β-hydroxybutyryl ACP"), "− H₂O →", M(CROT, "trans-crotonyl ACP"), "NADPH →", M(BUTACP, "butyryl ACP")], "t": "<b>6–8.</b> NADPH reduces the ketone, E1cB dehydration gives the trans double bond, and NADPH reduces it by conjugate hydride addition."},
    {"d": ["butyryl (C4) → C6 → … → palmitoyl ACP (C16)"], "t": "<b>9.</b> Each round adds two carbons from malonyl ACP, until palmitoyl ACP (C16). In vertebrates one huge synthase (two 2505-residue subunits) carries out all the steps up to palmitoyl ACP; the textbook counts 42 steps for an 18-carbon acid, whose last elongation is done by separate enzymes."}]}
P1["rx"]["fatty"] = {"title": "Fatty-acid reactions", "q": "What forms from", "note": "Sections 29.3 and 29.4.", "cases": [
    case("a fatty acyl CoA + FAD", [M(HEX, "hexanoyl CoA")], "acyl-CoA dehydrogenase, FAD", [M(ENOYL, "trans-hex-2-enoyl CoA")], "Step 1 of β-oxidation: a trans C2=C3 double bond.", alt=["(S)-3-hydroxyhexanoyl CoA"], drill="hexanoyl CoA"),
    case("an α,β-unsaturated acyl CoA + H₂O", [M(ENOYL, "trans-hex-2-enoyl CoA")], "enoyl CoA hydratase", [M(HYD, "(S)-3-hydroxyhexanoyl CoA")], "Conjugate addition of water to the β carbon.", alt=["3-oxohexanoyl CoA"], drill="trans-hex-2-enoyl CoA + H₂O"),
    case("a β-ketoacyl CoA + HSCoA", [M(KETO, "3-oxohexanoyl CoA")], "thiolase", [M(BUT, "butanoyl CoA"), PLUS, M(ACCOA, "acetyl CoA")], "Retro-Claisen: the chain loses two carbons.", alt=["hexanoyl CoA"], drill="3-oxohexanoyl CoA + HSCoA"),
    case("acetyl CoA + HCO₃⁻", [M(ACCOA, "acetyl CoA")], "acetyl CoA carboxylase, biotin, ATP", [M(MAL, "malonyl CoA")], "Biotin carries CO₂ to the thioester enolate.", alt=["acetoacetyl CoA"]),
    case("acetoacetyl ACP + NADPH", [M(AAACP, "acetoacetyl ACP")], "β-keto thioester reductase, NADPH", [M(HBACP, "(R)-β-hydroxybutyryl ACP")], "Ketone reduction; R in biosynthesis, S in β-oxidation.", alt=["butyryl ACP"])]}
P1["bank"]["fats"] = [
    ["Pathways that break large molecules into small ones are called:", ["catabolism", "anabolism", "metabolism", "digestion only"], 0, "Section 29.1."],
    ["ATP and ADP are:", ["phosphoric acid anhydrides", "phosphate esters only", "carboxylic acid anhydrides", "thioesters"], 0, "P–O–P linkages."],
    ["Phosphorylation by ATP usually needs which metal ion?", ["Mg²⁺", "Na⁺", "K⁺", "Fe³⁺"], 0, "It neutralizes the phosphate charges."],
    ["Glucose + Pᵢ → glucose 6-phosphate has ΔG°′ = +13.8 kJ/mol. With ATP (−30.5 kJ/mol) the overall ΔG°′ is:", ["−16.7 kJ/mol", "+44.3 kJ/mol", "−44.3 kJ/mol", "+16.7 kJ/mol"], 0, "+13.8 kJ/mol + (−30.5 kJ/mol) = −16.7 kJ/mol."],
    ["Lipase's catalytic triad is:", ["Asp, His, Ser", "Cys, His, Asp", "Lys, Glu, Ser", "Asp, Glu, Ser"], 0, "Section 29.2."],
    ["Glycerol from fats becomes which glycolysis intermediate?", ["dihydroxyacetone phosphate", "pyruvate", "fructose 6-phosphate", "acetyl CoA"], 0, "Section 29.2."],
    ["Each turn of β-oxidation removes:", ["two carbons as acetyl CoA", "one carbon as CO₂", "three carbons", "a phosphate"], 0, "Section 29.3."],
    ["The coenzyme in step 1 of β-oxidation is:", ["FAD", "NAD⁺", "NADPH", "biotin"], 0, "Acyl-CoA dehydrogenase."],
    ["The chain-shortening step of β-oxidation is a:", ["retro-Claisen reaction", "retro-aldol reaction", "Michael addition", "decarboxylation"], 0, "Thiolase."],
    ["Myristic acid (C14) gives how many acetyl CoA?", ["7", "6", "14", "12"], 0, "In 6 passages."],
    ["Fatty acids are built two carbons at a time from:", ["malonyl ACP", "propionyl CoA", "pyruvate", "citrate"], 0, "Section 29.4."],
    ["Biotin's job in fatty-acid synthesis is to carry:", ["CO₂", "acetyl groups", "hydride", "phosphate"], 0, "Acetyl CoA → malonyl CoA."],
    ["The reducing coenzyme in fatty-acid biosynthesis is:", ["NADPH", "FAD", "NAD⁺", "ATP"], 0, "Steps 6 and 8."]]

# ================================================================ page 2: 29.5-29.6
P2 = {"bars": {}, "steps": {}, "rx": {}, "bank": {}}
P2["steps"]["glyc1"] = {"title": "Glycolysis, steps 1–5 (Figure 29.8)", "note": "Section 29.5. Phosphates drawn as dianions; formal charges circled; every sugar's configuration checked with RDKit.", "steps": [
    {"d": [M(GLC, "α-D-glucose"), "ATP, Mg²⁺ →", M(G6P, "glucose 6-phosphate")], "t": "<b>1. Phosphorylation</b> (hexokinase): ATP phosphorylates the C6 –OH."},
    {"d": [M(G6P, "glucose 6-phosphate"), "⇌ open chain ⇌ cis-enediol ⇌", M(AF6P, "α-fructose 6-phosphate")], "t": "<b>2. Isomerization</b> (glucose 6-phosphate isomerase): the ring opens, keto–enol tautomerization gives a cis enediol, HO–C=C–OH, shared by glucose and fructose, and tautomerization the other way gives fructose, which closes to a five-membered ring (Figure 29.10)."},
    {"d": [M(BF6P, "β-fructose 6-phosphate"), "ATP, Mg²⁺ →", M(FBP, "fructose 1,6-bisphosphate")], "t": "<b>3. Phosphorylation</b> (phosphofructokinase). Step 2 gives the α anomer but the β anomer is phosphorylated: the two equilibrate quickly through the open chain."},
    {"d": [M(FBP, "fructose 1,6-bisphosphate"), "aldolase →", M(DHAP, "DHAP"), PLUS, M(GAP, "glyceraldehyde 3-phosphate")], "t": "<b>4. Retro-aldol cleavage</b> of the C3–C4 bond. In plants and animals a lysine of the enzyme first makes an iminium ion (a <b>Schiff base</b>), a better electron acceptor than the ketone (the live figure shows why)."},
    {"d": [M(DHAP, "DHAP"), "⇌ enediol ⇌", M(GAP, "glyceraldehyde 3-phosphate")], "t": "<b>5. Isomerization</b> (triose phosphate isomerase) through an enediol: so both halves continue, and steps 6–10 run twice per glucose."}]}
P2["steps"]["glyc2"] = {"title": "Glycolysis, steps 6–10 (Figure 29.9)", "note": "Section 29.5. Configurations checked with RDKit; formal charges circled.", "steps": [
    {"d": [M(GAP, "glyceraldehyde 3-phosphate"), "NAD⁺, Pᵢ →", M(BPG, "1,3-bisphosphoglycerate")], "t": "<b>6. Oxidation and phosphorylation.</b> A cysteine adds to the aldehyde (a hemithioacetal), NAD⁺ oxidizes it to a thioester, and phosphate gives an acyl phosphate, a mixed anhydride (Figure 29.12)."},
    {"d": [M(BPG, "1,3-bisphosphoglycerate"), "ADP →", M(PG3, "3-phosphoglycerate"), "+ ATP"], "t": "<b>7.</b> The anhydride transfers its phosphate to ADP (phosphoglycerate kinase, Mg²⁺). Steps 6 and 7 together oxidize an aldehyde to a carboxylic acid."},
    {"d": [M(PG3, "3-phosphoglycerate"), "→ 2,3-bisphosphoglycerate →", M(PG2, "2-phosphoglycerate")], "t": "<b>8. Isomerization</b> (phosphoglycerate mutase): in animals and yeast a phosphohistidine adds a phosphate to O2, then takes the one on O3."},
    {"d": [M(PG2, "2-phosphoglycerate"), "− H₂O →", M(PEP, "phosphoenolpyruvate (PEP)")], "t": "<b>9. E1cB dehydration</b> of a β-hydroxy carbonyl compound (enolase, two Mg²⁺)."},
    {"d": [M(PEP, "PEP"), "ADP →", M(ENOLPYR, "enolpyruvate"), "→", M(PYR, "pyruvate"), "+ ATP"], "t": "<b>10.</b> PEP gives its phosphate to ADP (pyruvate kinase), and enolpyruvate tautomerizes to pyruvate. Overall: glucose + 2 NAD⁺ + 2 Pᵢ + 2 ADP → 2 pyruvate + 2 NADH + 2 ATP + 2 H₂O + 2 H⁺."}]}
P2["bars"]["atp"] = {"title": "The ATP ledger of glycolysis, per glucose", "unit": "ATP", "keyA": "ATP made (+) or used (−)", "keyB": "",
    "rows": [["step 1 (hexokinase)", -1, "", 0], ["step 3 (phosphofructokinase)", -1, "", 0], ["step 7 (×2, phosphoglycerate kinase)", 2, "", 0], ["step 10 (×2, pyruvate kinase)", 2, "", 0], ["net", 2, "", 0]],
    "text": "Two ATP are spent to set up the cleavage; steps 7 and 10 each run twice (once per glyceraldehyde 3-phosphate), so four are made: a net of two ATP per glucose, plus two NADH.", "note": "Counted from the steps in Section 29.5."}
PYM, OPP = "Cc1ncc(c(N)n1)C", "CC[Qp]"   # thiamin's aminopyrimidinylmethyl group on N3 and CH2CH2-OPP on C5
TZ = PYM + "[n+]1csc(" + OPP + ")c1C"; YL = PYM + "[n+]1[c-]sc(" + OPP + ")c1C"; ADD = PYM + "[n+]1c(C(C)(O)C(=O)[O-])sc(" + OPP + ")c1C"; HET = PYM + "N1C(=C(C)O)SC(" + OPP + ")=C1C"
LIPO = stereo("[Qz]NC(=O)CCCC[C{}H]1CCSS1", ["R"]); ACLIPO = stereo("[Qz]NC(=O)CCCC[C{}H](S)CCSC(C)=O", ["R"]); DHLIPO = stereo("[Qz]NC(=O)CCCC[C{}H](S)CCS", ["R"])
P2["steps"]["pdh"] = {"title": "Pyruvate to acetyl CoA (Figure 29.13)", "note": "Section 29.6. OPP is the diphosphate group of thiamin diphosphate (TPP); Enz is the enzyme's lysine; lipoamide is R, checked with RDKit. Formal charges circled. The live figure computes the ylide.", "steps": [
    {"d": [M(TZ, "TPP's thiazolium ring"), "base →", M(YL, "TPP ylide")], "t": "<b>1.</b> The ring C–H between N and S is weakly acidic (pK<sub>a</sub> ≈ 18), so a base makes an ylide, a nucleophile like a Wittig ylide."},
    {"d": [M(YL, "ylide"), PLUS, M(PYR, "pyruvate"), "→", M(ADD, "addition product")], "t": "<b>1 (cont.).</b> The ylide adds to pyruvate's ketone carbonyl."},
    {"d": [M(ADD, "addition product"), "− CO₂ →", M(HET, "hydroxyethylthiamin diphosphate (HETPP)")], "t": "<b>2. Decarboxylation.</b> The C=N⁺ β to the carboxylate accepts the electrons as CO₂ leaves, as the C=O of a β-keto acid does."},
    {"d": [M(HET, "HETPP, an enamine"), PLUS, M(LIPO, "lipoamide"), "→ hemithioacetal →", M(ACLIPO, "acetyl dihydrolipoamide"), "+ TPP ylide"], "t": "<b>3–4.</b> The nucleophilic enamine attacks a sulfur of lipoamide's disulfide (S<sub>N</sub>2-like); the hemithioacetal then expels the TPP ylide, leaving a thioester."},
    {"d": [M(ACLIPO, "acetyl dihydrolipoamide"), "HSCoA →", M(ACCOA, "acetyl CoA"), PLUS, M(DHLIPO, "dihydrolipoamide")], "t": "<b>5. Acyl transfer</b> to coenzyme A. FAD reoxidizes the dihydrolipoamide, and NAD⁺ reoxidizes the FADH₂. Three enzymes and four coenzymes in all."}]}
P2["rx"]["glyc"] = {"title": "Glycolysis: what comes next?", "q": "What forms from", "note": "Sections 29.5 and 29.6.", "cases": [
    case("glucose 6-phosphate (isomerase)", [M(G6P, "glucose 6-phosphate")], "glucose 6-phosphate isomerase", [M(AF6P, "fructose 6-phosphate")], "Through the shared cis-enediol.", alt=["glucose 1-phosphate"]),
    case("fructose 1,6-bisphosphate (aldolase)", [M(FBP, "fructose 1,6-bisphosphate")], "aldolase", [M(DHAP, "DHAP"), PLUS, M(GAP, "glyceraldehyde 3-phosphate")], "Retro-aldol cleavage of C3–C4.", alt=["two pyruvate"]),
    case("glyceraldehyde 3-phosphate + NAD⁺ + Pᵢ", [M(GAP, "glyceraldehyde 3-phosphate")], "GAP dehydrogenase", [M(BPG, "1,3-bisphosphoglycerate")], "Oxidation to an acyl phosphate.", alt=["3-phosphoglycerate"]),
    case("2-phosphoglycerate (enolase)", [M(PG2, "2-phosphoglycerate")], "enolase, Mg²⁺", [M(PEP, "phosphoenolpyruvate")], "E1cB dehydration.", alt=["pyruvate"]),
    case("pyruvate, no oxygen (muscle)", [M(PYR, "pyruvate")], "NADH", [M(LACTATE, "(S)-lactate")], "Without oxygen, NADH reduces pyruvate to lactate; yeast ferments it to ethanol instead.", alt=["acetyl CoA"]),
    case("pyruvate, with oxygen", [M(PYR, "pyruvate")], "pyruvate dehydrogenase complex, TPP, lipoamide, HSCoA", [M(ACCOA, "acetyl CoA"), "+ CO₂"], "Oxidative decarboxylation.", alt=["lactate"])]}
P2["bank"]["glycolysis"] = [
    ["Glycolysis turns one glucose into two:", ["pyruvate", "acetyl CoA", "lactate", "glyceraldehyde"], 0, "Section 29.5."],
    ["Glycolysis has how many steps?", ["10", "8", "11", "4"], 0, "The Embden–Meyerhof pathway."],
    ["Glucose 6-phosphate isomerizes to fructose 6-phosphate through a:", ["cis enediol", "carbocation", "carbanion only", "epoxide"], 0, "Keto–enol tautomerization."],
    ["Aldolase cleaves fructose 1,6-bisphosphate by a:", ["retro-aldol reaction", "retro-Claisen reaction", "hydrolysis", "decarboxylation"], 0, "Step 4."],
    ["In animals, aldolase works through an iminium ion formed with a:", ["lysine", "cysteine", "serine", "histidine"], 0, "A Schiff base."],
    ["Triose phosphate isomerase converts DHAP into:", ["glyceraldehyde 3-phosphate", "pyruvate", "glycerol", "lactate"], 0, "Step 5."],
    ["1,3-Bisphosphoglycerate is a mixed:", ["carboxylic–phosphoric anhydride", "diester", "acetal", "thioester"], 0, "Step 6."],
    ["Phosphoenolpyruvate forms by a(n):", ["E1cB dehydration", "E2 elimination", "SN2 reaction", "oxidation"], 0, "Step 9."],
    ["Net ATP from glycolysis, per glucose:", ["2", "4", "1", "36"], 0, "4 made, 2 used."],
    ["Without oxygen, muscle reduces pyruvate to:", ["lactate", "ethanol", "acetyl CoA", "alanine"], 0, "Section 29.6."],
    ["Thiamin diphosphate's ring C–H has a pK<sub>a</sub> of about:", ["18", "5", "35", "10"], 0, "So a base makes the ylide."],
    ["Which coenzyme is NOT in the pyruvate dehydrogenase complex?", ["biotin", "TPP", "lipoamide", "coenzyme A"], 0, "Biotin carries CO₂ in carboxylations."]]

# ================================================================ page 3: 29.7-29.10
P3 = {"names": {}, "bars": {}, "steps": {}, "bank": {}}
OAA = "[O-]C(=O)CC(=O)C(=O)[O-]"; CITCOA = stereo("[O-]C(=O)C[C{}](O)(CC(=O)[Qs])C(=O)[O-]", ["S"]); CIT = "[O-]C(=O)CC(O)(CC(=O)[O-])C(=O)[O-]"
ACON = stereo("[O-]C(=O)C[]C(=C[]C(=O)[O-])C(=O)[O-]", [], ["Z"]); ICIT = stereo("[O-]C(=O)C[C{}H](C(=O)[O-])[C{}H](O)C(=O)[O-]", ["S", "R"])
OXS = "[O-]C(=O)CC(C(=O)[O-])C(=O)C(=O)[O-]"; AKG = "[O-]C(=O)CCC(=O)C(=O)[O-]"; SUCCOA = "[O-]C(=O)CCC(=O)[Qs]"; SUCC = "[O-]C(=O)CCC(=O)[O-]"
FUM = stereo("[O-]C(=O)/C=C[]C(=O)[O-]".replace("/", "[]", 1), [], ["E"]); MALATE = stereo("[O-]C(=O)C[C{}H](O)C(=O)[O-]", ["S"])
P3["steps"]["tca"] = {"title": "The citric acid cycle (Figure 29.14)", "note": "Section 29.7. Carboxylates drawn as anions; (S)-citryl CoA, (2R,3S)-isocitrate, (S)-malate, cis-aconitate (Z) and fumarate (E) checked with RDKit.", "steps": [
    {"d": [M(ACCOA, "acetyl CoA"), PLUS, M(OAA, "oxaloacetate"), "→", M(CITCOA, "(S)-citryl CoA"), "H₂O →", M(CIT, "citrate")], "t": "<b>1. Aldol addition</b> of acetyl CoA's enolate to the Si face of oxaloacetate's ketone (citrate synthase), then hydrolysis of the thioester. The pro-<i>S</i> arm of citrate comes from acetyl CoA."},
    {"d": [M(CIT, "citrate"), "− H₂O →", M(ACON, "cis-aconitate"), "+ H₂O →", M(ICIT, "(2R,3S)-isocitrate")], "t": "<b>2. Isomerization</b> (aconitase): E1cB dehydration on the pro-<i>R</i> arm, then conjugate addition of water the other way round: a secondary alcohol."},
    {"d": [M(ICIT, "isocitrate"), "NAD⁺ →", M(OXS, "oxalosuccinate"), "− CO₂ →", M(AKG, "α-ketoglutarate")], "t": "<b>3. Oxidation and decarboxylation</b> (isocitrate dehydrogenase): the ketone makes a β-keto acid, which loses CO₂; a metal ion polarizes the C=O."},
    {"d": [M(AKG, "α-ketoglutarate"), "TPP, lipoamide, HSCoA, NAD⁺ →", M(SUCCOA, "succinyl CoA"), "+ CO₂"], "t": "<b>4. Oxidative decarboxylation</b>, exactly like pyruvate → acetyl CoA: TPP ylide addition, decarboxylation, lipoamide, coenzyme A."},
    {"d": [M(SUCCOA, "succinyl CoA"), "GDP, Pᵢ →", M(SUCC, "succinate"), "+ GTP"], "t": "<b>5.</b> Through an acyl phosphate, the thioester is “hydrolyzed” without water and GDP is phosphorylated to GTP."},
    {"d": [M(SUCC, "succinate"), "FAD →", M(FUM, "fumarate"), "+ FADH₂"], "t": "<b>6. Dehydrogenation</b> (succinate dehydrogenase), like step 1 of β-oxidation: the pro-<i>S</i> H from one carbon, the pro-<i>R</i> H from the other."},
    {"d": [M(FUM, "fumarate"), "H₂O →", M(MALATE, "(S)-malate"), "NAD⁺ →", M(OAA, "oxaloacetate")], "t": "<b>7–8.</b> Conjugate addition of water (fumarase, net anti) and oxidation by NAD⁺ return oxaloacetate, ready for the next acetyl CoA."}]}
P3["bars"]["tca"] = {"title": "What one turn of the cycle makes, per acetyl CoA", "unit": "molecules", "keyA": "per acetyl group", "keyB": "",
    "rows": [["CO₂ (steps 3 and 4)", 2, "", 0], ["NADH (steps 3, 4 and 8)", 3, "", 0], ["FADH₂ (step 6)", 1, "", 0], ["GTP (step 5)", 1, "", 0]],
    "text": "Acetyl CoA + 3 NAD⁺ + FAD + GDP + Pᵢ + 2 H₂O → 2 CO₂ + HSCoA + 3 NADH + 2 H⁺ + FADH₂ + GTP. The NADH and FADH₂ are reoxidized by the electron-transport chain, which needs oxygen.", "note": "Counted from the steps in Section 29.7."}
OAA_G = OAA
P3["steps"]["gng"] = {"title": "Gluconeogenesis (Figures 29.15 and 29.16)", "note": "Section 29.8. The steps that bypass glycolysis's three one-way steps (1–2 and 9–11, four enzymes) are marked.", "steps": [
    {"d": [M(LACTATE, "(S)-lactate"), "· alanine · glycerol →", M(PYR, "pyruvate")], "t": "<b>0.</b> Higher organisms can't make glucose from acetyl CoA; they start from lactate, alanine or glycerol, all easily turned into pyruvate."},
    {"d": [M(PYR, "pyruvate"), "HCO₃⁻, ATP, biotin →", M(OAA_G, "oxaloacetate"), "GTP, − CO₂ →", M(PEP, "PEP")], "t": "<b>1–2. Different from glycolysis.</b> Pyruvate carboxylase adds CO₂ (biotin, as in fatty-acid synthesis); PEP carboxykinase removes it again while GTP phosphorylates the enolate."},
    {"d": [M(PEP, "PEP"), "→", M(PG2, "2-PG"), "→", M(PG3, "3-PG"), "→", M(BPG, "1,3-BPG"), "→", M(GAP, "GAP"), "⇌", M(DHAP, "DHAP")], "t": "<b>3–7.</b> The reverse of glycolysis steps 9 to 5, all with equilibrium constants near 1; NADH reduces the thioester to the aldehyde."},
    {"d": [M(DHAP, "DHAP"), PLUS, M(GAP, "GAP"), "aldolase →", M(FBP, "fructose 1,6-bisphosphate")], "t": "<b>8. Aldol reaction</b>, through the same lysine iminium and its enamine."},
    {"d": [M(FBP, "fructose 1,6-bisphosphate"), "H₂O →", M(BF6P, "fructose 6-phosphate"), "→", M(G6P, "glucose 6-phosphate"), "H₂O →", M(GLC, "glucose")], "t": "<b>9–11. Different from glycolysis.</b> Making ATP from ADP here would be uphill, so two phosphatases simply hydrolyze the phosphates: water attacks in step 9, a histidine in step 11."}]}
PLP_ENZ = "Cc1ncc(COP(=O)([O-])[O-])c(C=N[Qz])c1O"
ALA = stereo("C[C{}H]([NH3+])C(=O)[O-]", ["S"]); EXT = stereo("Cc1ncc(COP(=O)([O-])[O-])c(C=N[C{}H](C)C(=O)[O-])c1O", ["S"])
KET = "Cc1ncc(COP(=O)([O-])[O-])c(CN=C(C)C(=O)[O-])c1O"; PMP = "Cc1ncc(COP(=O)([O-])[O-])c(C[NH3+])c1O"; GLU = stereo("[O-]C(=O)CC[C{}H]([NH3+])C(=O)[O-]", ["S"])
P3["steps"]["transam"] = {"title": "Transamination with pyridoxal phosphate (Figure 29.17)", "note": "Section 29.9. Shown for alanine; Enz = the enzyme's lysine; amino acids L, checked with RDKit. Formal charges circled.", "steps": [
    {"d": [M(PLP_ENZ, "PLP bound to the enzyme's lysine (an imine)"), PLUS, M(ALA, "alanine")], "t": "<b>1. Transimination.</b> The amino acid's –NH₂ adds to the C=N of the PLP–lysine imine, and lysine leaves."},
    {"d": [M(EXT, "PLP–alanine imine")], "t": "<b>1 (cont.).</b> Now the amino acid is the imine partner of PLP."},
    {"d": [M(EXT, "PLP–alanine imine"), "Lys base →", M(KET, "PMP–pyruvate imine")], "t": "<b>2. Tautomerization.</b> Lysine removes the α proton; the pyridine ring (protonated in the enzyme, though drawn neutral here) is the electron sink; reprotonation next to the ring moves the C=N."},
    {"d": [M(KET, "PMP–pyruvate imine"), "+ H₂O →", M(PYR, "pyruvate (an α-keto acid)"), PLUS, M(PMP, "pyridoxamine phosphate (PMP)")], "t": "<b>3–4. Hydrolysis</b> gives the α-keto acid, which can enter the citric acid cycle."},
    {"d": [M(PMP, "PMP"), PLUS, M(AKG, "α-ketoglutarate"), "→ … →", M(PLP_ENZ, "PLP–enzyme"), PLUS, M(GLU, "glutamate")], "t": "<b>5.</b> The exact reverse with α-ketoglutarate regenerates PLP and makes glutamate. The nitrogen goes on to urea."}]}
STAT = [("atorvastatin (Lipitor)", "CC(C)c1c(C(=O)Nc2ccccc2)c(-c2ccccc2)c(-c2ccc(F)cc2)n1CC[C@@H](O)C[C@@H](O)CC(=O)O", "synthetic; the 3,5-dihydroxy acid mimics the reduced HMG unit"),
        ("simvastatin (Zocor)", "CCC(C)(C)C(=O)O[C@H]1C[C@@H](C)C=C2C=C[C@H](C)[C@H](CC[C@@H]3C[C@@H](O)CC(=O)O3)[C@H]21", "a lactone; opened in the body to the dihydroxy acid"),
        ("rosuvastatin (Crestor)", "CC(C)c1nc(N(C)S(C)(=O)=O)nc(-c2ccc(F)cc2)c1/C=C/[C@@H](O)C[C@@H](O)CC(=O)O", "synthetic; a pyrimidine with a sulfonamide"),
        ("pravastatin (Pravachol)", "CC[C@H](C)C(=O)O[C@H]1C[C@H](O)C=C2C=C[C@H](C)[C@H](CC[C@@H](O)C[C@@H](O)CC(=O)O)[C@H]21", "the open dihydroxy acid, with an extra –OH"),
        ("lovastatin (Mevacor)", "CC[C@H](C)C(=O)O[C@H]1C[C@@H](C)C=C2C=C[C@H](C)[C@H](CC[C@@H]3C[C@@H](O)CC(=O)O3)[C@H]21", "from a fungus; a lactone")]
P3["names"]["statins"] = {"title": "Name that statin (Chemistry Matters)", "note": "Structures from ChEMBL, drawn as the parent compounds.", "items": [{"mol": M(s, ""), "name": n, "why": w[0].upper() + w[1:] + "."} for n, s, w in STAT]}
HMG = stereo("C[C{}](O)(CC(=O)[O-])CC(=O)[Qs]", ["S"]); MEV = stereo("C[C{}](O)(CCO)CC(=O)[O-]", ["R"])
P3["steps"]["statin"] = {"title": "How statins work (Chemistry Matters)", "note": "Section 29.10. (3S)-HMG-CoA and (R)-mevalonate checked with RDKit. The live figure shows atorvastatin in the enzyme's crystal structure.", "steps": [
    {"d": [M(HMG, "(3S)-HMG-CoA"), "HMG-CoA reductase, 2 NADPH →", M(MEV, "(R)-mevalonate")], "t": "<b>1.</b> The rate-limiting step of cholesterol biosynthesis (Section 27.5). About 75% of blood cholesterol, about 1 gram a day, is made in the liver."},
    {"d": [M(STAT[0][1], "atorvastatin")], "t": "<b>2.</b> Statins block HMG-CoA reductase. Their 3,5-dihydroxy acid end looks like the reduced HMG unit and binds in its place. Since their introduction, coronary death rates have fallen markedly (33% in the U.S. in the following decade)."}]}
P3["bank"]["cycle"] = [
    ["The citric acid cycle oxidizes acetyl groups to:", ["CO₂", "pyruvate", "glucose", "lactate"], 0, "Section 29.7."],
    ["Acetyl CoA enters the cycle by an aldol reaction with:", ["oxaloacetate", "citrate", "malate", "α-ketoglutarate"], 0, "Step 1."],
    ["Aconitase converts citrate into:", ["isocitrate", "oxaloacetate", "succinate", "fumarate"], 0, "Through cis-aconitate."],
    ["Which steps release CO₂?", ["3 and 4", "1 and 2", "6 and 7", "5 and 8"], 0, "Isocitrate and α-ketoglutarate."],
    ["Step 4 of the cycle is most like:", ["pyruvate → acetyl CoA", "glycolysis step 4", "β-oxidation step 2", "transamination"], 0, "Oxidative decarboxylation."],
    ["Succinate → fumarate uses:", ["FAD", "NAD⁺", "GTP", "biotin"], 0, "Like β-oxidation step 1."],
    ["The cycle needs oxygen because:", ["NADH and FADH₂ must be reoxidized", "O₂ is a reactant in step 1", "CO₂ is made", "O₂ makes GTP"], 0, "Electron-transport chain."],
    ["Gluconeogenesis starts from:", ["pyruvate", "acetyl CoA", "fatty acids", "citrate"], 0, "Lactate, alanine or glycerol → pyruvate."],
    ["Pyruvate carboxylase uses which coenzyme?", ["biotin", "TPP", "PLP", "lipoamide"], 0, "A CO₂ carrier."],
    ["Fructose 1,6-bisphosphate → fructose 6-phosphate in gluconeogenesis is a:", ["hydrolysis", "transfer to ADP", "aldol", "isomerization"], 0, "Making ATP would be uphill."],
    ["Transamination uses the coenzyme:", ["pyridoxal phosphate", "thiamin diphosphate", "FAD", "biotin"], 0, "Vitamin B₆."],
    ["Most amino acids lose their nitrogen to:", ["α-ketoglutarate, giving glutamate", "pyruvate", "urea directly", "oxaloacetate only"], 0, "Section 29.9."],
    ["Statins inhibit:", ["HMG-CoA reductase", "citrate synthase", "lipase", "aldolase"], 0, "Chemistry Matters."]]

for name, data in (("learn-29-fats", P1), ("learn-29-glycolysis", P2), ("learn-29-cycle", P3)):
    d = os.path.join(HERE, name, "source"); os.makedirs(d, exist_ok=True)
    json.dump(data, open(os.path.join(d, "structures.json"), "w"), ensure_ascii=False)
    print(name, round(os.path.getsize(os.path.join(d, "structures.json")) / 1024), "KB")
