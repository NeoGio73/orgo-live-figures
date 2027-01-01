"""Structures and tool data for the three Chapter 27 section pages (RDKit).

Writes learn-27-fats (27.1-27.3), learn-27-terpenoids (27.4-27.5) and learn-27-steroids (27.6-27.7)
structures.json. Natural products use PubChem's isomeric SMILES; (R)-limonene, (1R,4R)-camphor,
(R)-mevalonate and (3S)-HMG-CoA were set by hand and checked with RDKit's CIP labeler, and every
fatty acid's double-bond geometry was checked the same way. "OPP" is the diphosphate group and
"SCoA" coenzyme A, abbreviated as in the textbook. Melting points, compositions, percentages and
other numbers are the textbook's (Tables 27.1-27.3).
Run: python3 learn_structures.py
"""
import json, os, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "tools"))
from molsvg import entry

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

# Table 27.1
FA = [("lauric acid", 12, 43.2, "CCCCCCCCCCCC(=O)O", "saturated"), ("myristic acid", 14, 53.9, "CCCCCCCCCCCCCC(=O)O", "saturated"),
      ("palmitic acid", 16, 63.1, "CCCCCCCCCCCCCCCC(=O)O", "saturated"), ("stearic acid", 18, 68.8, "CCCCCCCCCCCCCCCCCC(=O)O", "saturated"),
      ("arachidic acid", 20, 76.5, "CCCCCCCCCCCCCCCCCCCC(=O)O", "saturated"),
      ("palmitoleic acid", 16, -0.1, "CCCCCC/C=C\\CCCCCCCC(=O)O", "one cis C=C"), ("oleic acid", 18, 13.4, "CCCCCCCC/C=C\\CCCCCCCC(=O)O", "one cis C=C"),
      ("linoleic acid", 18, -12, "CCCCC/C=C\\C/C=C\\CCCCCCCC(=O)O", "two cis C=C"), ("linolenic acid", 18, -11, "CC/C=C\\C/C=C\\C/C=C\\CCCCCCCC(=O)O", "three cis C=C (omega-3)"),
      ("arachidonic acid", 20, -49.5, "CCCCC/C=C\\C/C=C\\C/C=C\\C/C=C\\CCCC(=O)O", "four cis C=C")]
S = {n: s for n, _c2, _m, s, _k in FA}
ELAIDIC = "CCCCCCCC/C=C/CCCCCCCC(=O)O"
GLYCEROL = "OCC(O)CO"
TAG = "CCCCCCCCCCCCCCCCCC(=O)OCC(OC(=O)CCCCCCC/C=C\\CCCCCCCC)COC(=O)CCCCCCC/C=C\\C/C=C\\CCCCC"   # stearoyl, oleoyl, linoleoyl (the textbook's example)
TRISTEARIN = "CCCCCCCCCCCCCCCCCC(=O)OCC(OC(=O)CCCCCCCCCCCCCCCCC)COC(=O)CCCCCCCCCCCCCCCCC"
NA_STEARATE = "CCCCCCCCCCCCCCCCCC(=O)[O-].[Na+]"
WAX = "CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCOC(=O)CCCCCCCCCCCCCCC"

# ================================================================ page 1: 27.1-27.3
P1 = {"names": {}, "bars": {}, "steps": {}, "rx": {}, "bank": {}}
P1["names"]["fa"] = {"title": "Name that fatty acid (Table 27.1)", "note": "Structures from Table 27.1; the double-bond geometry of each was checked with RDKit.", "items": [
    {"mol": M(s, ""), "name": n, "why": f"C{c}, {k}; mp {m:g} °C.".replace("mp -", "mp −")} for n, c, m, s, k in FA]}
P1["bars"]["mp"] = {"title": "Melting points of fatty acids (Table 27.1)", "unit": "°C", "keyA": "melting point", "keyB": "",
    "rows": [[f"{n.replace(' acid', '')} (C{c})", m, "", 0] for n, c, m, s, k in FA],
    "text": "Saturated acids melt higher as the chain grows. Each cis double bond puts a kink in the chain, the molecules pack less well, and the melting point drops: stearic 68.8 °C, oleic 13.4 °C, linoleic −12 °C.",
    "note": "Values from Table 27.1."}
SRC = [("lard", 1, 25, 15, 50, 6, 0), ("butter", 10, 25, 10, 25, 5, 2), ("human fat", 3, 25, 8, 46, 10, 1), ("whale blubber", 8, 12, 3, 35, 10, 0),
       ("coconut", 18, 8, 2, 6, 1, 50), ("corn", 1, 10, 4, 35, 45, 0), ("olive", 1, 5, 5, 80, 7, 0), ("peanut", 0, 7, 5, 60, 20, 0)]
P1["bars"]["sources"] = {"title": "Fats and oils: saturated or unsaturated? (Table 27.2)", "unit": "%", "keyA": "C₁₂–C₁₈ saturated acids", "keyB": "C₁₈ unsaturated acids (oleic + linoleic)",
    "rows": [[f"{n}: saturated", my + pa + st + la, "unsaturated", ol + li] for n, my, pa, st, ol, li, la in SRC],
    "text": "Coconut oil is the exception among vegetable oils: mostly saturated (half of it lauric acid). Olive, corn and peanut oils are mostly unsaturated, which is why they are liquids.",
    "note": "Sums of the columns of Table 27.2 (approximate compositions)."}
P1["steps"]["tag"] = {"title": "Fats and oils are triacylglycerols", "note": "Section 27.1. The textbook's example triacylglycerol.", "steps": [
    {"d": [M(GLYCEROL, "glycerol"), "+ 3 fatty acids →", M(TAG, "a triacylglycerol")], "t": "<b>1.</b> A fat or oil is a triester of glycerol with three long-chain fatty acids. The textbook's example has three different ones: a stearoyl group (saturated), an oleoyl group (one cis C=C) and a linoleoyl group (two cis C=C)."},
    {"d": [M(S["stearic acid"], "stearic acid"), M(S["oleic acid"], "oleic acid (cis)")], "t": "<b>2.</b> Fatty acids are unbranched with an even number of carbons, usually 12 to 20; their double bonds are mostly <i>Z</i> (cis)."},
    {"d": [M(TAG, "triacylglycerol"), "NaOH, H₂O →", M(GLYCEROL, "glycerol"), "+ 3 fatty acid salts"], "t": "<b>3.</b> Hydrolysis with aqueous NaOH gives back glycerol and the three fatty acids (as their salts). Fats store about six times as much energy as an equal weight of hydrated glycogen."}]}
P1["rx"]["fats"] = {"title": "Reactions of fats and oils", "q": "What forms from", "note": "Sections 27.1 and 27.2.", "cases": [
    case("oleic acid + H₂", [M(S["oleic acid"], "oleic acid")], "H₂, Ni catalyst, heat", [M(S["stearic acid"], "stearic acid")], "Catalytic hydrogenation saturates the C=C: a liquid oil becomes a solid fat.", alt=["linoleic acid"], drill="oleic acid"),
    case("linoleic acid, partial hydrogenation", [M(S["linoleic acid"], "linoleic acid")], "H₂, catalyst", [M(ELAIDIC, "elaidic acid (trans)")], "One C=C is reduced and the other isomerizes from cis to trans: a trans fat. The product is a mixture: some molecules keep a cis C=C (oleic acid), some are fully saturated, and some are trans. The FDA no longer considers trans fats safe (2015).", alt=["linolenic acid"], answer="a mixture that includes trans fats such as elaidic acid", class_answer=True, drill="linoleic acid"),
    case("tristearin + NaOH (saponification)", [M(TRISTEARIN, "tristearin")], "NaOH, H₂O", [M(NA_STEARATE, "sodium stearate (soap), ×3"), PLUS, M(GLYCEROL, "glycerol")], "Saponification: base hydrolysis of the three esters gives soap (carboxylate salts) and glycerol.", alt=["stearic acid + glycerol"], drill="tristearin"),
    case("triacontyl hexadecanoate (beeswax) + NaOH", [M(WAX, "triacontyl hexadecanoate")], "NaOH, H₂O", [M("CCCCCCCCCCCCCCCC(=O)[O-].[Na+]", "sodium hexadecanoate"), PLUS, M("CCCCCCCCCCCCCCCCCCCCCCCCCCCCCCO", "1-triacontanol")], "A wax is an ester of a long-chain acid (C₁₆) and a long-chain alcohol (C₃₀); hydrolysis gives both back.", alt=["glycerol"], drill="triacontyl hexadecanoate (beeswax)")]}
P1["steps"]["soap"] = {"title": "How soap works (Figure 27.2)", "note": "Section 27.2. Formal charges circled.", "steps": [
    {"d": [M(NA_STEARATE, "sodium stearate, a soap")], "t": "<b>1.</b> A soap molecule has an ionic, hydrophilic head (–CO₂⁻) and a long, nonpolar, hydrophobic tail."},
    {"d": ["tails inside, heads outside → a micelle around a grease droplet"], "t": "<b>2.</b> In water the tails cluster inside a ball, a <b>micelle</b>, with the heads on the surface in the water. Grease dissolves in the oily center and is rinsed away."},
    {"d": [M(NA_STEARATE, "sodium stearate"), "+ Ca²⁺ → (C₁₇H₃₅CO₂⁻)₂Ca²⁺, calcium stearate (scum)"], "t": "<b>3.</b> In hard water, Ca²⁺ and Mg²⁺ turn the soluble sodium salts into insoluble ones: bathtub ring and gray laundry."},
    {"d": [M("CCCCCCCCCCCCc1ccc(cc1)S(=O)(=O)[O-].[Na+]", "a sodium alkylbenzenesulfonate (detergent)")], "t": "<b>4.</b> Synthetic detergents work the same way, but their sulfonate heads don't form insoluble calcium or magnesium salts, so they leave no scum."}]}
PA_TAILS = "CCCCCCCCCCCCCCCC(=O)OC[C@@H](OC(=O)CCCCCCC/C=C\\CCCCCCCC)"
P1["steps"]["phospho"] = {"title": "Phospholipids (Section 27.3)", "note": "Drawn with a palmitoyl group (saturated) at C1 and an oleoyl group (unsaturated) at C2, as is typical; each has R configuration at C2, checked with RDKit. Formal charges circled.", "steps": [
    {"d": [M(PA_TAILS + "COP(=O)(O)O", "a phosphatidic acid")], "t": "<b>1.</b> Glycerophospholipids are built on phosphatidic acid: glycerol esterified to two fatty acids and one phosphoric acid. The C1 acyl group is usually saturated and the C2 one unsaturated; C2 is <i>R</i> (L)."},
    {"d": [M(PA_TAILS + "COP(=O)([O-])OCC[N+](C)(C)C", "a phosphatidylcholine (lecithin)")], "t": "<b>2.</b> The phosphate is also bonded to an amino alcohol: choline gives phosphatidylcholine…"},
    {"d": [M(PA_TAILS + "COP(=O)([O-])OCC[NH3+]", "a phosphatidylethanolamine")], "t": "<b>3.</b> …ethanolamine gives phosphatidylethanolamine, and serine phosphatidylserine."},
    {"d": [M("CCCCCCCCCCCCC/C=C/[C@H]([C@H](CO)N)O", "sphingosine"), "→", M("CCCCCCCCCCCCC/C=C/[C@H]([C@H](COP(=O)([O-])OCC[N+](C)(C)C)NC(=O)CCCCCCCCCCCCCCCCC)O", "a sphingomyelin")], "t": "<b>4.</b> Sphingomyelins use sphingosine as the backbone; they are abundant in the coating around nerve fibers."},
    {"d": ["polar heads | nonpolar tails ‖ nonpolar tails | polar heads"], "t": "<b>5.</b> Like soaps, phospholipids have polar heads and nonpolar tails. In cell membranes (50–60% phospholipid) they form a <b>lipid bilayer</b> about 5.0 nm thick, tails inside: a barrier to water and ions (Figure 27.3)."}]}
P1["bank"]["fats"] = [
    ["Lipids are defined by their:", ["solubility in nonpolar solvents", "structure", "ester groups", "molecular weight"], 0, "A physical property, not a structure."],
    ["A wax is an ester of a long-chain acid and a long-chain:", ["alcohol", "amine", "glycerol", "phosphate"], 0, "Section 27.1."],
    ["Fats and oils are:", ["triesters of glycerol", "esters of cholesterol", "phosphates", "amides"], 0, "Triacylglycerols."],
    ["Natural fatty acids usually have:", ["an even number of carbons and cis C=C", "an odd number of carbons", "branched chains", "trans C=C"], 0, "Section 27.1."],
    ["Which melts lowest?", ["linoleic acid", "stearic acid", "palmitic acid", "oleic acid"], 0, "Two cis double bonds: −12 °C."],
    ["Vegetable oils are liquids mainly because their fatty acids are:", ["unsaturated, with kinks", "shorter", "more polar", "esters of cholesterol"], 0, "Kinks stop packing."],
    ["An omega-3 fatty acid has a C=C:", ["three carbons from the noncarboxyl end", "at C3", "three in total", "trans"], 0, "Linolenic acid."],
    ["Partial hydrogenation of vegetable oils can produce:", ["trans fatty acids", "cholesterol", "glycerol only", "omega-3 acids"], 0, "Cis–trans isomerization."],
    ["Saponification of a fat gives:", ["glycerol and soap", "cholesterol", "a wax", "phospholipids"], 0, "Section 27.2."],
    ["In a micelle, the hydrocarbon tails are:", ["inside, away from water", "outside, in the water", "bonded to each other", "ionized"], 0, "Section 27.2."],
    ["Soaps form scum in hard water because:", ["Ca²⁺ and Mg²⁺ carboxylates are insoluble", "they hydrolyze", "they oxidize", "they lose their tails"], 0, "Section 27.2."],
    ["Phospholipids are esters of:", ["phosphoric acid", "sulfuric acid", "cholesterol", "glucose"], 0, "Section 27.3."],
    ["A lipid bilayer is about:", ["5.0 nm thick", "5.0 μm thick", "0.5 nm thick", "50 nm thick"], 0, "50 Å."]]

# ================================================================ page 2: 27.4-27.5
P2 = {"names": {}, "bars": {}, "steps": {}, "bank": {}}
PG = {"arachidonic acid": "CCCCC/C=C\\C/C=C\\C/C=C\\C/C=C\\CCCC(=O)O",
      "PGE₁": "CCCCC[C@@H](/C=C/[C@H]1[C@@H](CC(=O)[C@@H]1CCCCCCC(=O)O)O)O",
      "PGE₂": "CCCCC[C@@H](/C=C/[C@H]1[C@@H](CC(=O)[C@@H]1C/C=C\\CCCC(=O)O)O)O",
      "PGH₂": "CCCCC[C@@H](/C=C/[C@H]1[C@H]2C[C@@H]([C@@H]1C/C=C\\CCCC(=O)O)OO2)O",
      "PGI₂ (prostacyclin)": "CCCCC[C@@H](/C=C/[C@H]1[C@@H](C[C@H]2[C@@H]1C/C(=C/CCCC(=O)O)/O2)O)O",
      "TXA₂": "CCCCC[C@@H](/C=C/[C@@H]1[C@H]([C@@H]2C[C@@H](O2)O1)C/C=C\\CCCC(=O)O)O",
      "LTE₄": "CCCCC/C=C\\C/C=C\\C=C\\C=C\\[C@H]([C@H](CCCC(=O)O)O)SC[C@@H](C(=O)O)N"}
P2["steps"]["eico"] = {"title": "Eicosanoids from arachidonic acid (Figure 27.4)", "note": "Section 27.4. Structures from PubChem.", "steps": [
    {"d": [M(PG["arachidonic acid"], "arachidonic acid (C20)")], "t": "<b>1.</b> All eicosanoids come from arachidonic acid, 5,8,11,14-eicosatetraenoic acid. Carbons are numbered from the –CO₂H (C1) to the –CH₃ (C20)."},
    {"d": [M(PG["PGE₁"], "PGE₁"), M(PG["PGE₂"], "PGE₂")], "t": "<b>2. Prostaglandins (PG)</b> have a cyclopentane ring with two side chains. The letter gives the ring's substitution pattern and the subscript the number of C=C: PGE₁ has one, PGE₂ two."},
    {"d": [M(PG["PGI₂ (prostacyclin)"], "PGI₂ (prostacyclin)")], "t": "<b>3.</b> PGI₂ (prostacyclin) has an extra oxygen ring fused to the cyclopentane."},
    {"d": [M(PG["TXA₂"], "thromboxane A₂ (TXA₂)")], "t": "<b>4. Thromboxanes (TX)</b> have a six-membered ring containing oxygen. (The textbook's figure lists \"thromboxane E₂\"; thromboxane A₂, the common one, is drawn here.)"},
    {"d": [M(PG["LTE₄"], "leukotriene E₄ (LTE₄)")], "t": "<b>5. Leukotrienes (LT)</b> are acyclic."}]}
P2["steps"]["pghs"] = {"title": "From arachidonic acid to PGE₂", "note": "Section 27.4 and Figure 27.6. Structures from PubChem.", "steps": [
    {"d": [M(PG["arachidonic acid"], "arachidonic acid"), "PGH synthase (COX), 2 O₂ →", M(PG["PGH₂"], "PGH₂")], "t": "<b>1.</b> PGH synthase, also called cyclooxygenase (COX), adds O₂ to give PGG₂ and then reduces its –OOH to the alcohol, PGH₂. COX-1 makes prostaglandins for normal body functions; COX-2 makes extra ones in inflammation."},
    {"d": [M(PG["PGH₂"], "PGH₂"), "PGE synthase →", M(PG["PGE₂"], "PGE₂")], "t": "<b>2.</b> PGE synthase isomerizes PGH₂ to PGE₂: the O–O bridge opens to a ketone and an alcohol (Figure 27.6). Prostaglandins lower blood pressure, affect clotting, control inflammation and stimulate uterine contractions."}]}
TERP = [("camphor", "CC1(C)[C@@H]2CC[C@@]1(C)C(=O)C2", "monoterpenoid, C10"), ("patchouli alcohol", "C[C@H]1CC[C@@]2([C@@]3([C@H]1C[C@H](C2(C)C)CC3)C)O", "sesquiterpenoid, C15"),
        ("lanosterol", "C[C@H](CCC=C(C)C)[C@H]1CC[C@@]2([C@@]1(CCC3=C2CC[C@@H]4[C@@]3(CC[C@@H](C4(C)C)O)C)C)C", "triterpenoid, C30"),
        ("β-carotene", "CC1=C(C(CCC1)(C)C)/C=C/C(=C/C=C/C(=C/C=C/C=C(/C=C/C=C(/C=C/C2=C(CCCC2(C)C)C)\\C)\\C)/C)/C", "tetraterpenoid, C40"),
        ("(R)-limonene", "CC1=CC[C@@H](CC1)C(=C)C", "monoterpenoid, C10 (citrus oils)"), ("geraniol", "CC(=CCC/C(=C/CO)/C)C", "monoterpenoid, C10 (rose oil)"),
        ("α-terpineol", "CC1=CCC(CC1)C(C)(C)O", "monoterpenoid, C10"), ("squalene", "CC(=CCC/C(=C/CC/C(=C/CC/C=C(/CC/C=C(/CCC=C(C)C)\\C)\\C)/C)/C)C", "triterpene, C30")]
P2["names"]["terp"] = {"title": "Name that terpenoid", "note": "Figure 27.7 and Section 27.5. Structures from PubChem; limonene and camphor drawn as the natural (R) and (1R,4R) enantiomers.", "items": [
    {"mol": M(s, ""), "name": n, "why": f"A {k}: a multiple of five carbons, from isopentenyl diphosphate."} for n, s, k in TERP]}
P2["bars"]["classes"] = {"title": "Terpenoid classes", "unit": "C atoms", "keyA": "carbons", "keyB": "",
    "rows": [["monoterpenoids", 10, "", 0], ["sesquiterpenoids", 15, "", 0], ["diterpenoids", 20, "", 0], ["triterpenoids", 30, "", 0], ["tetraterpenoids", 40, "", 0]],
    "text": "Two, three, four, six and eight isopentenyl diphosphate units. C30 and C40 terpenoids are made by joining two C15 or two C20 units.", "note": "Section 27.5."}
ACCOA, AACOA = "CC(=O)[Qs]", "CC(=O)CC(=O)[Qs]"
HMG = "C[C@](O)(CC(=O)O)CC(=O)[Qs]"   # (3S), checked with RDKit using SH for SCoA
MEV = "C[C@@](O)(CCO)CC(=O)O"   # (R)
IPP, DMAPP = "C=C(C)CC[Qp]", "CC(C)=CC[Qp]"
P2["steps"]["mevalonate"] = {"title": "The mevalonate pathway (Figure 27.8)", "note": "Section 27.5. SCoA is coenzyme A and OPP the diphosphate group, as in the textbook; acids are drawn uncharged.", "steps": [
    {"d": [M(ACCOA, "acetyl CoA"), "×2, Claisen →", M(AACOA, "acetoacetyl CoA")], "t": "<b>1. Claisen condensation.</b> An acetyl group is first bound to a cysteine –SH of acetoacetyl-CoA acetyltransferase; the enolate of a second acetyl CoA attacks it."},
    {"d": [M(AACOA, "acetoacetyl CoA"), "+ acetyl CoA, aldol →", M(HMG, "(3S)-HMG-CoA")], "t": "<b>2. Aldol-like addition</b> of a third acetyl CoA enolate (HMG-CoA synthase) gives (3<i>S</i>)-3-hydroxy-3-methylglutaryl CoA."},
    {"d": [M(HMG, "(3S)-HMG-CoA"), "2 NADPH →", M(MEV, "(R)-mevalonate")], "t": "<b>3. Reduction</b> by HMG-CoA reductase with two NADPH: a hydride replaces SCoA (giving an aldehyde), and a second hydride reduces the aldehyde to the alcohol."},
    {"d": [M(MEV, "(R)-mevalonate"), "2 ATP →", M("C[C@@](O)(CC[Qp])CC(=O)O", "mevalonate 5-diphosphate")], "t": "<b>4a. Two phosphorylations</b> by ATP put a diphosphate on the primary –OH."},
    {"d": [M("C[C@@](O)(CC[Qp])CC(=O)O", "mevalonate 5-diphosphate"), "ATP; −CO₂, −phosphate →", M(IPP, "isopentenyl diphosphate (IPP)")], "t": "<b>4b.</b> A third ATP phosphorylates the tertiary –OH, which leaves (S<sub>N</sub>1-like) to give a tertiary carbocation; the cation pulls electrons as a β carbonyl would, and CO₂ leaves: isopentenyl diphosphate."}]}
GPP = "CC(C)=CCC/C(C)=C/C[Qp]"; FPP = "CC(C)=CCC/C(C)=C/CC/C(C)=C/C[Qp]"
P2["steps"]["ipp"] = {"title": "From IPP to GPP and FPP (Figures 27.9 and 27.10)", "note": "Section 27.5. Formal charges circled; OPP is the diphosphate group. The live figure computes the two carbocations.", "steps": [
    {"d": [M(IPP, "IPP"), "+ H⁺ →", M("C[C+](C)CC[Qp]", "tertiary carbocation"), "− H⁺ →", M(DMAPP, "DMAPP")], "t": "<b>1. IPP isomerase.</b> A cysteine protonates the IPP double bond to give a tertiary carbocation; a glutamate removes a proton from the neighboring CH₂ (C2) to give dimethylallyl diphosphate (DMAPP). The enzyme hides the cation deep in its pocket."},
    {"d": [M(DMAPP, "DMAPP"), "→", M("CC(C)=C[CH2+]", "allylic carbocation"), "+ PPᵢ"], "t": "<b>2.</b> With Mg²⁺, DMAPP's allylic diphosphate leaves (S<sub>N</sub>1-like): the cation's positive charge is shared by two carbons."},
    {"d": [M("CC(C)=C[CH2+]", "allylic cation"), PLUS, M(IPP, "IPP"), "→ − H⁺ →", M(GPP, "geranyl diphosphate (GPP), C10")], "t": "<b>3.</b> The IPP double bond attacks the cation, and loss of a proton gives geranyl diphosphate (farnesyl diphosphate synthase). Its alcohol, geraniol, is in rose oil."},
    {"d": [M(GPP, "GPP"), "+ IPP →", M(FPP, "farnesyl diphosphate (FPP), C15")], "t": "<b>4.</b> The same coupling with another IPP gives farnesyl diphosphate. Two FPP join to make squalene (C30), the parent of the triterpenoids and steroids."}]}
LPP = "C=CC(C)(CCC=C(C)C)[Qp]"
TERPINYL = "CC1=CCC(CC1)[C+](C)C"
P2["steps"]["limonene"] = {"title": "Limonene and α-terpineol from GPP (Figure 27.11 and Worked Example 27.1)", "note": "Section 27.5. Formal charges circled.", "steps": [
    {"d": [M(GPP, "geranyl diphosphate"), "⇌", M(LPP, "linalyl diphosphate (LPP)")], "t": "<b>1.</b> GPP ionizes to an allylic cation and recombines at the other end, giving linalyl diphosphate. The C2–C3 double bond is now a single bond, so the chain can turn and cyclize."},
    {"d": [M(LPP, "LPP"), "− OPP →", M(TERPINYL, "a cyclic tertiary cation")], "t": "<b>2.</b> LPP ionizes again, and the cationic carbon adds to the far double bond: a six-membered ring and a new tertiary cation."},
    {"d": [M(TERPINYL, "cation"), "− H⁺ →", M("CC1=CC[C@@H](CC1)C(=C)C", "(R)-limonene")], "t": "<b>3.</b> Losing a proton gives limonene, found in citrus oils."},
    {"d": [M(TERPINYL, "cation"), "+ H₂O, − H⁺ →", M("CC1=CCC(CC1)C(C)(C)O", "α-terpineol")], "t": "<b>4. Worked Example 27.1:</b> if water captures the same cation instead, the product is α-terpineol."}]}
P2["bank"]["terp"] = [
    ["Prostaglandins are made biologically from:", ["arachidonic acid", "cholesterol", "stearic acid", "squalene"], 0, "Section 27.4."],
    ["The subscript in PGE₂ gives the number of:", ["C=C double bonds", "rings", "oxygens", "carbons"], 0, "Section 27.4."],
    ["Which eicosanoids are acyclic?", ["leukotrienes", "prostaglandins", "thromboxanes", "all of them"], 0, "Section 27.4."],
    ["COX-2 inhibitors such as Vioxx were designed to reduce:", ["inflammation", "blood clotting", "cholesterol", "fever only"], 0, "COX-2 makes prostaglandins in inflammation."],
    ["Every terpenoid has a number of carbons that is a multiple of:", ["5", "2", "6", "10"], 0, "From the C5 unit IPP."],
    ["A sesquiterpenoid has how many carbons?", ["15", "10", "20", "30"], 0, "Three IPP units."],
    ["The mevalonate pathway starts from:", ["acetyl CoA", "glucose", "arachidonic acid", "glycerol"], 0, "Three acetyl CoA."],
    ["HMG-CoA is reduced to mevalonate by:", ["NADPH", "ATP", "FADH₂", "water"], 0, "Two NADPH."],
    ["IPP isomerase converts IPP to DMAPP through a:", ["tertiary carbocation", "carbanion", "radical", "epoxide"], 0, "Section 27.5."],
    ["Geranyl diphosphate has how many carbons?", ["10", "5", "15", "20"], 0, "DMAPP + IPP."],
    ["Squalene is made from two molecules of:", ["farnesyl diphosphate", "geranyl diphosphate", "IPP", "lanosterol"], 0, "C15 + C15."],
    ["Limonene comes from GPP by way of:", ["linalyl diphosphate and a cationic cyclization", "an aldol reaction", "a Diels–Alder reaction", "an epoxide opening"], 0, "Figure 27.11."]]

# ================================================================ page 3: 27.6-27.7
P3 = {"names": {}, "bars": {}, "steps": {}, "bank": {}}
CHOL = "C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C"
P3["steps"]["decalin"] = {"title": "Steroid rings: cis and trans fusion (Figure 27.12)", "note": "Section 27.6. The live figure computes both decalins and cholesterol's two C3 epimers.", "steps": [
    {"d": [M("C1CC[C@H]2CCCC[C@H]2C1", "cis-decalin"), M("C1CC[C@@H]2CCCC[C@H]2C1", "trans-decalin")], "t": "<b>1.</b> Two cyclohexane rings can share a bond cis (both ring-junction H on one side, cis-decalin) or trans (on opposite sides, trans-decalin)."},
    {"d": [M("C1CCC2C(C1)CCC1C2CCC2CCCC12", "the steroid skeleton")], "t": "<b>2.</b> A steroid has four fused rings, A, B and C (six-membered) and D (five-membered), lettered from the lower left. The six-membered rings are chairs that can't ring-flip."},
    {"d": [M(CHOL, "cholesterol")], "t": "<b>3.</b> The A–B fusion can be cis or trans; B–C and C–D are usually trans. Substituents are axial or equatorial, and equatorial is usually better: cholesterol's –OH is equatorial."}]}
HORM = [("testosterone", "C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2O)CCC4=CC(=O)CC[C@]34C", "an androgen (male sex hormone)"),
        ("androsterone", "C[C@]12CC[C@H](C[C@@H]1CC[C@@H]3[C@@H]2CC[C@]4([C@H]3CCC4=O)C)O", "an androgen"),
        ("androstenedione", "C[C@]12CCC(=O)C=C1CC[C@@H]3[C@@H]2CC[C@]4([C@H]3CCC4=O)C", "a minor androgen"),
        ("estrone", "C[C@]12CC[C@H]3[C@H]([C@@H]1CCC2=O)CCC4=C3C=CC(=C4)O", "an estrogen: aromatic A ring"),
        ("estradiol", "C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@@H]2O)CCC4=C3C=CC(=C4)O", "an estrogen: aromatic A ring"),
        ("progesterone", "CC(=O)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CCC4=CC(=O)CC[C@]34C)C", "a progestin"),
        ("aldosterone", "C[C@]12CCC(=O)C=C1CC[C@@H]3[C@@H]2[C@H](C[C@]4([C@H]3CC[C@@H]4C(=O)CO)C=O)O", "a mineralocorticoid (Na⁺/K⁺ balance)"),
        ("hydrocortisone", "C[C@]12CCC(=O)C=C1CC[C@@H]3[C@@H]2[C@H](C[C@]4([C@H]3CC[C@@]4(C(=O)CO)O)C)O", "a glucocorticoid (glucose metabolism, inflammation)"),
        ("ethynylestradiol", "C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@]2(C#C)O)CCC4=C3C=CC(=C4)O", "a synthetic estrogen (birth control)"),
        ("norethindrone", "C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@]2(C#C)O)CCC4=CC(=O)CC[C@H]34", "a synthetic progestin"),
        ("methandrostenolone", "C[C@]12CC[C@H]3[C@H]([C@@H]1CC[C@]2(C)O)CCC4=CC(=O)C=C[C@]34C", "an anabolic steroid (Dianabol)")]
P3["names"]["hormones"] = {"title": "Name that steroid", "note": "Section 27.6. Structures from PubChem.", "items": [{"mol": M(s, ""), "name": n, "why": f"{w[0].upper() + w[1:]}."} for n, s, w in HORM]}
OXSQ = "CC(=CCC/C(=C/CC/C(=C/CC/C=C(\\C)/CC/C=C(\\C)/CC[C@H]1C(O1)(C)C)/C)/C)C"
LANO = "C[C@H](CCC=C(C)C)[C@H]1CC[C@@]2([C@@]1(CCC3=C2CC[C@@H]4[C@@]3(CC[C@@H](C4(C)C)O)C)C)C"
SQUALENE = "CC(=CCC/C(=C/CC/C(=C/CC/C=C(/CC/C=C(/CCC=C(C)C)\\C)\\C)/C)/C)C"
P3["steps"]["lanosterol"] = {"title": "From squalene to lanosterol and cholesterol (Figures 27.13–27.15)", "note": "Section 27.7. Structures from PubChem; (3S)-2,3-oxidosqualene set with RDKit.", "steps": [
    {"d": [M(FPP, "farnesyl diphosphate"), "×2 →", M(SQUALENE, "squalene (C30)")], "t": "<b>1.</b> Reductive dimerization of two farnesyl diphosphates gives squalene, an open-chain, achiral hydrocarbon."},
    {"d": [M(SQUALENE, "squalene"), "O₂, NADPH, FAD →", M(OXSQ, "(3S)-2,3-oxidosqualene")], "t": "<b>2.</b> Squalene epoxidase epoxidizes one end. A flavin hydroperoxide delivers the oxygen, much as a peroxyacid does in the laboratory."},
    {"d": ["epoxide protonated (Asp) → four cationic cyclizations → protosteryl cation"], "t": "<b>3.</b> Oxidosqualene-lanosterol cyclase folds the chain and protonates the epoxide; each double bond in turn adds to the carbocation before it, closing rings A, B, C and D. The third closure gives a secondary cation at C13 rather than the tertiary one at C14 (non-Markovnikov), probably stabilized by an aromatic ring in the enzyme."},
    {"d": ["hydride shifts C17→C20 and C13→C17; methyl shifts C14→C13 and C8→C14; His removes H from C9"], "t": "<b>4.</b> Two hydride and two methyl shifts move the positive charge to C8, and a histidine removes the proton on C9."},
    {"d": [M(LANO, "lanosterol"), "→", M(CHOL, "cholesterol")], "t": "<b>5.</b> Lanosterol: six new C–C bonds, four rings and seven chirality centers from an achiral chain, with only two enzymes. Further steps give cholesterol, the precursor of all other steroids."}]}
P3["bars"]["lipo"] = {"title": "Lipoproteins (Table 27.3)", "unit": "%", "keyA": "lipid", "keyB": "protein",
    "rows": [["VLDL (0.930–1.006 g/mL): lipid", 90, "protein", 10], ["LDL (1.019–1.063 g/mL): lipid", 75, "protein", 25], ["HDL (1.063–1.210 g/mL): lipid", 67, "protein", 33]],
    "text": "More protein, higher density. LDL carries cholesterol to the tissues (optimal below 100 mg/dL); HDL carries it away (optimal above 60 mg/dL).", "note": "Values from Table 27.3 (Chemistry Matters)."}
P3["bank"]["steroids"] = [
    ["A steroid has how many fused rings?", ["four", "three", "five", "two"], 0, "A, B, C and D."],
    ["Steroid rings B–C and C–D are usually fused:", ["trans", "cis", "either equally", "through oxygen"], 0, "Section 27.6."],
    ["In trans-decalin, the ring-junction hydrogens are:", ["on opposite sides", "on the same side", "both axial to one ring only", "absent"], 0, "Section 27.6."],
    ["Cholesterol's –OH is:", ["equatorial", "axial", "on ring D", "a phenol"], 0, "Section 27.6."],
    ["Estrogens differ from androgens in having:", ["an aromatic A ring", "no D ring", "a carboxylic acid", "five rings"], 0, "Estrone and estradiol."],
    ["Which is a glucocorticoid?", ["hydrocortisone", "aldosterone", "testosterone", "estradiol"], 0, "Glucose metabolism and inflammation."],
    ["Aldosterone regulates:", ["Na⁺ and K⁺ balance", "glucose", "puberty", "the menstrual cycle"], 0, "A mineralocorticoid."],
    ["Most birth control pills combine a synthetic estrogen and a synthetic:", ["progestin", "androgen", "glucocorticoid", "prostaglandin"], 0, "Ethynylestradiol and norethindrone."],
    ["Steroids are made biologically from the triterpenoid:", ["lanosterol", "limonene", "camphor", "β-carotene"], 0, "Section 27.7."],
    ["The cyclization of oxidosqualene to lanosterol makes how many new rings?", ["four", "two", "six", "one"], 0, "Section 27.7."],
    ["A low level of which lipoprotein is good?", ["LDL", "HDL", "both", "neither"], 0, "Low LDL, high HDL."]]

for name, data in (("learn-27-fats", P1), ("learn-27-terpenoids", P2), ("learn-27-steroids", P3)):
    d = os.path.join(HERE, name, "source"); os.makedirs(d, exist_ok=True)
    json.dump(data, open(os.path.join(d, "structures.json"), "w"), ensure_ascii=False)
    print(name, round(os.path.getsize(os.path.join(d, "structures.json")) / 1024), "KB")
