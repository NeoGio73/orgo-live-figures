"""Structures and tool data for the three Chapter 6 section pages (RDKit).

Writes learn-6-1 (6.1-6.3), learn-6-4 (6.4-6.6) and learn-6-7 (6.7-6.11 and Chemistry Matters) structures.json.
Equilibrium and thermodynamic values, bond strengths (Table 6.3) and the drug-discovery statistics are the textbook's.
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

# ================================================================ page 1: 6.1-6.3
P1 = {"steps": {}, "bank": {}}
P1["steps"]["kinds"] = {"title": "Four kinds of organic reactions (Section 6.1)", "note": "Addition, elimination, substitution, rearrangement.", "steps": [
    {"d": [M("C=C", "ethylene"), "+ HBr →", M("CCBr", "bromoethane")], "t": "<b>Addition:</b> two reactants add together to give one product, with no atoms left over."},
    {"d": [M("OC1CCCCC1", "cyclohexanol"), "→ (acid)", M("C1=CCCCC1", "cyclohexene"), "+ H₂O"], "t": "<b>Elimination:</b> the reverse of addition. One reactant splits into two products, often with a small molecule such as water or HBr."},
    {"d": [M("COC(C)=O", "methyl acetate"), "+ H₂O →", M("CC(=O)O", "acetic acid"), "+", M("CO", "methanol")], "t": "<b>Substitution:</b> two reactants exchange parts to give two new products, as in the metabolism of dietary fats."},
    {"d": [M("O=C(CO)COP(=O)(O)O", "dihydroxyacetone phosphate"), "→", M("O=C[C@H](O)COP(=O)(O)O", "glyceraldehyde 3-phosphate")], "t": "<b>Rearrangement:</b> one reactant reorganizes into an isomer, here a step of glycolysis."}]}
P1["steps"]["mechanism"] = {"title": "Mechanisms: how bonds break and form (Section 6.2)", "note": "Full-headed arrow: two electrons. Fishhook: one electron.", "steps": [
    {"d": ["A : B → A⁺ + :B⁻  (heterolytic, full-headed arrow)"], "t": "<b>Heterolytic</b> (unsymmetrical) bond breaking: both electrons go to one fragment, leaving the other with a vacant orbital."},
    {"d": ["A : B → A· + ·B  (homolytic, fishhook arrows)"], "t": "<b>Homolytic</b> (symmetrical) bond breaking: one electron goes to each fragment."},
    {"d": ["A⁺ + :B⁻ → A : B  (polar)", "A· + ·B → A : B  (radical)"], "t": "<b>Bonds form</b> the same two ways. Unsymmetrical breaking and making are <b>polar reactions</b>, the most common kind; symmetrical ones are <b>radical reactions</b>. A <b>radical</b> has an unpaired electron. Pericyclic reactions, a third kind, come in Chapter 30."}]}
P1["steps"]["polar"] = {"title": "Polar reactions: nucleophiles and electrophiles (Section 6.3)", "note": "Electron-rich sites react with electron-poor sites.", "steps": [
    {"d": [M("CCl", "chloromethane: δ+ carbon"), M("C[Li]", "methyllithium: δ− carbon")], "t": "<b>Bond polarity.</b> Carbon bonded to O, N, F or Cl is δ+; carbon bonded to a metal is δ−. Carbon is always positively polarized except when bonded to a metal."},
    {"d": [M("CO", "methanol"), "+ H⁺ →", M("C[OH2+]", "protonated methanol")], "t": "<b>Acids increase polarity.</b> Protonating methanol's oxygen gives it a full positive charge, which makes the carbon much more electron-poor."},
    {"d": ["I larger than Cl; S larger than O: more polarizable"], "t": "<b>Polarizability:</b> large atoms with loosely held electrons respond to nearby charges, so C–S and C–I bonds react as if polar."},
    {"d": [M("N", "ammonia"), M("O", "water"), M("[OH-]", "hydroxide"), M("[Cl-]", "chloride")], "t": "<b>Nucleophiles</b> (\"nucleus-loving\") have an electron-rich atom and donate an electron pair. They can be neutral or negative. Lewis bases are nucleophiles."},
    {"d": [M("[OH3+]", "hydronium (acid)"), M("CBr", "an alkyl halide"), M("CC(C)=O", "a carbonyl compound")], "t": "<b>Electrophiles</b> (\"electron-loving\") have an electron-poor atom and accept an electron pair. They can be neutral or positive. Lewis acids are electrophiles. Water and carbonyl compounds can act as either."},
    {"d": ["NO₂⁺: electrophile", "CN⁻: nucleophile", "CH₃NH₂: either", "(CH₃)₃S⁺: electrophile"], "t": "<b>Worked example.</b> A positive charge means electrophile; a negative charge or a lone pair means nucleophile; methylamine has both a lone pair and acidic N–H hydrogens."}]}
P1["bank"]["polar"] = [
    ["Ethylene + HBr → bromoethane is:", ["an addition", "an elimination", "a substitution", "a rearrangement"], 0, "Section 6.1."],
    ["An alcohol losing water to give an alkene is:", ["an elimination", "an addition", "a substitution", "a rearrangement"], 0, "Section 6.1."],
    ["Methyl acetate + water → acetic acid + methanol is:", ["a substitution", "an addition", "an elimination", "a rearrangement"], 0, "Section 6.1."],
    ["DHAP → glyceraldehyde 3-phosphate is:", ["a rearrangement", "an addition", "a substitution", "an elimination"], 0, "Section 6.1."],
    ["Symmetrical bond breaking is called:", ["homolytic", "heterolytic", "polar", "pericyclic"], 0, "Section 6.2."],
    ["A fishhook arrow shows the movement of:", ["one electron", "two electrons", "a proton", "a nucleus"], 0, "Section 6.2."],
    ["Which kind of reaction is most common?", ["polar", "radical", "pericyclic", "nuclear"], 0, "Section 6.2."],
    ["In methyllithium the carbon is:", ["δ−", "δ+", "neutral", "a radical"], 0, "Section 6.3."],
    ["Which is a nucleophile?", ["NH₃", "H₃O⁺", "NO₂⁺", "(CH₃)₃S⁺"], 0, "Section 6.3."],
    ["Which is an electrophile?", ["NO₂⁺", "CN⁻", "OH⁻", "Cl⁻"], 0, "Worked example."],
    ["A Lewis acid behaves as:", ["an electrophile", "a nucleophile", "a radical", "a solvent"], 0, "Section 6.3."],
    ["Which atom is most polarizable?", ["I", "Cl", "F", "O"], 0, "Section 6.3."]]

# ================================================================ page 2: 6.4-6.6
P2 = {"steps": {}, "bank": {}}
P2["steps"]["hbr"] = {"title": "Addition of HBr to ethylene (Section 6.4)", "note": "An electrophilic addition: the C=C bond is the nucleophile, HBr the electrophile.", "steps": [
    {"d": [M("C=C", "ethylene"), "+ HBr"], "t": "<b>The reactants.</b> The C=C π electrons lie above and below the plane, accessible and electron-rich: the double bond is a nucleophile. HBr, a strong acid, is an electrophile (H⁺ donor)."},
    {"d": [M("C=C", "ethylene"), "+ H–Br →", M("C[CH2+]", "ethyl carbocation"), "+ Br⁻"], "t": "<b>Step 1.</b> One arrow from the middle of the C=C bond to the H of HBr (a new C–H bond); a second from the H–Br bond to Br (Br⁻ leaves with both electrons). The other carbon is left with six valence electrons: a <b>carbocation</b>."},
    {"d": [M("C[CH2+]", "carbocation"), "+ Br⁻ →", M("CCBr", "bromoethane")], "t": "<b>Step 2.</b> The carbocation, an electrophile, accepts an electron pair from nucleophilic Br⁻, forming the C–Br bond."}]}
P2["steps"]["arrows"] = {"title": "Using curved arrows (Section 6.5)", "note": "Arrows go from the electron source to the electron sink.", "steps": [
    {"d": ["Nu: or Nu:⁻ → E or E⁺"], "t": "<b>Rule 1.</b> Electrons move <i>from</i> a nucleophilic source (a lone pair or a multiple bond) <i>to</i> an electrophilic sink (a positively charged or polarized atom)."},
    {"d": [M("[OH-]", "hydroxide: becomes neutral"), M("N", "ammonia: becomes positive")], "t": "<b>Rule 2.</b> The nucleophile can be negative (its donating atom becomes neutral) or neutral (its donating atom becomes positive)."},
    {"d": [M("[OH3+]", "H₃O⁺: its O becomes neutral"), M("CC(C)=O", "acetone: its O becomes negative")], "t": "<b>Rule 3.</b> The electrophile can be positive (its atom becomes neutral) or neutral (the accepting atom becomes negative, which works only on an electronegative atom like O, N or a halogen). Together, Rules 2 and 3 conserve charge."},
    {"d": [M("C=C", "ethylene"), "+ H₃O⁺ →", M("C[CH2+]", "carbocation"), "+ H₂O"], "t": "<b>Rule 4.</b> The octet rule holds: no second-row atom gets ten electrons (no H gets four). When the C=C electrons move to an H of H₃O⁺, the H–O bond must break and its electrons stay on oxygen."},
    {"d": [M("[CH2-]C(C)=O", "acetone carbanion (negative charge on C1)"), "+", M("CBr", "CH₃Br"), "→", M("CCC(C)=O", "new C–C bond"), "+ Br⁻"], "t": "<b>Worked example.</b> One arrow from the nucleophilic carbon's electrons to the carbon of CH₃Br (a new C–C bond); a second from the C–Br bond to Br, which leaves as Br⁻."}]}
P2["steps"]["radical"] = {"title": "Radical reactions (Section 6.6)", "note": "A radical has an odd number of valence electrons (usually seven) and reacts to complete its octet.", "steps": [
    {"d": ["Rad· + A:B → Rad:A + B·"], "t": "<b>Radical substitution:</b> a radical abstracts an atom and one bonding electron, leaving a new radical."},
    {"d": ["Rad· + C=C → Rad–C–C·"], "t": "<b>Radical addition:</b> a radical takes one electron from a double bond, giving a new radical."},
    {"d": ["Cl₂ + light → 2 Cl·", "(a) Cl· + CH₄ → HCl + ·CH₃", "(b) ·CH₃ + Cl₂ → CH₃Cl + Cl·"], "t": "<b>Chlorination of methane</b>, an industrial route to CH₃Cl (and then CH₂Cl₂ and CHCl₃). UV light breaks the weak Cl–Cl bond; steps (a) and (b) then repeat: a <b>chain reaction</b>."},
    {"d": ["arachidonic acid + Fe–O· → carbon radical → + O₂ → … → prostaglandin H₂"], "t": "<b>In biology:</b> prostaglandin biosynthesis starts when an iron–oxygen radical abstracts a hydrogen atom from arachidonic acid; the carbon radical adds O₂ and then a C=C bond within the same molecule."}]}
P2["bank"]["arrows"] = [
    ["In HBr + ethylene, the nucleophile is:", ["the C=C bond", "HBr", "Br⁻", "the C–H bond"], 0, "Section 6.4."],
    ["The intermediate in HBr addition to ethylene is a:", ["carbocation", "radical", "carbanion", "carbene"], 0, "Section 6.4."],
    ["Why is a C=C bond nucleophilic?", ["its π electrons are accessible and electron-rich", "carbon is electronegative", "it has a positive charge", "it has lone pairs"], 0, "Section 6.4."],
    ["A curved arrow starts at:", ["the electron source", "the electron sink", "the most positive atom", "a hydrogen"], 0, "Rule 1."],
    ["A neutral nucleophile's donating atom ends up:", ["positive", "negative", "neutral", "a radical"], 0, "Rule 2."],
    ["In a neutral electrophile, the atom that ultimately accepts the electron pair ends up:", ["negative", "positive", "neutral", "a radical"], 0, "Rule 3: in ethylene + HBr the pair goes to H, and bromine, which ultimately keeps the bonding pair, becomes Br⁻."],
    ["When ethylene's π electrons move to an H of H₃O⁺, what else must happen?", ["the H–O bond breaks", "a C–C bond breaks", "a C–O bond forms", "nothing"], 0, "Rule 4."],
    ["A radical usually has how many valence electrons?", ["seven", "eight", "six", "two"], 0, "Section 6.6."],
    ["Light starts methane chlorination by breaking the:", ["Cl–Cl bond", "C–H bond", "H–Cl bond", "C–Cl bond"], 0, "Section 6.6."],
    ["In a chain reaction, the propagation steps:", ["repeat, each making a new radical", "happen once", "use up all radicals", "need no radicals"], 0, "Section 6.6."]]

# ================================================================ page 3: 6.7-6.11 and Chemistry Matters
P3 = {"steps": {}, "bars": {}, "bank": {}}
P3["steps"]["thermo"] = {"title": "Equilibria, rates and energy changes (Section 6.7)", "note": "ΔG° = −RT ln K_eq;  ΔG° = ΔH° − TΔS°.", "steps": [
    {"d": ["K_eq = [C]^c[D]^d / [A]^a[B]^b"], "t": "<b>Equilibrium constant.</b> K_eq ≫ 1: products favored; near 1: both present; ≪ 1: reactants favored. Above about 10³, less than 0.1% of the reactant is left."},
    {"d": ["CH₂=CH₂ + HBr ⇌ CH₃CH₂Br,  K_eq ≈ 7.1 × 10⁷ at room temperature"], "t": "<b>Ethylene + HBr</b> goes essentially to completion: more than 99.999 99% of the ethylene becomes bromoethane."},
    {"d": ["ln K_eq = ln(7.1 × 10⁷) = 18.08", "ΔG° = −RT ln K_eq = −(8.314 J/(K·mol)) × (298 K) × (18.08)", "= −44,800 J/mol = −44.8 kJ/mol"], "t": "<b>Worked example, with units:</b> the kelvins cancel, leaving J/mol. Negative ΔG°: <b>exergonic</b>, energy released; positive: <b>endergonic</b>."},
    {"d": ["ΔG° = ΔH° − TΔS°", "ΔS° = −0.132 kJ/(K·mol), so TΔS° = (298 K)(−0.132 kJ/(K·mol)) = −39.3 kJ/mol", "ΔH° = ΔG° + TΔS° = −44.8 kJ/mol + (−39.3 kJ/mol) = −84.1 kJ/mol"], "t": "<b>Enthalpy and entropy.</b> ΔH° is the heat of reaction (negative: <b>exothermic</b>). ΔS° measures the change in freedom of motion: negative for an addition (two molecules become one), positive for an elimination."},
    {"d": ["Rate: is the reaction fast or slow?", "Equilibrium: in what direction does it go?"], "t": "<b>Rates and equilibria are different.</b> Gasoline and O₂ have a huge K_eq but react slowly at 298 K, until a match supplies the heat."}]}
BD = [("Cl–Cl", 242), ("CH₃–Br", 294), ("CH₃–Cl", 350), ("C₂H₅–H", 421), ("H–Cl", 431), ("H–H", 436), ("CH₃–H", 439), ("H₂C=CH–H", 464), ("HO–H", 497), ("HC≡C–H", 558), ("H–F", 570), ("H₂C=CH₂", 728)]
P3["bars"]["bde"] = {"title": "Bond strengths (Table 6.3)", "unit": "kJ/mol", "keyA": "bond dissociation energy D", "keyB": "",
    "rows": [[n, v, "", 0] for n, v in BD],
    "text": "The energy to break a bond into two radicals, in the gas phase at 25 °C. Exothermic reactions are favored by weak bonds in the reactants and strong bonds in the products.", "note": "Table 6.3 (a selection)."}
P3["steps"]["diagram"] = {"title": "Energy diagrams, transition states and intermediates (Sections 6.9 and 6.10)", "note": "ΔG‡ sets the rate; ΔG° sets the equilibrium.", "steps": [
    {"d": ["reactants → [transition state]‡ → products"], "t": "<b>Reaction coordinate.</b> As the reactants approach, the energy rises to a maximum, the <b>transition state</b>: bonds partly broken and partly formed, unstable, never isolated."},
    {"d": ["ΔG‡ = G(transition state) − G(reactants)"], "t": "<b>Activation energy, ΔG‡.</b> High: slow; low: fast. Many organic reactions have 40–150 kJ/mol; ethylene + HBr about 140 kJ/mol. Below about 80 kJ/mol, reactions run at or below room temperature."},
    {"d": ["(a) fast, exergonic", "(b) slow, exergonic", "(c) fast, endergonic", "(d) slow, endergonic"], "t": "<b>Every reaction has its own profile</b>: ΔG‡ (rate) and ΔG° (equilibrium) are different quantities, so a reaction can be fast or slow whether it is exergonic or endergonic (though an endergonic step's ΔG‡ can't be smaller than its ΔG°)."},
    {"d": ["reactants → TS1 → carbocation (intermediate) → TS2 → bromoethane"], "t": "<b>Intermediates</b> sit in energy wells between steps: higher than reactants and products, so they can't normally be isolated, but lower than the transition states on each side. The overall ΔG‡ runs from the reactants to the highest transition state."},
    {"d": ["uncatalyzed: one big barrier", "enzyme-catalyzed: many small steps"], "t": "<b>Biological reactions</b> must run at body temperature and release energy in small amounts, so enzymes break them into many steps, each with a small barrier."}]}
P3["steps"]["bio"] = {"title": "Biological versus laboratory reactions (Section 6.11)", "note": "Same rules, different conditions.", "steps": [
    {"d": ["Solvent: organic liquid  |  water in cells", "Temperature: −80 to 150 °C  |  the organism's", "Catalyst: none or simple  |  large enzymes"], "t": "<b>Conditions.</b> Enzymes are large globular proteins with an <b>active site</b>, a pocket shaped to hold the substrate; hexokinase phosphorylates glucose there, with a lysine acting as base."},
    {"d": ["Reagents: H₂, Br₂, NaBH₄  |  coenzymes: ATP, NADH", "Specificity: little  |  very high"], "t": "<b>Reagents and specificity.</b> Most of a coenzyme like NADH is there for binding and solubility; only one hydrogen is transferred. An enzyme usually catalyzes one specific reaction."}]}
P3["bars"]["drugs"] = {"title": "Where new drugs come from (Chemistry Matters)", "unit": "%", "keyA": "share of new molecular entities", "keyB": "",
    "rows": [["entirely synthetic", 33, "", 0], ["natural product, modified", 28, "", 0], ["natural product, unmodified", 24, "", 0], ["vaccines and engineered proteins", 15, "", 0]],
    "text": "Two thirds of new drugs take their lead from nature. Of drugs entering human trials, about 70% pass phase I, and only 33% and 25% of the original group pass phases II and III; after about ten years and at least $500 million, about 20% are approved.", "note": "Chemistry Matters, from a U.S. National Cancer Institute study; 1237 NMEs approved 1983–2022."}
P3["bank"]["energy"] = [
    ["K_eq = 7.1 × 10⁷ means the reaction:", ["goes almost completely to products", "barely happens", "is at a 50 : 50 balance", "is fast"], 0, "Section 6.7."],
    ["ΔG° for ethylene + HBr is about:", ["−44.8 kJ/mol", "+44.8 kJ/mol", "−84.1 kJ/mol", "−132 kJ/mol"], 0, "Section 6.7."],
    ["A negative ΔG° means the reaction is:", ["exergonic", "endergonic", "endothermic", "fast"], 0, "Section 6.7."],
    ["For an addition A + B → C, ΔS° is usually:", ["negative", "positive", "zero", "infinite"], 0, "Section 6.7."],
    ["K_eq tells you:", ["how far a reaction goes", "how fast it goes", "its mechanism", "its activation energy"], 0, "Section 6.7."],
    ["The C–H bond strength in methane is:", ["439 kJ/mol", "242 kJ/mol", "728 kJ/mol", "100 kJ/mol"], 0, "Table 6.3."],
    ["Which bond is weakest?", ["Cl–Cl", "H–Cl", "CH₃–H", "H–F"], 0, "Table 6.3."],
    ["Exothermic reactions are favored by:", ["weak bonds in reactants, strong bonds in products", "strong bonds in reactants", "high activation energy", "positive ΔH"], 0, "Section 6.8."],
    ["The highest-energy point of a step is the:", ["transition state", "intermediate", "product", "reactant"], 0, "Section 6.9."],
    ["Reactions with ΔG‡ below about ___ run at room temperature:", ["80 kJ/mol", "8 kJ/mol", "300 kJ/mol", "800 kJ/mol"], 0, "Section 6.9."],
    ["An intermediate is:", ["a species in an energy well between steps", "the highest-energy point", "the final product", "a catalyst"], 0, "Section 6.10."],
    ["The overall ΔG‡ of a multistep reaction runs from the reactants to:", ["the highest transition state", "the first transition state", "the intermediate", "the products"], 0, "Section 6.10."],
    ["Enzyme-catalyzed reactions typically go through:", ["many small steps", "one large step", "no transition states", "radicals only"], 0, "Section 6.10."],
    ["About what share of new drugs is entirely synthetic?", ["33%", "67%", "5%", "90%"], 0, "Chemistry Matters."]]

for name, data in (("learn-6-1", P1), ("learn-6-4", P2), ("learn-6-7", P3)):
    d = os.path.join(HERE, name, "source"); os.makedirs(d, exist_ok=True)
    json.dump(data, open(os.path.join(d, "structures.json"), "w"), ensure_ascii=False)
    print(name, round(os.path.getsize(os.path.join(d, "structures.json")) / 1024), "KB")
