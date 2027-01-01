"""Package the Chapter 23 molecules (COND23_OUT/<key>.json from compute.py, orbitals23.txt from orbitals.py)
for the live figure. Writes ../data/index.js and ../data/<view>.js, cond23_records/, and figure.template.html.
Run: COND23_OUT=/path python3 export.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "tools"))
sys.path.insert(0, HERE)
from figexport import *  # noqa: F401,F403
from species23 import SPECIES

IN = os.environ.get("COND23_OUT", os.path.join(HERE, "cond23_data"))
M = load_dir(IN)
ORB = json.load(open(os.path.join(IN, "orbitals23.txt")))
C_A, C_B, C_C = "#167a78", "#c0611a", "#7a5bb5"
def E(k, w): return M[k]["energy_water_hartree" if w else "energy_hartree"]
def dE(prods, reacts, w=True): return (sum(E(k, w) for k in prods) - sum(E(k, w) for k in reacts)) * HART
def ev(x): return f"{x:.2f}".replace("-", "−")
ENTROPY = ("These are electronic energies, without the entropy that is lost when two molecules join into one (it works against every addition by a similar amount) or gained when one molecule splits into two, as in a dehydration. Compare them with each other rather than with zero.")

# ---------------------------------------------------------------- view 1: aldol addition and dehydration
ALD = [("MeCHO", "acetaldehyde", "MeCHO_ald", "crotonal", None), ("PhAcH", "phenylacetaldehyde", "PhAcH_ald", None, 90),
       ("Me2CO", "acetone", "Me2CO_ald", "mesityl", None), ("chx", "cyclohexanone", "chx_ald", "chx_enone", 22)]
ALD = [a for a in ALD if a[0] in M and a[2] in M]
add = {a[0]: (dE([a[2]], [a[0], a[0]]), dE([a[2]], [a[0], a[0]], False)) for a in ALD}
deh = {a[0]: (dE([a[3], "H2O"], [a[2]]), dE([a[3], "H2O"], [a[2]], False)) for a in ALD if a[3] and a[3] in M}
for k in add: print("add", k, [round(x, 1) for x in add[k]], "deh", [round(x, 1) for x in deh.get(k, (np.nan, np.nan))])
NAME1 = {a[0]: a[1] for a in ALD}; PCT = {a[0]: a[4] for a in ALD}
def bars_add(idx):
    rows = [(NAME1[k], add[k][idx], C_A if k in ("MeCHO", "PhAcH") else C_B, kj(add[k][idx]) + (f"  (textbook: {PCT[k]}% aldol)" if PCT[k] else "")) for k in add]
    v = [r[1] for r in rows]; lo, hi = min(0, min(v)), max(0, max(v))
    return hbars(rows, "computed ΔE of the aldol step (2 carbonyl → aldol), kJ/mol" + (" (in water)" if idx == 0 else " (gas)"), (np.floor((lo - 10) / 10) * 10, np.ceil((hi + max(30, 1.3 * (hi - lo))) / 10) * 10), xstep=10 if hi - lo < 40 else 20, L=160)
def bars_both():
    rows = []
    for k in deh:
        rows += [(f"{NAME1[k]}: aldol step", add[k][0], C_B, kj(add[k][0])), (f"{NAME1[k]}: dehydration", deh[k][0], C_C, kj(deh[k][0])), (f"{NAME1[k]}: both", add[k][0] + deh[k][0], C_A, kj(add[k][0] + deh[k][0]))]
    v = [r[1] for r in rows]; lo, hi = min(0, min(v)), max(0, max(v))
    return hbars(rows, "computed ΔE in water, kJ/mol", (np.floor((lo - 10) / 10) * 10, np.ceil((hi + 30) / 10) * 10), xstep=40, L=260, rowh=30)
ald_order = sorted(add, key=lambda k: add[k][0])
aldehydes_first = all(add[a][0] < add[b][0] for a in ("MeCHO", "PhAcH") for b in ("Me2CO", "chx") if a in add and b in add)
txt1 = ("The energy of the aldol step itself, two molecules joining into one β-hydroxy carbonyl compound, computed in water. Most favorable first: "
        + ", ".join(f"{NAME1[k]} {kj(add[k][0])}" for k in ald_order) + ". "
        + ("Both aldehydes come out ahead of both ketones, the textbook's pattern: the equilibrium favors the aldol for aldehydes with no α substituent (phenylacetaldehyde, 90%) and disfavors it for most ketones (cyclohexanone, 22%). "
           if aldehydes_first else "The textbook's pattern is aldehydes ahead of ketones; the computed order differs in places. ")
        + "The textbook suggests a steric reason: the ketone's extra groups crowd the new carbon–carbon bond. " + ENTROPY)
uphill = all(deh[k][0] > 0 for k in deh)
txt1b = ("The second step, loss of water from the aldol to give the conjugated enone, in water: "
         + ", ".join(f"{NAME1[k]} {kj(deh[k][0])}" for k in deh) + "; the two steps together: " + ", ".join(f"{NAME1[k]} {kj(add[k][0] + deh[k][0])}" for k in deh) + ". "
         + ("By electronic energy alone, the dehydration is uphill for every one of them. What drives it is probably largely what these numbers leave out: one molecule becomes two, the enone and a water molecule, a gain in entropy that grows with temperature, and the zero-point and thermal terms, which also tend to favor freeing a water molecule (no free energies were computed here). The textbook says only that the reaction is heated. "
            "Removing the water as it forms pulls the reaction further, by Le Châtelier's principle. That is how cyclohexanone, with only 22% aldol at equilibrium, can give 92% of the enone. "
            if uphill else
            "Where the dehydration is downhill it adds to the drive; it also makes two molecules from one, a gain in entropy that these electronic energies leave out. ")
         + "The textbook adds that conjugation helps: the C=C ends up next to the C=O, the most stable place for it (Figure 23.3); no unconjugated isomer was computed here to test that.")
vA = {"id": "aldol", "kind": "plot", "tab": "Sections 23.1 and 23.3", "sub": "aldol and dehydration", "title": "Does the aldol step favor the product?", "text": txt1,
      "table": {"caption": "ΔE: aldol step E(aldol) − 2E(carbonyl); dehydration E(enone) + E(H₂O) − E(aldol). Electronic energies, B3LYP/6-31+G* at B3LYP/6-31G* geometries.",
                "head": ["Compound", "Aldol step, water", "Aldol step, gas", "Dehydration, water", "Both, water", "Textbook"],
                "rows": [[NAME1[k], kj(add[k][0]), kj(add[k][1]), kj(deh[k][0]) if k in deh else "—", kj(add[k][0] + deh[k][0]) if k in deh else "—", f"{PCT[k]}% aldol" if PCT[k] else ("92% enone" if k == "chx" else "")] for k in add]},
      "variants": [{"label": "Aldol step", "svg": bars_add(0)}, {"label": "Both steps", "svg": bars_both(), "text": txt1b},
                   {"label": "Gas phase", "svg": bars_add(1), "text": "The same aldol step without solvent. " + ("The aldehydes still come out ahead of the ketones." if all(add[a][1] < add[b][1] for a in ("MeCHO", "PhAcH") for b in ("Me2CO", "chx") if a in add and b in add) else "The order changes in places without solvent.")}]}

# ---------------------------------------------------------------- view 2: Figure 23.4, ring size
RING = [("hexd", "2,5-hexanedione", "mcpone", "cyclopentenone (path a)", "cpe", "cyclopropene (path b)"),
        ("heptd", "2,6-heptanedione", "mchone", "cyclohexenone", "cbe", "cyclobutene")]
RING = [r for r in RING if all(k in M for k in (r[0], r[2], r[4]))]
rr = {}
for d0, dn, good, gn, bad, bn in RING:
    rr[d0] = {"good": dE([good, "H2O"], [d0]), "bad": dE([bad, "H2O"], [d0]), "goodg": dE([good, "H2O"], [d0], False), "badg": dE([bad, "H2O"], [d0], False)}
    print("ring", d0, {k: round(v, 1) for k, v in rr[d0].items()})
rows2 = []
for d0, dn, good, gn, bad, bn in RING:
    rows2 += [(f"{dn} → {gn}", rr[d0]["good"], C_A, kj(rr[d0]["good"])), (f"{dn} → {bn}", rr[d0]["bad"], C_B, kj(rr[d0]["bad"]))]
v2v = [r[1] for r in rows2]
svg2 = hbars(rows2, "computed ΔE of ring closure + dehydration, in water, kJ/mol", (np.floor((min(0, min(v2v)) - 10) / 20) * 20, np.ceil((max(0, max(v2v)) + 60) / 20) * 20), xstep=80, L=270, rowh=36)
txt2 = ((("Figure 23.4, computed. From 2,5-hexanedione, closing the five-membered ring and losing water (path a) comes out " + kj(rr["hexd"]["good"])
         + f"; closing the three-membered ring (path b) comes out {kj(rr['hexd']['bad'])}. The cyclopentenone is {kj(rr['hexd']['bad'] - rr['hexd']['good']).lstrip('+')} more stable than the cyclopropene, which carries the strain of a three-membered ring with a double bond in it. ") if "hexd" in rr else "")
        + ((f"From 2,6-heptanedione, the cyclohexenone ({kj(rr['heptd']['good'])}) beats the acylcyclobutene ({kj(rr['heptd']['bad'])}) by {kj(rr['heptd']['bad'] - rr['heptd']['good']).lstrip('+')}. ") if "heptd" in rr else "")
        + "Since every step of an intramolecular aldol is reversible, the reaction settles on the far more stable, relatively strain-free ring, as the textbook says. The two products from one diketone are isomers, so the entropy correction to their difference is small. Even the favored ring closures come out uphill by electronic energy; as in the aldol view, the water molecule set free, an entropy gain these numbers leave out, helps pull them forward.")
vR = {"id": "ring", "kind": "plot", "tab": "Section 23.6", "sub": "which ring?", "title": "Why the five-membered ring wins", "text": txt2,
      "table": {"caption": "ΔE = E(ring product) + E(H₂O) − E(diketone); electronic energies", "head": ["Diketone", "Product", "ΔE in water", "ΔE gas phase"],
                "rows": [[dn, n, kj(rr[d0][s]), kj(rr[d0][s + "g"])] for d0, dn, good, gn, bad, bn in RING for n, s in ((gn, "good"), (bn, "bad"))]},
      "variants": [{"label": "In water", "svg": svg2}]}

# ---------------------------------------------------------------- view 3: Claisen driving force
RT10 = 8.314462618e-3 * 298.15 * 2.302585093
c1w, c1g = dE(["EAA", "EtOH"], ["EtOAc", "EtOAc"]), dE(["EAA", "EtOH"], ["EtOAc", "EtOAc"], False)
c2w, c2g = dE(["EAA_base", "EtOH"], ["EAA", "EtOH_base"]), dE(["EAA_base", "EtOH"], ["EAA", "EtOH_base"], False)
print("claisen", round(c1w, 1), round(c2w, 1), round(c1g, 1), round(c2g, 1))
def cbars(a, b, lab):
    rows = [("2 ethyl acetate → ethyl acetoacetate + ethanol", a, C_B, kj(a)), ("ethyl acetoacetate + ethoxide → its enolate + ethanol", b, C_C, kj(b)), ("both", a + b, C_A, kj(a + b))]
    v = [r[1] for r in rows]
    return hbars(rows, lab, (np.floor((min(0, min(v)) - 10) / 20) * 20, np.ceil((max(0, max(v)) + 30) / 20) * 20), xstep=40, L=330, rowh=40)
txt3 = (f"The Claisen condensation of ethyl acetate in two stages, in water. The condensation itself, two esters giving the β-keto ester and ethanol, comes out at {kj(c1w)}: "
        + ("not favorable on its own. " if c1w > 0 else "only modestly favorable. ")
        + f"Then ethoxide removes the doubly activated hydrogen of the product: {kj(c2w)} in the calculation. The pK<sub>a</sub> values (ethyl acetoacetate 11, Table 22.1; ethanol 16, Section 22.5) put this step at about {kj(-5 * RT10)}, so the solvent model overstates it, as it does for small anions such as ethoxide; the calculated total, {kj(c1w + c2w)}, is therefore no proof that the equilibrium is pulled over. "
        + "The textbook names that second step as the driving force: it pulls the whole equilibrium to the product side, and it uses up the base, which is why a full equivalent is needed. "
        + "Both stages turn two molecules into two, so entropy changes little.")
vC = {"id": "claisen", "kind": "plot", "tab": "Section 23.7", "sub": "the driving force", "title": "What drives a Claisen condensation?", "text": txt3,
      "table": {"caption": "Electronic energies, B3LYP/6-31+G* at B3LYP/6-31G* geometries; ethyl acetate, ethyl acetoacetate, its enolate, ethanol and ethoxide are the Chapter 20 and 22 calculations",
                "head": ["Stage", "ΔE in water", "ΔE gas phase"],
                "rows": [["2 ethyl acetate → ethyl acetoacetate + ethanol", kj(c1w), kj(c1g)], ["ethyl acetoacetate + ethoxide → enolate + ethanol", kj(c2w), kj(c2g)], ["both", kj(c1w + c2w), kj(c1g + c2g)]]},
      "variants": [{"label": "In water", "svg": cbars(c1w, c2w, "computed ΔE in water, kJ/mol")},
                   {"label": "Gas phase", "svg": cbars(c1g, c2g, "computed ΔE in the gas phase, kJ/mol"), "text": f"Without solvent, deprotonating the product by ethoxide is far more favorable still ({kj(c2g)}), because a bare ethoxide ion, with its charge on one oxygen, is very unstable, while the enolate spreads its charge over two carbonyl groups."}]}

# ---------------------------------------------------------------- views 4 and 5: Michael acceptor and enamine donor
def face(d, i, r=1.6, rad=1.9):
    X = np.array([a["xyz"] for a in d["atoms"]]); nb = [b if a == i else a for a, b, _ in d["bonds"] if i in (a, b)]
    n = np.cross(X[nb[1]] - X[nb[0]], X[nb[2]] - X[nb[0]]); n /= np.linalg.norm(n)
    vals = [float(d["_e"][np.linalg.norm(d["_v"] - (X[i] + s * r * n), axis=1) < rad].mean()) * HART for s in (1, -1)]
    return sum(vals) / 2
def nbrs(d, i): return [b if a == i else a for a, b, _ in d["bonds"] if i in (a, b)]
def ch2(d):
    el = [a["el"] for a in d["atoms"]]
    return [i for i, e in enumerate(el) if e == "C" and sorted(el[j] for j in nbrs(d, i)) == ["C", "H", "H"] and any(bond(d, i, j) < 1.40 for j in nbrs(d, i) if el[j] == "C")][0]
def withH(d, i): return d["iao_charges"][i] + sum(d["iao_charges"][j] for j in nbrs(d, i) if d["atoms"][j]["el"] == "H")
# 3-buten-2-one: C1 (=CH2, β), C2 (α), C3 (carbonyl C), O
mv = M["MVK"]; el = [a["el"] for a in mv["atoms"]]
b_ = ch2(mv); a_ = [j for j in nbrs(mv, b_) if el[j] == "C"][0]; c_ = [j for j in nbrs(mv, a_) if el[j] == "C" and j != b_][0]; o_ = el.index("O")
lu = ORB["MVK"]; sh = lambda k, i: ORB[k]["share"][str(i)]
mface = {"beta": face(mv, b_), "carbonyl": face(mv, c_)}
col4, sc4 = shared_scale(M, ["MVK"])
vM = {"id": "michael", "kind": "3d", "tab": "Section 23.10", "sub": "a Michael acceptor", "mols": ["MVK"], "colors": col4, "scale": sc4, "title": "3-Buten-2-one, the Michael acceptor",
      "text": (f"Where does a nucleophile add to 3-buten-2-one? Its lowest unoccupied orbital, the one an incoming nucleophile fills, lies at {ev(lu['energy_eV'])} eV and is spread over the whole conjugated system: "
               f"{sh('MVK', b_) * 100:.0f}% on the β carbon (the CH₂ end), {sh('MVK', a_) * 100:.0f}% on the α carbon, {sh('MVK', c_) * 100:.0f}% on the carbonyl carbon and {sh('MVK', o_) * 100:.0f}% on oxygen. "
               + ("The β carbon carries the largest share: an incoming nucleophile's electrons can go to the far end of the C=C, which is where a stabilized nucleophile such as a β-dicarbonyl enolate adds (Section 23.10). "
                  if sh("MVK", b_) >= max(sh("MVK", a_), sh("MVK", c_)) else
                  "The β carbon and the carbonyl carbon both carry large shares: both are electrophilic sites, and stabilized enolates add at the β carbon (Section 23.10). ")
               + f"The potential map points the same way, even more clearly: over the faces of the β carbon it is {kj(mface['beta'])}, and over the carbonyl carbon {kj(mface['carbonyl'])}. The partial charges alone don't show it (the carbonyl carbon is the most positive atom), which is why the orbital and the potential are the better guides. Orbitals, charges and the map come from the gas-phase density."),
      "table": {"caption": "B3LYP/6-31+G* at the B3LYP/6-31G* geometry; orbital shares by projection onto intrinsic atomic orbitals", "head": ["Atom", "Share of the LUMO", "Charge (IAO, e; CH₂ and CH with their H)", "Potential over the faces"],
                "rows": [["β carbon (CH₂)", f"{sh('MVK', b_) * 100:.0f}%", sgn(withH(mv, b_)), kj(mface["beta"])], ["α carbon (CH)", f"{sh('MVK', a_) * 100:.0f}%", sgn(withH(mv, a_)), "—"],
                         ["carbonyl carbon", f"{sh('MVK', c_) * 100:.0f}%", sgn(mv["iao_charges"][c_]), kj(mface["carbonyl"])], ["oxygen", f"{sh('MVK', o_) * 100:.0f}%", sgn(mv["iao_charges"][o_]), "—"]]}}
dk = ["enamine", "MeCHO_enol", "propene"]
col5, sc5 = shared_scale(M, dk)
NM5 = {"enamine": "N,N-dimethylaminoethylene", "MeCHO_enol": "ethenol", "propene": "propene"}
dd = {}
for k in dk:
    d = M[k]; c1 = ch2(d); c2 = [j for j in nbrs(d, c1) if d["atoms"][j]["el"] == "C"][0]
    dd[k] = {"e": ORB[k]["energy_eV"], "s1": sh(k, c1), "s2": sh(k, c2), "q": withH(d, c1), "face": face(d, c1)}
print("donors", {k: {a: round(b, 3) for a, b in v.items()} for k, v in dd.items()})
order_e = sorted(dk, key=lambda k: -dd[k]["e"])
vN = {"id": "enamine", "kind": "3d", "tab": "Section 23.11", "sub": "enamine vs enol", "mols": dk, "colors": col5, "scale": sc5, "title": "An enamine, an enol and an alkene",
      "text": ("Section 23.11 says an enamine is electronically like an enolate: the nitrogen lone pair pushes electron density onto the α carbon. Here it is beside the neutral Chapter 22 enol and propene (an enolate, being an anion, isn't comparable on this scale). "
               f"Highest occupied orbital, the electrons a nucleophile gives up: {', '.join(NM5[k] + ' ' + ev(dd[k]['e']) + ' eV' for k in order_e)}. "
               + ("The enamine's is highest, so it is the best electron donor of the three, consistent with the usual explanation that nitrogen donates its lone pair more readily than oxygen. " if order_e[0] == "enamine" else "")
               + f"Its HOMO has {dd['enamine']['s1'] * 100:.0f}% on the CH₂ carbon and only {dd['enamine']['s2'] * 100:.0f}% on the other C=C carbon (against {dd['propene']['s1'] * 100:.0f}% and {dd['propene']['s2'] * 100:.0f}% in propene); much of the rest is on nitrogen, so of the two C=C carbons the CH₂ end is the one that reacts. "
               + f"The CH₂ group carries {sgn(dd['enamine']['q'])} e in the enamine, {sgn(dd['MeCHO_enol']['q'])} e in the enol and {sgn(dd['propene']['q'])} e in propene (IAO charges, H included). "
               + (f"Over the faces of the CH₂ carbon the potential is {kj(dd['enamine']['face'])} in the enamine, against {kj(dd['propene']['face'])} in propene: the red shift toward the α position that the textbook's map shows. " + (f"(The enol's is {kj(dd['MeCHO_enol']['face'])}, less negative than propene's, because its own O–H hydrogen sits near that carbon; see Chapter 22.)" if dd['MeCHO_enol']['face'] > dd['propene']['face'] else "")
                  if dd["enamine"]["face"] < dd["propene"]["face"] else
                  f"Over the faces of the CH₂ carbon the potential is {kj(dd['enamine']['face'])} in the enamine and {kj(dd['propene']['face'])} in propene.")),
      "table": {"caption": "B3LYP/6-31+G* at B3LYP/6-31G* geometries; ethenol and propene are the Chapter 22 calculations", "head": ["Molecule", "HOMO energy", "HOMO on CH₂ C / other C=C carbon", "Charge on CH₂ (with H), e", "Potential over the CH₂ carbon"],
                "rows": [[NM5[k], f"{ev(dd[k]['e'])} eV", f"{dd[k]['s1'] * 100:.0f}% / {dd[k]['s2'] * 100:.0f}%", sgn(dd[k]["q"]), kj(dd[k]["face"])] for k in dk]}}

views = [vA, vR, vC, vM, vN]
NAMES = {"MVK": "3-buten-2-one", **NM5}
mols = {v["id"]: {k: mol_entry(M[k], NAMES[k]) for k in v["mols"]} for v in views if v["kind"] == "3d"}
BOOK = "John McMurry, <i>Organic Chemistry: A Tenth Edition</i> (OpenStax), free at <a href=\"https://openstax.org/details/books/organic-chemistry\">openstax.org/details/books/organic-chemistry</a>. Not affiliated with or endorsed by OpenStax."
how = ("<p>Each molecule was built from SMILES with RDKit (the lowest of 12 MMFF conformers) and optimized at B3LYP/6-31G* in PySCF (density fitting; geomeTRIC) in the gas phase. At each geometry, B3LYP/6-31+G* gave the gas-phase energy, the energy in water (IEF-PCM, ε = 78.4), "
       "intrinsic atomic orbital (IAO) partial charges and, where shown, the electrostatic potential on the 0.002 e/bohr<sup>3</sup> density surface (charges, potentials and orbitals all from the gas-phase density). Acetaldehyde, acetone, cyclohexanone, water, ethyl acetate, ethyl acetoacetate and its enolate, ethanol, ethoxide, ethenol and propene are the same calculations as in Chapters 19–22. "
       "The phenylacetaldehyde aldol has two stereocenters; one diastereomer, (2S*,3S*), was computed. For the floppier aldols, 12 MMFF conformers may miss the lowest one.</p>"
       "<p>Reaction energies are differences of electronic energies, with no zero-point, thermal or entropy terms. Water, the solvent model used throughout, stands in for the ethanol of the textbook's reactions. "
       "orbitals.py gives the energy of the highest occupied orbital (the donors) or the lowest unoccupied orbital (3-buten-2-one) and its share on each heavy atom, from its projection onto the IAOs. "
       "“Potential over the faces” is the mean surface potential within 1.9 Å of the two points 1.6 Å above and below the carbon, as in Chapters 19–22.</p>")
index = {"title": "Carbonyl condensations, computed", "where": "Live figure for Sections 23.1, 23.3, 23.6, 23.7, 23.10 and 23.11",
         "caption": "<b>Live figure.</b> Whether the aldol step favors the product and what dehydration adds, why ring closure picks five- and six-membered rings, what drives a Claisen condensation, and where a Michael acceptor and an enamine donor react.",
         "credit": "An original companion figure for Chapter 23 of " + BOOK, "how": how, "views": views}
write(os.path.join(HERE, "..", "data"), index, mols)
records(M, os.path.join(HERE, "cond23_records"))
json.dump(ORB, open(os.path.join(HERE, "cond23_records", "orbitals23.json"), "w"), indent=1)
t = open(os.path.join(HERE, "..", "..", "..", "tools", "figure_generic.template.html")).read().replace("__TITLE__", "Carbonyl Condensation Reactions")
open(os.path.join(HERE, "figure.template.html"), "w").write(t)
for v in views: print(v["id"], "|", v["text"][:1600])
for v in vA["variants"] + vC["variants"]: print("  var", v["label"], "|", v.get("text", "")[:900])
