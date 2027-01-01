"""Package the Chapter 19 molecules (CARB_OUT/<key>.json from compute.py) for the live figure.
Writes ../data/index.js and ../data/<view>.js, carb_records/, and figure.template.html.
Run: CARB_OUT=/path python3 export.py
"""
import os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "tools"))
from figexport import *  # noqa: F401,F403

IN = os.environ.get("CARB_OUT", os.path.join(HERE, "carb_data"))
M = load_dir(IN)
RT = 8.314462618e-3 * 298.15


def carbonyl(d):
    """Indices of the C=O carbon and oxygen (the O bonded to only one heavy atom, a carbon)."""
    el = [a["el"] for a in d["atoms"]]
    for i, j, r in d["bonds"]:
        for o, c in ((i, j), (j, i)):
            if el[o] == "O" and el[c] == "C" and r < 1.30: return c, o


def face(d, i, r=1.6, rad=1.9):
    """Mean surface potential (kJ/mol) near the points r Å above and below atom i, along the normal of the plane of its three neighbors."""
    X = np.array([a["xyz"] for a in d["atoms"]]); nb = [b if a == i else a for a, b, _ in d["bonds"] if i in (a, b)]
    n = np.cross(X[nb[1]] - X[nb[0]], X[nb[2]] - X[nb[0]]); n /= np.linalg.norm(n)
    vals = []
    for s in (1, -1):
        m = np.linalg.norm(d["_v"] - (X[i] + s * r * n), axis=1) < rad
        vals.append(float(d["_e"][m].mean()) * HART)
    return sum(vals) / 2


COL = {"HCHO": "#167a78", "MeCHO": "#167a78", "PhCHO": "#c0611a", "Me2CO": "#7a5bb5"}
NAME = {"HCHO": "formaldehyde", "MeCHO": "acetaldehyde", "Me2CO": "acetone", "PhCHO": "benzaldehyde", "acro": "propenal"}
BOOKPCT = {"HCHO": "99.9% hydrate", "Me2CO": "0.1% hydrate"}

# ---- charge maps
keys = ["HCHO", "MeCHO", "Me2CO", "PhCHO"]
col1, sc1 = shared_scale(M, keys)
info = {}
for k in keys:
    c, o = carbonyl(M[k]); info[k] = {"qC": M[k]["iao_charges"][c], "qO": M[k]["iao_charges"][o], "CO": bond(M[k], c, o), "face": face(M[k], c)}
    print(k, {a: round(b, 3) for a, b in info[k].items()})
v1 = {"id": "maps", "kind": "3d", "tab": "Section 19.4", "sub": "charge maps", "mols": keys, "colors": col1, "scale": sc1,
      "title": "Formaldehyde, acetaldehyde, acetone and benzaldehyde",
      "text": ("Each carbonyl oxygen is red and electron-rich, and each carbonyl carbon is the electron-poor end. The table gives the potential above and below the plane at the carbonyl carbon "
               "(a nucleophile comes in at about 105° to the C=O bond, close to that direction; the region averaged also reaches over the oxygen): "
               f" formaldehyde {kj(info['HCHO']['face'])}, acetaldehyde {kj(info['MeCHO']['face'])}, acetone {kj(info['Me2CO']['face'])} and benzaldehyde {kj(info['PhCHO']['face'])}. "
               + ("Benzaldehyde's is the least positive of the aldehydes, as the textbook's comparison with formaldehyde shows: the ring donates electrons to the carbonyl group by resonance. "
                  + ("By this measure it is even less positive than acetone's, although benzaldehyde actually hydrates a little more than acetone, so the potential is only a rough guide to reactivity. " if info["PhCHO"]["face"] < info["Me2CO"]["face"] else "")
                  if info["PhCHO"]["face"] < info["MeCHO"]["face"] and info["PhCHO"]["face"] < info["HCHO"]["face"] else
                  "In this calculation benzaldehyde's carbonyl carbon is not the least positive by this measure, unlike the textbook's charge-map comparison; partial charges and potentials are model quantities. ")
               + (f"Each methyl group lowers it further ({kj(info['HCHO']['face'])} → {kj(info['MeCHO']['face'])} → {kj(info['Me2CO']['face'])}), in line with the textbook's electronic reason that aldehydes are more reactive than ketones."
                  if info["Me2CO"]["face"] < info["MeCHO"]["face"] < info["HCHO"]["face"] else "Methyl groups don't lower it in a simple order here.")
               + f" The book puts that reason as the aldehyde C=O being more polarized; the computed charges don't show this: the carbonyl carbon runs {sgn(info['HCHO']['qC'])} e, {sgn(info['MeCHO']['qC'])} e, {sgn(info['Me2CO']['qC'])} e and the oxygen {sgn(info['HCHO']['qO'])} e, {sgn(info['MeCHO']['qO'])} e, {sgn(info['Me2CO']['qO'])} e, slightly more polarized in acetone. Atomic charges are model quantities; here the potential, not the charge count, is the measure that follows the book."),
      "table": {"caption": "Computed in the gas phase (B3LYP/6-31+G*)", "head": ["Molecule", "Potential over the carbonyl C (faces)", "Charge on the carbonyl C, e", "Charge on O, e", "C=O bond"],
                "rows": [[NAME[k], kj(info[k]["face"]), sgn(info[k]["qC"]), sgn(info[k]["qO"]), f"{info[k]['CO']:.3f} Å"] for k in keys]}}

# ---- hydration energies
def dE(k, key): return (M[k + "_h"][key] - M[k][key] - M["H2O"][key]) * HART
hyd = {k: (dE(k, "energy_water_hartree"), dE(k, "energy_hartree")) for k in keys if k + "_h" in M}
for k, (w, g) in hyd.items(): print("hydration", k, round(w, 1), round(g, 1))
book_dG = {"HCHO": -RT * np.log(99.9 / 0.1), "Me2CO": -RT * np.log(0.1 / 99.9)}
spread_calc = hyd["Me2CO"][0] - hyd["HCHO"][0]; spread_book = book_dG["Me2CO"] - book_dG["HCHO"]
def bars(idx, lab):
    vals = [hyd[k][idx] for k in hyd]
    lo, hi = min(0, min(vals)), max(0, max(vals))
    step = 10 if hi - lo < 80 else 20
    rows = [(NAME[k], hyd[k][idx], COL[k], kj(hyd[k][idx]) + (f"  (textbook: {BOOKPCT[k]})" if k in BOOKPCT else "")) for k in hyd]
    return hbars(rows, lab, (np.floor((lo - 5) / step) * step, np.ceil((hi + 45) / step) * step), xstep=step)
order = sorted(hyd, key=lambda k: hyd[k][0])
tbl = {"caption": "ΔE = E(hydrate) − E(carbonyl compound) − E(H₂O); electronic energies, B3LYP/6-31+G*", "head": ["Carbonyl compound", "ΔE in water", "ΔE gas phase", "Textbook"],
       "rows": [[NAME[k], kj(hyd[k][0]), kj(hyd[k][1]), BOOKPCT.get(k, "not given")] for k in keys if k in hyd]}
v2 = {"id": "hyd", "kind": "plot", "tab": "Section 19.5", "sub": "hydration, computed",
      "title": "How favorable is adding water?",
      "text": (f"The computed energy of hydration, most favorable first: {', '.join(NAME[k] + ' ' + kj(hyd[k][0]) for k in order)} (in water). "
               "Formaldehyde, with no alkyl groups, is far more favorable than acetone, with two, as the textbook says. "
               + ("Benzaldehyde comes out least favorable of all, below acetone; measured hydration constants put it slightly ahead of acetone (about 8 × 10⁻³ against 1.4 × 10⁻³), so here the calculation overstates the book's point that aromatic aldehydes are less reactive than aliphatic ones. " if "PhCHO" in hyd and hyd["PhCHO"][0] > hyd["Me2CO"][0] else "")
               + f"The textbook reports that aqueous formaldehyde is 99.9% hydrate and aqueous acetone only about 0.1%. Those two percentages correspond to free energies of about {kj(book_dG['HCHO'])} and {kj(book_dG['Me2CO'])}, "
               f"a difference of {kj(spread_book).lstrip('+')}; the computed difference between acetone and formaldehyde is {kj(spread_calc).lstrip('+')}. "
               "The computed values themselves are all more negative than the free energies, mainly because they leave out the entropy lost when two molecules become one; that offset is not the same for every compound, and zero-point, thermal and solvation-model errors add to it."),
      "table": tbl,
      "variants": [{"label": "In water", "svg": bars(0, "computed ΔE of hydration in water, kJ/mol (more negative: hydrate more favored)")},
                   {"label": "Gas phase", "svg": bars(1, "computed ΔE of hydration in the gas phase, kJ/mol")}]}

# ---- propenal
a = M["acro"]; el = [x["el"] for x in a["atoms"]]
c1, o = carbonyl(a)
nb = lambda i: [j for p, q, _ in a["bonds"] for j in ((q,) if p == i else (p,) if q == i else ()) if el[j] != "H"]
c2 = [j for j in nb(c1) if el[j] == "C"][0]; c3 = [j for j in nb(c2) if j != c1][0]
q = a["iao_charges"]
fa = {"C1": face(a, c1), "C2": face(a, c2), "C3": face(a, c3)}
qH = lambda i: q[i] + sum(q[j] for p, r_, _ in a["bonds"] for j in ((r_,) if p == i else (p,) if r_ == i else ()) if el[j] == "H")
col3 = {"acro": [0.0, col1["HCHO"][1]]}
v3 = {"id": "acro", "kind": "3d", "tab": "Section 19.13", "sub": "α,β-unsaturated", "mols": ["acro"], "colors": col3,
      "scale": {"neg": sc1["neg"], "pos": sc1["pos"], "note": "On the same scale as the four molecules of the first view."},
      "title": "Propenal, an α,β-unsaturated aldehyde",
      "text": (f"Over the faces of the carbon atoms, the potential is {kj(fa['C1'])} at the carbonyl carbon, {kj(fa['C2'])} at the α carbon and {kj(fa['C3'])} at the β carbon. "
               + ("The β carbon's region is more positive than the α carbon's, but mostly because the β carbon, a CH₂, has two hydrogens in that region and the α carbon one; over the carbon atoms themselves the two are about equal. The book's point, from the resonance form with + on the β carbon, is that the oxygen pulls electron density from the far end of the C=C, which makes the β carbon a target for nucleophiles in conjugate addition. "
                  if fa["C3"] > fa["C2"] else "In this calculation the β carbon is not more positive than the α carbon by this measure. ")
               + f"Over the carbonyl carbon itself the oxygen's nearby negative region pulls the average down, though its partial charge is still the largest. Partial charges in units of e, each carbon counted with its hydrogens: carbonyl C {sgn(qH(c1))}, α {sgn(qH(c2))}, β {sgn(qH(c3))}."),
      "table": {"caption": "Computed in the gas phase (B3LYP/6-31+G*)", "head": ["Carbon", "Potential over its faces", "Charge (with its H atoms)"],
                "rows": [["carbonyl (C1)", kj(fa["C1"]), sgn(qH(c1))], ["α (C2)", kj(fa["C2"]), sgn(qH(c2))], ["β (C3)", kj(fa["C3"]), sgn(qH(c3))]]}}

views = [v1, v2, v3]
mols = {v["id"]: {k: mol_entry(M[k], NAME[k]) for k in v["mols"]} for v in views if v["kind"] == "3d"}
BOOK = "John McMurry, <i>Organic Chemistry: A Tenth Edition</i> (OpenStax), free at <a href=\"https://openstax.org/details/books/organic-chemistry\">openstax.org/details/books/organic-chemistry</a>. Not affiliated with or endorsed by OpenStax."
how = ("<p>Each molecule was built from SMILES with RDKit (the lowest of 12 MMFF conformers) and optimized in the gas phase at B3LYP/6-31G* in PySCF (density fitting; geomeTRIC). At each geometry, B3LYP/6-31+G* gave the gas-phase energy, the energy in water (IEF-PCM, ε = 78.4), "
       "intrinsic atomic orbital (IAO) partial charges and the electrostatic potential on the 0.002 e/bohr<sup>3</sup> density surface.</p>"
       "<p>The hydration energy is ΔE = E(hydrate) − E(carbonyl compound) − E(H<sub>2</sub>O). These are electronic energies, with no zero-point, thermal or entropy terms, so they are not free energies: "
       "the entropy lost when two molecules combine works against every hydration and is missing here. Compare the values with each other, not with zero. "
       "The free energies quoted from the textbook's percentages use ΔG = −RT ln K at 25 °C, with K = [hydrate]/[carbonyl compound].</p>"
       "<p>“Potential over the faces” is the mean surface potential within 1.9 Å of the two points 1.6 Å above and below the atom, along the normal to the plane of its three bonded neighbors: close to the direction a nucleophile approaches from (the book gives about 105° to the C=O bond).</p>")
index = {"title": "Aldehydes and ketones, computed", "where": "Live figure for Sections 19.4, 19.5 and 19.13",
         "caption": "<b>Live figure.</b> Charge maps of four carbonyl compounds, their computed hydration energies beside the textbook's equilibria, and an α,β-unsaturated aldehyde.",
         "credit": "An original companion figure for Chapter 19 of " + BOOK, "how": how, "views": views}
write(os.path.join(HERE, "..", "data"), index, mols)
records(M, os.path.join(HERE, "carb_records"))
t = open(os.path.join(HERE, "..", "..", "..", "tools", "figure_generic.template.html")).read().replace("__TITLE__", "Aldehydes and Ketones")
open(os.path.join(HERE, "figure.template.html"), "w").write(t)
for v in views: print(v["id"], "|", v["text"][:900])
