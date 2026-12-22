"""Package the Chapter 30 live figure. Writes ../data/index.js and ../data/<view>.js and figure.template.html.

  * Figures 30.2 and 30.3: the pi molecular orbitals of 1,3-butadiene and 1,3,5-hexatriene, taken from the Chapter 14
    calculation (ch14/conjugated-pi/source/pi_data.json: B3LYP/6-31G* geometry and orbitals, isosurfaces at
    +-0.05 e^1/2/bohr^3/2). Each orbital is drawn as a surface whose two phases are colored blue (+) and red (-).
  * Transition states, once the ORCA jobs come back (PERI30_OUT/<key>.json from orca_import.py): added here when present.
Run: [PERI30_OUT=/path] python3 export.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..", "..")
sys.path.insert(0, os.path.join(ROOT, "tools"))
from figexport import *  # noqa: F401,F403

PI = json.load(open(os.path.join(ROOT, "ch14", "conjugated-pi", "source", "pi_data.json")))
IN = os.environ.get("PERI30_OUT", os.path.join(HERE, "peri30_data"))
T = load_dir(IN) if os.path.isdir(IN) else {}
views, mols = [], {}
PHASE = 0.5   # value given to each phase's vertices (a.u. on the color scale); only the sign matters

def mesh(s):
    q = unpack(s["p"], "<i2").astype(np.float32) * 8 / 32767
    f = unpack(s["i"], "<u4" if s["w"] == 4 else "<u2").astype(np.uint32)
    return q.reshape(-1, 3), f.reshape(-1, 3)

def orbital_entry(m, k, label):
    o = m["pi"][k]; vs, fs, es = [], [], []; n0 = 0
    for ph, sign in (("pos", 1.0), ("neg", -1.0)):
        if ph not in o["surf"]: continue
        v, f = mesh(o["surf"][ph]); vs.append(v); fs.append(f + n0); es.append(np.full(len(v), sign * PHASE, np.float32)); n0 += len(v)
    d = {"charge": 0, "atoms": m["atoms"], "bonds": [[a, b, 0] for a, b, *_ in m["bonds"]], "_v": np.vstack(vs), "_f": np.vstack(fs), "_e": np.concatenate(es)}
    return mol_entry(d, label)

def labels(m):
    nocc = m["nocc"]; n = len(m["pi"]); out = []
    for k in range(n):
        star = "*" if k >= nocc else ""
        tag = " · HOMO" if k == nocc - 1 else " · LUMO" if k == nocc else ""
        out.append(f"ψ{str(k + 1).translate(str.maketrans('0123456789', '₀₁₂₃₄₅₆₇₈₉'))}{star}{tag}")
    return out

def ev(x): return f"{x:.2f} eV".replace("-", "−")
SCALE = {"neg": "one phase (−)", "pos": "the other phase (+)", "note": "Orbital lobes: blue and red are the two algebraic signs (phases) of the wave function; which one is called + is arbitrary, only whether two lobes match matters."}
for key, fig, tab in (("butadiene", "Figure 30.2", "1,3-butadiene"), ("hexatriene", "Figure 30.3", "1,3,5-hexatriene")):
    m = [x for x in PI["mols"] if x["key"] == key][0]; L = labels(m); n = len(m["pi"]); nocc = m["nocc"]
    keys = [f"{key}{k + 1}" for k in range(n)]
    mols[key] = {kk: orbital_entry(m, k, L[k]) for k, kk in enumerate(keys)}
    E = [p["eV"] for p in m["pi"]]
    if key == "butadiene":
        txt = ("Figure 30.2, computed: the four π molecular orbitals of 1,3-butadiene (B3LYP/6-31G*), lowest energy on the left. ψ₁ has no node between nuclei, ψ₂ one, ψ₃* two and ψ₄* three; the two bonding orbitals hold the four π electrons. "
               "Look only at the end carbons, C1 and C4, where the new σ bond forms in an electrocyclic reaction. In the ground-state HOMO, ψ₂, the two end lobes on the same face have opposite colors, so the ends must turn the same way, conrotatory, to bring like lobes together: the thermal reaction. "
               "Light promotes an electron from ψ₂ to ψ₃*, which becomes the HOMO of the excited state, and its end lobes on the same face match: disrotatory, the photochemical reaction (Table 30.1).")
        rows = [[L[k], ev(E[k]), "filled" if k < nocc else "empty", str(k)] for k in range(n)]
    else:
        txt = ("Figure 30.3, computed: the six π molecular orbitals of (E)-1,3,5-hexatriene (B3LYP/6-31G*), from ψ₁ (no nodes) to ψ₆* (five). In the ground state the three bonding orbitals are filled. "
               "Now the HOMO, ψ₃, has matching end lobes on the same face, the reverse of butadiene's: thermal ring closure of a triene is disrotatory. "
               "In the excited state ψ₄* is the HOMO, with opposite end lobes: photochemical closure is conrotatory. Three electron pairs against two: odd and even give opposite rules.")
        rows = [[L[k], ev(E[k]), "filled" if k < nocc else "empty", str(k)] for k in range(n)]
    col = {kk: [0.0, PHASE] for kk in keys}
    views.append({"id": key, "kind": "3d", "tab": fig, "sub": f"{tab} π MOs", "mols": keys, "colors": col, "scale": SCALE, "mapLabel": "Show the orbital lobes",
                  "title": f"The π molecular orbitals of {tab}", "text": txt,
                  "table": {"caption": "B3LYP/6-31G* orbital energies (Kohn–Sham) and isosurfaces at ±0.05 e<sup>1/2</sup>/bohr<sup>3/2</sup>, from the Chapter 14 live figure's calculation. An asterisk marks an antibonding orbital.",
                            "head": ["Orbital", "Energy", "Ground state", "Nodes between nuclei"], "rows": rows}})

ORDER = ["butadiene", "hexatriene", "conrot", "dmcb", "cope", "claisen"]
views.sort(key=lambda v: ORDER.index(v["id"]))
BOOK = "John McMurry, <i>Organic Chemistry: A Tenth Edition</i> (OpenStax), free at <a href=\"https://openstax.org/details/books/organic-chemistry\">openstax.org/details/books/organic-chemistry</a>. Not affiliated with or endorsed by OpenStax."
how = ("<p>The π molecular orbitals come from the Chapter 14 live figure's calculation: B3LYP/6-31G* geometries and Kohn–Sham orbitals in PySCF, the π orbitals picked as those at least 95% made of out-of-plane functions, "
       "drawn as isosurfaces at ±0.05 e<sup>1/2</sup>/bohr<sup>3/2</sup>.</p>")
index = {"title": "Pericyclic reactions, computed", "where": "Live figure for Sections 30.1–30.8",
         "caption": "<b>Live figure.</b> The π molecular orbitals of butadiene and hexatriene, whose end lobes decide conrotatory or disrotatory, and (when computed) the transition states of electrocyclic, Cope and Claisen reactions.",
         "credit": "An original companion figure for Chapter 30 of " + BOOK, "how": how, "views": views}
write(os.path.join(HERE, "..", "data"), index, mols)
t = open(os.path.join(ROOT, "tools", "figure_generic.template.html")).read().replace("__TITLE__", "Pericyclic reactions")
open(os.path.join(HERE, "figure.template.html"), "w").write(t)
for v in views: print(v["id"], "|", v["text"][:120])
