"""Package the Chapter 18 molecules (ETH_OUT/<key>.json from compute.py) for the live figure.
Writes ../data/index.js and ../data/<view>.js, eth_records/, and figure.template.html
(a copy of tools/figure_generic.template.html). Run: ETH_OUT=/path python3 export.py
"""
import os, shutil, sys
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "tools"))
from figexport import *  # noqa: F401,F403

IN = os.environ.get("ETH_OUT", os.path.join(HERE, "eth_data"))
M = load_dir(IN)


def idx(d, el): return [i for i, a in enumerate(d["atoms"]) if a["el"] == el]


def heavy_nb(d, i):
    return [j for a, b, r in d["bonds"] for j in ((b,) if a == i else (a,) if b == i else ()) if d["atoms"][j]["el"] != "H"]


# ---- dimethyl ether and dimethyl sulfide
e, s = M["Me2O"], M["Me2S"]
o = idx(e, "O")[0]; co = heavy_nb(e, o); sx = idx(s, "S")[0]; cs = heavy_nb(s, sx)
aO, aS = angle(e, co[0], o, co[1]), angle(s, cs[0], sx, cs[1])
bO, bS = bond(e, o, co[0]), bond(s, sx, cs[0])
qO, qS = e["iao_charges"][o], s["iao_charges"][sx]
col1, sc1 = shared_scale(M, ["Me2O", "Me2S"])
v1 = {"id": "Me2O", "kind": "3d", "tab": "Section 18.1", "sub": "ether vs sulfide", "mols": ["Me2O", "Me2S"], "colors": col1, "scale": sc1,
      "title": "Dimethyl ether and dimethyl sulfide",
      "text": (f"The computed C–O–C angle of dimethyl ether is {aO:.1f}°, close to the textbook's 112°: nearly tetrahedral, as for an sp³ oxygen. "
               f"Sulfur's bonds are longer ({bS:.2f} Å against {bO:.2f} Å) and its C–S–C angle is much narrower, {aS:.1f}°. "
               f"Both maps are red over the lone pairs. Oxygen's region is the more negative at its deepest point ({kj(e['esp_min_au'] * HART)} against {kj(s['esp_min_au'] * HART)}) but compact; "
               f"sulfur's is weaker, and sulfur itself is almost neutral ({sgn(qS)} e, against {sgn(qO)} e for oxygen). "
               "So the electrostatic picture alone favors oxygen. The textbook's reason sulfides are more nucleophilic is a different one (Section 18.7): sulfur's valence electrons are 3p electrons, farther from the nucleus and less tightly held than oxygen's 2p, which a charge map doesn't measure."),
      "table": {"caption": "Computed in the gas phase: geometries at B3LYP/6-31G*, charges and surface potentials at B3LYP/6-31+G*", "head": ["Molecule", "C–X–C angle", "C–X bond", "Charge on O or S", "Most negative surface potential"],
                "rows": [["dimethyl ether", f"{aO:.1f}°", f"{bO:.2f} Å", sgn(qO), kj(e["esp_min_au"] * HART)], ["dimethyl sulfide", f"{aS:.1f}°", f"{bS:.2f} Å", sgn(qS), kj(s["esp_min_au"] * HART)]]}}

# ---- epoxides: ethylene oxide, 2,2-dimethyloxirane, protonated
def ring_bonds(d):
    o = idx(d, "O")[0]; cs = heavy_nb(d, o)
    deg = {c: len(heavy_nb(d, c)) for c in cs}
    tert = max(cs, key=lambda c: deg[c]); ch2 = min(cs, key=lambda c: deg[c])
    return o, tert, ch2
eo = M["EO"]; dmo, dmoh = M["DMO"], M["DMOH"]
o1, t1, c1 = ring_bonds(dmo); o2, t2, c2 = ring_bonds(dmoh)
def qgroup(d, i, ring):   # a ring carbon with its hydrogens and any methyl groups (with theirs)
    X = [a["xyz"] for a in d["atoms"]]; el = [a["el"] for a in d["atoms"]]; q = d["iao_charges"]
    def near(a, b, r): return sum((X[a][k] - X[b][k]) ** 2 for k in range(3)) ** 0.5 < r
    me = [j for j in range(len(el)) if el[j] == "C" and j not in ring and near(i, j, 1.65)]
    grp = [i] + me
    return sum(q[j] for j in grp) + sum(q[h] for h in range(len(el)) if el[h] == "H" and any(near(h, j, 1.2) for j in grp))
gt1, gc1 = qgroup(dmo, t1, (o1, t1, c1)), qgroup(dmo, c1, (o1, t1, c1))
gt2, gc2 = qgroup(dmoh, t2, (o2, t2, c2)), qgroup(dmoh, c2, (o2, t2, c2))
bt1, bc1, bt2, bc2 = bond(dmo, o1, t1), bond(dmo, o1, c1), bond(dmoh, o2, t2), bond(dmoh, o2, c2)
q = lambda d, i: d["iao_charges"][i]
oe = idx(eo, "O")[0]; ceo = heavy_nb(eo, oe)
col2, sc2 = shared_scale(M, ["EO", "DMO"])
col2["DMOH"] = own_relative(M, "DMOH")
v2 = {"id": "epox", "kind": "3d", "tab": "Section 18.5", "sub": "protonated epoxide", "mols": ["EO", "DMO", "DMOH"], "colors": col2,
      "scale": {"neg": sc2["neg"], "pos": sc2["pos"], "note": "Ethylene oxide and 2,2-dimethyloxirane share this scale. The protonated epoxide is positive all over, so it is colored relative to its own median: blue is more positive."},
      "aliases": {"DMOH": "DMOH", "DMO": "DMO"},
      "title": "Where does the ring open? 2,2-Dimethyloxirane, before and after H⁺",
      "text": (f"Both computed in water. In 2,2-dimethyloxirane the two C–O bonds are nearly equal: {bt1:.3f} Å to the tertiary carbon and {bc1:.3f} Å to the CH₂. "
               f"Add H⁺ to the oxygen and both stretch, but unequally: the bond to the tertiary carbon grows to {bt2:.2f} Å (+{bt2 - bt1:.2f} Å), the bond to the CH₂ only to {bc2:.2f} Å (+{bc2 - bc1:.2f} Å). "
               f"Counted with its methyl groups, the tertiary end also takes more of the new positive charge ({sgn(gt1)} e to {sgn(gt2)} e, against {sgn(gc1)} e to {sgn(gc2)} e for the CH₂ end). "
               "The weakened bond to the tertiary carbon is the sign of S<sub>N</sub>1-like character, the start of a tertiary carbocation, that sends the nucleophile to the more substituted carbon (Section 18.5). "
               "The oxygen is still bonded on the front side, so the nucleophile comes in from the back, as in S<sub>N</sub>2."),
      "table": {"caption": "Computed in water (IEF-PCM) for the 2,2-dimethyloxirane pair; ethylene oxide in the gas phase", "head": ["Molecule", "C–O to the more substituted C", "C–O to the CH₂", "Charge on the more substituted C", "Charge on O"],
                "rows": [["ethylene oxide", f"{bond(eo, oe, ceo[0]):.3f} Å", f"{bond(eo, oe, ceo[1]):.3f} Å", sgn(q(eo, ceo[0])), sgn(q(eo, oe))],
                         ["2,2-dimethyloxirane", f"{bt1:.3f} Å", f"{bc1:.3f} Å", sgn(q(dmo, t1)), sgn(q(dmo, o1))],
                         {"key": "DMOH", "cells": ["protonated 2,2-dimethyloxirane", f"{bt2:.3f} Å", f"{bc2:.3f} Å", sgn(q(dmoh, t2)), sgn(q(dmoh, o2))]}]}}

# ---- trimethylsulfonium
m3 = M["Me3S"]; s3 = idx(m3, "S")[0]; c3 = heavy_nb(m3, s3)
col3 = {"Me3S": own_relative(M, "Me3S")}
qC = sum(q(m3, c) + sum(q(m3, h) for h in [j for a, b, r in m3["bonds"] for j in ((b,) if a == c else (a,) if b == c else ()) if m3["atoms"][j]["el"] == "H"]) for c in c3) / 3
v3 = {"id": "S", "kind": "3d", "tab": "Section 18.7", "sub": "sulfonium ion", "mols": ["Me3S"], "colors": col3,
      "scale": {"neg": kj((col3["Me3S"][0] - col3["Me3S"][1]) * HART) + ", less positive", "pos": "more positive, " + kj((col3["Me3S"][0] + col3["Me3S"][1]) * HART),
                "note": "The ion is positive all over, so white is its median surface potential, " + kj(col3["Me3S"][0] * HART) + "."},
      "title": "The trimethylsulfonium ion",
      "text": (f"Dimethyl sulfide + iodomethane gives this ion (Section 18.7). Most of the positive charge sits on sulfur ({sgn(q(m3, s3))} e); the rest is spread over the three CH₃ groups ({sgn(qC)} e each, hydrogens included). Yet the map is least positive near sulfur: its remaining lone pair faces outward on that side, so the potential just outside the surface is lowest there. "
               f"A nucleophile can attack one of those carbons and push out neutral dimethyl sulfide, which is why sulfonium ions, "
               "<i>S</i>-adenosylmethionine among them, are alkylating agents. C–S bonds: " + f"{bond(m3, s3, c3[0]):.2f} Å."),
      "table": {"caption": "Computed in the gas phase", "head": ["Ion", "C–S bond", "Charge on S", "Charge on each CH₃"], "rows": [["trimethylsulfonium", f"{bond(m3, s3, c3[0]):.3f} Å", sgn(q(m3, s3)), sgn(qC)]]}}

names = {"Me2O": "dimethyl ether", "Me2S": "dimethyl sulfide", "EO": "ethylene oxide", "DMO": "2,2-dimethyloxirane", "DMOH": "protonated<br>2,2-dimethyloxirane", "Me3S": "trimethylsulfonium ion"}
views = [v1, v2, v3]
mols = {v["id"]: {k: mol_entry(M[k], names[k]) for k in v["mols"]} for v in views}
BOOK = "John McMurry, <i>Organic Chemistry: A Tenth Edition</i> (OpenStax), free at <a href=\"https://openstax.org/details/books/organic-chemistry\">openstax.org/details/books/organic-chemistry</a>. Not affiliated with or endorsed by OpenStax."
how = ("<p>Each molecule was built from SMILES with RDKit and optimized at B3LYP/6-31G* in PySCF (density fitting; geomeTRIC optimizer). The two 2,2-dimethyloxirane species were optimized in water (IEF-PCM, ε = 78.4), "
       "where acid-catalyzed opening takes place; the others in the gas phase. At each geometry, B3LYP/6-31+G* gave the intrinsic atomic orbital (IAO) partial charges and the electrostatic potential, from the water (IEF-PCM) density for the two 2,2-dimethyloxirane species and the gas-phase density for the others. Electronic structure only: no energies or thermal terms are used.</p>"
       "<p>The surface is the 0.002 e/bohr<sup>3</sup> electron-density contour, colored by the electrostatic potential energy of a +1 test charge. Partial charges are model quantities: compare them between molecules rather than reading one alone.</p>")
index = {"title": "Ethers, epoxides and sulfides, computed", "where": "Live figure for Sections 18.1, 18.5 and 18.7",
         "caption": "<b>Live figure.</b> Dimethyl ether beside dimethyl sulfide, an epoxide before and after protonation, and a sulfonium ion, each with its computed charge map.",
         "credit": "An original companion figure for Chapter 18 of " + BOOK, "how": how, "views": views}
write(os.path.join(HERE, "..", "data"), index, mols)
records(M, os.path.join(HERE, "eth_records"))
t = open(os.path.join(HERE, "..", "..", "..", "tools", "figure_generic.template.html")).read().replace("__TITLE__", "Ethers, Epoxides and Sulfides")
open(os.path.join(HERE, "figure.template.html"), "w").write(t)
print(v1["text"]); print(v2["text"]); print(v3["text"])
