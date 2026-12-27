"""Turn compute.py's results (AROM_IN/<key>.json) into the figure's data file.

Writes ../pi_data.js (window.AROM_DATA = {...}), loaded by the figure with a
<script src>, so the browser caches it once for every view of the figure.
Also writes arom_data/<key>.json: the same results without the isosurfaces,
kept in the repository as a record of the computed numbers.

For each molecule:
  - π orbital energies, and the same relative to the lowest π orbital (ψ1),
    because the anion's orbital energies are all shifted up by its charge;
  - nodal planes of each π orbital around the ring: sign changes of the ring
    atoms' pz coefficients taken in order around the ring (coefficients under
    8 % of the largest count as zero: a nodal plane through that atom),
    divided by 2; not given for naphthalene, which has no single ring path;
  - ring bond lengths (Å) from the optimized geometry;
  - for pyridine, the in-plane nitrogen lone pair orbital.
Run: AROM_IN=/path/to/arom_data python3 export.py
"""
import json, os, math
HERE = os.path.dirname(os.path.abspath(__file__))
IN = os.environ.get("AROM_IN", os.path.join(HERE, "arom_data"))
ORDER = ["benzene", "pyridine", "pyrrole", "cpanion", "tropylium", "cyclobutadiene", "naphthalene"]
LABEL = {"benzene": "benzene", "pyridine": "pyridine", "pyrrole": "pyrrole", "cpanion": "C₅H₅⁻ anion", "tropylium": "C₇H₇⁺ cation",
         "cyclobutadiene": "cyclobutadiene", "naphthalene": "naphthalene"}


def ring_nodes(cz):
    big = max(abs(c) for c in cz)
    s = [1 if c > 0 else -1 for c in cz if abs(c) > 0.08 * big]
    ch = sum(1 for i in range(len(s)) if s[i] != s[i - 1])
    return ch // 2


fig = {"mols": []}
for key in ORDER:
    p = os.path.join(IN, key + ".json")
    if not os.path.exists(p):
        print("missing", key); continue
    r = json.load(open(p))
    X = [a["xyz"] for a in r["atoms"]]
    heavy = [i for i, a in enumerate(r["atoms"]) if a["el"] != "H"]
    rb = []
    for b in r["bonds"]:
        i, j = b[0], b[1]
        if i in heavy and j in heavy:
            rb.append(round(math.dist(X[i], X[j]), 3))
    e0 = r["pi"][0]["eV"]
    pis = []
    for m in r["pi"]:
        nd = None if key == "naphthalene" else ring_nodes(m["carbon_pz"])
        pis.append({"eV": round(m["eV"], 3), "rel": round(m["eV"] - e0, 3), "occ": m["occ"], "nodes": nd, "surf": m["surf"]})
    # bond orders as drawn: RDKit's Kekulé orders draw alternating double bonds; where the computed ring bonds agree within 0.03 Å
    # (benzene, C5H5-, C7H7+, pyridine...) every ring bond is drawn alike, and only rings that really alternate keep their double bonds
    hb = [b for b in r["bonds"] if b[0] in heavy and b[1] in heavy and len(b) > 2 and b[2] in (1, 2, 1.5)]
    even = bool(hb) and max(math.dist(X[b[0]], X[b[1]]) for b in hb) - min(math.dist(X[b[0]], X[b[1]]) for b in hb) < 0.03
    drawn = [[b[0], b[1], 1.5] if even and b in hb else list(b) for b in r["bonds"]]
    mol = {"key": key, "name": r["name"], "label": LABEL[key], "charge": r["charge"], "atoms": r["atoms"], "bonds": drawn,
           "gap": round(r["homo_lumo_eV"], 3), "nocc": sum(1 for m in r["pi"] if m["occ"] > 0), "pi": pis,
           "ringBonds": sorted(rb)}
    if r.get("lone_pair"):
        lp = r["lone_pair"]
        mol["lp"] = {"eV": round(lp["eV"], 3), "rel": round(lp["eV"] - e0, 3), "N_weight": round(lp["N_weight"], 3), "surf": lp["surf"]}
    fig["mols"].append(mol)
    rec = {k: v for k, v in r.items() if k not in ("pi", "lone_pair")}
    rec["pi"] = [{k: v for k, v in m.items() if k != "surf"} for m in r["pi"]]
    if r.get("lone_pair"):
        rec["lone_pair"] = {k: v for k, v in r["lone_pair"].items() if k != "surf"}
    if IN != os.path.join(HERE, "arom_data"):
        json.dump(rec, open(os.path.join(HERE, "arom_data", key + ".json"), "w"), indent=0)
    print(f"{key:15s} gap {mol['gap']:.2f} eV  rel {[x['rel'] for x in pis]}  nodes {[x['nodes'] for x in pis]}  ring bonds {mol['ringBonds'][0]}–{mol['ringBonds'][-1]} Å" + (f"  lone pair {mol['lp']['eV']:.2f} eV, N weight {mol['lp']['N_weight']}" if 'lp' in mol else ""))
with open(os.path.join(HERE, "..", "pi_data.js"), "w") as f:
    f.write("window.AROM_DATA=" + json.dumps(fig, separators=(",", ":")) + ";\n")
print("wrote pi_data.js", round(os.path.getsize(os.path.join(HERE, "..", "pi_data.js")) / 1024), "KB")
