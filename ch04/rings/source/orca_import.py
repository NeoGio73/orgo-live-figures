"""Read the Chapter 4 ORCA results (orca/ch04_orca run on Omen with ORCA 6.1.1) into RING4_OUT/st_<key>.json and ax_<family>.json for export.py.
For each structure: B3LYP-D3(BJ)/6-31G* electronic energy, enthalpy and free-energy corrections at 298.15 K (quasi-RRHO entropy, as ORCA prints),
imaginary frequencies, the optimized geometry, the B3LYP-D3(BJ)/def2-TZVP single point and the DLPNO-CCSD(T)/cc-pVTZ single point.
Each chair is checked after optimization: still a chair (ring torsions alternate in sign, all over 40°) and each substituent still axial or equatorial
(angle between the ring-carbon-to-substituent bond and the ring's mean-plane normal: under 35° axial, over 55° equatorial).
Run: RING4_OUT=dir python3 orca_import.py /path/to/ch04_orca
"""
import json, os, re, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
S = json.load(open(os.path.join(HERE, "orca", "starts.json")))
D = sys.argv[1]
OUT = os.environ.get("RING4_OUT", os.path.join(HERE, "ring4_data")); os.makedirs(OUT, exist_ok=True)
SPLIT = re.compile(r"\${10,}\s+JOB NUMBER\s+\d+\s+\${10,}")
COV = {"H": 0.31, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "Cl": 1.02, "Br": 1.20}

def last(pat, txt, cast=float):
    m = re.findall(pat, txt); return cast(m[-1]) if m else None

def read(k):
    t = open(os.path.join(D, k + ".out"), errors="replace").read()
    assert "ORCA TERMINATED NORMALLY" in t, k
    parts = SPLIT.split(t); j1, j2 = parts[1], parts[2]
    e631 = last(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", j1)
    H = last(r"Total Enthalpy\s+\.\.\.\s+(-?\d+\.\d+)", j1); G = last(r"Final Gibbs free energy\s+\.\.\.\s+(-?\d+\.\d+)", j1)
    fb = j1.split("VIBRATIONAL FREQUENCIES")[-1].split("NORMAL MODES")[0]
    freqs = [float(x) for x in re.findall(r"^\s*\d+:\s+(-?\d+\.\d+) cm\*\*-1", fb, re.M)]
    etz = last(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", j2)
    tc = open(os.path.join(D, k + "_cc.out"), errors="replace").read()
    assert "ORCA TERMINATED NORMALLY" in tc, k + "_cc"
    ecc = last(r"E\(CCSD\(T\)\)\s+\.\.\.\s+(-?\d+\.\d+)", tc)
    L = open(os.path.join(D, k + ".xyz")).read().split("\n")
    atoms = [{"el": l.split()[0], "xyz": [float(v) for v in l.split()[1:4]]} for l in L[2:2 + int(L[0])]]
    return {"key": k, "name": S[k]["name"], "e_631gs": e631, "h298_corr_hartree": H - e631, "g298_corr_hartree": G - e631,
            "e_b3lyp_tz": etz, "e_cc": ecc, "imag": [f for f in freqs if f < 0], "lowest_cm": min(f for f in freqs if f > 0), "atoms": atoms}

def geom(d):
    P = np.array([a["xyz"] for a in d["atoms"]]); el = [a["el"] for a in d["atoms"]]
    nb = {i: [j for j in range(len(el)) if j != i and np.linalg.norm(P[i] - P[j]) < 1.2 * (COV[el[i]] + COV[el[j]])] for i in range(len(el))}
    return P, el, nb

def rings6(P, el, nb):
    """all six-membered carbon rings, each as an ordered list"""
    C = [i for i in range(len(el)) if el[i] == "C"]; found = set(); out = []
    def walk(path):
        if len(path) == 6:
            if path[0] in nb[path[-1]]:
                key = frozenset(path)
                if key not in found: found.add(key); out.append(list(path))
            return
        for j in nb[path[-1]]:
            if j in C and j not in path and (len(path) > 1 or j > path[0]): walk(path + [j])
    for i in C: walk([i])
    return out

def tors(P, a, b, c, d):
    b0, b1, b2 = P[a] - P[b], P[c] - P[b], P[d] - P[c]; b1n = b1 / np.linalg.norm(b1)
    v = b0 - (b0 @ b1n) * b1n; w = b2 - (b2 @ b1n) * b1n
    return float(np.degrees(np.arctan2(np.cross(b1n, v) @ w, v @ w)))

def is_chair(P, r):
    t = [tors(P, *(r[(i + j) % 6] for j in range(4))) for i in range(6)]
    return all(abs(x) > 40 for x in t) and all(t[i] * t[(i + 1) % 6] < 0 for i in range(6)), t

def sub_kind(P, r, c, x):
    n = np.linalg.svd(P[r] - P[r].mean(0))[2][2]; v = P[x] - P[c]
    ang = float(np.degrees(np.arccos(abs(v @ n) / np.linalg.norm(v))))
    return ("ax" if ang < 35 else "eq" if ang > 55 else "?"), ang

def classify(d, fam):
    P, el, nb = geom(d); R = rings6(P, el, nb)
    if fam in ("transdecalin", "cisdecalin"):
        return "chairs" if len(R) == 2 and all(is_chair(P, r)[0] for r in R) else "not chairs"
    rings = [r for r in R if not all(el[j] == "C" and len(nb[j]) == 3 and all(el[q] == "C" for q in nb[j]) for j in r)]   # skip phenyl
    r = rings[0]; ok, _ = is_chair(P, r)
    subs = [(c, x) for c in r for x in nb[c] if x not in r and el[x] != "H"]
    if fam == "tBuCl":   # first label: tert-butyl, second: Cl
        subs.sort(key=lambda s: el[s[1]] != "C")
    kinds = [sub_kind(P, r, c, x)[0] for c, x in subs]
    lab = ",".join(kinds)
    if fam == "cis12" and sorted(kinds) == ["ax", "eq"]: lab = S[d["key"]]["form"]   # the two chairs are mirror images: one methyl axial, one equatorial either way
    return lab if ok else lab + " (not a chair)"

def chiral_conf(atoms):
    """True if this conformation cannot be superimposed on its mirror image (best RMS over symmetry-equivalent atom matchings above 0.1 Å).
    A chiral conformation of an achiral molecule has an equal-energy mirror-image twin, worth RT ln 2 in free energy."""
    from rdkit import Chem
    from rdkit.Chem import rdDetermineBonds, rdMolAlign
    m = Chem.MolFromXYZBlock(f"{len(atoms)}\n\n" + "\n".join(f"{a['el']} {a['xyz'][0]:.6f} {a['xyz'][1]:.6f} {a['xyz'][2]:.6f}" for a in atoms)); rdDetermineBonds.DetermineConnectivity(m)
    mir = Chem.Mol(m); c = mir.GetConformer()
    for i in range(m.GetNumAtoms()):
        q = c.GetAtomPosition(i); c.SetAtomPosition(i, (-q.x, q.y, q.z))
    rms = rdMolAlign.GetBestRMS(Chem.Mol(m), mir)
    return bool(rms > 0.10), round(float(rms), 3)

ALL = {k: read(k) for k in S}
for k, d in ALL.items(): d["chiral_conf"], d["mirror_rms"] = chiral_conf(d["atoms"])
for k, d in ALL.items():
    if d["imag"]: print("IMAGINARY:", k, d["imag"])
    if "n" in S[k] or k == "twistboat":
        json.dump(dict(d, key="st_" + k), open(os.path.join(OUT, "st_" + k + ".json"), "w"))   # prefixed key: export.py's load_dir indexes every file by it
fams = {}
for k in S:
    if "family" in S[k]: fams.setdefault(S[k]["family"], []).append(k)
for fam, ks in fams.items():
    forms = {}
    for k in ks:
        d = dict(ALL[k]); d["mmff_kJ"] = S[k]["mmff_kJ"]; d["kind_after_opt"] = classify(d, fam); forms[S[k]["form"]] = d
        if d["kind_after_opt"] != S[k]["form"]: print("CHANGED:", k, S[k]["form"], "->", d["kind_after_opt"])
    json.dump({"key": "ax_" + fam, "family": fam, "forms": forms}, open(os.path.join(OUT, "ax_" + fam + ".json"), "w"))
HART = 2625.4996
for fam, ks in fams.items():
    f = {S[k]["form"]: ALL[k] for k in ks}; a, b = sorted(f)[0], sorted(f)[-1]
    if len(f) == 2:
        dd = {q: (f[a][q] - f[b][q]) * HART for q in ("e_cc", "e_b3lyp_tz", "e_631gs")}
        dH = dd["e_cc"] + (f[a]["h298_corr_hartree"] - f[b]["h298_corr_hartree"]) * HART; dG = dd["e_cc"] + (f[a]["g298_corr_hartree"] - f[b]["g298_corr_hartree"]) * HART
        print(f"{fam:13s} {a}−{b}: CC {dd['e_cc']:6.2f}  TZ {dd['e_b3lyp_tz']:6.2f}  631 {dd['e_631gs']:6.2f}  ΔH {dH:6.2f}  ΔG {dG:6.2f} kJ/mol")
print("written to", OUT)
