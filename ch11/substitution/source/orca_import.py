"""Read the Chapter 11 ORCA results (run on the author's PC from the inputs that make_inputs-style
code wrote) into the JSON the figure's export.py reads.

ORCA 6.1.1, B3LYP with RIJCOSX (def2/J):
  sn2/    Cl- and the five alkyl chlorides: 6-31+G* gas-phase optimization + frequencies, then a
          CPCM(water) single point; the five Cl- + R-Cl identity transition states: OptTS (exact
          Hessian, recalculated every 10 steps) + frequencies, then a CPCM(water) single point.
  chairs/ chlorocyclohexane, menthyl and neomenthyl chloride, Cl axial and Cl equatorial:
          6-31G* gas-phase optimization, then a 6-31+G* single point.

Run: ORCA_DIR=/path/with/sn2+chairs  SN2TS_OUT=/path/out  CHAIRS_JSON=/path/out/chairs.json  python3 orca_import.py
Then sn2ts.py's surface() adds the charge maps (PySCF, same functional and basis) to each <key>_ts.json.
"""
import json, os, re, sys
import numpy as np
from rdkit import Chem

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "tools"))
import qcspecies as Q  # noqa: E402  (orient, bond_cut)

ORCA = os.environ["ORCA_DIR"]
OUT = os.environ["SN2TS_OUT"]
CHJ = os.environ["CHAIRS_JSON"]
PREV = os.environ.get("SN2TS_PREV")  # earlier PySCF TS files: atom order, centre and SMILES (the ORCA inputs were written from them)


def energies(path):
    """(gas energy of job 1, energy of job 2 or None, imaginary frequencies of job 1's last frequency block)."""
    s = open(path).read()
    assert "ORCA TERMINATED NORMALLY" in s, path
    parts = re.split(r"\$+\s*JOB NUMBER\s+2", s)
    g = float(re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", parts[0])[-1])
    w = float(re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", parts[1])[-1]) if len(parts) > 1 else None
    imag = []
    if "VIBRATIONAL FREQUENCIES" in parts[0]:
        b = parts[0].split("VIBRATIONAL FREQUENCIES")[-1].split("NORMAL MODES")[0]
        imag = [float(x) for x in re.findall(r"^\s*\d+:\s+(-?\d+\.\d+) cm", b, re.M) if float(x) < 0]
    return g, w, imag


def xyz(path):
    L = open(path).read().splitlines()
    n = int(L[0]); rows = [l.split() for l in L[2:2 + n]]
    return [r[0] for r in rows], np.array([[float(v) for v in r[1:4]] for r in rows])


SN = os.path.join(ORCA, "sn2")
clg, clw, _ = energies(os.path.join(SN, "Cl_anion.out"))
os.makedirs(OUT, exist_ok=True)
for key, sub in (("me", "MeCl"), ("et", "EtCl"), ("ipr", "iPrCl"), ("tbu", "tBuCl"), ("neo", "neoCl")):
    g, w, imag = energies(os.path.join(SN, key + "_ts.out"))
    sg, sw, simag = energies(os.path.join(SN, sub + ".out"))
    assert len(imag) == 1 and not simag, (key, imag, simag)
    syms, X = xyz(os.path.join(SN, key + "_ts.xyz"))
    prev = json.load(open(os.path.join(PREV, key + "_ts.json"))) if PREV else {}
    c = prev.get("center", 1); cl_in, cl_out = 0, len(syms) - 1
    assert syms[c] == "C" and syms[cl_in] == "Cl" and syms[cl_out] == "Cl", key
    r = [float(np.linalg.norm(X[c] - X[j])) for j in (cl_in, cl_out)]
    res = {"key": key, "smiles": prev.get("smiles"), "center": c, "cl_in": cl_in, "cl_out": cl_out,
           "r_ts": round(sum(r) / 2, 4), "r_both": [round(x, 4) for x in r],
           "energy_hartree": g, "energy_water_hartree": w, "imag_cm": imag[0],
           "ref": {"sub_gas": sg, "sub_water": sw, "cl_gas": clg, "cl_water": clw},
           "atoms": [{"el": s, "xyz": [round(float(v), 4) for v in x]} for s, x in zip(syms, X)],
           "method": "ORCA 6.1.1: B3LYP/6-31+G* (RIJCOSX) OptTS with exact Hessian, one imaginary frequency; water by CPCM single point; "
                     "reactants optimized at the same level"}
    json.dump(res, open(os.path.join(OUT, key + "_ts.json"), "w"))
    print(key, "imag", imag[0], "r", res["r_both"], flush=True)

# ---------------- chairs
CH = os.path.join(ORCA, "chairs")
starts = json.load(open(os.path.join(CH, "mmff_starts.json")))
NAMES = {"chlorocyclohexane": "chlorocyclohexane", "menthyl": "menthyl chloride", "neomenthyl": "neomenthyl chloride"}


def ring_info(m, X):
    ring = [r for r in m.GetRingInfo().AtomRings() if len(r) == 6][0]
    P = X[list(ring)]; cc = P.mean(0); _, v = np.linalg.eigh((P - cc).T @ (P - cc)); nrm = v[:, 0]; tors = []
    for k in range(6):
        a, b, c3, d = [X[ring[(k + j) % 6]] for j in range(4)]
        b0, b1, b2 = a - b, c3 - b, d - c3; b1n = b1 / np.linalg.norm(b1); vv = b0 - (b0 @ b1n) * b1n; ww = b2 - (b2 @ b1n) * b1n
        tors.append(np.degrees(np.arctan2(np.cross(b1n, vv) @ ww, vv @ ww)))
    chair = all(40 < abs(t) < 75 for t in tors) and all(np.sign(tors[k]) != np.sign(tors[(k + 1) % 6]) for k in range(6))
    return ring, nrm, chair


res = {}
for stem, name in NAMES.items():
    out = {}
    for kind, tag in (("Cl axial", "Clax"), ("Cl equatorial", "Cleq")):
        nm = f"{stem}_{tag}"
        g, sp, _ = energies(os.path.join(CH, nm + ".out"))
        m = Chem.AddHs(Chem.MolFromSmiles(starts[nm]["smiles"]))
        sym, Xe = xyz(os.path.join(CH, nm + ".xyz"))
        assert sym == [a.GetSymbol() for a in m.GetAtoms()], nm
        ring, nrm, chair = ring_info(m, Xe)
        cl = sym.index("Cl"); ccl = m.GetAtomWithIdx(cl).GetNeighbors()[0].GetIdx()
        u = Xe[cl] - Xe[ccl]; u /= np.linalg.norm(u)
        still = ("Cl axial" if abs(u @ nrm) > 0.8 else "Cl equatorial") == kind
        subs = []
        for a in ring:
            for n in m.GetAtomWithIdx(a).GetNeighbors():
                if n.GetIdx() not in ring and n.GetSymbol() == "C":
                    v = Xe[n.GetIdx()] - Xe[a]; v /= np.linalg.norm(v); subs.append("ax" if abs(v @ nrm) > 0.8 else "eq")
        heavy = [i for i, s in enumerate(sym) if s != "H"]
        P = Q.orient(Xe, heavy)
        bonds = [[i, j, round(float(np.linalg.norm(P[i] - P[j])), 4)] for i in range(len(sym)) for j in range(i + 1, len(sym))
                 if np.linalg.norm(P[i] - P[j]) < Q.bond_cut(sym[i], sym[j])]
        out[kind] = {"energy_hartree": sp, "energy_opt_basis_hartree": g, "chair_after_opt": bool(chair), "kept_class": bool(still),
                     "other_carbon_groups": subs, "mmff_kcal": starts[nm]["mmff_kcal"],
                     "atoms": [{"el": s, "xyz": [round(float(v), 4) for v in c]} for s, c in zip(sym, P)], "bonds": bonds}
        print(name, kind, sp, "chair", chair, "kept", still, subs, flush=True)
    res[name] = {"smiles": starts[f"{stem}_Clax"]["smiles"], "conformers": out}
res["method"] = ("Chairs from 60 RDKit/MMFF conformers (lowest of each kind); ORCA 6.1.1 B3LYP/6-31G* (RIJCOSX) gas-phase geometries; "
                 "B3LYP/6-31+G* single points")
os.makedirs(os.path.dirname(CHJ), exist_ok=True)
json.dump(res, open(CHJ, "w"))
print("chairs written", flush=True)
