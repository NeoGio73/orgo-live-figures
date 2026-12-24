"""Read the Chapter 30 ORCA results (run on Omen with ORCA 6.1.1; inputs from make_orca.py) and write PERI30_OUT/<key>.json.

For each job: the final B3LYP-D3(BJ)/6-31G* geometry, its electronic energy, the thermal enthalpy and free-energy corrections
from the final Freq (298.15 K, 1 atm), the imaginary frequencies, the B3LYP-D3(BJ)/def2-TZVP single-point energy, and, for
transition states, the IRC path (energies at 6-31G* and geometries, both directions joined). Then, in PySCF, a charge map at
that geometry (B3LYP/6-31+G* electrostatic potential on the 0.002 e/bohr^3 surface, as in tools/qcspecies.py) and IAO charges.
Run: PERI30_OUT=dir python3 orca_import.py /path/to/ch30_orca
"""
import json, os, re, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "tools"))
import qcspecies as Q
from pyscf import gto
from skimage import measure

SRC = sys.argv[1]
OUT = os.environ.get("PERI30_OUT", os.path.join(HERE, "peri30_data")); os.makedirs(OUT, exist_ok=True)
MIN = ["hexadiene", "cyclobutene", "butadiene", "dmcb", "ez_hexadiene", "ave", "pentenal"]
TS = ["cb_conrot", "dmcb_conrot", "cope_chair", "cope_boat", "claisen"]
S = json.load(open(os.path.join(HERE, "orca", "starts.json")))

def read_xyz_frames(p):
    L = open(p).read().splitlines(); fr = []; i = 0
    while i < len(L):
        if not L[i].strip(): i += 1; continue
        n = int(L[i]); c = L[i + 1]; m = re.search(r"E\s+(-?\d+\.\d+)", c)
        at = [(l.split()[0], [float(x) for x in l.split()[1:4]]) for l in L[i + 2:i + 2 + n]]
        fr.append((float(m.group(1)) if m else None, at)); i += 2 + n
    return fr

def parse(key):
    t = open(os.path.join(SRC, key + ".out"), errors="ignore").read()
    assert "ORCA TERMINATED NORMALLY" in t, key
    jobs = re.split(r"\${10,}\s+JOB NUMBER\s+\d+\s+\${10,}", t)
    j1, j2 = jobs[1], jobs[2]
    e1 = [float(x) for x in re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", j1)]
    tot_h = [float(x) for x in re.findall(r"Total Enthalpy\s+\.\.\.\s+(-?\d+\.\d+)", j1)]
    g_corr = [float(x) for x in re.findall(r"G-E\(el\)\s+\.\.\.\s+(-?\d+\.\d+)", j1)]
    # the last frequency block of job 1 (an OptTS job also prints one for its starting Hessian)
    fblocks = re.findall(r"VIBRATIONAL FREQUENCIES\s*-+\s*(.*?)\n\s*\n\s*-+\s*\n\s*NORMAL MODES", j1, re.S)
    imag = [float(x) for x in re.findall(r"(-\d+\.\d+)\s+cm\*\*-1\s+\*\*\*imaginary mode\*\*\*", fblocks[-1])] if fblocks else []
    e_tz = float(re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", j2)[-1])
    fr = read_xyz_frames(os.path.join(SRC, key + ".xyz"))
    sym = [a for a, _ in fr[-1][1]]; X = np.array([x for _, x in fr[-1][1]])
    res = {"key": key, "name": S[key]["name"], "charge": 0, "kind": "ts" if key in TS else "min",
           "e_631gs": e1[-1], "h_corr": tot_h[-1] - e1[-1], "g_corr": g_corr[-1], "imag_cm": [abs(x) for x in imag], "e_tz": e_tz,
           "atoms0": [{"el": s, "xyz": [round(float(v), 5) for v in x]} for s, x in zip(sym, X)]}
    if key in TS:
        irc = read_xyz_frames(os.path.join(SRC, key + "_job3_IRC_Full_trj.xyz"))
        res["irc"] = {"e": [e for e, _ in irc], "xyz": [[[round(v, 4) for v in x] for _, x in at] for _, at in irc]}
    return res, sym, X

def surface(key, sym, X, res):
    heavy = [i for i, s in enumerate(sym) if s != "H"]
    xyz = Q.orient(X, heavy)
    mol = gto.M(atom=list(zip(sym, xyz)), basis=Q.SP_BASIS, unit="Ang", verbose=0)
    mf = Q.rks(mol); mf.kernel(); assert mf.converged, key
    dm = mf.make_rdm1(); q = Q.iao_charges(mol, mf)
    bonds = []
    for i in range(mol.natm):
        for j in range(i + 1, mol.natm):
            r = np.linalg.norm(xyz[i] - xyz[j])
            if r < Q.bond_cut(sym[i], sym[j]) * (1.25 if res["kind"] == "ts" and "H" not in (sym[i], sym[j]) else 1.0): bonds.append([i, j, round(float(r), 4)])
    lo_, hi_ = xyz.min(0) - Q.PAD, xyz.max(0) + Q.PAD
    n = [int(np.ceil((hi_[i] - lo_[i]) / Q.STEP)) + 1 for i in range(3)]
    ax = [lo_[i] + Q.STEP * np.arange(n[i]) for i in range(3)]
    G = np.stack(np.meshgrid(*ax, indexing="ij"), -1).reshape(-1, 3) / Q.BOHR
    rho = np.zeros(len(G))
    for i0 in range(0, len(G), 30000):
        ao = mol.eval_gto("GTOval", G[i0:i0 + 30000]); rho[i0:i0 + 30000] = np.einsum("gi,ij,gj->g", ao, dm, ao, optimize=True)
    v, f, _n, _ = measure.marching_cubes(rho.reshape(n), level=Q.ISO, spacing=(Q.STEP,) * 3); v = v + lo_
    esp = Q.esp_at(mol, dm, v / Q.BOHR)
    res.update({"atoms": [{"el": s, "xyz": [round(float(c), 4) for c in p]} for s, p in zip(sym, xyz)], "bonds": bonds,
                "iao_charges": [round(float(x), 3) for x in q], "verts": Q.b64(v.astype(np.float32)), "faces": Q.b64(f.astype(np.uint32)),
                "esp": Q.b64(esp.astype(np.float32)), "esp_min_au": float(esp.min()), "esp_max_au": float(esp.max())})

for key in MIN + TS:
    p = os.path.join(OUT, key + ".json")
    if os.path.exists(p): continue
    t0 = time.time(); res, sym, X = parse(key); surface(key, sym, X, res)
    json.dump(res, open(p, "w")); print(key, res["kind"], "imag", res["imag_cm"], round(res["e_tz"], 6), round(time.time() - t0), "s", flush=True)
