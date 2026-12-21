"""SN2 transition states for the identity reaction Cl- + R-Cl -> Cl-R + Cl- (Section 11.3, steric effects).

The identity reaction's transition state is symmetric: both C-Cl distances are equal.
So it is found by optimizing everything else with both C-Cl distances held at r
(geomeTRIC constraints), for a few values of r, and taking the lowest point of a
parabola through them: along the symmetric stretch the transition state is a
minimum, and the reaction coordinate (one bond longer, the other shorter) is the
direction the constraint removes. B3LYP/6-31+G* (diffuse functions, which the
chloride ion needs) in the gas phase, density fitting; single points in water
(IEF-PCM) at the gas-phase geometries.

Run: SN2TS_OUT=/path python3 sn2ts.py [key ...]
Writes SN2TS_OUT/<key>_ts.json (finished keys are skipped).
"""
import json, os, sys, time, tempfile
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from pyscf import gto, dft
from pyscf.solvent import pcm  # noqa: F401
from pyscf.geomopt.geometric_solver import optimize

OUT = os.environ.get("SN2TS_OUT", os.path.join(os.path.dirname(os.path.abspath(__file__)), "sn2ts_data"))
BASIS = "6-31+g*"
# key: (SMILES of R-Cl with the reacting Cl written first, first guess for r in Angstrom)
SUBS = {
    "me":   ("ClC", 2.33),
    "et":   ("ClCC", 2.37),
    "ipr":  ("ClC(C)C", 2.43),
    "tbu":  ("ClC(C)(C)C", 2.60),
    "neo":  ("ClCC(C)(C)C", 2.42),
}


def rks(mol):
    mf = dft.RKS(mol).density_fit(); mf.xc = "b3lyp"; mf.conv_tol = 1e-9; mf.max_cycle = 200
    return mf


def guess(smi, r):
    """R-Cl from RDKit, reacting carbon at the origin, C-Cl along +z; the three groups on
    that carbon moved (each with everything beyond it) into the z = 0 plane; Cl at +r, the
    second chloride at -r."""
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    AllChem.EmbedMolecule(m, randomSeed=7); AllChem.MMFFOptimizeMolecule(m)
    X = m.GetConformer().GetPositions()
    cl, c = 0, m.GetAtomWithIdx(0).GetNeighbors()[0].GetIdx()
    X = X - X[c]
    z = X[cl] / np.linalg.norm(X[cl])
    a = np.cross(z, [1, 0, 0]); a = a / np.linalg.norm(a) if np.linalg.norm(a) > 1e-6 else np.array([0, 1, 0.])
    b = np.cross(z, a)
    X = X @ np.stack([a, b, z], axis=1)
    for nb in m.GetAtomWithIdx(c).GetNeighbors():
        s = nb.GetIdx()
        if s == cl: continue
        branch, todo = {s}, [s]
        while todo:
            k = todo.pop()
            for n2 in m.GetAtomWithIdx(k).GetNeighbors():
                j = n2.GetIdx()
                if j not in branch and j != c: branch.add(j); todo.append(j)
        dz = X[s][2]
        for j in branch: X[j][2] -= dz
    X[cl] = [0, 0, r]
    syms = [at.GetSymbol() for at in m.GetAtoms()] + ["Cl"]
    X = np.vstack([X, [0, 0, -r]])
    return syms, X, c


def constrained(syms, X, c, r, label):
    mol = gto.M(atom=list(zip(syms, X)), basis=BASIS, charge=-1, unit="Ang", verbose=0)
    n = len(syms)
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
        f.write(f"$set\ndistance {c + 1} 1 {r:.4f}\ndistance {c + 1} {n} {r:.4f}\n")
        cf = f.name
    mol_eq = optimize(rks(mol), constraints=cf, maxsteps=150)
    mf = rks(mol_eq); e = mf.kernel(); assert mf.converged, label
    return float(e), mol_eq.atom_coords(unit="Ang")


def run(key):
    path = os.path.join(OUT, key + "_ts.json")
    if os.path.exists(path): print("skip", key, flush=True); return
    t0 = time.time()
    smi, r0 = SUBS[key]
    syms, X, c = guess(smi, r0)
    pts = {}
    for r in (r0 - 0.08, r0, r0 + 0.08):
        e, X1 = constrained(syms, X, c, r, key); pts[round(r, 4)] = (e, X1); X = X1
        print(key, "r", round(r, 3), e, round(time.time() - t0), "s", flush=True)
    rs = sorted(pts); es = [pts[r][0] for r in rs]
    A = np.polyfit(rs, es, 2); rmin = float(-A[1] / (2 * A[0]))
    rmin = min(max(rmin, rs[0] - 0.08), rs[-1] + 0.08)
    near = min(rs, key=lambda r: abs(r - rmin))
    e, X1 = constrained(syms, pts[near][1], c, rmin, key)
    mol = gto.M(atom=list(zip(syms, X1)), basis=BASIS, charge=-1, unit="Ang", verbose=0)
    mw = rks(mol).PCM(); mw.with_solvent.eps = 78.3553; ew = mw.kernel(); assert mw.converged
    res = {"key": key, "smiles": smi, "center": c, "cl_in": 0, "cl_out": len(syms) - 1, "r_ts": round(rmin, 4),
           "scan": [[r, pts[r][0]] for r in rs], "energy_hartree": e, "energy_water_hartree": float(ew),
           "atoms": [{"el": s, "xyz": [round(float(v), 4) for v in x]} for s, x in zip(syms, X1)],
           "method": "B3LYP/6-31+G* (density fitting), gas-phase geometry with both C-Cl held equal; water by IEF-PCM single point",
           "seconds": round(time.time() - t0)}
    os.makedirs(OUT, exist_ok=True); json.dump(res, open(path, "w"))
    print(key, "TS r", round(rmin, 3), e, ew, res["seconds"], "s", flush=True)


def refine(key, step=0.08, max_extra=6):
    """If the lowest scan point is at the edge of the scan, keep stepping outward until the minimum along the
    symmetric stretch is bracketed (a lower point with a higher one on each side), then refit and reoptimize."""
    path = os.path.join(OUT, key + "_ts.json"); d = json.load(open(path))
    pts = {round(r, 4): e for r, e in d["scan"]}
    syms = [a["el"] for a in d["atoms"]]; X = np.array([a["xyz"] for a in d["atoms"]]); c = d["center"]
    t0 = time.time(); extra = 0
    while extra < max_extra:
        rs = sorted(pts); i = min(range(len(rs)), key=lambda j: pts[rs[j]])
        if 0 < i < len(rs) - 1: break
        r = rs[-1] + step if i == len(rs) - 1 else rs[0] - step
        e, X = constrained(syms, X, c, r, key); pts[round(r, 4)] = e; extra += 1
        print(key, "extra r", round(r, 3), e, round(time.time() - t0), "s", flush=True)
    rs = sorted(pts); i = min(range(len(rs)), key=lambda j: pts[rs[j]])
    bracketed = 0 < i < len(rs) - 1
    if bracketed:
        three = rs[i - 1:i + 2]
        A = np.polyfit(three, [pts[r] for r in three], 2); rmin = float(-A[1] / (2 * A[0]))
    else:
        rmin = rs[i]
    e, X1 = constrained(syms, X, c, rmin, key)
    mol = gto.M(atom=list(zip(syms, X1)), basis=BASIS, charge=-1, unit="Ang", verbose=0)
    mw = rks(mol).PCM(); mw.with_solvent.eps = 78.3553; ew = mw.kernel(); assert mw.converged
    d.update({"r_ts": round(rmin, 4), "scan": [[r, pts[r]] for r in rs], "energy_hartree": e, "energy_water_hartree": float(ew),
              "atoms": [{"el": s_, "xyz": [round(float(v), 4) for v in x]} for s_, x in zip(syms, X1)], "bracketed": bracketed,
              "seconds": d["seconds"] + round(time.time() - t0)})
    for k_ in ("verts", "faces", "esp"): d.pop(k_, None)
    json.dump(d, open(path, "w")); print(key, "refined r", round(rmin, 3), "bracketed", bracketed, e, ew, flush=True)


def surface(key):
    """Electrostatic potential on the density surface of a finished transition state (as tools/qcspecies.py does)."""
    path = os.path.join(OUT, key + "_ts.json"); d = json.load(open(path))
    if "verts" in d: print("skip surface", key, flush=True); return
    sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "tools"))
    import qcspecies as Q
    from skimage import measure
    sym = [a["el"] for a in d["atoms"]]; X = np.array([a["xyz"] for a in d["atoms"]])
    mol = gto.M(atom=list(zip(sym, X)), basis=BASIS, charge=-1, unit="Ang", verbose=0)
    mf = rks(mol); mf.kernel(); dm = mf.make_rdm1()
    lo_, hi_ = X.min(0) - Q.PAD, X.max(0) + Q.PAD
    n = [int(np.ceil((hi_[i] - lo_[i]) / Q.STEP)) + 1 for i in range(3)]
    ax = [lo_[i] + Q.STEP * np.arange(n[i]) for i in range(3)]
    G = np.stack(np.meshgrid(*ax, indexing="ij"), -1).reshape(-1, 3) / Q.BOHR
    rho = np.zeros(len(G))
    for i0 in range(0, len(G), 30000):
        ao = mol.eval_gto("GTOval", G[i0:i0 + 30000]); rho[i0:i0 + 30000] = np.einsum("gi,ij,gj->g", ao, dm, ao, optimize=True)
    v, f, _n, _ = measure.marching_cubes(rho.reshape(n), level=Q.ISO, spacing=(Q.STEP,) * 3)
    v = v + lo_; esp = Q.esp_at(mol, dm, v / Q.BOHR)
    d["iao_charges"] = [round(float(x), 3) for x in Q.iao_charges(mol, mf)]
    d.update({"verts": Q.b64(v.astype(np.float32)), "faces": Q.b64(f.astype(np.uint32)), "esp": Q.b64(esp.astype(np.float32)),
              "esp_min_au": float(esp.min()), "esp_max_au": float(esp.max())})
    json.dump(d, open(path, "w")); print("surface", key, flush=True)


if __name__ == "__main__":
    args = sys.argv[1:]
    if args and args[0] == "surf":
        for k in (args[1:] or list(SUBS)): surface(k)
    elif args and args[0] == "refine":
        for k in (args[1:] or list(SUBS)): refine(k)
    else:
        for k in (args or list(SUBS)): run(k)
