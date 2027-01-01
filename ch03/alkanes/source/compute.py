"""Functional groups, branching and conformations, computed (Chapter 3). All into ALK3_OUT/<key>.json.

  * Molecules (tools/qcspecies.py): B3LYP/6-31G* geometries, B3LYP/6-31+G* IAO charges and charge maps on the
    0.002 e/bohr^3 density surface (part mol): Table 3.1 examples and the pentane and octane isomers of Section 3.5.
  * Torsion scans (part scan): ethane H-C-C-H 0-60 deg, propane H-C1-C2-C3 0-60 deg, butane C1-C2-C3-C4 0-180 deg, each
    point a constrained B3LYP-D3(BJ)/6-31G* optimization (geomeTRIC), then single points at DF-MP2/cc-pVTZ (frozen core)
    and B3LYP-D3(BJ)/def2-TZVP.
  * Conformer charge maps (part conf): staggered and eclipsed ethane, anti, gauche and syn butane at their scan
    geometries, B3LYP/6-31+G* surfaces as in qcspecies.
Run: ALK3_OUT=dir python3 compute.py [parts: mol scan conf]
"""
import json, os, sys, time, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "tools"))
import qcspecies as Q
from pyscf import gto, dft, scf, lib
from pyscf.mp import dfmp2
from pyscf.geomopt.geometric_solver import optimize
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms
from skimage import measure

OUT = os.environ.get("ALK3_OUT", "alk3_data")
lib.num_threads(int(os.environ.get("NTHREADS", "2")))
HART = 2625.4996

MOLS = {  # Table 3.1 examples
    "ethylene": "C=C", "acetylene": "C#C", "benzene": "c1ccccc1", "chloromethane": "CCl", "methanol": "CO", "dimethylether": "COC",
    "methylamine": "CN", "acetonitrile": "CC#N", "methanethiol": "CS", "dimethylsulfide": "CSC", "dimethyldisulfide": "CSSC",
    "acetaldehyde": "CC=O", "acetone": "CC(C)=O", "acetic": "CC(=O)O", "methylacetate": "COC(C)=O", "thioester": "CSC(C)=O",
    "acetamide": "CC(N)=O", "acetylchloride": "CC(Cl)=O",
    # Section 3.5 branching
    "pentane": "CCCCC", "isopentane": "CCC(C)C", "neopentane": "CC(C)(C)C", "octane": "CCCCCCCC", "isooctane": "CC(C)CC(C)(C)C"}

SCANS = {"ethane": ("CC", (2, 0, 1, 5), list(range(0, 61, 10))),
         "propane": ("CCC", (3, 0, 1, 2), list(range(0, 61, 10))),
         "butane": ("CCCC", (0, 1, 2, 3), list(range(0, 181, 15)))}


def run_mols():
    for k, s in MOLS.items(): Q.run(k, s, OUT)


def ks(mol):
    mf = dft.RKS(mol).density_fit(); mf.xc = "b3lyp"; mf.disp = "d3bj"; mf.conv_tol = 1e-10; mf.grids.level = 4; return mf

def scan_point(smi, dih, ang, seed_xyz=None):
    m = Chem.AddHs(Chem.MolFromSmiles(smi)); AllChem.EmbedMolecule(m, randomSeed=7); AllChem.MMFFOptimizeMolecule(m)
    c = m.GetConformer()
    if seed_xyz is not None:
        for i, x in enumerate(seed_xyz): c.SetAtomPosition(i, x.tolist())
    rdMolTransforms.SetDihedralDeg(c, *dih, float(ang))
    sym = [a.GetSymbol() for a in m.GetAtoms()]; X = np.array([list(c.GetAtomPosition(i)) for i in range(m.GetNumAtoms())])
    mol = gto.M(atom=list(zip(sym, X)), basis="6-31g*", unit="Ang", verbose=0)
    with tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False) as f:
        f.write(f"$set\ndihedral {dih[0] + 1} {dih[1] + 1} {dih[2] + 1} {dih[3] + 1} {float(ang):.1f}\n"); cfile = f.name
    mol = optimize(ks(mol), constraints=cfile, maxsteps=200); os.unlink(cfile)
    X = mol.atom_coords(unit="Ang")
    e_opt = ks(mol).kernel()
    big = gto.M(atom=list(zip(sym, X)), basis="def2-tzvp", unit="Ang", verbose=0)
    mf = ks(big); e_dft = mf.kernel(); assert mf.converged
    mp = gto.M(atom=list(zip(sym, X)), basis="cc-pvtz", unit="Ang", verbose=0, max_memory=4000)
    hf = scf.RHF(mp).density_fit(); hf.conv_tol = 1e-10; e_hf = hf.kernel(); assert hf.converged
    pt = dfmp2.DFMP2(hf, frozen=sum(1 for s in sym if s == "C")); pt.kernel()
    v1, v2, v3 = X[dih[1]] - X[dih[0]], X[dih[2]] - X[dih[1]], X[dih[3]] - X[dih[2]]
    n1, n2 = np.cross(v1, v2), np.cross(v2, v3)
    real = np.degrees(np.arctan2(np.linalg.norm(v2) * v1 @ n2, n1 @ n2))
    return {"angle": float(ang), "angle_check": float(abs(real)), "e_opt_631gs": float(e_opt), "e_b3lyp_tz": float(e_dft), "e_mp2_tz": float(pt.e_tot),
            "atoms": [{"el": s, "xyz": [round(float(v), 5) for v in x]} for s, x in zip(sym, X)]}, X

def run_scans():
    for key, (smi, dih, angles) in SCANS.items():
        p = os.path.join(OUT, f"scan_{key}.json")
        d = json.load(open(p)) if os.path.exists(p) else {"key": f"scan_{key}", "smiles": smi, "dihedral_atoms": list(dih), "points": []}
        done = {pt["angle"] for pt in d["points"]}; prev = None
        for a in angles:
            if float(a) in done: continue
            t0 = time.time(); pt, prev = scan_point(smi, dih, a, prev); pt["seconds"] = round(time.time() - t0)
            d["points"].append(pt); d["points"].sort(key=lambda x: x["angle"]); json.dump(d, open(p, "w"))
            print(key, a, round(pt["angle_check"], 1), round(pt["e_mp2_tz"], 6), pt["seconds"], "s", flush=True)

CONF = {"ethane_staggered": ("ethane", 60), "ethane_eclipsed": ("ethane", 0), "butane_anti": ("butane", 180), "butane_gauche": ("butane", 60), "butane_syn": ("butane", 0)}
def run_conf():
    for key, (sc, ang) in CONF.items():
        p = os.path.join(OUT, key + ".json")
        if os.path.exists(p): continue
        t0 = time.time()
        pt = [x for x in json.load(open(os.path.join(OUT, f"scan_{sc}.json")))["points"] if x["angle"] == float(ang)][0]
        sym = [a["el"] for a in pt["atoms"]]; X0 = np.array([a["xyz"] for a in pt["atoms"]])
        X = Q.orient(X0, [i for i, s in enumerate(sym) if s != "H"])
        mol = gto.M(atom=list(zip(sym, X)), basis=Q.SP_BASIS, unit="Ang", verbose=0)
        mf = Q.rks(mol); e = mf.kernel(); assert mf.converged
        dm = mf.make_rdm1(); q = Q.iao_charges(mol, mf)
        lo_, hi_ = X.min(0) - Q.PAD, X.max(0) + Q.PAD
        n = [int(np.ceil((hi_[i] - lo_[i]) / Q.STEP)) + 1 for i in range(3)]
        ax = [lo_[i] + Q.STEP * np.arange(n[i]) for i in range(3)]
        G = np.stack(np.meshgrid(*ax, indexing="ij"), -1).reshape(-1, 3) / Q.BOHR
        rho = np.zeros(len(G))
        for i0 in range(0, len(G), 30000):
            ao = mol.eval_gto("GTOval", G[i0:i0 + 30000]); rho[i0:i0 + 30000] = np.einsum("gi,ij,gj->g", ao, dm, ao, optimize=True)
        v, f, _, _ = measure.marching_cubes(rho.reshape(n), level=Q.ISO, spacing=(Q.STEP,) * 3); v = v + lo_
        esp = Q.esp_at(mol, dm, v / Q.BOHR)
        bonds = [[i, j, round(float(np.linalg.norm(X[i] - X[j])), 4)] for i in range(len(sym)) for j in range(i + 1, len(sym)) if np.linalg.norm(X[i] - X[j]) < Q.bond_cut(sym[i], sym[j])]
        res = {"key": key, "charge": 0, "method": "constrained B3LYP-D3(BJ)/6-31G* scan geometry; B3LYP/6-31+G* charges and charge map", "scan": sc, "angle": ang,
               "atoms": [{"el": s, "xyz": [round(float(c), 4) for c in x]} for s, x in zip(sym, X)], "bonds": bonds, "iao_charges": [round(float(x), 3) for x in q],
               "energy_hartree": float(e), "verts": Q.b64(v.astype(np.float32)), "faces": Q.b64(f.astype(np.uint32)), "esp": Q.b64(esp.astype(np.float32)),
               "esp_min_au": float(esp.min()), "esp_max_au": float(esp.max()), "seconds": round(time.time() - t0)}
        json.dump(res, open(p, "w")); print(key, res["seconds"], "s", flush=True)


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    parts = sys.argv[1:] or ["mol", "scan", "conf"]
    if "mol" in parts: run_mols()
    if "scan" in parts: run_scans()
    if "conf" in parts: run_conf()
