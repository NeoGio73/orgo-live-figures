"""Charge maps for the Chapter 25 figure: at each ORCA geometry, a PySCF B3LYP/6-31+G* single point (density
fitting), IAO charges and the electrostatic potential on the 0.002 e/bohr^3 density surface (as tools/qcspecies.py).
Run: SUGAR25_OUT=/path python3 surfaces.py key [key ...]"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "tools"))
import qcspecies as Q
from pyscf import gto, lib
from skimage import measure
lib.num_threads(int(os.environ.get("NTHREADS", "2")))
OUT = os.environ["SUGAR25_OUT"]
for k in sys.argv[1:]:
    p = os.path.join(OUT, k + ".json"); d = json.load(open(p))
    if "verts" in d: print("skip", k, flush=True); continue
    sym = [a["el"] for a in d["atoms"]]; X = np.array([a["xyz"] for a in d["atoms"]])
    mol = gto.M(atom=list(zip(sym, X)), basis=Q.SP_BASIS, charge=0, unit="Ang", verbose=0)
    mf = Q.rks(mol); mf.kernel(); assert mf.converged, k; dm = mf.make_rdm1()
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
    d["pyscf_energy_hartree"] = float(mf.e_tot)
    d.update({"verts": Q.b64(v.astype(np.float32)), "faces": Q.b64(f.astype(np.uint32)), "esp": Q.b64(esp.astype(np.float32)),
              "esp_min_au": float(esp.min()), "esp_max_au": float(esp.max())})
    json.dump(d, open(p, "w")); print("surface", k, flush=True)
