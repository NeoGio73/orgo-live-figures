"""Stage A of the saddle-point fix (Dec 30, 2026).

The Z8 frequency check (ORCA 6.1.1, B3LYP/6-31G*) found imaginary frequencies for 43 distinct structures used in the
live figures. For each, displaced.json holds the record geometry and a copy pushed 0.12 A (largest atom) along the
imaginary mode(s). Here each displaced copy is re-optimized in PySCF at the records' own optimization level
(B3LYP/6-31G*, or 6-31+G* for Chapter 17's acid_data, density fitting, IEF-PCM water where the record was optimized in water) with tight geomeTRIC criteria,
and its energy compared with the record geometry's energy at the same level.
A clear drop means the record sat on a hill and should be replaced; no drop means the ORCA imaginary frequency came
from the small differences between the programs.
Run: SADDLE_OUT=dir python3 stageA.py   (resumable: finished jobs are skipped)
"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, ".."))
import qcspecies as Q
from pyscf import gto
from pyscf.geomopt.geometric_solver import optimize

OUT = os.environ.get("SADDLE_OUT", os.path.join(HERE, "stageA_out"))
os.makedirs(OUT, exist_ok=True)
CONV = {"convergence_energy": 1e-7, "convergence_grms": 1.5e-5, "convergence_gmax": 4.5e-5,
        "convergence_drms": 6e-5, "convergence_dmax": 1.8e-4}
HART = 2625.4996
jobs = [j for j in json.load(open(os.environ.get("DISPLACED", os.path.join(HERE, "displaced.json")))) if j["dup_of"] is None]
only = sys.argv[1:]
for j in jobs:
    if only and j["job"] not in only: continue
    p = os.path.join(OUT, j["job"] + ".json")
    if os.path.exists(p): continue
    rec = json.load(open(os.path.join(os.environ["CACHE"], j["src"])))
    t0 = time.time()
    basis = "6-31+g*" if j["src"].startswith("acid_data/") else Q.OPT_BASIS   # Chapter 17 optimized at 6-31+G*
    def mf_for(xyz):
        mol = gto.M(atom=list(zip(j["sym"], xyz)), basis=basis, charge=rec["charge"], unit="Ang", verbose=0)
        return Q.water(Q.rks(mol)) if j["water"] else Q.rks(mol)
    m_old = mf_for(j["xyz"]); e_old = m_old.kernel(); assert m_old.converged
    m0 = mf_for(j["xyz_disp"])
    mol_eq = optimize(m0, maxsteps=300, conv_params=CONV)
    xyz = mol_eq.atom_coords(unit="Ang")
    m_new = mf_for(xyz); e_new = m_new.kernel(); assert m_new.converged
    X0 = np.array(j["xyz"]); X0 -= X0.mean(0); X1 = xyz - xyz.mean(0)
    H, _, Vt = np.linalg.svd(X1.T @ X0); R = H @ Vt
    if np.linalg.det(R) < 0: H[:, -1] *= -1; R = H @ Vt
    rmsd = float(np.sqrt(((X1 @ R - X0) ** 2).sum(1).mean()))
    res = {"job": j["job"], "water": j["water"], "basis": basis, "e_old": e_old, "e_new": e_new, "dE_kJ": (e_new - e_old) * HART,
           "rmsd_A": rmsd, "sym": j["sym"], "xyz_new": xyz.round(5).tolist(), "imag_orca": j["imag"], "seconds": round(time.time() - t0)}
    json.dump(res, open(p, "w"))
    print(f"{j['job']:26s} dE {res['dE_kJ']:+8.3f} kJ/mol  rmsd {rmsd:.3f} A  {res['seconds']} s", flush=True)
