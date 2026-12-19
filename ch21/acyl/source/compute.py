"""Carboxylic acid derivatives, computed (Sections 21.2 and 21.10).

1. Each molecule of species21.py through tools/qcspecies.py (B3LYP/6-31G* geometry,
   B3LYP/6-31+G* energies in gas and water, IAO charges, potential surface).
2. For the IR set, the B3LYP/6-31G* harmonic frequencies at that geometry (analytic
   Hessian, density fitting); the C=O stretching modes are picked out by how much
   each mode stretches a C=O bond. Written to OUT/<key>_freq.json.
Run: ACYL21_OUT=dir python3 compute.py [keys]
"""
import json, os, sys, time
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "..", "..", "..", "tools"))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np
import qcspecies as Q
from pyscf import gto, lib
from pyscf.hessian import thermo
from rdkit import Chem
from species21 import SPECIES


def carbonyls(smi):
    m = Chem.MolFromSmiles(smi)
    return [tuple(t) for t in m.GetSubstructMatches(Chem.MolFromSmarts("[CX3]=[OX1]"))]


def freq(key, smi, res, out):
    path = os.path.join(out, key + "_freq.json")
    if os.path.exists(path): print("skip freq", key, flush=True); return
    t0 = time.time()
    atoms = [(a["el"], a["xyz"]) for a in res["atoms"]]
    mol = gto.M(atom=atoms, basis=Q.OPT_BASIS, charge=res["charge"], unit="Ang", verbose=0)
    mf = Q.rks(mol); mf.conv_tol = 1e-10; mf.kernel(); assert mf.converged
    grad = float(np.abs(mf.nuc_grad_method().kernel()).max())
    h = mf.Hessian().kernel()
    ha = thermo.harmonic_analysis(mol, h)
    f = np.asarray(ha["freq_wavenumber"]); modes = np.asarray(ha["norm_mode"])
    xyz = mol.atom_coords()
    co = []
    for c, o in carbonyls(smi):
        u = xyz[o] - xyz[c]; u /= np.linalg.norm(u)
        for i in range(len(f)):
            if np.iscomplexobj(f) and abs(f[i].imag) > 1e-6: continue
            d = modes[i]
            ch = abs(np.dot(d[o] - d[c], u)) / np.sqrt((d ** 2).sum())
            co.append((float(ch), float(np.real(f[i])), i, c, o))
    best = {}
    for ch, fr, i, c, o in sorted(co, reverse=True):
        if 1500 < fr < 2100 and i not in best: best[i] = (fr, ch)
    picks = sorted(best.items(), key=lambda kv: -kv[1][1])[:len(carbonyls(smi))]
    r = {"key": key, "method": "B3LYP/6-31G* harmonic frequencies (analytic Hessian, density fitting) at the B3LYP/6-31G* geometry",
         "max_gradient_au": grad, "n_imaginary": int(np.sum(np.iscomplex(f) & (np.abs(np.imag(f)) > 1e-6))) if np.iscomplexobj(f) else 0,
         "co_modes": sorted([{"freq_cm1": round(fr, 1), "co_character": round(ch, 3)} for i, (fr, ch) in picks], key=lambda m: -m["freq_cm1"]),
         "all_real_freq_cm1": [round(float(np.real(x)), 1) for x in f], "seconds": round(time.time() - t0)}
    json.dump(r, open(path, "w"))
    print("freq", key, [m["freq_cm1"] for m in r["co_modes"]], r["seconds"], "s", flush=True)


if __name__ == "__main__":
    lib.num_threads(int(os.environ.get("NTHREADS", "2")))
    out = os.environ.get("ACYL21_OUT", "acyl21_data")
    for k in sys.argv[1:] or list(SPECIES):
        smi, name, surf, ow, fq = SPECIES[k]
        res = Q.run(k, smi, out, opt_water=ow, surface=surf, extra={"name": name})
        if fq: freq(k, smi, res, out)
