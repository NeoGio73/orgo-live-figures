"""Frontier orbitals for the Chapter 23 figure: energy of the HOMO (donors: the enamine, ethenol, propene)
or the LUMO (the Michael acceptor 3-buten-2-one), and that orbital's share on each heavy atom (squared
projection onto the IAOs, as in Chapter 22's homo.py). B3LYP/6-31+G* at the compute.py geometries.
Writes COND23_OUT/orbitals23.txt (JSON; not .json, so the molecule loader skips it).
Run: COND23_OUT=dir python3 orbitals.py"""
import json, os
import numpy as np
from pyscf import gto, dft, lo
D = os.environ.get("COND23_OUT", "cond23_data")
JOBS = {"enamine": "homo", "MeCHO_enol": "homo", "propene": "homo", "MVK": "lumo"}
out = {}
for k, which in JOBS.items():
    d = json.load(open(os.path.join(D, k + ".json")))
    mol = gto.M(atom=[(a["el"], a["xyz"]) for a in d["atoms"]], basis="6-31+g*", unit="Ang", verbose=0)
    mf = dft.RKS(mol).density_fit(auxbasis="def2-universal-jkfit"); mf.xc = "b3lyp"; mf.kernel()
    occ = np.where(mf.mo_occ > 0)[0]; h = int(occ[-1]); i = h if which == "homo" else h + 1
    # IAOs span the occupied space; for the LUMO, use IAOs built from the valence space of the occupied
    # orbitals plus the LUMO, so its share is measured in a minimal valence basis too
    S = mf.get_ovlp()
    space = mf.mo_coeff[:, mf.mo_occ > 0] if which == "homo" else mf.mo_coeff[:, : h + 2]
    c = lo.vec_lowdin(lo.iao.iao(mol, space), S)
    pop = (c.T @ S @ mf.mo_coeff[:, i]) ** 2
    share = {}
    for j, (ia, *_r) in enumerate(lo.iao.reference_mol(mol).ao_labels(fmt=False)): share[ia] = share.get(ia, 0.0) + float(pop[j])
    tot = sum(share.values())
    out[k] = {"orbital": which, "energy_eV": float(mf.mo_energy[i] * 27.211386), "captured": round(tot, 3),
              "share": {str(a): round(v / tot, 4) for a, v in share.items()}}
json.dump(out, open(os.path.join(D, "orbitals23.txt"), "w"), indent=1)
print(json.dumps({k: (v["orbital"], round(v["energy_eV"], 2), v["captured"], {a: s for a, s in v["share"].items() if s > 0.03}) for k, v in out.items()}))
