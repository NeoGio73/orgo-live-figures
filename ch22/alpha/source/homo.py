"""HOMO energy and the HOMO's share on each heavy atom (IAO projection) for ethenol and propene,
B3LYP/6-31+G* at the compute.py geometries. Writes ALPHA22_OUT/homo22.txt (JSON; not .json, so the molecule loader skips it). Run: ALPHA22_OUT=dir python3 homo.py"""
import json, os
import numpy as np
from pyscf import gto, dft, lo
D = os.environ.get("ALPHA22_OUT", "alpha22_data")
out = {}
for k in ["MeCHO_enol", "propene"]:
    d = json.load(open(os.path.join(D, k + ".json")))
    mol = gto.M(atom=[(a["el"], a["xyz"]) for a in d["atoms"]], basis="6-31+g*", unit="Ang", verbose=0)
    mf = dft.RKS(mol).density_fit(auxbasis="def2-universal-jkfit"); mf.xc = "b3lyp"; mf.kernel()
    h = int(np.where(mf.mo_occ > 0)[0][-1])
    S = mf.get_ovlp(); c = lo.vec_lowdin(lo.iao.iao(mol, mf.mo_coeff[:, mf.mo_occ > 0]), S)
    pop = (c.T @ S @ mf.mo_coeff[:, h]) ** 2
    share = {}
    for i, (ia, *_r) in enumerate(lo.iao.reference_mol(mol).ao_labels(fmt=False)): share[ia] = share.get(ia, 0.0) + float(pop[i])
    out[k] = {"homo_eV": float(mf.mo_energy[h] * 27.211386), "share": {str(i): round(v, 4) for i, v in share.items()}}
json.dump(out, open(os.path.join(D, "homo22.txt"), "w"), indent=1)
print(out)
