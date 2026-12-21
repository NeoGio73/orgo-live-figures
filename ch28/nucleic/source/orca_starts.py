"""Starting geometries for the Chapter 28 ORCA jobs (run on Omen; see orca/README.txt).

  * G.C and A.T pairs: the bases and C1' of G4.C21 and A5.T20 from 1BNA, C1' made a methyl group,
    hydrogens added by RDKit, then the pair optimized with GFN2-xTB (gas). Each base's start is its
    half of that pair.
  * Trityl and DMT cations and alcohols: lowest of 12 MMFF conformers, each re-optimized with GFN2-xTB
    (gas), keeping the lowest.
Writes orca/starts.json. Run: python3 orca_starts.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import compute as C
from rdkit import Chem
from rdkit.Chem import AllChem

def atoms(sym, xyz): return [{"el": s, "xyz": [round(float(v), 6) for v in c]} for s, c in zip(sym, xyz)]
out, rows = {}, C.cif_atoms()
NAME = {"DG": "9-methylguanine", "DC": "1-methylcytosine", "DA": "9-methyladenine", "DT": "1-methylthymine"}
for key, ((c1, n1), (c2, n2)) in C.PAIRS.items():
    nm1, m1, names1 = C.base_from_cif(rows, c1, n1); nm2, m2, names2 = C.base_from_cif(rows, c2, n2)
    sym = [a.GetSymbol() for a in m1.GetAtoms()] + [a.GetSymbol() for a in m2.GetAtoms()]; nA = m1.GetNumAtoms()
    x0 = np.vstack([m1.GetConformer().GetPositions(), m2.GetConformer().GetPositions()])
    xx, ex = C.xtb(sym, x0, key)
    out[key + "_pair"] = {"name": f"{NAME[nm1]} · {NAME[nm2]} (Watson-Crick pair from 1BNA {c1}{n1}/{c2}{n2})", "charge": 0, "n_first": nA,
                          "names": names1 + names2, "atoms": atoms(sym, xx), "xtb_hartree": ex}
    out[nm1[1]] = {"name": NAME[nm1], "charge": 0, "atoms": atoms(sym[:nA], xx[:nA]), "from": key + "_pair"}
    out[nm2[1]] = {"name": NAME[nm2], "charge": 0, "atoms": atoms(sym[nA:], xx[nA:]), "from": key + "_pair"}
    print(key, ex, flush=True)
for key, (smi, name) in C.TRITYL.items():
    m = Chem.AddHs(Chem.MolFromSmiles(smi)); cids = list(AllChem.EmbedMultipleConfs(m, 12, randomSeed=11))
    AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=2000) if AllChem.MMFFHasAllMoleculeParams(m) else AllChem.UFFOptimizeMoleculeConfs(m, maxIters=2000)
    sym = [a.GetSymbol() for a in m.GetAtoms()]; q = Chem.GetFormalCharge(m); best = None
    for i, cid in enumerate(cids):
        x, e = C.xtb(sym, np.array(m.GetConformer(cid).GetPositions()), f"{key}{i}", q)
        if best is None or e < best[1]: best = (x, e)
    out[key] = {"name": name, "smiles": smi, "charge": q, "atoms": atoms(sym, best[0]), "xtb_hartree": best[1]}
    print(key, best[1], flush=True)
os.makedirs(os.path.join(HERE, "orca"), exist_ok=True)
json.dump(out, open(os.path.join(HERE, "orca", "starts.json"), "w"), indent=0)
print("wrote", list(out))
