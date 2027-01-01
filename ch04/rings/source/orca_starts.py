"""Starting geometries for the Chapter 4 ORCA jobs (axial/equatorial and ring strain), written to orca/starts.json.
Axial: compute.candidates() (100 ETKDG conformers, MMFF94, chair filter, classified), the 3 lowest of each class re-ranked
by GFN2-xTB optimization; the lowest kept, with its MMFF94 energy. Strain: (CH2)n rings 3-8 from 60 MMFF94 conformers,
the 4 lowest re-ranked by GFN2-xTB; hexane, heptane, octane all-anti (compute.chain), xTB-optimized.
Run (needs xtb): RING4_OUT=dir python3 orca_starts.py
"""
import json, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import compute as C
from rdkit import Chem
from rdkit.Chem import AllChem

work = os.path.join(C.OUT, "xtb_tmp"); os.makedirs(work, exist_ok=True)
S = {}
def put(key, name, sym, X, extra=None):
    S[key] = {"name": name, "atoms": [{"el": s, "xyz": [round(float(v), 6) for v in x]} for s, x in zip(sym, X)], **(extra or {})}

def family(key, name, smi, cls, kinds):
    sym, cands, m = C.candidates(smi, cls)
    assert all(k in cands for k in kinds), (key, list(cands))
    for k in kinds:
        ranked = sorted([(C.xtb_energy(sym, X, work), mm) for mm, X in cands[k]], key=lambda t: t[0][0])
        (e_x, X), _ = ranked[0]
        conf = m.GetConformer(); [conf.SetAtomPosition(i, X[i].tolist()) for i in range(len(sym))]
        after = cls(m, conf) if C.all_chairs(m, conf) else "not a chair"
        put(f"{key}_{k.replace(',', '')}", f"{name}, {k}", sym, X, {"family": key, "form": k, "smiles": smi, "mmff_kJ": float(min(mm for mm, _ in cands[k])),
                                                            "xtb_hartree": float(e_x), "kind_after_xtb": after})
        print(key, k, after, round(e_x, 6), flush=True)

NAMES = {"Me": "methylcyclohexane", "Et": "ethylcyclohexane", "iPr": "isopropylcyclohexane", "tBu": "tert-butylcyclohexane", "Ph": "phenylcyclohexane",
         "F": "fluorocyclohexane", "Cl": "chlorocyclohexane", "Br": "bromocyclohexane", "OH": "cyclohexanol", "CN": "cyclohexanecarbonitrile", "CO2H": "cyclohexanecarboxylic acid"}
for nm, sub in C.SUBS.items():
    family(nm, NAMES[nm], "C1CCC(CC1)" + sub, lambda m, c: C.kind_of(m, c, 3, 6), ["eq", "ax"])
def two(ci1, xi1, ci2, xi2, want_cis):
    def cls(m, c):
        if (C.face_of(m, c, ci1, xi1) == C.face_of(m, c, ci2, xi2)) != want_cis: return None
        return C.kind_of(m, c, ci1, xi1) + "," + C.kind_of(m, c, ci2, xi2)
    return cls
family("trans12", "trans-1,2-dimethylcyclohexane", "C[C@@H]1CCCC[C@H]1C", two(1, 0, 6, 7, False), ["eq,eq", "ax,ax"])
family("cis12", "cis-1,2-dimethylcyclohexane", "C[C@@H]1CCCC[C@@H]1C", two(1, 0, 6, 7, True), ["ax,eq", "eq,ax"])
family("tBuCl", "cis-1-tert-butyl-4-chlorocyclohexane", "CC(C)(C)C1CCC(Cl)CC1", two(4, 1, 7, 8, True), ["eq,ax", "ax,eq"])
def dec(want_cis):
    def cls(m, c):
        ring, P, nrm = C.ring_info(m, c)
        h = [[n.GetIdx() for n in m.GetAtomWithIdx(b).GetNeighbors() if n.GetSymbol() == "H"][0] for b in (3, 8)]
        return "chairs" if (((P[h[0]] - P[3]) @ nrm > 0) == ((P[h[1]] - P[8]) @ nrm > 0)) == want_cis else None
    return cls
family("transdecalin", "trans-decalin", "C1CC[C@@H]2CCCC[C@H]2C1", dec(False), ["chairs"])
family("cisdecalin", "cis-decalin", "C1CC[C@@H]2CCCC[C@@H]2C1", dec(True), ["chairs"])

RN = {3: "cyclopropane", 4: "cyclobutane", 5: "cyclopentane", 6: "cyclohexane", 7: "cycloheptane", 8: "cyclooctane"}
for n, nm in RN.items():
    m = Chem.AddHs(Chem.MolFromSmiles("C1" + "C" * (n - 1) + "1")); cids = list(AllChem.EmbedMultipleConfs(m, 60, randomSeed=7))
    res = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=2000); sym = [a.GetSymbol() for a in m.GetAtoms()]
    low = sorted(zip([e for _, e in res], cids))[:4]
    best = min((C.xtb_energy(sym, np.array(m.GetConformer(c).GetPositions()), work) for _, c in low), key=lambda t: t[0])
    put(f"ring{n}", nm, sym, best[1], {"n": n}); print("ring", n, round(best[0], 6), flush=True)
for n, nm in ((6, "hexane"), (7, "heptane"), (8, "octane")):
    sym, X = C.chain(n); e, X = C.xtb_energy(sym, X, work); put(nm, f"{nm} (all anti)", sym, X, {"n": -n}); print(nm, round(e, 6), flush=True)

os.makedirs(os.path.join(HERE, "orca"), exist_ok=True)
json.dump(S, open(os.path.join(HERE, "orca", "starts.json"), "w"), indent=0)
print(len(S), "starts")
