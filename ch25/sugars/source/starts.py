"""Lowest-energy MMFF conformer of each Chapter 25 molecule in the wanted ring form (RDKit, 150 conformers, seed 25)."""
import json, os, numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from species25 import SP

def ring_data(m, X, ring):
    P = X[list(ring)]; c = P.mean(0); _, v = np.linalg.eigh((P - c).T @ (P - c)); nrm = v[:, 0]
    n = len(ring); tors = []
    for k in range(n):
        a, b, cc, d = [X[ring[(k + j) % n]] for j in range(4)]
        b0, b1, b2 = a - b, cc - b, d - cc; b1n = b1 / np.linalg.norm(b1); vv = b0 - (b0 @ b1n) * b1n; ww = b2 - (b2 @ b1n) * b1n
        tors.append(np.degrees(np.arctan2(np.cross(b1n, vv) @ ww, vv @ ww)))
    chair = n == 6 and all(40 < abs(t) < 75 for t in tors) and all(np.sign(tors[k]) != np.sign(tors[(k + 1) % n]) for k in range(n))
    return nrm, chair

def subs(m, X, ring, nrm):
    """axial/equatorial for each exocyclic heavy atom on the ring: {(ring atom, sub atom): 'ax'|'eq'}"""
    out = {}
    for a in ring:
        for nb in m.GetAtomWithIdx(a).GetNeighbors():
            j = nb.GetIdx()
            if j in ring or nb.GetSymbol() == "H": continue
            u = X[j] - X[a]; u /= np.linalg.norm(u); out[(a, j)] = "ax" if abs(u @ nrm) > 0.75 else "eq"
    return out

def accept(key, m, X):
    want = SP[key][2]
    rings = [r for r in m.GetRingInfo().AtomRings()]
    if want == "any": return True, {}
    info = {}
    for r in rings:
        if len(r) != 6: continue
        nrm, chair = ring_data(m, X, r)
        if not chair: return False, {}
        sd = subs(m, X, r, nrm); info[r] = sd
        ringO = [a for a in r if m.GetAtomWithIdx(a).GetSymbol() == "O"]
        if want in ("4C1", "1C4") and ringO:
            # C5: ring carbon next to the ring O that carries an exocyclic carbon (CH2OH); 4C1 puts it equatorial
            c5 = [(a, j) for (a, j) in sd if m.GetAtomWithIdx(j).GetSymbol() == "C"
                  and any(n.GetIdx() in ringO for n in m.GetAtomWithIdx(a).GetNeighbors())
                  and len([n for n in m.GetAtomWithIdx(j).GetNeighbors() if n.GetSymbol() == "O"]) == 1
                  and m.GetAtomWithIdx(j).GetTotalNumHs(includeNeighbors=True) == 2]
            if not c5: raise RuntimeError("no C5 found for " + key)  # e.g. the fructofuranose ring of sucrose is 5-membered and skipped above
            if sd[c5[0]] != ("eq" if want == "4C1" else "ax"): return False, {}
        if want in ("ax", "eq"):
            ome = [(a, j) for (a, j) in sd if m.GetAtomWithIdx(j).GetSymbol() == "O" and j not in r]
            if sd[ome[0]] != want: return False, {}
    return True, info

if __name__ == "__main__":
    res = {}
    for key, (smi, name, want) in SP.items():
        m = Chem.AddHs(Chem.MolFromSmiles(smi))
        cids = list(AllChem.EmbedMultipleConfs(m, 150, randomSeed=25))
        en = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=5000)
        best = None; nok = 0
        for cid, (conv, e) in zip(cids, en):
            X = m.GetConformer(cid).GetPositions()
            ok, info = accept(key, m, X)
            if ok:
                nok += 1
                if best is None or e < best[0]: best = (e, cid, info)
        e, cid, info = best
        X = m.GetConformer(cid).GetPositions()
        res[key] = {"smiles": smi, "name": name, "want": want, "mmff_kcal": round(e, 2), "n_accepted": nok,
                    "atoms": [{"el": a.GetSymbol(), "xyz": [round(float(v), 5) for v in X[a.GetIdx()]]} for a in m.GetAtoms()],
                    "subs": {f"{a}-{j}": v for r, sd in info.items() for (a, j), v in sd.items()}}
        print(key, want, "accepted", nok, "of", len(cids), "MMFF", round(e, 2), "kcal/mol", res[key]["subs"], flush=True)
    json.dump(res, open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "orca", "starts.json"), "w"), indent=0)
