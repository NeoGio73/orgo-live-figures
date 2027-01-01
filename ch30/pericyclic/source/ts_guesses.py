"""Starting geometries for the Chapter 30 ORCA jobs (see make_orca.py), all from GFN2-xTB (gas phase).

Transition-state guesses (constrained xTB optimizations; ORCA then finds the true saddle point):
  * cope_chair, cope_boat: two allyl fragments, C3H5, stacked 2.0 A apart, the second turned 180 degrees
    (chair, C2h) or not (boat, C2v); then optimized with both C1...C6 and C3...C4 held at 2.0 A.
  * claisen: the chair guess with one terminal CH2 of the lower fragment replaced by O (allyl vinyl ether
    -> 4-pentenal), forming C...C held at 2.25 A and breaking O...C at 2.05 A.
  * cb_conrot, dmcb_conrot: cyclobutene and cis-3,4-dimethylcyclobutene stretched along C3-C4 in steps to
    2.15 A with the H-C3-C4-H (or CH3-C3-C4-CH3) dihedral held at 50 degrees, which forces the conrotatory
    twist; then optimized with only the distance held.
Minima: lowest of 12 MMFF conformers, each re-optimized with xTB (gas), keeping the lowest.
Writes orca/starts.json. Run: python3 ts_guesses.py
"""
import json, os, subprocess, sys, tempfile
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
HERE = os.path.dirname(os.path.abspath(__file__))

def xtb(sym, xyz, tag, charge=0, constrain=()):
    d = tempfile.mkdtemp(prefix=tag)
    with open(os.path.join(d, "in.xyz"), "w") as f:
        f.write(f"{len(sym)}\n{tag}\n" + "".join(f"{s} {x:.6f} {y:.6f} {z:.6f}\n" for s, (x, y, z) in zip(sym, xyz)))
    args = ["xtb", "in.xyz", "--gfn", "2", "--opt", "tight", "--chrg", str(charge)]
    if constrain:
        open(os.path.join(d, "x.inp"), "w").write("$constrain\n  force constant=5.0\n" + "".join(f"  {c}\n" for c in constrain) + "$end\n")
        args += ["--input", "x.inp"]
    r = subprocess.run(args, cwd=d, capture_output=True, text=True, env={**os.environ, "OMP_NUM_THREADS": "2"})
    lines = open(os.path.join(d, "xtbopt.xyz")).read().splitlines()[2:]
    e = [float(l.split()[3]) for l in r.stdout.splitlines() if "TOTAL ENERGY" in l][-1]
    return np.array([[float(v) for v in l.split()[1:4]] for l in lines if l.strip()]), e

def lowest(smi, tag):
    m = Chem.AddHs(Chem.MolFromSmiles(smi)); cids = list(AllChem.EmbedMultipleConfs(m, 12, randomSeed=5)); AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=2000)
    sym = [a.GetSymbol() for a in m.GetAtoms()]; best = None
    for i, cid in enumerate(cids):
        x, e = xtb(sym, np.array(m.GetConformer(cid).GetPositions()), f"{tag}{i}")
        if best is None or e < best[1]: best = (x, e)
    return sym, best[0], best[1]

def rec(name, sym, xyz, e, **kw): return {"name": name, "charge": 0, "atoms": [{"el": s, "xyz": [round(float(v), 6) for v in c]} for s, c in zip(sym, xyz)], "xtb_hartree": e, **kw}

def allyl(z, flip):
    """allyl C3H5 in a plane z = const; central C at +y (or -y if flip); terminal C at x = +-1.25"""
    s = -1.0 if flip else 1.0
    C = [(-1.25, 0.0, z), (0.0, 0.70 * s, z), (1.25, 0.0, z)]
    H = [(-2.15, 0.60 * s, z), (-1.30, -1.08 * s, z), (0.0, 1.78 * s, z), (2.15, 0.60 * s, z), (1.30, -1.08 * s, z)]
    return ["C"] * 3 + ["H"] * 5, np.array(C + H)

out = {}
# ---- Cope: atoms 0-2 = C1 C2 C3 of the upper fragment (z = +1), 8-10 = C6 C5 C4 of the lower (z = -1); forming/breaking: 0...8, 2...10
for key, flip in (("cope_chair", True), ("cope_boat", False)):
    s1, x1 = allyl(1.0, False); s2, x2 = allyl(-1.0, flip)
    sym, xyz = s1 + s2, np.vstack([x1, x2])
    x, e = xtb(sym, xyz, key, constrain=("distance: 1, 9, 2.0", "distance: 3, 11, 2.0"))
    out[key] = rec(f"Cope transition-state guess ({key.split('_')[1]})", sym, x, e, ts=True, bonds_partial=[[0, 8], [2, 10]])
    print(key, e, flush=True)
# ---- Claisen: lower fragment's C at index 10 becomes O (and loses its two H, indices 14 and 15)
s1, x1 = allyl(1.0, False); s2, x2 = allyl(-1.0, True)
sym, xyz = s1 + s2, np.vstack([x1, x2])
sym[10] = "O"; keep = [i for i in range(len(sym)) if i not in (14, 15)]
sym = [sym[i] for i in keep]; xyz = xyz[keep]
x, e = xtb(sym, xyz, "claisen", constrain=("distance: 1, 9, 2.25", "distance: 3, 11, 2.05"))
out["claisen"] = rec("Claisen transition-state guess (chair), allyl vinyl ether -> 4-pentenal", sym, x, e, ts=True, bonds_partial=[[0, 8], [2, 10]])
print("claisen", e, flush=True)
# ---- conrotatory ring openings
for key, smi, name in (("cb_conrot", "C1=CCC1", "cyclobutene"), ("dmcb_conrot", "C[C@H]1C=C[C@H]1C", "cis-3,4-dimethylcyclobutene")):
    m = Chem.AddHs(Chem.MolFromSmiles(smi)); AllChem.EmbedMolecule(m, randomSeed=3); AllChem.MMFFOptimizeMolecule(m)
    sym = [a.GetSymbol() for a in m.GetAtoms()]; x = np.array(m.GetConformer().GetPositions())
    ring = [a.GetIdx() for a in m.GetAtoms() if a.IsInRing()]
    sp3 = [i for i in ring if m.GetAtomWithIdx(i).GetHybridization() == Chem.HybridizationType.SP3]
    a, b = sp3
    def sub(i):   # the substituent to twist: CH3 if present, otherwise the H on the face given by the first sp3 carbon's choice
        nb = [n.GetIdx() for n in m.GetAtomWithIdx(i).GetNeighbors() if n.GetIdx() not in ring]
        c = [n for n in nb if sym[n] == "C"]
        return c[0] if c else nb
    if key == "dmcb_conrot": sa, sb = sub(a), sub(b)
    else:
        ha, hb = sub(a), sub(b)
        nrm = np.cross(x[ring[1]] - x[ring[0]], x[ring[2]] - x[ring[0]])
        sa = max(ha, key=lambda h: (x[h] - x[a]) @ nrm); sb = max(hb, key=lambda h: (x[h] - x[b]) @ nrm)   # the two H on the same face (cis)
    cur = x
    for d_ in (1.75, 1.95, 2.15):
        cur, e = xtb(sym, cur, key, constrain=(f"distance: {a + 1}, {b + 1}, {d_}", f"dihedral: {sa + 1}, {a + 1}, {b + 1}, {sb + 1}, 50.0"))
    cur, e = xtb(sym, cur, key, constrain=(f"distance: {a + 1}, {b + 1}, 2.15",))
    out[key] = rec(f"conrotatory ring-opening transition-state guess, {name}", sym, cur, e, ts=True, bonds_partial=[[a, b]], cis_pair=[int(sa), int(sb)])
    print(key, e, float(np.linalg.norm(cur[a] - cur[b])), flush=True)
# ---- minima
for key, smi, name in (("hexadiene", "C=CCCC=C", "1,5-hexadiene"), ("cyclobutene", "C1=CCC1", "cyclobutene"), ("butadiene", "C=C/C=C/[H]", "1,3-butadiene (s-trans)"),
                       ("dmcb", "C[C@H]1C=C[C@H]1C", "cis-3,4-dimethylcyclobutene"), ("ez_hexadiene", "C/C=C/C=C\\C", "(2E,4Z)-2,4-hexadiene"),
                       ("ave", "C=COCC=C", "allyl vinyl ether"), ("pentenal", "C=CCCC=O", "4-pentenal")):
    sym, x, e = lowest(smi, key); out[key] = rec(name, sym, x, e, smiles=smi); print(key, e, flush=True)
os.makedirs(os.path.join(HERE, "orca"), exist_ok=True)
json.dump(out, open(os.path.join(HERE, "orca", "starts.json"), "w"), indent=0)
print("wrote", list(out))
