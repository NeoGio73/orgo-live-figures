"""Lipids, computed (Sections 27.1, 27.2, 27.5 and 27.6).

Three kinds of calculation, all into LIPID27_OUT/<key>.json:
  * B3LYP (tools/qcspecies.py: B3LYP/6-31G* geometry, B3LYP/6-31+G* energies in gas and water, IAO charges,
    charge map where wanted) for the decalins, the IPP/DMAPP models and their carbocations, and the two
    soap/detergent anions. Long chains start from an all-anti geometry pre-optimized with GFN2-xTB, so
    the B3LYP optimization keeps the extended chain instead of starting from a folded MMFF conformer.
  * GFN2-xTB only (xtb 6.8, gas phase) for the four C18 fatty acids, built with every chain C-C bond anti
    (allylic bonds skew, 120 degrees) and then optimized without restraints.
  * Cholesterol and its 3-alpha epimer (epicholesterol): GFN2-xTB geometries (the epimer made from the
    cholesterol geometry by swapping the 3-OH and 3-H, so the side chain stays identical), then
    B3LYP/6-31G* single points in gas and water at those geometries.
Run: LIPID27_OUT=dir python3 compute.py [keys]
"""
import json, os, subprocess, sys, tempfile, time
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms as T
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "tools"))
import qcspecies as Q
from pyscf import gto, lib

OUT = os.environ.get("LIPID27_OUT", "lipid27_data")
STEROID_BASIS = "6-31g*"   # cholesterol single points: no diffuse functions (a neutral alcohol; 6-31+G* took too long here)
CHOL = "C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@@H](C4)O)C)C"
EPI = "C[C@H](CCCC(C)C)[C@H]1CC[C@@H]2[C@@]1(CC[C@H]3[C@H]2CC=C4[C@@]3(CC[C@H](C4)O)C)C"
# key -> (SMILES, name, surface, how): how = "dft" (qcspecies), "dft_chain" (xTB all-anti start, then qcspecies), "xtb_chain" (xTB only)
SPECIES = {
    "cisdec": ("C1CC[C@H]2CCCC[C@H]2C1", "cis-decalin", False, "dft"),
    "transdec": ("C1CC[C@@H]2CCCC[C@H]2C1", "trans-decalin", False, "dft"),
    "isoprenol": ("C=C(C)CCO", "3-methylbut-3-en-1-ol (IPP's carbon skeleton)", False, "dft"),
    "prenol": ("CC(C)=CCO", "3-methylbut-2-en-1-ol (DMAPP's carbon skeleton)", False, "dft"),
    "tert_cation": ("C[C+](C)CCO", "tertiary cation (IPP + H⁺)", True, "dft"),
    "prenyl_cation": ("CC(C)=C[CH2+]", "dimethylallyl (prenyl) cation", True, "dft"),
    "laurate": ("CCCCCCCCCCCC(=O)[O-]", "dodecanoate (laurate), a soap anion", True, "dft_chain"),
    "dbs": ("CCCCCCCCCCCCc1ccc(cc1)S(=O)(=O)[O-]", "4-dodecylbenzenesulfonate, a detergent anion", True, "sp_chain"),
    "stearic": ("CCCCCCCCCCCCCCCCCC(=O)O", "stearic acid", False, "xtb_chain"),
    "oleic": ("CCCCCCCC/C=C\\CCCCCCCC(=O)O", "oleic acid (cis)", False, "xtb_chain"),
    "elaidic": ("CCCCCCCC/C=C/CCCCCCCC(=O)O", "elaidic acid (trans)", False, "xtb_chain"),
    "linolenic": ("CC/C=C\\C/C=C\\C/C=C\\CCCCCCCC(=O)O", "linolenic acid (all cis)", False, "xtb_chain"),
    "chol": (CHOL, "cholesterol (3β-OH, equatorial)", False, "steroid"),
    "epichol": (EPI, "epicholesterol (3α-OH, axial)", False, "steroid"),
}

def xtb(sym, xyz, tag, charge=0):
    d = tempfile.mkdtemp(prefix=tag)
    with open(os.path.join(d, "in.xyz"), "w") as f:
        f.write(f"{len(sym)}\n{tag}\n" + "".join(f"{s} {x:.6f} {y:.6f} {z:.6f}\n" for s, (x, y, z) in zip(sym, xyz)))
    r = subprocess.run(["xtb", "in.xyz", "--gfn", "2", "--opt", "tight", "--chrg", str(charge)], cwd=d, capture_output=True, text=True,
                       env={**os.environ, "OMP_NUM_THREADS": os.environ.get("NTHREADS", "2")})
    lines = open(os.path.join(d, "xtbopt.xyz")).read().splitlines()[2:]
    e = [float(l.split()[3]) for l in r.stdout.splitlines() if "TOTAL ENERGY" in l][-1]
    return np.array([[float(v) for v in l.split()[1:4]] for l in lines if l.strip()]), e, "GEOMETRY OPTIMIZATION CONVERGED" in r.stdout

def all_anti(smi):
    """RDKit molecule with its longest carbon chain set all-anti (allylic C-C bonds skew, 120 degrees)."""
    m = Chem.AddHs(Chem.MolFromSmiles(smi)); AllChem.EmbedMolecule(m, randomSeed=5); AllChem.MMFFOptimizeMolecule(m, maxIters=500)
    heavy = Chem.RemoveHs(m)
    # longest path between heavy atoms (the chain): BFS from each end atom
    dm = Chem.GetDistanceMatrix(heavy); i, j = np.unravel_index(np.argmax(dm), dm.shape)
    path = list(Chem.GetShortestPath(heavy, int(i), int(j)))
    conf = m.GetConformer(); allyl = []
    for k in range(len(path) - 3):
        a, b, c, d = path[k:k + 4]
        bd = m.GetBondBetweenAtoms(b, c)
        if bd.GetBondType() != Chem.BondType.SINGLE or bd.IsInRing(): continue
        allylic = any(m.GetBondBetweenAtoms(x, y).GetBondType() == Chem.BondType.DOUBLE for x, y in ((a, b), (c, d)) if not m.GetBondBetweenAtoms(x, y).GetIsAromatic())
        if allylic: allyl.append((a, b, c, d)); continue
        try: T.SetDihedralDeg(conf, a, b, c, d, 180.0)
        except ValueError: pass
    # allylic C-C bonds are skew (+120 or -120 degrees): of every sign combination, keep the most extended chain
    best = None
    for code in range(2 ** len(allyl)):
        for n, q in enumerate(allyl): T.SetDihedralDeg(conf, *q, 120.0 if (code >> n) & 1 else -120.0)
        p = np.array(conf.GetPositions()); L = float(np.linalg.norm(p[path[0]] - p[path[-1]]))
        if best is None or L > best[0]: best = (L, p.copy())
    if best:
        for i, xyz in enumerate(best[1]): conf.SetAtomPosition(i, xyz.tolist())
    return m

def chain_start(smi, tag):
    m = all_anti(smi); sym = [a.GetSymbol() for a in m.GetAtoms()]
    xyz, e, conv = xtb(sym, np.array(m.GetConformer().GetPositions()), tag, Chem.GetFormalCharge(m))
    return m, sym, xyz, e, conv

def bonds_of(sym, xyz):
    out = []
    for i in range(len(sym)):
        for j in range(i + 1, len(sym)):
            r = np.linalg.norm(xyz[i] - xyz[j])
            if r < Q.bond_cut(sym[i], sym[j]): out.append([i, j, round(float(r), 4)])
    return out

def save(key, res):
    os.makedirs(OUT, exist_ok=True); json.dump(res, open(os.path.join(OUT, key + ".json"), "w"))

def run_xtb_chain(key, smi, name):
    t0 = time.time(); m, sym, xyz, e, conv = chain_start(smi, key)
    heavy = [i for i, s in enumerate(sym) if s != "H"]; x = Q.orient(xyz, heavy)
    save(key, {"key": key, "smiles": smi, "name": name, "charge": 0, "method": "GFN2-xTB geometry (gas phase), xtb 6.8, from an all-anti chain",
               "energy_xtb_hartree": e, "converged": conv, "atoms": [{"el": s, "xyz": [round(float(v), 4) for v in c]} for s, c in zip(sym, x)],
               "bonds": bonds_of(sym, x), "seconds": round(time.time() - t0)})
    print(key, conv, e, round(time.time() - t0), "s", flush=True)

def run_steroid(keys):
    t0 = time.time()
    m = Chem.AddHs(Chem.MolFromSmiles(CHOL)); cids = AllChem.EmbedMultipleConfs(m, 20, randomSeed=3)
    res = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=2000); best = min(range(len(cids)), key=lambda i: res[i][1])
    sym = [a.GetSymbol() for a in m.GetAtoms()]
    xyz_c, e_c, conv_c = xtb(sym, np.array(m.GetConformer(cids[best]).GetPositions()), "chol")
    o = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "O"][0]; c3 = [n.GetIdx() for n in m.GetAtomWithIdx(o).GetNeighbors() if n.GetSymbol() == "C"][0]
    h3 = [n.GetIdx() for n in m.GetAtomWithIdx(c3).GetNeighbors() if n.GetSymbol() == "H"][0]; ho = [n.GetIdx() for n in m.GetAtomWithIdx(o).GetNeighbors() if n.GetSymbol() == "H"][0]
    xe = xyz_c.copy(); u_o = xyz_c[o] - xyz_c[c3]; u_h = xyz_c[h3] - xyz_c[c3]
    xe[o] = xyz_c[c3] + u_h / np.linalg.norm(u_h) * 1.43; xe[h3] = xyz_c[c3] + u_o / np.linalg.norm(u_o) * 1.10
    xe[ho] = xe[o] + (xe[o] - xyz_c[c3]) / np.linalg.norm(xe[o] - xyz_c[c3]) * 0.97 + np.array([0.3, 0.3, 0.0])
    xyz_e, e_e, conv_e = xtb(sym, xe, "epichol")
    for key, xyz, e, conv in (("chol", xyz_c, e_c, conv_c), ("epichol", xyz_e, e_e, conv_e)):
        if key not in keys: continue
        heavy = [i for i, s in enumerate(sym) if s != "H"]; x = Q.orient(xyz, heavy)
        mol = gto.M(atom=list(zip(sym, x)), basis=STEROID_BASIS, charge=0, unit="Ang", verbose=0, max_memory=int(os.environ.get("MAXMEM", "2500")))
        mf = Q.rks(mol); eg = mf.kernel(); assert mf.converged
        print(key, "gas", eg, round(time.time() - t0), "s", flush=True)
        mw = Q.water(Q.rks(mol)); ew = mw.kernel(); assert mw.converged
        save(key, {"key": key, "smiles": SPECIES[key][0], "name": SPECIES[key][1], "charge": 0,
                   "method": "B3LYP/6-31G* single points (gas, and water by IEF-PCM) at GFN2-xTB geometries", "energy_xtb_hartree": e, "converged": conv,
                   "energy_hartree": float(eg), "energy_water_hartree": float(ew), "atoms": [{"el": s, "xyz": [round(float(v), 4) for v in c]} for s, c in zip(sym, x)],
                   "bonds": bonds_of(sym, x), "iao_charges": [round(float(v), 3) for v in Q.iao_charges(mol, mf)], "o_index": o, "c3_index": c3,
                   "seconds": round(time.time() - t0)})
        print(key, conv, e, eg, ew, round(time.time() - t0), "s", flush=True)

if __name__ == "__main__":
    lib.num_threads(int(os.environ.get("NTHREADS", "2")))
    keys = sys.argv[1:] or list(SPECIES)
    for k in keys:
        smi, name, surf, how = SPECIES[k]
        if how == "steroid" or os.path.exists(os.path.join(OUT, k + ".json")): continue
        if how == "xtb_chain": run_xtb_chain(k, smi, name); continue
        if how == "sp_chain":   # too slow to optimize here: B3LYP single points at the extended GFN2-xTB geometry
            m, sym, xyz, e, conv = chain_start(smi, k)
            orig, orig_opt = Q.start, Q.optimize
            Q.start = lambda s, _x=xyz, _sym=sym, _m=m: ([(a, list(c)) for a, c in zip(_sym, _x)], Chem.GetFormalCharge(_m))
            Q.optimize = lambda mf, **kw: mf.mol
            Q.run(k, smi, OUT, surface=surf, extra={"name": name, "start": "all-anti chain, GFN2-xTB geometry (not reoptimized)", "energy_xtb_hartree": e,
                                                    "method": "B3LYP/6-31+G* single points at a GFN2-xTB geometry; water by IEF-PCM"})
            Q.start, Q.optimize = orig, orig_opt
        elif how == "dft_chain":
            m, sym, xyz, e, conv = chain_start(smi, k)
            orig = Q.start; Q.start = lambda s, _x=xyz, _sym=sym, _m=m: ([(a, list(c)) for a, c in zip(_sym, _x)], Chem.GetFormalCharge(_m))
            Q.run(k, smi, OUT, surface=surf, extra={"name": name, "start": "all-anti chain, GFN2-xTB pre-optimized"}); Q.start = orig
        else:
            Q.run(k, smi, OUT, surface=surf, extra={"name": name})
    if any(k in keys for k in ("chol", "epichol")): run_steroid(keys)   # last: the slowest
