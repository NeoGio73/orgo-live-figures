"""Metabolic pathways, computed (Sections 29.1, 29.5 and 29.6). All into META29_OUT/<key>.json.

  * The thiamin ylide (Section 29.6): 3,4-dimethylthiazolium, the ring of thiamin diphosphate, and its C2
    ylide; for comparison 1,3-dimethylimidazolium and its carbene (tools/qcspecies.py: B3LYP/6-31G*
    geometry, B3LYP/6-31+G* energies in gas and water, IAO charges, charge maps). The exchange
    thiazolium + imidazolylidene -> thiazolylidene + imidazolium compares with the measured pKa values.
  * Iminium against ketone (Section 29.5, step 4, class I aldolase): acetone and its N-methyliminium ion,
    the same recipe, plus each one's LUMO energy (B3LYP/6-31+G*, water).
  * ATP's triphosphate (Section 29.1): methyl triphosphate tetraanion, alone and chelated by Mg2+
    through one oxygen each on the beta and gamma phosphorus. Geometries GFN2-xTB in water (ALPB),
    then B3LYP/6-31+G* single points in water (IEF-PCM): IAO charges and charge maps.
Electronic energies only. Run: META29_OUT=dir python3 compute.py [keys]
"""
import json, os, subprocess, sys, tempfile, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "tools"))
import qcspecies as Q
from rdkit import Chem
from rdkit.Chem import AllChem
from pyscf import gto, lib

OUT = os.environ.get("META29_OUT", "meta29_data")
SPECIES = {
    "thz": ("Cc1csc[n+]1C", "3,4-dimethylthiazolium (thiamin's ring)"),
    "thz_ylide": ("Cc1cs[c-][n+]1C", "3,4-dimethylthiazol-2-ylidene (the ylide)"),
    "imz": ("Cn1cc[n+](C)c1", "1,3-dimethylimidazolium"),
    "imz_ylide": ("Cn1cc[n+](C)[c-]1", "1,3-dimethylimidazol-2-ylidene"),
    "acetone": ("CC(C)=O", "acetone"),
    "iminium": ("CC(C)=[NH+]C", "acetone N-methyliminium ion"),
}
TP = "COP(=O)([O-])OP(=O)([O-])OP(=O)([O-])[O-]"


def lumo(key):
    d = json.load(open(os.path.join(OUT, key + ".json")))
    mol = gto.M(atom=[(a["el"], a["xyz"]) for a in d["atoms"]], basis=Q.SP_BASIS, charge=d["charge"], unit="Ang", verbose=0)
    mf = Q.water(Q.rks(mol)); mf.kernel(); assert mf.converged
    e = mf.mo_energy; occ = mf.mo_occ
    d["lumo_water_ev"] = float(e[occ == 0][0] * 27.2114); d["homo_water_ev"] = float(e[occ > 0][-1] * 27.2114)
    json.dump(d, open(os.path.join(OUT, key + ".json"), "w")); print(key, "LUMO", d["lumo_water_ev"], flush=True)


def xtb_water(sym, xyz, tag, charge):
    d = tempfile.mkdtemp(prefix=tag)
    with open(os.path.join(d, "in.xyz"), "w") as f:
        f.write(f"{len(sym)}\n{tag}\n" + "".join(f"{s} {x:.6f} {y:.6f} {z:.6f}\n" for s, (x, y, z) in zip(sym, xyz)))
    r = subprocess.run(["xtb", "in.xyz", "--gfn", "2", "--alpb", "water", "--opt", "tight", "--chrg", str(charge)], cwd=d, capture_output=True, text=True,
                       env={**os.environ, "OMP_NUM_THREADS": os.environ.get("NTHREADS", "2")})
    lines = open(os.path.join(d, "xtbopt.xyz")).read().splitlines()[2:]
    return np.array([[float(v) for v in l.split()[1:4]] for l in lines if l.strip()]), "GEOMETRY OPTIMIZATION CONVERGED" in r.stdout


def run_tp(key):
    t0 = time.time()
    m = Chem.AddHs(Chem.MolFromSmiles(TP)); cids = list(AllChem.EmbedMultipleConfs(m, 10, randomSeed=7)); AllChem.UFFOptimizeMoleculeConfs(m, maxIters=1000)
    sym = [a.GetSymbol() for a in m.GetAtoms()]; xyz = np.array(m.GetConformer(cids[0]).GetPositions()); q = -4
    if key == "mgtp":
        P = [a.GetIdx() for a in m.GetAtoms() if a.GetSymbol() == "P"]   # P order in the SMILES: alpha, beta, gamma
        def term_o(p): return [n.GetIdx() for n in m.GetAtomWithIdx(p).GetNeighbors() if n.GetSymbol() == "O" and n.GetDegree() == 1]
        best = None   # the conformer whose beta and gamma terminal oxygens come closest together, to hold the Mg between them
        for cid in cids:
            x = np.array(m.GetConformer(cid).GetPositions())
            pairs = [(np.linalg.norm(x[a] - x[b]), a, b) for a in term_o(P[1]) for b in term_o(P[2])]
            d_, a, b = min(pairs)
            if best is None or d_ < best[0]: best = (d_, cid, a, b)
        _, cid, a, b = best; xyz = np.array(m.GetConformer(cid).GetPositions())
        mid = (xyz[a] + xyz[b]) / 2; away = mid - xyz[[P[1], P[2]]].mean(0); away /= np.linalg.norm(away)
        xyz = np.vstack([xyz, mid + 1.3 * away]); sym = sym + ["Mg"]; q = -2
    x, conv = xtb_water(sym, xyz, key, q)
    heavy = [i for i, s in enumerate(sym) if s != "H"]; x = Q.orient(x, heavy)
    mol = gto.M(atom=list(zip(sym, x)), basis=Q.SP_BASIS, charge=q, unit="Ang", verbose=0)
    mf = Q.water(Q.rks(mol)); e = mf.kernel(); assert mf.converged
    res = {"key": key, "smiles": TP + (".[Mg+2]" if key == "mgtp" else ""), "charge": q, "converged": conv,
           "name": "methyl triphosphate with Mg²⁺" if key == "mgtp" else "methyl triphosphate (ATP's triphosphate)",
           "method": "GFN2-xTB geometry in water (ALPB); B3LYP/6-31+G* single point in water (IEF-PCM): IAO charges and charge map",
           "energy_water_hartree": float(e), "atoms": [{"el": s, "xyz": [round(float(v), 4) for v in c]} for s, c in zip(sym, x)],
           "bonds": [[i, j, round(float(np.linalg.norm(x[i] - x[j])), 4)] for i in range(len(sym)) for j in range(i + 1, len(sym))
                     if np.linalg.norm(x[i] - x[j]) < (2.3 if "Mg" in (sym[i], sym[j]) else Q.bond_cut(sym[i], sym[j]))],
           "iao_charges": [round(float(v), 3) for v in Q.iao_charges(mol, mf)]}
    # charge map (the density of the water calculation)
    dm = mf.make_rdm1(); lo_, hi_ = x.min(0) - Q.PAD, x.max(0) + Q.PAD
    n = [int(np.ceil((hi_[i] - lo_[i]) / Q.STEP)) + 1 for i in range(3)]
    G = np.stack(np.meshgrid(*[lo_[i] + Q.STEP * np.arange(n[i]) for i in range(3)], indexing="ij"), -1).reshape(-1, 3) / Q.BOHR
    rho = np.zeros(len(G))
    for i0 in range(0, len(G), 20000):
        ao = mol.eval_gto("GTOval", G[i0:i0 + 20000]); rho[i0:i0 + 20000] = np.einsum("gi,ij,gj->g", ao, dm, ao, optimize=True)
    from skimage import measure
    v, f, _n, _ = measure.marching_cubes(rho.reshape(n), level=Q.ISO, spacing=(Q.STEP,) * 3); v = v + lo_
    esp = Q.esp_at(mol, dm, v / Q.BOHR)
    res.update({"verts": Q.b64(v.astype(np.float32)), "faces": Q.b64(f.astype(np.uint32)), "esp": Q.b64(esp.astype(np.float32)),
                "esp_min_au": float(esp.min()), "esp_max_au": float(esp.max()), "seconds": round(time.time() - t0)})
    os.makedirs(OUT, exist_ok=True); json.dump(res, open(os.path.join(OUT, key + ".json"), "w")); print(key, e, conv, res["seconds"], "s", flush=True)


if __name__ == "__main__":
    lib.num_threads(int(os.environ.get("NTHREADS", "2")))
    keys = sys.argv[1:] or [*SPECIES, "tp", "mgtp"]
    for k in keys:
        if k in ("tp", "mgtp"):
            if not os.path.exists(os.path.join(OUT, k + ".json")): run_tp(k)
            continue
        smi, name = SPECIES[k]
        Q.run(k, smi, OUT, surface=True, extra={"name": name})
        if k in ("acetone", "iminium") and "lumo_water_ev" not in json.load(open(os.path.join(OUT, k + ".json"))): lumo(k)
