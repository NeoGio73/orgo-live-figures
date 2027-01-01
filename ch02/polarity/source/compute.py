"""Polar bonds, resonance, acids and bases, and noncovalent interactions, computed (Chapter 2). All into POL2_OUT/<key>.json.

  * Molecules and ions (tools/qcspecies.py): B3LYP/6-31G* geometries in the gas phase, B3LYP/6-31+G* IAO charges and the
    electrostatic potential on the 0.002 e/bohr^3 density surface (charge maps).
  * Dipole moments (Table 2.1): B3LYP/aug-cc-pVTZ at those geometries (part dip).
  * Noncovalent pairs (Section 2.12): water dimer, ammonia dimer and methane dimer optimized at B3LYP-D3(BJ)/def2-TZVP;
    interaction energies at the pair geometry, counterpoise-corrected, compared with the S22 CCSD(T) benchmarks; charge maps (part pairs).
Run: POL2_OUT=dir python3 compute.py [parts: mol dip pairs]
"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "tools"))
import qcspecies as Q
from pyscf import gto, dft, lib
from pyscf.geomopt.geometric_solver import optimize
from rdkit import Chem
from rdkit.Chem import AllChem
from skimage import measure

OUT = os.environ.get("POL2_OUT", "pol2_data")
lib.num_threads(int(os.environ.get("NTHREADS", "2")))
HART = 2625.4996
MOLS = {
    # Table 2.1 dipole set
    "NaCl": "[Na]Cl", "formaldehyde": "C=O", "CH3Cl": "CCl", "water": "O", "methanol": "CO", "acetic": "CC(=O)O", "methanethiol": "CS",
    "ammonia": "N", "methylamine": "CN", "CO2": "O=C=O", "methane": "C", "ethane": "CC", "benzene": "c1ccccc1",
    # 2.1, 2.3
    "methyllithium": "[Li]C", "DMSO": "C[S+](C)[O-]",
    # 2.4-2.6
    "acetate": "CC(=O)[O-]", "carbonate": "[O-]C(=O)[O-]", "enolate": "CC(=C)[O-]", "acac": "CC(=O)[CH-]C(C)=O",
    # 2.10
    "methoxide": "C[O-]", "acetone": "CC(C)=O",
    # 2.11
    "BF3": "FB(F)F", "dimethylether": "COC", "BF3_OMe2": "C[O+](C)[B-](F)(F)F",
}
DIPOLE_SET = ["NaCl", "formaldehyde", "CH3Cl", "water", "methanol", "acetic", "methanethiol", "ammonia", "methylamine", "CO2", "methane", "ethane", "benzene"]


def run_mols():
    for k, smi in MOLS.items(): Q.run(k, smi, OUT)


def run_dipoles():
    for k in DIPOLE_SET:
        p = os.path.join(OUT, k + ".json"); d = json.load(open(p))
        if "dipole_D" in d: continue
        t0 = time.time()
        mol = gto.M(atom=[(a["el"], a["xyz"]) for a in d["atoms"]], basis="aug-cc-pvtz", charge=d["charge"], unit="Ang", verbose=0)
        mf = Q.rks(mol); mf.kernel(); assert mf.converged, k
        mu = mf.dip_moment(unit="Debye", verbose=0)
        d["dipole_D"] = float(np.linalg.norm(mu)); d["dipole_vec_D"] = [float(x) for x in mu]
        json.dump(d, open(p, "w")); print(k, "dipole", round(d["dipole_D"], 3), "D", round(time.time() - t0), "s", flush=True)


# ------------------------------------------------------------------------------------------- noncovalent pairs
def monomer(smi):
    m = Chem.AddHs(Chem.MolFromSmiles(smi)); AllChem.EmbedMolecule(m, randomSeed=3); AllChem.MMFFOptimizeMolecule(m)
    c = m.GetConformer(); sym = [a.GetSymbol() for a in m.GetAtoms()]
    X = np.array([list(c.GetAtomPosition(i)) for i in range(m.GetNumAtoms())]); return sym, X - X[0]
def rot(a, b):
    """rotation taking unit vector a onto unit vector b"""
    a, b = a / np.linalg.norm(a), b / np.linalg.norm(b); v = np.cross(a, b); c = a @ b
    if np.linalg.norm(v) < 1e-8: return np.eye(3) if c > 0 else -np.eye(3) + 2 * np.outer(np.array([0, 0, 1.0]), [0, 0, 1.0])
    K = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]]); return np.eye(3) + K + K @ K * (1 / (1 + c))
def hbond_pair(smi, dist):
    """donor: one X-H along +x; acceptor: heavy atom at dist on +x, its lone-pair direction (away from its H's) pointing back at the donor"""
    s, X = monomer(smi); Hs = [i for i, e in enumerate(s) if e == "H"]
    D = X @ rot(X[Hs[0]], np.array([1.0, 0, 0])).T
    lp = -X[Hs].mean(0)   # lone pair side of the acceptor
    A = X @ rot(lp, np.array([-1.0, 0, 0])).T + np.array([dist, 0, 0])
    return s + s, np.vstack([D, A]), len(s)
def methane_pair(dist=3.7):
    s, X = monomer("C"); Hs = [i for i, e in enumerate(s) if e == "H"]
    A = X @ rot(X[Hs[0]], np.array([1.0, 0, 0])).T          # one C-H toward the partner
    B = A + np.array([dist, 0, 0])   # partner's one C-H points away, so it shows a face (three H's) back
    return s + s, np.vstack([A, B]), len(s)

def rks_d3(mol):
    mf = dft.RKS(mol).density_fit(auxbasis="def2-universal-jkfit"); mf.xc = "b3lyp"; mf.disp = "d3bj"; mf.conv_tol = 1e-10; mf.grids.level = 4; return mf
def energy(sym, X, ghost=(), disp=True):
    atoms = [(("ghost-" + e) if i in ghost else e, x) for i, (e, x) in enumerate(zip(sym, X))]
    mol = gto.M(atom=atoms, basis="def2-tzvp", unit="Ang", verbose=0)
    mf = rks_d3(mol)
    if not disp: mf.disp = None
    e = mf.kernel(); assert mf.converged; return float(e), mol, mf

PAIRS = {"water_dimer": ("hb", "O", 2.95), "ammonia_dimer": ("hb", "N", 3.25), "methane_dimer": ("me", None, 3.7)}
S22 = {"water_dimer": 5.02, "ammonia_dimer": 3.17, "methane_dimer": 0.53}   # CCSD(T)/CBS, kcal/mol (Jurecka et al. 2006)
def run_pairs():
    for key, (kind, smi, dist) in PAIRS.items():
        p = os.path.join(OUT, key + ".json")
        if os.path.exists(p): continue
        t0 = time.time()
        sym, X, nA = hbond_pair(smi, dist) if kind == "hb" else methane_pair(dist)
        mol = gto.M(atom=list(zip(sym, X)), basis="def2-tzvp", unit="Ang", verbose=0)
        mol = optimize(rks_d3(mol), maxsteps=300)
        X = mol.atom_coords(unit="Ang")
        e_ab, molAB, mfAB = energy(sym, X)
        A, B = list(range(nA)), list(range(nA, len(sym)))
        sub = lambda idx, disp=True: energy([sym[i] for i in idx], X[idx], disp=disp)[0]
        # interaction energy at the pair geometry (monomers as they sit in the pair), counterpoise-corrected (Boys-Bernardi):
        # electronic part without D3 using ghost basis functions, plus the D3 part (which has no basis set)
        e_ab_nd = energy(sym, X, disp=False)[0]
        eA_gh = energy(sym, X, ghost=set(B), disp=False)[0]; eB_gh = energy(sym, X, ghost=set(A), disp=False)[0]
        eA_nd, eB_nd = sub(A, False), sub(B, False)
        d3 = ((e_ab - e_ab_nd) - (sub(A) - eA_nd) - (sub(B) - eB_nd)) * HART          # negative = attractive
        elec_cp = (e_ab_nd - eA_gh - eB_gh) * HART
        elec_raw = (e_ab_nd - eA_nd - eB_nd) * HART
        bind_cp = -(elec_cp + d3); bsse = elec_cp - elec_raw; disp_int = -d3
        bind_raw = -(elec_raw + d3)
        dm = mfAB.make_rdm1(); q = Q.iao_charges(molAB, mfAB)
        lo_, hi_ = X.min(0) - Q.PAD, X.max(0) + Q.PAD
        n = [int(np.ceil((hi_[i] - lo_[i]) / Q.STEP)) + 1 for i in range(3)]
        ax = [lo_[i] + Q.STEP * np.arange(n[i]) for i in range(3)]
        G = np.stack(np.meshgrid(*ax, indexing="ij"), -1).reshape(-1, 3) / Q.BOHR
        rho = np.zeros(len(G))
        for i0 in range(0, len(G), 30000):
            ao = molAB.eval_gto("GTOval", G[i0:i0 + 30000]); rho[i0:i0 + 30000] = np.einsum("gi,ij,gj->g", ao, dm, ao, optimize=True)
        v, f, _, _ = measure.marching_cubes(rho.reshape(n), level=Q.ISO, spacing=(Q.STEP,) * 3); v = v + lo_
        esp = Q.esp_at(molAB, dm, v / Q.BOHR)
        bonds = [[i, j, round(float(np.linalg.norm(X[i] - X[j])), 4)] for i in range(len(sym)) for j in range(i + 1, len(sym))
                 if (i < nA) == (j < nA) and np.linalg.norm(X[i] - X[j]) < Q.bond_cut(sym[i], sym[j])]
        res = {"key": key, "charge": 0, "n_first": nA, "method": "B3LYP-D3(BJ)/def2-TZVP geometry and energies; counterpoise-corrected; charge map B3LYP-D3(BJ)/def2-TZVP density",
               "atoms": [{"el": e, "xyz": [round(float(c), 4) for c in x]} for e, x in zip(sym, X)], "bonds": bonds, "iao_charges": [round(float(x), 3) for x in q],
               "binding_raw_kJ": bind_raw, "bsse_kJ": bsse, "binding_cp_kJ": bind_cp, "dispersion_kJ": disp_int, "s22_kcal": S22[key],
               "verts": Q.b64(v.astype(np.float32)), "faces": Q.b64(f.astype(np.uint32)), "esp": Q.b64(esp.astype(np.float32)),
               "esp_min_au": float(esp.min()), "esp_max_au": float(esp.max()), "seconds": round(time.time() - t0)}
        json.dump(res, open(p, "w")); print(key, "binding (CP)", round(bind_cp, 2), "kJ/mol; BSSE", round(bsse, 2), "; D3 part", round(disp_int, 2), res["seconds"], "s", flush=True)


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    parts = sys.argv[1:] or ["mol", "dip", "pairs"]
    if "mol" in parts: run_mols()
    if "dip" in parts: run_dipoles()
    if "pairs" in parts: run_pairs()
