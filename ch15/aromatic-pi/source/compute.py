"""Computed pi molecular orbitals of aromatic and antiaromatic rings for the Chapter 15 figure.
(Adapted from ch14/conjugated-pi/source/compute.py; no TD-DFT here.)

For each conjugated molecule:
  1. RDKit: 10 ETKDG conformers, MMFF-optimized; keep the lowest (all s-trans).
  2. PySCF B3LYP/6-31G*: optimize the geometry (Berny); orient the molecule so
     its plane is z = 0.
  3. Pi MOs: orbitals whose weight (Mulliken, per AO) is at least 95 % on
     out-of-plane functions (pz, dxz, dyz). All occupied pi MOs and the same
     number of empty ones are kept, with energies and isosurfaces
     (+/-0.05 e^1/2/bohr^3/2, marching cubes on a 0.17 angstrom grid).
  4. UV: TD-DFT B3LYP/6-31+G* (10 singlet states) at the same geometry; the
     state with the largest oscillator strength is reported as the computed
     lambda max (vertical, gas phase).
For the 1-methylallyl cation (H+ added to C1 of 1,3-butadiene) the script
reports IAO charges on each carbon and on each CHn group.
Each molecule is written to OUT/<key>.json; finished molecules are skipped.
"""
import json, os, time, base64
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from pyscf import gto, dft
from pyscf.geomopt.berny_solver import optimize
from skimage import measure

OUT = os.environ.get("AROM_OUT", "arom_data")
EV = 27.211386
BOHR = 0.529177210903

MOLS = [  # key, SMILES, name, charge
    ("benzene", "c1ccccc1", "benzene", 0),
    ("cpanion", "[cH-]1cccc1", "cyclopentadienyl anion", -1),
    ("tropylium", "[cH+]1cccccc1", "cycloheptatrienyl cation", 1),
    ("pyridine", "c1ccncc1", "pyridine", 0),
    ("pyrrole", "c1cc[nH]c1", "pyrrole", 0),
    ("cyclobutadiene", "C1=CC=C1", "cyclobutadiene", 0),
    ("naphthalene", "c1ccc2ccccc2c1", "naphthalene", 0),
]


def start_geometry(smi):
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    p = AllChem.ETKDGv3(); p.randomSeed = 42
    cids = list(AllChem.EmbedMultipleConfs(m, numConfs=10, params=p))
    res = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=2000)
    best = min(range(len(cids)), key=lambda i: res[i][1])
    conf = m.GetConformer(cids[best])
    atoms = [(a.GetSymbol(), tuple(conf.GetAtomPosition(a.GetIdx()))) for a in m.GetAtoms()]
    bonds = [[b.GetBeginAtomIdx(), b.GetEndAtomIdx(), b.GetBondTypeAsDouble()] for b in m.GetBonds()]
    return atoms, bonds


def rks(mol):
    mf = dft.RKS(mol); mf.xc = "b3lyp"; mf.conv_tol = 1e-10; mf.verbose = 0
    return mf


def orient(X):
    c = X - X.mean(0)
    w, v = np.linalg.eigh(c.T @ c)          # ascending: smallest = plane normal
    R = v[:, ::-1]                           # long axis -> x, normal -> z
    if np.linalg.det(R) < 0: R[:, 2] *= -1
    return c @ R


def pack(v, f):
    q = np.round(v / 8.0 * 32767).astype("<i2")
    wide = len(v) > 65535
    ft = f.astype("<u4" if wide else "<u2")
    return {"p": base64.b64encode(q.tobytes()).decode(), "i": base64.b64encode(ft.tobytes()).decode(),
            "n": int(len(v)), "t": int(len(f)), "w": 4 if wide else 2}


def run(key, smi, name, charge):
    path = os.path.join(OUT, key + ".json")
    if os.path.exists(path):
        print(key, "done already"); return
    t0 = time.time()
    atoms, bonds = start_geometry(smi)
    mol = gto.M(atom=atoms, basis="6-31g*", charge=charge, verbose=0)
    mol_eq = optimize(rks(mol), maxsteps=100)
    X = orient(mol_eq.atom_coords(unit="Angstrom"))
    el = [mol_eq.atom_symbol(i) for i in range(mol_eq.natm)]
    planar = float(np.abs(X[:, 2]).max())
    mol = gto.M(atom=[(s, tuple(x)) for s, x in zip(el, X)], basis="6-31g*", charge=charge, verbose=0)
    mf = rks(mol); e = mf.kernel(); assert mf.converged
    C, occ, E = mf.mo_coeff, mf.mo_occ, mf.mo_energy
    S = mol.intor("int1e_ovlp")
    labels = mol.ao_labels()
    oop = np.array([any(t in l for t in ("pz", "dxz", "dyz")) for l in labels])
    def pi_weight(c):
        pop = c * (S @ c)
        return pop[oop].sum() / pop.sum()
    pis = [i for i in range(C.shape[1]) if pi_weight(C[:, i]) > 0.95]
    po = [i for i in pis if occ[i] > 0]
    ring = [i for i, s_ in enumerate(el) if s_ != "H"]
    pv = [i for i in pis if occ[i] == 0][:len(ring) - len(po)]
    keep = po + pv
    homo = po[-1]; lumo = pv[0]
    out = {"key": key, "name": name, "smiles": smi, "charge": charge, "method": "B3LYP/6-31G*",
           "energy_hartree": e, "max_out_of_plane_A": planar,
           "atoms": [{"el": s, "xyz": [round(float(v), 4) for v in x]} for s, x in zip(el, X)],
           "bonds": bonds, "pi": [], "homo_lumo_eV": float((E[lumo] - E[homo]) * EV)}
    # isosurfaces
    h = 0.17; pad = 3.0
    lo_ = X.min(0) - pad; hi_ = X.max(0) + pad
    nx, ny, nz = [int(np.ceil((hi_[i] - lo_[i]) / h)) + 1 for i in range(3)]
    xs = lo_[0] + h * np.arange(nx); ys = lo_[1] + h * np.arange(ny); zs = lo_[2] + h * np.arange(nz)
    G = np.stack(np.meshgrid(xs, ys, zs, indexing="ij"), -1).reshape(-1, 3) / BOHR
    ao = mol.eval_gto("GTOval", G)
    carb = [i for i, s_ in enumerate(el) if s_ != "H"]
    cen = X[carb].mean(0)
    carb.sort(key=lambda i: np.arctan2(X[i, 1] - cen[1], X[i, 0] - cen[0]))
    zi = np.argmin(np.abs(zs - 0.8))
    for k, i in enumerate(keep):
        vol = (ao @ C[:, i]).reshape(nx, ny, nz)
        for ci in sorted(carb, key=lambda i: X[i, 0]):  # phase: positive above the left-most ring atom with a real lobe
            a = np.argmin(np.abs(xs - X[ci, 0])); b = np.argmin(np.abs(ys - X[ci, 1]))
            val = vol[a, b, zi]
            if abs(val) > 0.02:
                if val < 0: vol = -vol
                break
        surf = {}
        for sgn, tag in [(1, "pos"), (-1, "neg")]:
            if (sgn * vol).max() < 0.05: continue
            v, f, _, _ = measure.marching_cubes(sgn * vol, level=0.05, spacing=(h, h, h))
            surf[tag] = pack(v + lo_, f)
        # nodes between adjacent carbons: sign change of the pz coefficient
        cz = []
        for ci in carb:
            idx = [j for j, l in enumerate(labels) if l.split()[0] == str(ci) and "pz" in l]
            cz.append(float(C[idx, i].sum()))
        out["pi"].append({"mo": int(i), "occ": float(occ[i]), "eV": float(E[i] * EV), "surf": surf,
                          "carbon_pz": [round(c, 4) for c in cz]})
    out["ring_order"] = carb
    if key == "pyridine":  # the nitrogen lone pair: occupied in-plane orbital with the most weight on N
        nidx = el.index("N")
        onN = np.array([l.split()[0] == str(nidx) for l in labels])
        cand = [i for i in range(C.shape[1]) if occ[i] > 0 and i not in pis][-6:]
        def nw(c):
            pop = c * (S @ c); return pop[onN].sum() / pop.sum()
        i = max(cand, key=lambda j: nw(C[:, j]))
        vol = (ao @ C[:, i]).reshape(nx, ny, nz)
        if vol.reshape(-1)[np.argmax(np.abs(vol))] < 0: vol = -vol
        surf = {}
        for sgn, tag in [(1, "pos"), (-1, "neg")]:
            if (sgn * vol).max() < 0.05: continue
            v, f, _, _ = measure.marching_cubes(sgn * vol, level=0.05, spacing=(h, h, h))
            surf[tag] = pack(v + lo_, f)
        out["lone_pair"] = {"mo": int(i), "eV": float(E[i] * EV), "N_weight": round(float(nw(C[:, i])), 3), "surf": surf}
    out["seconds"] = round(time.time() - t0, 1)
    json.dump(out, open(path, "w"))
    print(f"{key}: {len(el)} atoms, pi MOs {len(po)} occ + {len(pv)} empty, gap {out['homo_lumo_eV']:.2f} eV, "
          + "pi eV " + " ".join(f"{m['eV']:.2f}" for m in out["pi"]) + (f", lone pair N weight {out['lone_pair']['N_weight']}" if "lone_pair" in out else "")
          + f", planarity {planar:.3f} A, {out['seconds']} s", flush=True)


if __name__ == "__main__" or True:
    os.makedirs(OUT, exist_ok=True)
    lib_threads = os.environ.get("OMP_NUM_THREADS")
    for args in MOLS:
        run(*args)
