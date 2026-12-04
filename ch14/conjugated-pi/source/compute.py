"""Computed pi molecular orbitals and UV absorptions for the Chapter 14 figure.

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
from pyscf import gto, dft, lo, tddft
from pyscf.geomopt.berny_solver import optimize
from skimage import measure

OUT = os.environ.get("CONJ_OUT", "conj_data")
EV = 27.211386
BOHR = 0.529177210903

MOLS = [  # key, SMILES, name, charge
    ("ethylene", "C=C", "ethylene", 0),
    ("butadiene", "C=CC=C", "1,3-butadiene", 0),
    ("hexatriene", "C=C/C=C/C=C", "1,3,5-hexatriene", 0),
    ("octatetraene", "C=C/C=C/C=C/C=C", "1,3,5,7-octatetraene", 0),
    ("methylallyl", "C/C=C/[CH2+]", "1-methylallyl cation (protonated 1,3-butadiene)", 1),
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
    # the methyl group of the cation is not planar, so its pi orbitals mix a little with C-H bonds: looser cut
    pis = [i for i in range(C.shape[1]) if pi_weight(C[:, i]) > (0.95 if charge == 0 else 0.6)]
    po = [i for i in pis if occ[i] > 0]
    pv = [i for i in pis if occ[i] == 0][:len(po) if charge == 0 else len(po) + 1]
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
    carb = [i for i, s in enumerate(el) if s == "C"]
    carb.sort(key=lambda i: X[i, 0])
    zi = np.argmin(np.abs(zs - 0.8))
    for k, i in enumerate(keep):
        vol = (ao @ C[:, i]).reshape(nx, ny, nz)
        for ci in carb:  # phase: positive above the left-most carbon with a real lobe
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
    # UV: TD-DFT with diffuse functions
    if charge == 0:
        mol2 = gto.M(atom=[(s, tuple(x)) for s, x in zip(el, X)], basis="6-31+g*", verbose=0)
        mf2 = rks(mol2); mf2.kernel(); assert mf2.converged
        td = tddft.TDDFT(mf2); td.nstates = 10; td.verbose = 0; td.kernel()
        f = td.oscillator_strength()
        ex = [{"eV": float(w * EV), "nm": float(1239.84198 / (w * EV)), "f": float(fi)} for w, fi in zip(td.e, f)]
        best = max(ex, key=lambda d: d["f"])
        out["tddft"] = {"method": "TD-B3LYP/6-31+G*", "states": ex, "bright": best}
    else:  # charges on the allylic cation
        ci = lo.iao.iao(mol, C[:, occ > 0]); ci = lo.vec_lowdin(ci, S)
        proj = ci.T @ S @ C[:, occ > 0]
        dmi = 2 * proj @ proj.T
        pm = gto.M(atom=mol.atom, basis="minao", charge=charge, verbose=0)
        pop = np.zeros(mol.natm)
        for j, (ia, *_) in enumerate(pm.ao_labels(fmt=False)): pop[ia] += dmi[j, j]
        Z = np.array([mol.atom_charge(i) for i in range(mol.natm)])
        q = Z - pop
        group = {}
        for b in bonds:
            for a1, a2 in ((b[0], b[1]), (b[1], b[0])):
                if el[a1] == "C" and el[a2] == "H": group.setdefault(a1, []).append(a2)
        out["iao_charge"] = [round(float(x), 4) for x in q]
        out["group_charge"] = {str(c): round(float(q[c] + sum(q[hh] for hh in group.get(c, []))), 4) for c in range(mol.natm) if el[c] == "C"}
    out["seconds"] = round(time.time() - t0, 1)
    json.dump(out, open(path, "w"))
    print(f"{key}: {len(el)} atoms, pi MOs {len(po)} occ + {len(pv)} empty, gap {out['homo_lumo_eV']:.2f} eV, "
          + (f"TD bright {out['tddft']['bright']['nm']:.0f} nm f={out['tddft']['bright']['f']:.2f}" if charge == 0 else f"group q {out['group_charge']}")
          + f", planarity {planar:.3f} A, {out['seconds']} s", flush=True)


if __name__ == "__main__" or True:
    os.makedirs(OUT, exist_ok=True)
    lib_threads = os.environ.get("OMP_NUM_THREADS")
    for args in MOLS:
        run(*args)
