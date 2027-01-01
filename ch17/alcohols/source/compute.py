"""Alcohol and phenol acidity, computed (Section 17.2, Table 17.1, Figures 17.2 and 17.3).

Also chlorotrimethylsilane and tert-butyl chloride (Section 17.8), neutral only.

For every compound of Table 17.1 (tert-butyl alcohol, ethanol, water, methanol,
2,2,2-trifluoroethanol, p-aminophenol, methanethiol, p-methylphenol, phenol,
p-chlorophenol, p-nitrophenol) and its conjugate base:
  1. Starting geometry from RDKit (lowest of 12 MMFF conformers).
  2. PySCF B3LYP/6-31+G* (diffuse functions, which anions need), density
     fitting; geometry optimized in the gas phase with geomeTRIC.
  3. At that geometry: the gas-phase energy, the energy in water (IEF-PCM,
     eps 78.3553), IAO partial charges, and the electrostatic potential on the
     0.002 e/bohr^3 density surface.
The deprotonation energy dE = E(A-) - E(HA), in water, compared with phenol's,
gives a computed pKa shift: dpKa = [dE(X) - dE(phenol)] / (RT ln 10), 5.708 kJ/mol
per pKa unit at 298 K. Electronic energies only (no zero-point or thermal
corrections) and a continuum solvent, so the trend matters more than any one value.
Each structure goes to OUT/<key>.json; finished ones are skipped on a rerun.
Run in an environment with pyscf, geometric, scikit-image and rdkit.
"""
import base64, json, os, sys, time
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from pyscf import gto, dft, lo, lib
from pyscf.solvent import pcm  # noqa: F401  (registers mf.PCM)
from pyscf.geomopt.geometric_solver import optimize
from skimage import measure

OUT = os.environ.get("ACID_OUT", "acid_data")
BOHR = 0.529177210903
ISO, STEP, PAD = 0.002, 0.20, 4.0
BASIS = "6-31+g*"
ACIDS = {  # key: (SMILES of the acid, SMILES of its conjugate base, name, Table 17.1 pKa)
    "tBuOH": ("CC(C)(C)O", "CC(C)(C)[O-]", "tert-butyl alcohol", 18.00),
    "EtOH": ("CCO", "CC[O-]", "ethanol", 16.00),
    "H2O": ("O", "[OH-]", "water", 15.74),
    "MeOH": ("CO", "C[O-]", "methanol", 15.54),
    "TFE": ("OCC(F)(F)F", "[O-]CC(F)(F)F", "2,2,2-trifluoroethanol", 12.43),
    "pNH2": ("Nc1ccc(O)cc1", "Nc1ccc([O-])cc1", "p-aminophenol", 10.46),
    "MeSH": ("CS", "C[S-]", "methanethiol", 10.3),
    "pMe": ("Cc1ccc(O)cc1", "Cc1ccc([O-])cc1", "p-methylphenol", 10.17),
    "PhOH": ("Oc1ccccc1", "[O-]c1ccccc1", "phenol", 9.89),
    "pCl": ("Clc1ccc(O)cc1", "Clc1ccc([O-])cc1", "p-chlorophenol", 9.38),
    "pNO2": ("O=[N+]([O-])c1ccc(O)cc1", "O=[N+]([O-])c1ccc([O-])cc1", "p-nitrophenol", 7.15),
}


def start(smi):
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    if m.GetNumAtoms() < 3:
        AllChem.EmbedMolecule(m, randomSeed=11)
        conf = m.GetConformer()
        return [(a.GetSymbol(), list(conf.GetAtomPosition(a.GetIdx()))) for a in m.GetAtoms()], Chem.GetFormalCharge(m)
    cids = list(AllChem.EmbedMultipleConfs(m, 12, randomSeed=11))
    res = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=2000)
    best = cids[min(range(len(cids)), key=lambda i: res[i][1])]
    conf = m.GetConformer(best)
    return [(a.GetSymbol(), list(conf.GetAtomPosition(a.GetIdx()))) for a in m.GetAtoms()], Chem.GetFormalCharge(m)


def rks(mol):
    mf = dft.RKS(mol).density_fit(auxbasis="def2-universal-jkfit")
    mf.xc = "b3lyp"; mf.conv_tol = 1e-9; mf.max_cycle = 200
    return mf


def orient(xyz, heavy):
    """Center on the heavy atoms and turn their long axis along x."""
    c = xyz - xyz[heavy].mean(0)
    w, v = np.linalg.eigh(c[heavy].T @ c[heavy])
    v = v[:, ::-1]
    if np.linalg.det(v) < 0: v[:, 2] *= -1
    return c @ v


def esp_at(mol, dm, pts):
    out = np.zeros(len(pts))
    Z, R = mol.atom_charges().astype(float), mol.atom_coords()
    for i in range(len(Z)):
        out += Z[i] / np.linalg.norm(pts - R[i], axis=1)
    for k in range(0, len(pts), 300):
        blk = pts[k:k + 300]
        out[k:k + 300] -= np.einsum("gij,ij->g", mol.intor("int1e_grids", grids=blk), dm)
    return out


def iao_charges(mol, mf):
    occ = mf.mo_coeff[:, mf.mo_occ > 0]
    S = mf.get_ovlp()
    c = lo.vec_lowdin(lo.iao.iao(mol, occ), S)
    proj = c.T @ S @ occ
    pop = 2.0 * np.einsum("ij,ij->i", proj, proj)
    pm = lo.iao.reference_mol(mol)
    q = mol.atom_charges().astype(float)
    for i, (ia, *_r) in enumerate(pm.ao_labels(fmt=False)):
        q[ia] -= pop[i]
    return q


def b64(a): return base64.b64encode(a.tobytes()).decode()


def run(key, base):
    k = key + ("_base" if base else "")
    path = os.path.join(OUT, k + ".json")
    if os.path.exists(path):
        print("skip", k, flush=True); return
    t0 = time.time()
    smi = ACIDS[key][1 if base else 0]
    g, charge = start(smi)
    mol0 = gto.M(atom=g, basis=BASIS, charge=charge, unit="Ang", verbose=0)
    mol_eq = optimize(rks(mol0), maxsteps=150) if mol0.natm > 1 else mol0
    sym = [mol_eq.atom_symbol(i) for i in range(mol_eq.natm)]
    xyz0 = mol_eq.atom_coords(unit="Ang")
    heavy = [i for i, s in enumerate(sym) if s != "H"]
    xyz = orient(xyz0, heavy) if len(heavy) > 1 else xyz0 - xyz0[heavy].mean(0)
    mol = gto.M(atom=list(zip(sym, xyz)), basis=BASIS, charge=charge, unit="Ang", verbose=0)
    mf = rks(mol); e = mf.kernel(); assert mf.converged, k
    dm = mf.make_rdm1()
    q = iao_charges(mol, mf)
    mw = rks(mol).PCM(); mw.with_solvent.method = "IEF-PCM"; mw.with_solvent.eps = 78.3553
    ew = mw.kernel(); assert mw.converged, k + " water"
    bonds = []
    for i in range(mol.natm):
        for j in range(i + 1, mol.natm):
            r = np.linalg.norm(xyz[i] - xyz[j])
            if r < (1.25 if "H" in (sym[i], sym[j]) else 2.30 if "Si" in (sym[i], sym[j]) else 1.95 if "S" in (sym[i], sym[j]) or "Cl" in (sym[i], sym[j]) else 1.80):
                bonds.append([i, j, round(float(r), 4)])
    res = {"key": k, "acid": key, "base": base, "smiles": smi, "charge": charge,
           "method": "B3LYP/6-31+G* (density fitting); gas-phase geometry; water by IEF-PCM",
           "energy_hartree": float(e), "energy_water_hartree": float(ew),
           "atoms": [{"el": s, "xyz": [round(float(v), 4) for v in c]} for s, c in zip(sym, xyz)],
           "bonds": bonds, "iao_charges": [round(float(v), 3) for v in q]}
    lo_, hi_ = xyz.min(0) - PAD, xyz.max(0) + PAD
    n = [int(np.ceil((hi_[i] - lo_[i]) / STEP)) + 1 for i in range(3)]
    ax = [lo_[i] + STEP * np.arange(n[i]) for i in range(3)]
    G = np.stack(np.meshgrid(*ax, indexing="ij"), -1).reshape(-1, 3) / BOHR
    rho = np.zeros(len(G))
    for i0 in range(0, len(G), 30000):
        ao = mol.eval_gto("GTOval", G[i0:i0 + 30000])
        rho[i0:i0 + 30000] = np.einsum("gi,ij,gj->g", ao, dm, ao, optimize=True)
    v, f, _n, _ = measure.marching_cubes(rho.reshape(n), level=ISO, spacing=(STEP,) * 3)
    v = v + lo_
    esp = esp_at(mol, dm, v / BOHR)
    res.update({"verts": b64(v.astype(np.float32)), "faces": b64(f.astype(np.uint32)), "esp": b64(esp.astype(np.float32)),
                "esp_min_au": float(esp.min()), "esp_max_au": float(esp.max())})
    res["seconds"] = round(time.time() - t0)
    os.makedirs(OUT, exist_ok=True)
    json.dump(res, open(path, "w"))
    print(k, round(e, 6), round(ew, 6), res["seconds"], "s", flush=True)


EXTRA = {  # neutral molecules for Section 17.8 (Figure 17.10's comparison), gas phase only needed
    "TMSCl": ("C[Si](C)(C)Cl", "chlorotrimethylsilane"),
    "tBuCl": ("CC(C)(C)Cl", "tert-butyl chloride"),
}


if __name__ == "__main__":
    lib.num_threads(int(os.environ.get("NTHREADS", "2")))
    for key in sys.argv[1:] or list(ACIDS) + list(EXTRA):
        if key in EXTRA:
            ACIDS[key] = (EXTRA[key][0], None, EXTRA[key][1], None); run(key, False)
        else:
            run(key, False); run(key, True)
