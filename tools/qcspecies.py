"""Shared quantum-chemistry steps for the Chapter 18-20 figures.

For one molecule given by SMILES:
  1. Starting geometry from RDKit (lowest of 12 MMFF conformers; ETKDG alone if
     MMFF has no parameters, as for some cations).
  2. PySCF B3LYP/6-31G* with density fitting; geometry optimized with geomeTRIC,
     in the gas phase, or in water (IEF-PCM) when opt_water is set.
  3. At that geometry, B3LYP/6-31+G* (diffuse functions, which anions need):
     gas-phase energy, energy in water (IEF-PCM, eps 78.3553), IAO partial charges,
     and the electrostatic potential on the 0.002 e/bohr^3 density surface.
Results go to OUT/<key>.json; a finished key is skipped on a rerun.
Electronic energies only: no zero-point, thermal or entropy terms.
Run in an environment with pyscf, geometric, scikit-image and rdkit.
"""
import base64, json, os, time
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from pyscf import gto, dft, lo
from pyscf.solvent import pcm  # noqa: F401  (registers mf.PCM)
from pyscf.geomopt.geometric_solver import optimize
from skimage import measure

BOHR = 0.529177210903
ISO, STEP, PAD = 0.002, 0.20, 4.0
OPT_BASIS, SP_BASIS = "6-31g*", "6-31+g*"
METHOD = "B3LYP/6-31+G* single points at B3LYP/6-31G* geometries (density fitting); water by IEF-PCM"


def start(smi):
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    if m.GetNumAtoms() < 3:
        AllChem.EmbedMolecule(m, randomSeed=11)
        conf = m.GetConformer()
    else:
        cids = list(AllChem.EmbedMultipleConfs(m, 12, randomSeed=11))
        if AllChem.MMFFHasAllMoleculeParams(m):
            res = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=2000)
            best = cids[min(range(len(cids)), key=lambda i: res[i][1])]
        else:
            res = AllChem.UFFOptimizeMoleculeConfs(m, maxIters=2000)
            best = cids[min(range(len(cids)), key=lambda i: res[i][1])]
        conf = m.GetConformer(best)
    return [(a.GetSymbol(), list(conf.GetAtomPosition(a.GetIdx()))) for a in m.GetAtoms()], Chem.GetFormalCharge(m)


def rks(mol):
    mf = dft.RKS(mol).density_fit(auxbasis="def2-universal-jkfit")
    mf.xc = "b3lyp"; mf.conv_tol = 1e-9; mf.max_cycle = 200
    return mf


def imag_check(mol, opt_water=False):
    """analytic Hessian at the optimization level: number and size of imaginary frequencies (cm⁻¹)"""
    from pyscf.hessian import thermo
    mf = rks(mol)
    if opt_water: mf = water(mf)
    mf.kernel()
    w = np.asarray(thermo.harmonic_analysis(mol, mf.Hessian().kernel(), imaginary_freq=True)["freq_wavenumber"], dtype=complex)
    return {"n_imag": int(np.sum(np.abs(w.imag) > 20)), "imag_cm": [round(float(abs(x.imag)), 1) for x in w if abs(x.imag) > 20],
            "lowest_real_cm": round(float(min((x.real for x in w if abs(x.imag) <= 20), default=0)), 1)}


def water(mf):
    mw = mf.PCM(); mw.with_solvent.method = "IEF-PCM"; mw.with_solvent.eps = 78.3553
    return mw


def orient(xyz, heavy):
    """Center on the heavy atoms and turn their long axis along x (a proper rotation)."""
    c = xyz - xyz[heavy].mean(0)
    if len(heavy) < 2: return c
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


RCOV = {"H": 0.31, "Li": 1.28, "B": 0.84, "C": 0.76, "N": 0.71, "O": 0.66, "F": 0.57, "Na": 1.66, "Mg": 1.41, "Al": 1.21, "Si": 1.11,
        "P": 1.07, "S": 1.05, "Cl": 1.02, "Br": 1.20, "I": 1.39}
def bond_cut(a, b):
    """bonded if closer than 1.25 x the sum of covalent radii (Cordero 2008); the old fixed cutoffs missed S-H, C-Li and Na-Cl"""
    if a in RCOV and b in RCOV: return 1.25 * (RCOV[a] + RCOV[b])
    if "H" in (a, b): return 1.25
    if "S" in (a, b) or "Cl" in (a, b) or "Br" in (a, b): return 1.95
    return 1.80


def run(key, smi, out, opt_water=False, surface=True, extra=None, geom=None, freq=False):
    """geom: optional (symbols, xyz in Å) starting geometry in place of RDKit's; freq: also check the optimized geometry
    for imaginary frequencies (analytic Hessian at the optimization level), stored as n_imag and imag_cm."""
    path = os.path.join(out, key + ".json")
    if os.path.exists(path):
        print("skip", key, flush=True); return json.load(open(path))
    t0 = time.time()
    g, charge = start(smi)
    if geom is not None: g = list(zip(geom[0], np.asarray(geom[1], float)))
    mol0 = gto.M(atom=g, basis=OPT_BASIS, charge=charge, unit="Ang", verbose=0)
    if mol0.natm > 1:
        mf0 = water(rks(mol0)) if opt_water else rks(mol0)
        mol_eq = optimize(mf0, maxsteps=200)
    else:
        mol_eq = mol0
    sym = [mol_eq.atom_symbol(i) for i in range(mol_eq.natm)]
    xyz0 = mol_eq.atom_coords(unit="Ang")
    heavy = [i for i, s in enumerate(sym) if s != "H"] or [0]
    xyz = orient(xyz0, heavy)
    mol = gto.M(atom=list(zip(sym, xyz)), basis=SP_BASIS, charge=charge, unit="Ang", verbose=0)
    mf = rks(mol); e = mf.kernel(); assert mf.converged, key
    mw = water(rks(mol)); ew = mw.kernel(); assert mw.converged, key + " water"
    src = mw if opt_water else mf   # a molecule optimized in water gets its charges and surface potential from the water density too
    dm = src.make_rdm1()
    q = iao_charges(mol, src)
    bonds = []
    for i in range(mol.natm):
        for j in range(i + 1, mol.natm):
            r = np.linalg.norm(xyz[i] - xyz[j])
            if r < bond_cut(sym[i], sym[j]): bonds.append([i, j, round(float(r), 4)])
    res = {"key": key, "smiles": smi, "charge": charge,
           "method": METHOD + ("; geometry optimized in water; charges and surface potential from the water (IEF-PCM) density" if opt_water else "; gas-phase geometry"),
           "energy_hartree": float(e), "energy_water_hartree": float(ew),
           "atoms": [{"el": s, "xyz": [round(float(v), 4) for v in c]} for s, c in zip(sym, xyz)],
           "bonds": bonds, "iao_charges": [round(float(v), 3) for v in q]}
    if extra: res.update(extra)
    if freq and mol_eq.natm > 1: res.update(imag_check(mol_eq, opt_water))
    if surface:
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
    os.makedirs(out, exist_ok=True)
    json.dump(res, open(path, "w"))
    print(key, round(e, 6), round(ew, 6), res["seconds"], "s", flush=True)
    return res


def water_props(path, backup_dir):
    """Recompute the IAO charges and the potential surface of an existing record whose geometry was optimized in water
    from the water (IEF-PCM) density at that geometry (earlier runs used the gas-phase density). The record keeps its
    gas-phase values as iao_charges_gas and esp_min/max_gas; the original file is copied to backup_dir first."""
    import shutil
    d = json.load(open(path)); os.makedirs(backup_dir, exist_ok=True)
    bk = os.path.join(backup_dir, os.path.basename(path))
    if not os.path.exists(bk): shutil.copy(path, bk)
    if "from the water (IEF-PCM) density" in d["method"]: print("done already", path); return d
    t0 = time.time(); sym = [a["el"] for a in d["atoms"]]; xyz = np.array([a["xyz"] for a in d["atoms"]])
    mol = gto.M(atom=list(zip(sym, xyz)), basis=SP_BASIS, charge=d["charge"], unit="Ang", verbose=0)
    mw = water(rks(mol)); ew = mw.kernel(); assert mw.converged, path
    dm = mw.make_rdm1()
    d["iao_charges_gas"] = d["iao_charges"]; d["iao_charges"] = [round(float(v), 3) for v in iao_charges(mol, mw)]
    if "esp" in d:
        lo_, hi_ = xyz.min(0) - PAD, xyz.max(0) + PAD
        n = [int(np.ceil((hi_[i] - lo_[i]) / STEP)) + 1 for i in range(3)]
        ax = [lo_[i] + STEP * np.arange(n[i]) for i in range(3)]
        G = np.stack(np.meshgrid(*ax, indexing="ij"), -1).reshape(-1, 3) / BOHR
        rho = np.zeros(len(G))
        for i0 in range(0, len(G), 30000):
            ao = mol.eval_gto("GTOval", G[i0:i0 + 30000])
            rho[i0:i0 + 30000] = np.einsum("gi,ij,gj->g", ao, dm, ao, optimize=True)
        v, f, _n, _ = measure.marching_cubes(rho.reshape(n), level=ISO, spacing=(STEP,) * 3)
        v = v + lo_; esp = esp_at(mol, dm, v / BOHR)
        d["esp_min_gas"], d["esp_max_gas"] = d["esp_min_au"], d["esp_max_au"]
        d.update({"verts": b64(v.astype(np.float32)), "faces": b64(f.astype(np.uint32)), "esp": b64(esp.astype(np.float32)),
                  "esp_min_au": float(esp.min()), "esp_max_au": float(esp.max())})
    d["energy_water_check_hartree"] = float(ew)
    d["method"] += "; charges and surface potential from the water (IEF-PCM) density (recomputed Dec 2026)"
    d["seconds_water_props"] = round(time.time() - t0)
    json.dump(d, open(path, "w")); print(os.path.basename(path), d["seconds_water_props"], "s", flush=True)
    return d
