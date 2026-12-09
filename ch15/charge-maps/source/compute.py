"""Electrostatic potential (charge) maps for the Chapter 14 and 15 figures.

For each molecule:
  1. Starting geometry: RDKit (10 ETKDG conformers, MMFF, lowest kept); the
     1-methylallyl cation from the Chapter 14 figure's optimized geometry;
     [18]annulene from the 18-carbon perimeter of an ideal coronene lattice
     (12 H outside, 6 H inside).
  2. PySCF B3LYP/6-31G*: geometry optimized with geomeTRIC.
  3. The 0.002 e/bohr^3 electron-density surface (marching cubes, 0.18 Å grid)
     and the electrostatic potential at each of its vertices, plus IAO charges
     and the dipole moment.
Coordinates are centered and turned so the molecule's longest direction is x
and, for flat molecules, the molecular plane is z = 0.
Each molecule goes to OUT/<key>.json; finished molecules are skipped on a rerun.
Run in an environment with pyscf, geometric, scikit-image, rdkit.
"""
import base64, json, os, time, sys
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from pyscf import gto, dft, lo, lib
from pyscf.geomopt.geometric_solver import optimize
from skimage import measure

OUT = os.environ.get("ESP_OUT", "esp_data")
CH14 = os.environ.get("CH14_DATA", "")
BOHR = 0.529177210903
ISO, STEP, PAD = 0.002, 0.18, 4.0
MOLS = [  # key, SMILES or special, name, charge
    ("ethylene", "C=C", "ethylene", 0),
    ("butadiene", "C=C/C=C/[H]", "1,3-butadiene", 0),
    ("pentadiene", "C=CCC=C", "1,4-pentadiene", 0),
    ("allylcation", "ch14:methylallyl", "allylic carbocation (from H⁺ + 1,3-butadiene)", 1),
    ("propenal", "C=CC=O", "propenal", 0),
    ("propenenitrile", "C=CC#N", "propenenitrile", 0),
    ("benzene", "c1ccccc1", "benzene", 0),
    ("cyclobutadiene", "C1=CC=C1", "cyclobutadiene", 0),
    ("cot", "C1=CC=CC=CC=C1", "cyclooctatetraene", 0),
    ("cpanion", "[cH-]1cccc1", "cyclopentadienyl anion", -1),
    ("tropylium", "[cH+]1cccccc1", "cycloheptatrienyl cation", 1),
    ("pyridine", "c1ccncc1", "pyridine", 0),
    ("pyrimidine", "c1cncnc1", "pyrimidine", 0),
    ("pyrrole", "c1cc[nH]c1", "pyrrole", 0),
    ("imidazole", "c1c[nH]cn1", "imidazole", 0),
    ("naphthalene", "c1ccc2ccccc2c1", "naphthalene", 0),
    ("annulene18", "special:annulene", "[18]annulene", 0),
]


def rdkit_start(smi):
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    cids = AllChem.EmbedMultipleConfs(m, 10, randomSeed=7)
    best, e0 = None, 1e99
    if AllChem.MMFFHasAllMoleculeParams(m):
        for cid, (st, e) in zip(cids, AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=2000)):
            if e < e0: best, e0 = cid, e
    else:
        best = cids[0]
    c = m.GetConformer(best)
    return [(a.GetSymbol(), list(c.GetAtomPosition(a.GetIdx()))) for a in m.GetAtoms()]


def annulene_start():
    # graphene lattice, C–C 1.40 Å; coronene = hexagons around a center hexagon
    a = 1.40
    pts = set()
    a1, a2 = np.array([1.5 * a, np.sqrt(3) / 2 * a]), np.array([0, np.sqrt(3) * a])
    centers = [i * a1 + j * a2 for i in range(-2, 3) for j in range(-2, 3)]
    centers = [c for c in centers if np.linalg.norm(c) < 2.6 * a]     # 7 hexagons
    for c in centers:
        for k in range(6):
            t = np.radians(60 * k)
            p = c + a * np.array([np.cos(t), np.sin(t)])
            pts.add((round(p[0], 3), round(p[1], 3)))
    P = np.array(sorted(pts))
    assert len(P) == 24, len(P)
    r = np.linalg.norm(P, axis=1)
    outer = P[r > 1.5 * a]          # the 18-carbon perimeter
    inner = P[r <= 1.5 * a]
    atoms = [("C", [x, y, 0.0]) for x, y in outer]
    for x, y in outer:
        p = np.array([x, y])
        nin = inner[np.linalg.norm(inner - p, axis=1) < 1.5]
        if len(nin):                # was bonded to an inner carbon: H points inside
            d = (nin[0] - p) / np.linalg.norm(nin[0] - p)
        else:                       # outside H along the bisector, away from the ring
            nb = outer[(np.linalg.norm(outer - p, axis=1) < 1.5) & (np.linalg.norm(outer - p, axis=1) > 0.1)]
            d = p - nb.mean(0); d /= np.linalg.norm(d)
        h = p + 1.08 * d
        atoms.append(("H", [h[0], h[1], 0.02 * (len(atoms) % 3 - 1)]))
    # relieve the inner H–H clash with MMFF before the DFT optimization:
    # carbons in order around the ring, alternating double bonds, each H on its carbon
    from rdkit.Geometry import Point3D
    C = np.array([c for e, c in atoms if e == "C"]); Hh = np.array([c for e, c in atoms if e == "H"])
    order = np.argsort(np.arctan2(C[:, 1], C[:, 0]))
    rw = Chem.RWMol()
    for _ in range(18): rw.AddAtom(Chem.Atom(6))
    for _ in range(18): rw.AddAtom(Chem.Atom(1))
    for k in range(18):
        rw.AddBond(int(k), int((k + 1) % 18), Chem.BondType.DOUBLE if k % 2 == 0 else Chem.BondType.SINGLE)
    Cs = C[order]
    for j, h in enumerate(Hh):
        rw.AddBond(int(np.argmin(np.linalg.norm(Cs - h, axis=1))), 18 + j, Chem.BondType.SINGLE)
    m = rw.GetMol(); Chem.SanitizeMol(m)
    conf = Chem.Conformer(36)
    for k in range(18): conf.SetAtomPosition(k, Point3D(*map(float, Cs[k])))
    for j in range(18): conf.SetAtomPosition(18 + j, Point3D(*map(float, Hh[j])))
    m.AddConformer(conf, assignId=True)
    Chem.AssignStereochemistryFrom3D(m)
    AllChem.MMFFOptimizeMolecule(m, maxIters=5000)
    c = m.GetConformer()
    return [(a.GetSymbol(), list(c.GetAtomPosition(a.GetIdx()))) for a in m.GetAtoms()]


def orient(xyz):
    c = xyz - xyz.mean(0)
    w, v = np.linalg.eigh(c.T @ c)
    v = v[:, ::-1]
    if np.linalg.det(v) < 0: v[:, 2] *= -1
    return c @ v


def rks(mol):
    mf = dft.RKS(mol); mf.xc = "b3lyp"; mf.conv_tol = 1e-9; mf.max_cycle = 200
    return mf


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


def run(key, spec, name, charge):
    path = os.path.join(OUT, key + ".json")
    if os.path.exists(path):
        print("skip", key); return
    t0 = time.time()
    if spec.startswith("ch14:"):
        d = json.load(open(os.path.join(CH14, spec[5:] + ".json")))
        atoms = [(a["el"], a["xyz"]) for a in d["atoms"]]
    elif spec == "special:annulene":
        atoms = annulene_start()
    else:
        atoms = rdkit_start(spec)
    mol0 = gto.M(atom=atoms, basis="6-31g*", charge=charge, unit="Ang", verbose=0)
    mol_eq = optimize(rks(mol0), maxsteps=150)
    sym = [mol_eq.atom_symbol(i) for i in range(mol_eq.natm)]
    xyz = orient(mol_eq.atom_coords(unit="Ang"))
    mol = gto.M(atom=list(zip(sym, xyz)), basis="6-31g*", charge=charge, unit="Ang", verbose=0)
    mf = rks(mol); e = mf.kernel(); assert mf.converged, key
    dm = mf.make_rdm1()
    lo_, hi_ = xyz.min(0) - PAD, xyz.max(0) + PAD
    n = [int(np.ceil((hi_[i] - lo_[i]) / STEP)) + 1 for i in range(3)]
    ax = [lo_[i] + STEP * np.arange(n[i]) for i in range(3)]
    G = np.stack(np.meshgrid(*ax, indexing="ij"), -1).reshape(-1, 3) / BOHR
    rho = np.zeros(len(G))
    for k in range(0, len(G), 30000):
        ao = mol.eval_gto("GTOval", G[k:k + 30000])
        rho[k:k + 30000] = np.einsum("gi,ij,gj->g", ao, dm, ao, optimize=True)
    v, f, _n, _ = measure.marching_cubes(rho.reshape(n), level=ISO, spacing=(STEP,) * 3)
    v = v + lo_
    esp = esp_at(mol, dm, v / BOHR)
    q = iao_charges(mol, mf)
    dip = mf.dip_moment(unit="Debye", verbose=0)
    heavy = [i for i, s in enumerate(sym) if s != "H"]
    bonds = []
    for i in range(mol.natm):
        for j in range(i + 1, mol.natm):
            r = np.linalg.norm(xyz[i] - xyz[j])
            if r < (1.25 if "H" in (sym[i], sym[j]) else 1.75):
                bonds.append([i, j, round(float(r), 4)])
    res = {"key": key, "name": name, "spec": spec, "charge": charge, "method": "B3LYP/6-31G*",
           "energy_hartree": float(e), "max_out_of_plane_A": float(np.abs(xyz[heavy, 2]).max()),
           "atoms": [{"el": s, "xyz": [round(float(x), 4) for x in c]} for s, c in zip(sym, xyz)],
           "bonds": bonds, "iao_charges": [round(float(x), 3) for x in q],
           "dipole_D": round(float(np.linalg.norm(dip)), 3),
           "esp_min_au": float(esp.min()), "esp_max_au": float(esp.max()),
           "esp_p5_au": float(np.percentile(esp, 5)), "esp_p95_au": float(np.percentile(esp, 95)),
           "surface": {"p": b64(np.round(v / 8.0 * 32767).astype("<i2")), "i": b64(f.astype("<u4")), "w": 4,
                       "esp": b64(np.clip(np.round(esp * 40000), -32767, 32767).astype("<i2")),
                       "n": int(len(v)), "t": int(len(f))}}
    assert np.abs(v).max() < 8.0, (key, np.abs(v).max())
    os.makedirs(OUT, exist_ok=True)
    json.dump(res, open(path, "w"))
    print(f"{key}: ESP {esp.min():.3f} to {esp.max():.3f} au, dipole {res['dipole_D']:.2f} D, "
          f"out-of-plane {res['max_out_of_plane_A']:.3f} Å, {len(v)} verts, {time.time() - t0:.0f} s", flush=True)


if __name__ == "__main__":
    lib.num_threads(2)
    only = sys.argv[1:] or [m[0] for m in MOLS]
    for k, s, nme, q in MOLS:
        if k in only:
            try:
                run(k, s, nme, q)
            except Exception as err:
                print("FAILED", k, repr(err)[:300], flush=True)
