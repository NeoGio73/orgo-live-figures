"""Directing effects, computed: arenium ions (Section 16.4, Figures 16.13–16.17).

The intermediate of electrophilic aromatic substitution is a carbocation, the
arenium ion. Its stability decides both how fast a ring reacts and where.
Protonation stands in for the electrophile here: E+ = H+, so each arenium ion
is the substituted benzene with one ring carbon made sp3 (CH2).

For benzene and for C6H5-Y with Y = CH3, OH, Cl, Br, CHO, CN, COOH, NO2
(the substituents of the textbook's Table 16.2):
  1. Starting geometries from RDKit (ETKDG, MMFF where it has parameters).
     For Y with a rotatable bond (OH, CHO, COOH), the two rotamers about the
     ring-Y bond are both started, and the lower-energy one is kept.
  2. PySCF B3LYP/6-31G* with density fitting (def2-universal-jkfit);
     geometry optimized with geomeTRIC.
  3. For the neutral molecule and the ortho, meta and para arenium ions:
     electronic energy, IAO partial charges, and the
     electrostatic potential on its 0.002 e/bohr^3 density surface (for the
     neutral molecules too, for the charge maps of Figure 16.13).
The protonation energy of each site, compared with benzene's,
    dE = [E(ion) - E(C6H5Y)] - [E(C6H7+) - E(C6H6)],
is negative when that site of C6H5Y is easier to attack than benzene
(activated) and positive when harder (deactivated). Electronic energies only
(no zero-point or thermal corrections), single gas-phase molecules.
Each structure goes to OUT/<key>.json; finished ones are skipped on a rerun.
Energies in water (IEF-PCM) come from solvent.py; export.py packages both.
Run in an environment with pyscf, geometric, scikit-image and rdkit.
"""
import base64, json, os, sys, time
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem, rdMolTransforms
from pyscf import gto, dft, lo, lib
from pyscf.geomopt.geometric_solver import optimize
from skimage import measure

OUT = os.environ.get("DIR_OUT", "dir_data")
BOHR = 0.529177210903
ISO, STEP, PAD = 0.002, 0.20, 4.0
GROUPS = {  # key: (SMILES fragment, label, rotor)
    "H": (None, "H", False),
    "CH3": ("C", "CH₃", False),
    "OH": ("O", "OH", True),
    "Cl": ("Cl", "Cl", False),
    "Br": ("Br", "Br", False),
    "CHO": ("C=O", "CHO", True),
    "CN": ("C#N", "CN", False),
    "COOH": ("C(=O)O", "COOH", True),
    "NO2": ("[N+](=O)[O-]", "NO₂", False),
}


def smiles(y, site):
    """Neutral C6H5Y (site None) or its arenium ion; site in o, m, p.
    Ring written from the sp3 carbon: C1(H2) C2=C3 C4(+) C5=C6."""
    f = GROUPS[y][0]
    if site is None:
        return "c1ccccc1" + (f"({f})" if f else "") if y != "H" else "c1ccccc1"
    r = {"o": "C1C({f})=C[CH+]C=C1", "m": "C1C=C({f})[CH+]C=C1", "p": "C1C=C[C+]({f})C=C1"}[site]
    if y == "H":
        return "C1C=C[CH+]C=C1"
    return r.format(f=f)


def starts(smi, rotor):
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    charge = Chem.GetFormalCharge(m)
    cids = list(AllChem.EmbedMultipleConfs(m, 12, randomSeed=11))
    if AllChem.MMFFHasAllMoleculeParams(m):
        res = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=2000)
        order = sorted(range(len(cids)), key=lambda i: res[i][1])
    else:
        AllChem.UFFOptimizeMoleculeConfs(m, maxIters=2000)
        order = list(range(len(cids)))
    picks = [cids[order[0]]]
    if rotor:
        # torsion ring-C(ortho) - C(ipso) - X - Y of the substituent's first two heavy atoms
        ring = m.GetRingInfo().AtomRings()[0]
        ipso = next(a for a in ring if any(n.GetIdx() not in ring and n.GetAtomicNum() > 1 for n in m.GetAtomWithIdx(a).GetNeighbors()))
        x = next(n.GetIdx() for n in m.GetAtomWithIdx(ipso).GetNeighbors() if n.GetIdx() not in ring and n.GetAtomicNum() > 1)
        orth = next(n.GetIdx() for n in m.GetAtomWithIdx(ipso).GetNeighbors() if n.GetIdx() in ring)
        y = next((n.GetIdx() for n in m.GetAtomWithIdx(x).GetNeighbors() if n.GetIdx() != ipso and n.GetAtomicNum() > 1), None)
        if y is None:
            y = next(n.GetIdx() for n in m.GetAtomWithIdx(x).GetNeighbors() if n.GetIdx() != ipso)
        def tor(c): return rdMolTransforms.GetDihedralDeg(m.GetConformer(c), orth, ipso, x, y)
        t0 = tor(picks[0])
        other = next((cids[i] for i in order if abs(((tor(cids[i]) - t0 + 180) % 360) - 180) > 120), None)
        if other is None:   # make the other rotamer by turning the substituent 180 degrees
            conf = Chem.Conformer(m.GetConformer(picks[0]))
            rdMolTransforms.SetDihedralDeg(conf, orth, ipso, x, y, t0 + 180)
            other = m.AddConformer(conf, assignId=True)
        picks.append(other)
    out = []
    for c in picks:
        conf = m.GetConformer(c)
        out.append([(a.GetSymbol(), list(conf.GetAtomPosition(a.GetIdx()))) for a in m.GetAtoms()])
    return out, charge


def rks(mol):
    mf = dft.RKS(mol).density_fit(auxbasis="def2-universal-jkfit")
    mf.xc = "b3lyp"; mf.conv_tol = 1e-9; mf.max_cycle = 200
    return mf


def orient(xyz, ring):
    c = xyz - xyz[ring].mean(0)
    w, v = np.linalg.eigh(c[ring].T @ c[ring])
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


def run(y, site):
    key = y + ("_" + site if site else "")
    path = os.path.join(OUT, key + ".json")
    if os.path.exists(path):
        print("skip", key, flush=True); return
    t0 = time.time()
    smi = smiles(y, site)
    geoms, charge = starts(smi, GROUPS[y][2])
    best = None
    for g in geoms:
        mol0 = gto.M(atom=g, basis="6-31g*", charge=charge, unit="Ang", verbose=0)
        mol_eq = optimize(rks(mol0), maxsteps=150)
        mf = rks(mol_eq); e = mf.kernel(); assert mf.converged, key
        print(" ", key, "rotamer E =", round(e, 6), flush=True)
        if best is None or e < best[0]:
            best = (e, mol_eq, mf)
    e, mol_eq, mf = best
    sym = [mol_eq.atom_symbol(i) for i in range(mol_eq.natm)]
    rm = Chem.AddHs(Chem.MolFromSmiles(smi))
    ring = list(rm.GetRingInfo().AtomRings()[0])
    xyz = orient(mol_eq.atom_coords(unit="Ang"), ring)
    mol = gto.M(atom=list(zip(sym, xyz)), basis="6-31g*", charge=charge, unit="Ang", verbose=0)
    mf = rks(mol); e = mf.kernel(); assert mf.converged, key
    dm = mf.make_rdm1()
    q = iao_charges(mol, mf)
    bonds = []
    for i in range(mol.natm):
        for j in range(i + 1, mol.natm):
            r = np.linalg.norm(xyz[i] - xyz[j])
            if r < (1.25 if "H" in (sym[i], sym[j]) else 1.95 if "Br" in (sym[i], sym[j]) else 1.80):
                bonds.append([i, j, round(float(r), 4)])
    res = {"key": key, "y": y, "site": site, "smiles": smi, "charge": charge, "ring": ring,
           "method": "B3LYP/6-31G* (density fitting)", "energy_hartree": float(e),
           "atoms": [{"el": s, "xyz": [round(float(v), 4) for v in c]} for s, c in zip(sym, xyz)],
           "bonds": bonds, "iao_charges": [round(float(v), 3) for v in q], "n_rotamers": len(geoms)}
    if True:   # charge map for every structure, neutral molecules included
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
        res.update({"verts": b64(v.astype(np.float32)), "faces": b64(f.astype(np.uint32)), "esp": b64(esp.astype(np.float32)),
                    "esp_min_au": float(esp.min()), "esp_max_au": float(esp.max())})
    res["seconds"] = round(time.time() - t0)
    os.makedirs(OUT, exist_ok=True)
    json.dump(res, open(path, "w"))
    print(key, round(e, 6), res["seconds"], "s", flush=True)


if __name__ == "__main__":
    lib.num_threads(int(os.environ.get("NTHREADS", "2")))
    which = sys.argv[1:] or list(GROUPS)
    for y in which:
        if y == "H":
            run("H", None); run("H", "p")      # benzene and the benzenium ion (all sites equal)
        else:
            for site in (None, "p", "o", "m"):
                run(y, site)
