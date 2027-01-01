"""Nucleic acids, computed (Sections 28.1, 28.2 and 28.7).

NOTE (Dec 2026): the published numbers come from the ORCA route instead: orca_starts.py and make_orca.py write
the inputs (B3LYP-D3(BJ)/6-31G* optimizations with RIJCOSX, then 6-31+G* gas and CPCM water single points), and
counterpoise.py reads the outputs and adds the PySCF counterpoise corrections and the base_A/base_B fields that
export.py needs. This script is the earlier all-PySCF route, kept for reference; rerunning it gives different data.

Three calculations, all into NUC28_OUT/<key>.json:
  * Watson-Crick base pairs G.C and A.T (Figure 28.3). Each pair starts from the measured B-DNA crystal
    structure 1BNA (Drew et al., 1981; base pairs G4.C21 and A5.T20): the base atoms and C1' of each
    nucleotide are kept, C1' becomes a methyl group (9-methylguanine, 1-methylcytosine, 9-methyladenine,
    1-methylthymine), and hydrogens are added by RDKit. The pair is pre-optimized with GFN2-xTB, then
    optimized with B3LYP-D3(BJ)/6-31G* (PySCF + geomeTRIC, gas phase, no constraints); each base is also
    optimized alone at the same level. At those geometries, B3LYP-D3(BJ)/6-31+G* single points give
      binding energy = E(pair) - E(base 1, relaxed) - E(base 2, relaxed) + counterpoise correction,
    the counterpoise correction (Boys-Bernardi, for basis-set superposition) taken from each base at its
    in-pair geometry with and without the partner's ghost basis functions; the same energy in water
    (IEF-PCM, no counterpoise); hydrogen-bond distances; and each base's charge map at its in-pair geometry.
  * Trityl and 4,4'-dimethoxytrityl (DMT) cations and their alcohols (Section 28.7, step 2): GFN2-xTB
    geometries (lowest of 12 MMFF conformers, then xTB), then B3LYP-D3(BJ)/6-31G* single points in gas
    and water. The exchange Tr+ + DMT-OH -> Tr-OH + DMT+ compares with the measured pKR+ values.
  * Dimethyl phosphate anion, a model of the backbone's phosphodiester link: tools/qcspecies.py.
Electronic energies only: no zero-point, thermal or entropy terms.
Run: NUC28_OUT=dir python3 compute.py [keys]
"""
import json, os, subprocess, sys, tempfile, time
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "tools"))
import qcspecies as Q
from pyscf import gto, dft, lib
from pyscf.geomopt.geometric_solver import optimize

OUT = os.environ.get("NUC28_OUT", "nuc28_data")
OPT, SP = "6-31g*", os.environ.get("PAIR_SP_BASIS", "6-31+g*")
CIF = os.path.join(HERE, "1BNA.cif")
BASES = {   # residue name -> (SMILES of the N-methyl base; the methyl C is C1')
    "DG": "CN1C=NC2=C1N=C(N)NC2=O", "DC": "CN1C=CC(N)=NC1=O",
    "DA": "CN1C=NC2=C(N)N=CN=C21", "DT": "CC1=CN(C)C(=O)NC1=O"}
PAIRS = {"gc": (("A", 4), ("B", 21)), "at": (("A", 5), ("B", 20))}
TRITYL = {
    "tr_cat": ("[C+](c1ccccc1)(c1ccccc1)c1ccccc1", "trityl cation"),
    "dmt_cat": ("COc1ccc(cc1)[C+](c1ccccc1)c1ccc(OC)cc1", "4,4'-dimethoxytrityl (DMT) cation"),
    "tr_oh": ("OC(c1ccccc1)(c1ccccc1)c1ccccc1", "triphenylmethanol"),
    "dmt_oh": ("COc1ccc(cc1)C(O)(c1ccccc1)c1ccc(OC)cc1", "DMT alcohol"),
}
NOT_BASE = {"P", "OP1", "OP2", "O5'", "C5'", "C4'", "O4'", "C3'", "O3'", "C2'", "C1''", "H"}


def save(key, res):
    os.makedirs(OUT, exist_ok=True); json.dump(res, open(os.path.join(OUT, key + ".json"), "w"))


def done(key): return os.path.exists(os.path.join(OUT, key + ".json"))


def rks(mol, disp=True):
    mf = dft.RKS(mol).density_fit(auxbasis="def2-universal-jkfit")
    mf.xc = "b3lyp"; mf.conv_tol = 1e-9; mf.max_cycle = 200
    if disp: mf.disp = "d3bj"
    return mf


def energy(sym, xyz, basis, charge=0, water=False, disp=True, ghost=None):
    """ghost: indices whose atoms carry basis functions but no nuclei or electrons"""
    atoms = [(("ghost-" + s) if ghost and i in ghost else s, list(c)) for i, (s, c) in enumerate(zip(sym, xyz))]
    mol = gto.M(atom=atoms, basis=basis, charge=charge, unit="Ang", verbose=0, max_memory=int(os.environ.get("MAXMEM", "3000")))
    mf = rks(mol, disp=disp)
    if water: mf = Q.water(mf)
    e = mf.kernel(); assert mf.converged
    return float(e), mol, mf


def opt(sym, xyz, charge=0):
    mol = gto.M(atom=list(zip(sym, xyz)), basis=OPT, charge=charge, unit="Ang", verbose=0, max_memory=int(os.environ.get("MAXMEM", "3000")))
    meq = optimize(rks(mol), maxsteps=200)
    return meq.atom_coords(unit="Ang")


def xtb(sym, xyz, tag, charge=0, extra=()):
    d = tempfile.mkdtemp(prefix=tag)
    with open(os.path.join(d, "in.xyz"), "w") as f:
        f.write(f"{len(sym)}\n{tag}\n" + "".join(f"{s} {x:.6f} {y:.6f} {z:.6f}\n" for s, (x, y, z) in zip(sym, xyz)))
    r = subprocess.run(["xtb", "in.xyz", "--gfn", "2", "--opt", "tight", "--chrg", str(charge), *extra], cwd=d, capture_output=True, text=True,
                       env={**os.environ, "OMP_NUM_THREADS": os.environ.get("NTHREADS", "2")})
    lines = open(os.path.join(d, "xtbopt.xyz")).read().splitlines()[2:]
    e = [float(l.split()[3]) for l in r.stdout.splitlines() if "TOTAL ENERGY" in l][-1]
    return np.array([[float(v) for v in l.split()[1:4]] for l in lines if l.strip()]), e


def cif_atoms():
    rows, cols = [], []
    for line in open(CIF):
        if line.startswith("_atom_site."): cols.append(line.split(".")[1].strip())
        elif line.startswith("ATOM") or line.startswith("HETATM"): rows.append(dict(zip(cols, line.split())))
    for r in rows:
        r["atom"] = r["label_atom_id"].strip('"')
    return rows


def base_from_cif(rows, chain, num):
    """heavy atoms of the base + C1' of one nucleotide, with H added onto the methylated base"""
    res = [r for r in rows if r["auth_asym_id"] == chain and int(r["auth_seq_id"]) == num and r["atom"] not in NOT_BASE]
    name = res[0]["label_comp_id"]
    em = Chem.RWMol()
    for r in res:
        a = Chem.Atom(r["type_symbol"]); em.AddAtom(a)
    conf = Chem.Conformer(len(res))
    xyz = np.array([[float(r["Cartn_x"]), float(r["Cartn_y"]), float(r["Cartn_z"])] for r in res])
    for i in range(len(res)):
        conf.SetAtomPosition(i, xyz[i].tolist())
        for j in range(i):
            if np.linalg.norm(xyz[i] - xyz[j]) < 1.75: em.AddBond(i, j, Chem.BondType.SINGLE)
    m = em.GetMol(); m.AddConformer(conf, assignId=True)
    Chem.SanitizeMol(m, Chem.SanitizeFlags.SANITIZE_NONE)
    m = AllChem.AssignBondOrdersFromTemplate(Chem.MolFromSmiles(BASES[name]), m)
    mh = Chem.AddHs(m, addCoords=True)
    names = [r["atom"] for r in res] + [None] * (mh.GetNumAtoms() - len(res))
    return name, mh, names


def esp_surface(mol, mf, xyz):
    """the 0.002 e/bohr^3 density surface and the potential on it (tools/qcspecies.py's recipe)"""
    from skimage import measure
    dm = mf.make_rdm1()
    lo_, hi_ = xyz.min(0) - Q.PAD, xyz.max(0) + Q.PAD
    n = [int(np.ceil((hi_[i] - lo_[i]) / Q.STEP)) + 1 for i in range(3)]
    ax = [lo_[i] + Q.STEP * np.arange(n[i]) for i in range(3)]
    G = np.stack(np.meshgrid(*ax, indexing="ij"), -1).reshape(-1, 3) / Q.BOHR
    rho = np.zeros(len(G))
    for i0 in range(0, len(G), 20000):
        ao = mol.eval_gto("GTOval", G[i0:i0 + 20000])
        rho[i0:i0 + 20000] = np.einsum("gi,ij,gj->g", ao, dm, ao, optimize=True)
    v, f, _n, _ = measure.marching_cubes(rho.reshape(n), level=Q.ISO, spacing=(Q.STEP,) * 3)
    v = v + lo_
    esp = Q.esp_at(mol, dm, v / Q.BOHR)
    return {"verts": Q.b64(v.astype(np.float32)), "faces": Q.b64(f.astype(np.uint32)), "esp": Q.b64(esp.astype(np.float32)),
            "esp_min_au": float(esp.min()), "esp_max_au": float(esp.max())}


def hbonds(sym, xyz, nA):
    """N/O...N/O contacts under 3.3 A between the two bases, with the H between them"""
    out = []
    for i in range(nA):
        for j in range(nA, len(sym)):
            if sym[i] in "NO" and sym[j] in "NO":
                d = float(np.linalg.norm(xyz[i] - xyz[j]))
                if d < 3.3:
                    h = [k for k in range(len(sym)) if sym[k] == "H" and min(np.linalg.norm(xyz[k] - xyz[i]), np.linalg.norm(xyz[k] - xyz[j])) < 1.15]
                    out.append({"a": i, "b": j, "d": round(d, 3), "h": h[0] if h else None})
    return out


def run_pair(key):
    t0 = time.time(); rows = cif_atoms(); (c1, n1), (c2, n2) = PAIRS[key]
    nm1, m1, names1 = base_from_cif(rows, c1, n1); nm2, m2, names2 = base_from_cif(rows, c2, n2)
    sym = [a.GetSymbol() for a in m1.GetAtoms()] + [a.GetSymbol() for a in m2.GetAtoms()]
    nA = m1.GetNumAtoms()
    x0 = np.vstack([m1.GetConformer().GetPositions(), m2.GetConformer().GetPositions()])
    xx, ex = xtb(sym, x0, key)
    print(key, "xtb", round(time.time() - t0), "s", flush=True)
    xp = opt(sym, xx)
    print(key, "pair opt", round(time.time() - t0), "s", flush=True)
    heavy = [i for i, s in enumerate(sym) if s != "H"]; xp = Q.orient(xp, heavy)
    sA, sB = sym[:nA], sym[nA:]
    xA_rel = opt(sA, xp[:nA]); xB_rel = opt(sB, xp[nA:])
    print(key, "monomer opts", round(time.time() - t0), "s", flush=True)
    E = {}
    E["pair"], molP, mfP = energy(sym, xp, SP)
    E["A_rel"], _, _ = energy(sA, xA_rel, SP); E["B_rel"], _, _ = energy(sB, xB_rel, SP)
    E["A_inpair"], molA, mfA = energy(sA, xp[:nA], SP); E["B_inpair"], molB, mfB = energy(sB, xp[nA:], SP)
    # counterpoise: no dispersion (the D3 term has no basis set), so the difference is the same with or without it
    eA_own, _, _ = energy(sA, xp[:nA], SP, disp=False); eB_own, _, _ = energy(sB, xp[nA:], SP, disp=False)
    eA_gh, _, _ = energy(sym, xp, SP, disp=False, ghost=set(range(nA, len(sym))))
    eB_gh, _, _ = energy(sym, xp, SP, disp=False, ghost=set(range(nA)))
    E["cp"] = (eA_own - eA_gh) + (eB_own - eB_gh)          # positive: removes the superposition error
    print(key, "gas SPs", round(time.time() - t0), "s", flush=True)
    W = {}
    W["pair"], _, _ = energy(sym, xp, SP, water=True)
    W["A_rel"], _, _ = energy(sA, xA_rel, SP, water=True); W["B_rel"], _, _ = energy(sB, xB_rel, SP, water=True)
    kj = 2625.4996
    res = {"key": key, "bases": [nm1, nm2], "from": f"1BNA {c1}{n1}/{c2}{n2}",
           "method": f"B3LYP-D3(BJ)/{OPT} geometries (pair and each base, gas phase); B3LYP-D3(BJ)/{SP} single points; "
                     "counterpoise-corrected binding energy in gas; water by IEF-PCM (no counterpoise)",
           "energies_hartree": E, "water_hartree": W, "xtb_hartree": ex,
           "binding_kj": round((E["pair"] - E["A_rel"] - E["B_rel"] + E["cp"]) * kj, 1),
           "binding_nocp_kj": round((E["pair"] - E["A_rel"] - E["B_rel"]) * kj, 1),
           "interaction_kj": round((E["pair"] - E["A_inpair"] - E["B_inpair"] + E["cp"]) * kj, 1),
           "deformation_kj": round((E["A_inpair"] - E["A_rel"] + E["B_inpair"] - E["B_rel"]) * kj, 1),
           "binding_water_kj": round((W["pair"] - W["A_rel"] - W["B_rel"]) * kj, 1),
           "n_first": nA, "atoms": [{"el": s, "xyz": [round(float(v), 4) for v in c]} for s, c in zip(sym, xp)],
           "names": names1 + names2, "hbonds": hbonds(sym, xp, nA),
           "iao_charges": [round(float(v), 3) for v in Q.iao_charges(molP, mfP)],
           "surface_A": esp_surface(molA, mfA, xp[:nA]), "surface_B": esp_surface(molB, mfB, xp[nA:]),
           "seconds": round(time.time() - t0)}
    save(key, res)
    print(key, res["binding_kj"], res["binding_water_kj"], [h["d"] for h in res["hbonds"]], res["seconds"], "s", flush=True)


def run_trityl(key):
    t0 = time.time(); smi, name = TRITYL[key]
    m = Chem.AddHs(Chem.MolFromSmiles(smi)); cids = list(AllChem.EmbedMultipleConfs(m, 12, randomSeed=11))
    if AllChem.MMFFHasAllMoleculeParams(m): res = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=2000)
    else: res = AllChem.UFFOptimizeMoleculeConfs(m, maxIters=2000)
    sym = [a.GetSymbol() for a in m.GetAtoms()]; q = Chem.GetFormalCharge(m)
    best = None
    for i, cid in enumerate(cids):   # each conformer through xTB, keep the lowest
        x, e = xtb(sym, np.array(m.GetConformer(cid).GetPositions()), f"{key}{i}", q)
        if best is None or e < best[1]: best = (x, e)
    xyz, ex = best
    heavy = [i for i, s in enumerate(sym) if s != "H"]; xyz = Q.orient(xyz, heavy)
    eg, mol, mf = energy(sym, xyz, OPT, q); ew, _, _ = energy(sym, xyz, OPT, q, water=True)
    out = {"key": key, "smiles": smi, "name": name, "charge": q,
           "method": f"GFN2-xTB geometry (lowest of 12 conformers); B3LYP-D3(BJ)/{OPT} single points, gas and water (IEF-PCM)",
           "energy_xtb_hartree": ex, "energy_hartree": eg, "energy_water_hartree": ew,
           "atoms": [{"el": s, "xyz": [round(float(v), 4) for v in c]} for s, c in zip(sym, xyz)],
           "bonds": [[i, j, round(float(np.linalg.norm(xyz[i] - xyz[j])), 4)] for i in range(len(sym)) for j in range(i + 1, len(sym))
                     if np.linalg.norm(xyz[i] - xyz[j]) < Q.bond_cut(sym[i], sym[j])],
           "iao_charges": [round(float(v), 3) for v in Q.iao_charges(mol, mf)]}
    if q: out.update(esp_surface(mol, mf, xyz))
    out["seconds"] = round(time.time() - t0); save(key, out)
    print(key, eg, ew, out["seconds"], "s", flush=True)


if __name__ == "__main__":
    lib.num_threads(int(os.environ.get("NTHREADS", "2")))
    keys = sys.argv[1:] or ["phosphate", "gc", "at", *TRITYL]
    for k in keys:
        if done(k): print("skip", k); continue
        if k == "phosphate": Q.run(k, "COP(=O)([O-])OC", OUT, surface=True, extra={"name": "dimethyl phosphate anion"})
        elif k in PAIRS: run_pair(k)
        elif k in TRITYL: run_trityl(k)
