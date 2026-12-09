"""Computed energies for Chapters 13-15: heats of hydrogenation, HBr adducts,
the cyclohexane ring flip, the butadiene s-cis/s-trans scan, and the
Diels-Alder transition state.

Method (all jobs): PySCF B3LYP/6-31G* geometry (geomeTRIC optimizer), analytic
harmonic frequencies at 298.15 K and 1 atm for H and G (unscaled), and a
single-point B3LYP/def2-TZVP energy at that geometry. Reported enthalpies:
H = E(def2-TZVP) + [H(298 K) - E] from 6-31G* frequencies.
Starting geometries: RDKit, 10 ETKDG conformers, MMFF; for flexible molecules
the 3 lowest MMFF conformers are optimized and the lowest kept.
Transition states: geomeTRIC transition-state search started from a constrained
optimization, with the analytic Hessian supplied; each TS has exactly one
imaginary frequency, and is followed downhill both ways by displacing along that
mode and optimizing, which also gives the frames of the animation.
Each job writes OUT/<key>.json and is skipped on a rerun.
"""
import json, os, sys, time, tempfile
import numpy as np
from rdkit import Chem
from rdkit.Chem import AllChem
from pyscf import gto, dft, lib
from pyscf.hessian import thermo
from pyscf.geomopt.geometric_solver import optimize

OUT = os.environ.get("EN_OUT", "energy_data")
HART = 2625.4996  # kJ/mol
SPECIES = [  # key, SMILES, name, conformers to try
    ("h2", "[H][H]", "hydrogen", 1),
    ("cyclohexane", "C1CCCCC1", "cyclohexane", 1),
    ("cyclohexene", "C1=CCCCC1", "cyclohexene", 1),
    ("cyclohexadiene", "C1=CC=CCC1", "1,3-cyclohexadiene", 1),
    ("benzene", "c1ccccc1", "benzene", 1),
    ("butane", "CCCC", "butane", 2),
    ("butene1", "C=CCC", "1-butene", 2),
    ("butadiene", "C=C/C=C/[H]", "1,3-butadiene (s-trans)", 1),
    ("pentane", "CCCCC", "pentane", 1),
    ("pentadiene14", "C=CCC=C", "1,4-pentadiene", 2),
    ("ethylene", "C=C", "ethylene", 1),
    ("bromo3butene", "C=CC(C)Br", "3-bromo-1-butene (1,2 adduct)", 2),
    ("bromo1butene", "C/C=C/CBr", "(E)-1-bromo-2-butene (1,4 adduct)", 2),
    ("propane", "CCC", "propane", 1),
    ("allene", "C=C=C", "allene", 1),
    # lower priority: run last
    ("isobutane", "CC(C)C", "2-methylpropane", 1),
    ("isobutene", "C=C(C)C", "2-methylpropene", 1),
    ("isopentane", "CCC(C)C", "2-methylbutane", 1),
    ("isoprene", "C=CC(C)=C", "2-methyl-1,3-butadiene", 1),
]


def rks(mol, basis=None):
    mf = dft.RKS(mol); mf.xc = "b3lyp"; mf.conv_tol = 1e-10; mf.max_cycle = 200; mf.verbose = 0
    return mf


def starts(smi, n):
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    if m.GetNumAtoms() == 2:
        return [[("H", (0, 0, 0)), ("H", (0, 0, 0.74))]]
    p = AllChem.ETKDGv3(); p.randomSeed = 11
    cids = list(AllChem.EmbedMultipleConfs(m, numConfs=12, params=p))
    res = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=2000)
    order = sorted(range(len(cids)), key=lambda i: res[i][1])
    picked, seen = [], []
    for i in order:
        e = res[i][1]
        if any(abs(e - s) < 0.05 for s in seen): continue
        seen.append(e); c = m.GetConformer(cids[i])
        picked.append([(a.GetSymbol(), tuple(c.GetAtomPosition(a.GetIdx()))) for a in m.GetAtoms()])
        if len(picked) == n: break
    return picked


def hess_matrix(mf):
    h = mf.Hessian().kernel()
    n = h.shape[0]
    return h.transpose(0, 2, 1, 3).reshape(3 * n, 3 * n)


def thermo_of(mf, mol):
    h = mf.Hessian().kernel()
    ha = thermo.harmonic_analysis(mol, h)
    th = thermo.thermo(mf, ha["freq_au"], 298.15, 101325)
    f = np.asarray(ha["freq_wavenumber"])
    imag = [float(np.imag(x)) for x in f if np.iscomplexobj(x) and abs(np.imag(x)) > 1e-3]
    return ha, th, np.real(f), imag


def finish(key, name, mol, e631, ha, th, freq, imag, extra=None):
    X = mol.atom_coords(unit="Ang")
    big = gto.M(atom=[(mol.atom_symbol(i), X[i]) for i in range(mol.natm)], basis="def2-tzvp", charge=mol.charge, unit="Ang", verbose=0)
    mf2 = rks(big); etz = mf2.kernel(); assert mf2.converged
    H, G, ZPE = th["H_tot"][0], th["G_tot"][0], th["ZPE"][0]
    rec = {"key": key, "name": name, "method": "B3LYP/def2-TZVP//B3LYP/6-31G*",
           "E_631": e631, "E_tz": etz, "ZPE": ZPE, "H_corr": H - e631, "G_corr": G - e631,
           "H_tz": etz + H - e631, "G_tz": etz + G - e631,
           "freq": [round(float(x), 1) for x in freq], "imaginary": imag,
           "atoms": [{"el": mol.atom_symbol(i), "xyz": [round(float(v), 4) for v in mol.atom_coords(unit="Ang")[i]]} for i in range(mol.natm)]}
    if extra: rec.update(extra)
    json.dump(rec, open(os.path.join(OUT, key + ".json"), "w"))
    print(f"{key}: E(tz) {etz:.6f} Eh, H corr {(H - e631) * HART:.1f} kJ/mol, imag {imag}", flush=True)
    return rec


def species(key, smi, name, nconf):
    if os.path.exists(os.path.join(OUT, key + ".json")):
        return
    t0 = time.time(); best = None
    for atoms in starts(smi, nconf):
        mol = gto.M(atom=atoms, basis="6-31g*", unit="Ang", verbose=0)
        if mol.natm > 2:
            mol = optimize(rks(mol), maxsteps=150)
        mf = rks(mol); e = mf.kernel(); assert mf.converged
        if best is None or e < best[0]:
            best = (e, mol, mf)
    e, mol, mf = best
    if mol.natm == 2:
        mol = optimize(rks(mol), maxsteps=50); mf = rks(mol); e = mf.kernel()
    ha, th, freq, imag = thermo_of(mf, mol)
    finish(key, name, mol, e, ha, th, freq, imag, {"seconds": round(time.time() - t0)})


def constraint_file(lines):
    f = tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False)
    f.write("\n".join(lines) + "\n"); f.close()
    return f.name


def opt_traj(mol, **kw):
    frames = []
    def cb(envs):
        frames.append(np.asarray(envs["mol"].atom_coords(unit="Ang")).round(4).tolist())
    m = optimize(rks(mol), maxsteps=kw.pop("maxsteps", 150), callback=cb, **kw)
    return m, frames


def ts_search(key, name, guess_mol, sides_note):
    """TS search from guess_mol with analytic Hessian; then follow the mode both ways."""
    if os.path.exists(os.path.join(OUT, key + ".json")):
        return
    t0 = time.time()
    mf = rks(guess_mol); mf.kernel()
    H = hess_matrix(mf)
    hf = tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False); np.savetxt(hf, H); hf.close()
    ts = optimize(rks(guess_mol), maxsteps=120, transition=True, hessian="file:" + hf.name)
    mf = rks(ts); e = mf.kernel(); assert mf.converged
    ha, th, freq, imag = thermo_of(mf, ts)
    print(f"{key}: TS imaginary {imag}", flush=True)
    mode = np.real(np.asarray(ha["norm_mode"])[0])
    mode = mode / np.abs(mode).max()
    X = ts.atom_coords(unit="Ang")
    paths = {}
    for sgn, lab in ((1, "plus"), (-1, "minus")):
        m2 = ts.copy(); m2.set_geom_(X + sgn * 0.25 * mode, unit="Ang")
        end, frames = opt_traj(m2, maxsteps=200)
        mfe = rks(end); ee = mfe.kernel()
        paths[lab] = {"frames": frames, "E_end_631": ee,
                      "end_atoms": [[end.atom_symbol(i)] + end.atom_coords(unit="Ang")[i].round(4).tolist() for i in range(end.natm)]}
        print(f"{key}: {lab} side ends {(ee - e) * HART:.1f} kJ/mol from TS after {len(frames)} steps", flush=True)
    finish(key, name, ts, e, ha, th, freq, imag, {"paths": paths, "mode": mode.round(3).tolist(), "note": sides_note,
                                                "seconds": round(time.time() - t0)})


def mol_from_rdkit(smi, seed=3):
    m = Chem.AddHs(Chem.MolFromSmiles(smi)); AllChem.EmbedMolecule(m, randomSeed=seed); AllChem.MMFFOptimizeMolecule(m)
    c = m.GetConformer()
    return gto.M(atom=[(a.GetSymbol(), tuple(c.GetAtomPosition(a.GetIdx()))) for a in m.GetAtoms()], basis="6-31g*", unit="Ang", verbose=0), m


def ring_flip():
    key = "cyclohexane_ts"
    if os.path.exists(os.path.join(OUT, key + ".json")): return
    mol, m = mol_from_rdkit("C1CCCCC1")
    ring = list(m.GetRingInfo().AtomRings()[0])   # atoms in order around the ring
    # half-chair guess: four adjacent ring carbons coplanar
    a, b, c, d = [i + 1 for i in ring[:4]]
    cf = constraint_file(["$set", f"dihedral {a} {b} {c} {d} 0.0"])
    guess = optimize(rks(mol), maxsteps=100, constraints=cf)
    ts_search(key, "cyclohexane ring-flip transition state (half-chair)", guess,
              "one side should reach the chair, the other the twist-boat")


def butadiene_scan():
    key = "butadiene_scan"
    if os.path.exists(os.path.join(OUT, key + ".json")): return
    mol, m = mol_from_rdkit("C=C/C=C/[H]")
    heavy = [a.GetIdx() + 1 for a in m.GetAtoms() if a.GetSymbol() == "C"]
    pts = []
    cur = mol
    for ang in [180, 165, 150, 135, 120, 105, 90, 75, 60, 45, 30, 15, 0]:
        cf = constraint_file(["$set", "dihedral %d %d %d %d %.1f" % (*heavy, ang)])
        cur = optimize(rks(cur), maxsteps=100, constraints=cf)
        mf = rks(cur); e = mf.kernel()
        pts.append({"dihedral": ang, "E_631": e, "atoms": [[cur.atom_symbol(i)] + cur.atom_coords(unit="Ang")[i].round(4).tolist() for i in range(cur.natm)]})
        print(f"scan {ang}: {(e - pts[0]['E_631']) * HART:.1f} kJ/mol", flush=True)
    json.dump({"key": key, "method": "B3LYP/6-31G* relaxed scan of the C=C–C=C dihedral", "points": pts}, open(os.path.join(OUT, key + ".json"), "w"))


def diels_alder():
    key = "da_ts"
    if os.path.exists(os.path.join(OUT, key + ".json")): return
    # start from cyclohexene; stretch the two new sigma bonds (C3-C4 and C5-C6 of the product ring) to 2.25 A
    mol, m = mol_from_rdkit("C1=CCCCC1")
    # atoms: 0 C1=, 1 C2=, 2 C3, 3 C4, 4 C5, 5 C6 ; forming bonds are C3-C4 and C5-C6? In the product
    # cyclohexene from butadiene (C2=C3 becomes the new pi bond, here atoms 0=1) + ethylene (atoms 3,4):
    # new sigma bonds join butadiene C1 (atom 2) to ethylene C (atom 3) and butadiene C4 (atom 5) to ethylene C (atom 4)
    cf = constraint_file(["$set", "distance 3 4 2.25", "distance 5 6 2.25"])
    guess = optimize(rks(mol), maxsteps=120, constraints=cf)
    ts_search(key, "Diels–Alder transition state, 1,3-butadiene + ethylene", guess,
              "one side should reach cyclohexene, the other butadiene + ethylene")
    # s-cis butadiene for the barrier
    if not os.path.exists(os.path.join(OUT, "butadiene_scis.json")):
        mol2, m2 = mol_from_rdkit("C=CC=C")
        heavy = [a.GetIdx() + 1 for a in m2.GetAtoms() if a.GetSymbol() == "C"]
        cf = constraint_file(["$set", "dihedral %d %d %d %d 20.0" % tuple(heavy)])
        g = optimize(rks(mol2), maxsteps=80, constraints=cf)
        sc = optimize(rks(g), maxsteps=100)
        mf = rks(sc); e = mf.kernel()
        ha, th, freq, imag = thermo_of(mf, sc)
        finish("butadiene_scis", "1,3-butadiene (s-cis, gauche)", sc, e, ha, th, freq, imag)


if __name__ == "__main__":
    lib.num_threads(2)
    os.makedirs(OUT, exist_ok=True)
    jobs = sys.argv[1:] or ["species", "da", "flip", "scan"]
    for j in jobs:
        try:
            if j in ("species", "species2"):
                for s in (SPECIES[:-4] if j == "species" else SPECIES[-4:]):
                    try:
                        species(*s)
                    except Exception as err:
                        print("FAILED", s[0], repr(err)[:300], flush=True)
            elif j == "da": diels_alder()
            elif j == "flip": ring_flip()
            elif j == "scan": butadiene_scan()
        except Exception as err:
            import traceback; traceback.print_exc(); print("FAILED", j, repr(err)[:300], flush=True)
