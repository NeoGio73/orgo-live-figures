"""Chapter 5 live figure: chirality, computed. Writes CHIR5_OUT/*.json.
  part inversion - umbrella inversion at N, P and S (Section 5.10): NH3, ethylmethylamine, PH3, methylpropylphenylphosphine,
                   trimethylsulfonium. Pyramidal minimum and planar transition state (central atom held planar by one
                   dihedral constraint, everything else relaxed) at B3LYP-D3(BJ)/6-31G*, each with harmonic frequencies
                   (the transition state must have exactly one imaginary frequency) and free energies at 298 and 373 K;
                   single points at DF-MP2/cc-pVTZ (frozen core) and B3LYP-D3(BJ)/def2-TZVP.
  part mirror    - (R)-lactic acid, (S)-ibuprofen and propanoic acid with charge maps (tools/qcspecies.py), and each one's
                   mirror image made by reflecting the coordinates, its energy and charge map recomputed.
  part diast     - (2R,3R)- and meso-tartaric acid, (2S,3R)-threonine and its diastereomer (2S,3S)-allothreonine: 60 ETKDG
                   conformers, MMFF94, the 6 lowest re-ranked by GFN2-xTB, the 2 best optimized at B3LYP-D3(BJ)/6-31G*, the
                   lowest kept; single points as above, dipole moments, charge map. (2S,3S)-tartaric acid is the mirror image.
Run: CHIR5_OUT=dir python3 compute.py [parts: inversion mirror diast phosphine]
(methylpropylphenylphosphine is the part "phosphine": its Hessians use DFT grid level 2, the others level 4)
"""
import json, os, sys, time, subprocess, tempfile, shutil
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..", "..")
sys.path.insert(0, os.path.join(ROOT, "tools"))
import qcspecies as Q
import importlib.util
_sp = importlib.util.spec_from_file_location("compute4", os.path.join(ROOT, "ch04", "rings", "source", "compute.py"))
C4 = importlib.util.module_from_spec(_sp); _sp.loader.exec_module(C4)   # ks(), surface_record(), xtb_energy(), atoms_of()
from pyscf import gto, dft, scf, lib
from pyscf.mp import dfmp2
from pyscf.geomopt.geometric_solver import optimize
from pyscf.hessian import thermo
from rdkit import Chem
from rdkit.Chem import AllChem

OUT = os.environ.get("CHIR5_OUT", "chir5_data")
lib.num_threads(int(os.environ.get("NTHREADS", "2")))
HART = 2625.4996
CORE = {"H": 0, "C": 1, "N": 1, "O": 1, "P": 5, "S": 5}

def mk(sym, X, basis="6-31g*", charge=0, **kw):
    return gto.M(atom=list(zip(sym, X)), basis=basis, unit="Ang", verbose=0, charge=charge, **kw)

def singles(sym, X, charge=0):
    mf = C4.ks(mk(sym, X, "def2-tzvp", charge)); e_dft = mf.kernel(); assert mf.converged
    mol = mk(sym, X, "cc-pvtz", charge, max_memory=5000)
    hf = scf.RHF(mol).density_fit(); hf.conv_tol = 1e-10; hf.kernel(); assert hf.converged
    pt = dfmp2.DFMP2(hf, frozen=sum(CORE[s] for s in sym)); pt.kernel()
    return float(e_dft), float(pt.e_tot)

def freq_thermo(mol, grid=None):
    mf = C4.ks(mol)
    if grid: mf.grids.level = grid   # a coarser grid for the larger molecules' Hessians (the response step dominates the cost)
    e = mf.kernel(); assert mf.converged
    fr = thermo.harmonic_analysis(mol, mf.Hessian().kernel(), imaginary_freq=True)
    w = np.asarray(fr["freq_wavenumber"], dtype=complex)
    out = {"e_631gs": float(e), "n_imag": int(np.sum(np.abs(w.imag) > 1)), "imag_cm": [float(abs(x.imag)) for x in w if abs(x.imag) > 1]}
    re = np.real(w[np.abs(w.imag) <= 1]); freqs_au = np.array([x for x in fr["freq_au"] if np.isreal(x) and np.real(x) > 0]).real
    for T in (298.15, 373.15):
        th = thermo.thermo(mf, freqs_au, T, 101325)
        out[f"g_corr_{int(T)}"] = float(th["G_tot"][0] - th["E_elec"][0]); out[f"h_corr_{int(T)}"] = float(th["H_tot"][0] - th["E_elec"][0])
    out["zpe"] = float(th["ZPE"][0]); out["freqs_cm"] = [float(x) for x in re]
    return out

def dipole(sym, X, charge=0):
    mf = C4.ks(mk(sym, X, "def2-tzvp", charge)); mf.kernel(); return [float(x) for x in mf.dip_moment(unit="Debye", verbose=0)]

def embed(smi, seed=3):
    m = Chem.AddHs(Chem.MolFromSmiles(smi)); cids = AllChem.EmbedMultipleConfs(m, 30, randomSeed=seed)
    res = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=2000); best = min(range(len(cids)), key=lambda i: res[i][1])
    return m, [a.GetSymbol() for a in m.GetAtoms()], np.array(m.GetConformer(cids[best]).GetPositions())


# ------------------------------------------------------------------------------------------------ inversion
# center: index of N/P/S; planar: four atoms whose dihedral is held at 180 (three substituent atoms around the center)
INV = {"NH3": ("N", "ammonia", 0, None), "NHMeEt": ("CNCC", "ethylmethylamine", 0, None), "PH3": ("P", "phosphine", 0, None),
       "PMePrPh": ("C[P@](CCC)c1ccccc1", "(R)-methylpropylphenylphosphine", 0, 2), "SMe3": ("C[S+](C)C", "trimethylsulfonium ion", 1, None)}
def run_inversion(keys=("NH3", "NHMeEt", "PH3", "SMe3")):
    for key in keys:
        smi, name, charge, grid = INV[key]
        p = os.path.join(OUT, f"inv_{key}.json")
        if os.path.exists(p): continue
        t0 = time.time()
        m, sym, X = embed(smi)
        c = [i for i, s in enumerate(sym) if s in "NPS"][0]
        nb = [a.GetIdx() for a in m.GetAtomWithIdx(c).GetNeighbors()]
        assert len(nb) == 3, (key, nb)
        res = {"key": f"inv_{key}", "name": name, "smiles": smi, "charge": charge, "center": c, "neighbors": nb}
        mol = optimize(C4.ks(mk(sym, X, charge=charge)), maxsteps=300); Xm = mol.atom_coords(unit="Ang")
        res["min"] = {"atoms": C4.atoms_of(sym, Xm), **freq_thermo(mol, grid)}; res["hessian_grid_level"] = grid or 4
        res["min"]["e_b3lyp_tz"], res["min"]["e_mp2_tz"] = singles(sym, Xm, charge)
        # planar start: push the center into the plane of its three neighbors
        Xp = Xm.copy(); P3 = Xm[nb]; cen = P3.mean(0); nrm = np.cross(P3[1] - P3[0], P3[2] - P3[0]); nrm /= np.linalg.norm(nrm)
        d = (Xp[c] - cen) @ nrm; Xp[c] -= d * nrm
        for i in range(len(sym)):   # carry hydrogens on the center (NH, PH) along
            if i != c and i not in nb and np.linalg.norm(Xm[i] - Xm[c]) < 1.2: Xp[i] -= d * nrm
        cf = os.path.join(OUT, f"constr_{key}.txt")
        open(cf, "w").write(f"$set\ndihedral {nb[0] + 1} {c + 1} {nb[1] + 1} {nb[2] + 1} 180.0\n")
        mol = optimize(C4.ks(mk(sym, Xp, charge=charge)), maxsteps=300, constraints=cf); Xt = mol.atom_coords(unit="Ang")
        res["ts"] = {"atoms": C4.atoms_of(sym, Xt), **freq_thermo(mol, grid)}
        res["ts"]["e_b3lyp_tz"], res["ts"]["e_mp2_tz"] = singles(sym, Xt, charge)
        res["seconds"] = round(time.time() - t0)
        json.dump(res, open(p, "w"))
        print(key, "imag", res["min"]["n_imag"], res["ts"]["n_imag"], res["ts"]["imag_cm"][:1],
              "barrier MP2", round((res["ts"]["e_mp2_tz"] - res["min"]["e_mp2_tz"]) * HART, 1), "kJ/mol", res["seconds"], "s", flush=True)


# ------------------------------------------------------------------------------------------------ mirror images
MIRROR = {"lactic_R": ("C[C@@H](O)C(=O)O", "(R)-lactic acid"), "ibuprofen_S": ("C[C@H](C(=O)O)c1ccc(CC(C)C)cc1", "(S)-ibuprofen"),
          "propanoic": ("CCC(=O)O", "propanoic acid")}
def reflect(d, key, name):
    sym = [a["el"] for a in d["atoms"]]; X = np.array([a["xyz"] for a in d["atoms"]]); X[:, 0] *= -1
    return C4.surface_record(key, sym, X, {"name": name, "mirror_of": d["key"]})
def run_mirror():
    for key, (smi, name) in MIRROR.items():
        if not os.path.exists(os.path.join(OUT, key + ".json")):
            t0 = time.time(); Q.run(key, smi, OUT); print(key, round(time.time() - t0), "s", flush=True)
        mk_ = key.replace("_R", "_S") if key.endswith("_R") else key.replace("_S", "_R") if key.endswith("_S") else key + "_mirror"
        p = os.path.join(OUT, mk_ + ".json")
        if os.path.exists(p): continue
        d = json.load(open(os.path.join(OUT, key + ".json")))
        nm = name.replace("(R)", "(S)") if "(R)" in name else name.replace("(S)", "(R)") if "(S)" in name else name + ", mirror image"
        r = reflect(d, mk_, nm); json.dump(r, open(p, "w"))
        print(mk_, "E(mirror) - E =", (r["energy_hartree"] - d["energy_hartree"]) * HART, "kJ/mol", flush=True)


# ------------------------------------------------------------------------------------------------ diastereomers
DIA = {"tartaric_RR": ("O=C(O)[C@H](O)[C@@H](O)C(=O)O", "(2R,3R)-tartaric acid"), "tartaric_meso": ("O=C(O)[C@H](O)[C@H](O)C(=O)O", "meso-tartaric acid"),
       "threonine_2S3R": ("C[C@@H](O)[C@H](N)C(=O)O", "(2S,3R)-threonine"), "threonine_2S3S": ("C[C@H](O)[C@H](N)C(=O)O", "(2S,3S)-allothreonine")}
def run_diast():
    work = os.path.join(OUT, "xtb_tmp"); os.makedirs(work, exist_ok=True)
    for key, (smi, name) in DIA.items():
        p = os.path.join(OUT, key + ".json")
        if os.path.exists(p): continue
        t0 = time.time()
        m = Chem.AddHs(Chem.MolFromSmiles(smi)); cids = list(AllChem.EmbedMultipleConfs(m, 60, randomSeed=5))
        mm = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=2000); sym = [a.GetSymbol() for a in m.GetAtoms()]
        low = sorted(zip([e for _, e in mm], cids))[:6]
        xt = sorted((C4.xtb_energy(sym, np.array(m.GetConformer(c).GetPositions()), work) for _, c in low), key=lambda t: t[0])
        best = None
        for e_x, X in xt[:2]:
            mol = optimize(C4.ks(mk(sym, X)), maxsteps=300); mf = C4.ks(mol); e = mf.kernel()
            if best is None or e < best[0]: best = (float(e), mol.atom_coords(unit="Ang"))
        e631, X = best
        e_dft, e_mp2 = singles(sym, X); mu = dipole(sym, X)
        r = C4.surface_record(key, sym, X, {"name": name, "smiles": smi, "e_631gs": e631, "e_b3lyp_tz": e_dft, "e_mp2_tz": e_mp2,
                                             "dipole_D": mu, "mmff_kcal_lowest": float(low[0][0]), "seconds": round(time.time() - t0)})
        json.dump(r, open(p, "w")); print(key, "mu", round(float(np.linalg.norm(mu)), 2), "D", r["seconds"], "s", flush=True)
    # (2S,3S)-tartaric acid: the mirror image of (2R,3R)
    p = os.path.join(OUT, "tartaric_SS.json")
    if not os.path.exists(p):
        d = json.load(open(os.path.join(OUT, "tartaric_RR.json"))); r = reflect(d, "tartaric_SS", "(2S,3S)-tartaric acid")
        sym = [a["el"] for a in r["atoms"]]; X = np.array([a["xyz"] for a in r["atoms"]])
        r["e_b3lyp_tz"], r["e_mp2_tz"] = singles(sym, X); r["dipole_D"] = dipole(sym, X)
        json.dump(r, open(p, "w")); print("tartaric_SS", round((r["e_mp2_tz"] - d["e_mp2_tz"]) * HART, 6), "kJ/mol vs RR", flush=True)


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    for part in sys.argv[1:] or ["inversion", "mirror", "diast"]:
        {"inversion": run_inversion, "phosphine": lambda: run_inversion(("PMePrPh",)), "mirror": run_mirror, "diast": run_diast}[part]()
