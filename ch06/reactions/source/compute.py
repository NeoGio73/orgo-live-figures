"""Chapter 6 live figure: organic reactions, computed. Writes REACT6_OUT/*.json.
  part maps - charge maps (tools/qcspecies.py: B3LYP/6-31G* geometry, B3LYP/6-31+G* surface) of nucleophiles and electrophiles:
              chloromethane, methyllithium, ethylene, water, ammonia, formaldehyde, methanol, HCl (the Pople basis sets have no bromine).
  part dft  - every species for the bond strengths of Table 6.3, the ethylene + HBr equilibrium, and the radical chlorination
              of methane: M06-2X/def2-SVP geometries and harmonic frequencies (Hessians by finite differences of analytic
              gradients), thermal corrections at 298.15 K and 1 atm; single points at wB97M-V/def2-TZVP. Radicals: UKS.
              The transition states of Cl + CH4 -> HCl + CH3 and CH3 + Cl2 -> CH3Cl + Cl are searched with geomeTRIC from
              linear guesses (exactly one imaginary frequency required).
  part cc   - CCSD(T)/cc-pVTZ single points (frozen core; RHF, or ROHF orbitals with UCCSD(T) for open shells) for species with
              at most three heavy atoms (open shells: at most five atoms, for memory), smallest first.
Run: REACT6_OUT=dir python3 compute.py [parts: maps dft cc]
"""
import json, os, sys, time, tempfile
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..", "..")
sys.path.insert(0, os.path.join(ROOT, "tools"))
import qcspecies as Q
from pyscf import gto, dft, scf, cc, lib
from pyscf.geomopt.geometric_solver import optimize
from pyscf.hessian import thermo
from rdkit import Chem
from rdkit.Chem import AllChem

OUT = os.environ.get("REACT6_OUT", "react6_data")
lib.num_threads(int(os.environ.get("NTHREADS", "2")))
HART = 2625.4996
CORE = {"H": 0, "Li": 0, "C": 1, "N": 1, "O": 1, "F": 1, "Cl": 5, "Br": 14}

MAPS = {"chloromethane": "CCl", "methyllithium": "[Li]C", "ethylene": "C=C", "water": "O", "ammonia": "N",
        "formaldehyde": "C=O", "methanol": "CO", "hcl": "Cl"}

# key: (SMILES, unpaired electrons)
SP = {"H": ("[H]", 1), "F": ("[F]", 1), "Cl": ("[Cl]", 1), "Br": ("[Br]", 1),
      "H2": ("[H][H]", 0), "HF": ("F", 0), "HCl": ("Cl", 0), "HBr": ("Br", 0), "Cl2": ("ClCl", 0), "Br2": ("BrBr", 0),
      "CH4": ("C", 0), "CH3": ("[CH3]", 1), "CH3Cl": ("CCl", 0), "CH3Br": ("CBr", 0), "CH3OH": ("CO", 0), "CH3NH2": ("CN", 0),
      "OH": ("[OH]", 1), "NH2": ("[NH2]", 1), "H2O": ("O", 0), "NH3": ("N", 0), "CH3O": ("C[O]", 1), "H2O2": ("OO", 0),
      "C2H6": ("CC", 0), "C2H5": ("C[CH2]", 1), "C2H5Br": ("CCBr", 0), "C2H4": ("C=C", 0), "C2H3": ("C=[CH]", 1), "CH2": ("[CH2]", 2),
      "C3H8": ("CCC", 0), "iPr": ("C[CH]C", 1), "isobutane": ("CC(C)C", 0), "tBu": ("C[C](C)C", 1),
      "propene": ("C=CC", 0), "allyl": ("C=C[CH2]", 1)}
# Table 6.3 bonds: (label, molecule, fragments, textbook D in kJ/mol)
BDE = [("H–H", "H2", ["H", "H"], 436), ("H–F", "HF", ["H", "F"], 570), ("H–Cl", "HCl", ["H", "Cl"], 431), ("H–Br", "HBr", ["H", "Br"], 366),
       ("Cl–Cl", "Cl2", ["Cl", "Cl"], 242), ("Br–Br", "Br2", ["Br", "Br"], 194), ("CH₃–H", "CH4", ["CH3", "H"], 439),
       ("CH₃–Cl", "CH3Cl", ["CH3", "Cl"], 350), ("CH₃–Br", "CH3Br", ["CH3", "Br"], 294), ("CH₃–OH", "CH3OH", ["CH3", "OH"], 385),
       ("CH₃–NH₂", "CH3NH2", ["CH3", "NH2"], 386), ("C₂H₅–H", "C2H6", ["C2H5", "H"], 421), ("C₂H₅–Br", "C2H5Br", ["C2H5", "Br"], 293),
       ("(CH₃)₂CH–H", "C3H8", ["iPr", "H"], 410), ("(CH₃)₃C–H", "isobutane", ["tBu", "H"], 400), ("H₂C=CH–H", "C2H4", ["C2H3", "H"], 464),
       ("H₂C=CHCH₂–H", "propene", ["allyl", "H"], 369), ("CH₃–CH₃", "C2H6", ["CH3", "CH3"], 377), ("H₂C=CH₂", "C2H4", ["CH2", "CH2"], 728),
       ("HO–H", "H2O", ["OH", "H"], 497), ("HO–OH", "H2O2", ["OH", "OH"], 211), ("CH₃O–H", "CH3OH", ["CH3O", "H"], 440), ("NH₂–H", "NH3", ["NH2", "H"], 450)]

def ks(mol, xc="m062x"):
    mf = (dft.UKS(mol) if mol.spin else dft.RKS(mol)).density_fit()
    mf.xc = xc; mf.conv_tol = 1e-10; mf.max_cycle = 300; mf.grids.level = 5
    if xc == "wb97m_v": mf.nlc = "vv10"; mf.grids.level = 3; mf.nlcgrids.level = 1   # VV10 on a coarse grid: its cost dominates otherwise
    return mf

def geom(smi, seed=7):
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    if m.GetNumAtoms() == 1: return [m.GetAtomWithIdx(0).GetSymbol()], np.zeros((1, 3))
    cids = AllChem.EmbedMultipleConfs(m, 10, randomSeed=seed)
    if m.GetNumAtoms() > 2:
        try:
            res = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=2000); best = min(range(len(cids)), key=lambda i: res[i][1])
        except Exception: best = 0
    else: best = 0
    X = np.array(m.GetConformer(cids[best]).GetPositions())
    X += np.random.default_rng(3).normal(0, 0.03, X.shape)   # break symmetry, so the optimizer can't stay on a saddle (linear CH2, linear vinyl)
    return [a.GetSymbol() for a in m.GetAtoms()], X

def fd_hessian(mol, step=0.005):
    """Hessian (natm, natm, 3, 3) in hartree/bohr^2 by forward differences of analytic gradients (grid level 4), symmetrized"""
    X0 = mol.atom_coords(); n = mol.natm; H = np.zeros((n, 3, n, 3))
    mf0 = ks(mol); mf0.grids.level = 4; mf0.kernel(); dm0 = mf0.make_rdm1(); g0 = mf0.nuc_grad_method().kernel()   # the undisplaced density starts every displaced SCF
    for a in range(n):
        for k in range(3):
            X = X0.copy(); X[a, k] += step
            m2 = mol.set_geom_(X, unit="Bohr", inplace=False); mf = ks(m2); mf.grids.level = 4; mf.kernel(dm0=dm0); assert mf.converged
            H[a, k] = (mf.nuc_grad_method().kernel() - g0) / step
    H = 0.5 * (H + H.transpose(2, 3, 0, 1))
    return H.transpose(0, 2, 1, 3)

def thermo_of(mol, mf, H=None):
    T, R = 298.15, 8.314462618e-3 / HART   # R in hartree/K
    if mol.natm == 1:
        return {"zpe": 0.0, "h_corr": 2.5 * R * T, "g_corr": None, "freqs_cm": [], "n_imag": 0}
    if H is None: H = fd_hessian(mol)
    fr = thermo.harmonic_analysis(mol, H, imaginary_freq=True)
    w = np.asarray(fr["freq_wavenumber"], dtype=complex)
    real = np.array([x for x in fr["freq_au"] if np.isreal(x) and np.real(x) > 0]).real
    th = thermo.thermo(mf, real, T, 101325)
    return {"zpe": float(th["ZPE"][0]), "h_corr": float(th["H_tot"][0] - th["E_elec"][0]), "g_corr": float(th["G_tot"][0] - th["E_elec"][0]),
            "s_tot": float(th["S_tot"][0]), "freqs_cm": [float(np.real(x)) for x in w if abs(x.imag) < 1], "imag_cm": [float(abs(x.imag)) for x in w if abs(x.imag) >= 1],
            "n_imag": int(np.sum(np.abs(w.imag) >= 1)), "_H": H}

def sp_wb97mv(sym, X, spin):
    mf = ks(gto.M(atom=list(zip(sym, X)), basis="def2-tzvp", spin=spin, unit="Ang", verbose=0), "wb97m_v"); e = mf.kernel(); assert mf.converged
    return float(e)

def finish(key, sym, X, spin, mol, extra=None, H=None):
    mf = ks(mol); e = mf.kernel(); assert mf.converged, key
    th = thermo_of(mol, mf, H); th.pop("_H", None)
    res = {"key": key, "spin": spin, "atoms": [{"el": s, "xyz": [round(float(v), 6) for v in x]} for s, x in zip(sym, X)],
           "e_m062x_svp": float(e), "e_wb97mv_tz": sp_wb97mv(sym, X, spin), "wb97mv_grid": WGRID, **th, **(extra or {})}
    return res

WGRID = "3/1"   # wB97M-V grid levels (main/VV10)
def refresh_sp(p):
    d = json.load(open(p))
    if "atoms" in d and d.get("wb97mv_grid") != WGRID:
        d["e_wb97mv_tz"] = sp_wb97mv([a["el"] for a in d["atoms"]], np.array([a["xyz"] for a in d["atoms"]]), d["spin"]); d["wb97mv_grid"] = WGRID
        json.dump(d, open(p, "w")); print(d["key"], "wB97M-V redone", flush=True)
def run_species(key):
    p = os.path.join(OUT, f"sp_{key}.json")
    if os.path.exists(p): refresh_sp(p); return
    t0 = time.time(); smi, spin = SP[key]; sym, X = geom(smi)
    mol = gto.M(atom=list(zip(sym, X)), basis="def2-svp", spin=spin, unit="Ang", verbose=0)
    if mol.natm > 1: mol = optimize(ks(mol), maxsteps=200)
    X = mol.atom_coords(unit="Ang")
    res = finish(key, sym, X, spin, mol, {"smiles": smi})
    res["seconds"] = round(time.time() - t0); json.dump(res, open(p, "w"))
    print(key, "imag", res["n_imag"], round(res["e_wb97mv_tz"], 6), res["seconds"], "s", flush=True)

def run_ts(key, sym, X, spin, name):
    p = os.path.join(OUT, f"sp_{key}.json")
    if os.path.exists(p): return
    t0 = time.time()
    mol = gto.M(atom=list(zip(sym, X)), basis="def2-svp", spin=spin, unit="Ang", verbose=0)
    H = fd_hessian(mol)
    hf = tempfile.NamedTemporaryFile("w", suffix=".txt", delete=False); np.savetxt(hf, H.transpose(0, 2, 1, 3).reshape(3 * mol.natm, 3 * mol.natm)); hf.close()
    try:
        ts = optimize(ks(mol), maxsteps=150, transition=True, hessian="file:" + hf.name)
    except Exception as ex:
        json.dump({"key": key, "failed": str(ex)[:300]}, open(p, "w")); print(key, "TS search failed:", ex, flush=True); return
    Xt = ts.atom_coords(unit="Ang")
    res = finish(key, sym, Xt, spin, ts, {"name": name})
    res["seconds"] = round(time.time() - t0); json.dump(res, open(p, "w"))
    print(key, "imag", res["n_imag"], res.get("imag_cm"), round(res["e_wb97mv_tz"], 6), res["seconds"], "s", flush=True)

def run_dft():
    for k in SP: run_species(k)
    # Cl + CH4 -> HCl + CH3: Cl...H...C collinear, the CH3 group flattening
    sym = ["C", "H", "H", "H", "H", "Cl"]
    X = np.array([[0, 0, 0], [0, 0, 1.40], [1.05, 0, -0.30], [-0.525, 0.909, -0.30], [-0.525, -0.909, -0.30], [0, 0, 2.85]])
    run_ts("ts_abstraction", sym, X, 1, "Cl···H···CH₃ transition state")
    # CH3 + Cl2 -> CH3Cl + Cl: C...Cl...Cl collinear
    sym = ["C", "H", "H", "H", "Cl", "Cl"]
    X = np.array([[0, 0, 0], [1.07, 0, 0.10], [-0.535, 0.927, 0.10], [-0.535, -0.927, 0.10], [0, 0, -2.40], [0, 0, -4.55]])
    run_ts("ts_transfer", sym, X, 1, "H₃C···Cl···Cl transition state")

def run_cc():
    keys = [k for k in os.listdir(OUT) if k.startswith("sp_")]
    recs = sorted((json.load(open(os.path.join(OUT, k))) for k in keys), key=lambda d: len(d.get("atoms", [])) * 10 + sum(a["el"] != "H" for a in d.get("atoms", [])))
    for d in recs:
        if "atoms" not in d or "ccsdt" in d: continue
        if sum(a["el"] != "H" for a in d["atoms"]) > 3: continue
        if d["spin"] and len(d["atoms"]) > 5: continue   # open-shell UCCSD with cc-pVTZ beyond five atoms runs out of this machine's 7 GB
        t0 = time.time(); sym = [a["el"] for a in d["atoms"]]; spin = d["spin"]
        mol = gto.M(atom=[(a["el"], a["xyz"]) for a in d["atoms"]], basis="cc-pvtz", spin=spin, unit="Ang", verbose=0, max_memory=3000)
        if mol.nelectron == 1:
            mf = scf.ROHF(mol).run(); e = float(mf.e_tot)
        else:
            mf = (scf.ROHF(mol) if spin else scf.RHF(mol)).run(conv_tol=1e-10); assert mf.converged
            if spin: mf = scf.addons.convert_to_uhf(mf); c = cc.UCCSD(mf)
            else: c = cc.CCSD(mf)
            c.frozen = sum(CORE[s] for s in sym); c.conv_tol = 1e-8; c.kernel(); assert c.converged
            e = float(c.e_tot + c.ccsd_t())
        d["ccsdt"] = e; d["ccsdt_seconds"] = round(time.time() - t0)
        json.dump(d, open(os.path.join(OUT, "sp_" + d["key"] + ".json"), "w")); print(d["key"], "CCSD(T)", round(e, 6), d["ccsdt_seconds"], "s", flush=True)

def run_maps():
    for k, s in MAPS.items():
        if not os.path.exists(os.path.join(OUT, k + ".json")):
            t0 = time.time(); Q.run(k, s, OUT); print(k, round(time.time() - t0), "s", flush=True)


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    for part in sys.argv[1:] or ["maps", "dft", "cc"]:
        {"maps": run_maps, "dft": run_dft, "cc": run_cc}[part]()
