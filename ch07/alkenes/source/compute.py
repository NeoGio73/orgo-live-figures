"""Chapter 7 live figure: alkenes, computed. Writes ALK7_OUT/*.json.
  part hydrog - heats of hydrogenation (Table 7.2): the alkenes, their alkanes and H2. Lowest MMFF94 conformer, B3LYP-D3(BJ)/6-31G*
                optimization and analytic harmonic frequencies (thermal enthalpy at 298.15 K); single points at wB97M-V/def2-TZVP.
  part cation - gas-phase heterolysis R-Cl -> R+ + Cl- for methyl, ethyl, isopropyl and tert-butyl chloride (Section 7.9):
                same geometry and frequency level; single points at wB97M-V/def2-TZVPD (diffuse functions for chloride).
                Charge maps of the four cations (tools/qcspecies.py, on one shared scale).
  part twist  - turning ethylene's pi bond (Section 7.4): rigid torsion scan of one CH2 group, 0 to 90 degrees in 10-degree steps,
                at the B3LYP-D3(BJ)/6-31G* geometry of planar ethylene; CASSCF(2,2)/cc-pVTZ (the pi pair in pi and pi*, so the
                twisted diradical is described properly) and strongly contracted NEVPT2 on top; pi natural-orbital occupations.
Run: ALK7_OUT=dir python3 compute.py [parts: hydrog cation twist]
"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..", "..")
sys.path.insert(0, os.path.join(ROOT, "tools"))
import qcspecies as Q
from pyscf import gto, dft, scf, mcscf, mrpt, lib
from pyscf.geomopt.geometric_solver import optimize
from pyscf.hessian import thermo
from rdkit import Chem
from rdkit.Chem import AllChem

OUT = os.environ.get("ALK7_OUT", "alk7_data")
lib.num_threads(int(os.environ.get("NTHREADS", "2")))
HART = 2625.4996

HYD = {"H2": "[H][H]", "ethylene": "C=C", "ethane": "CC", "propene": "C=CC", "propane": "CCC",
       "cis2butene": "C/C=C\\C", "trans2butene": "C/C=C/C", "butane": "CCCC", "isobutene": "C=C(C)C", "isobutane": "CC(C)C",
       "2m2butene": "CC=C(C)C", "2mbutane": "CCC(C)C", "tetramethylethylene": "CC(C)=C(C)C", "23dmbutane": "CC(C)C(C)C",
       "1butene": "C=CCC"}
CAT = {"CH3Cl": ("CCl", 0), "C2H5Cl": ("CCCl", 0), "iPrCl": ("CC(C)Cl", 0), "tBuCl": ("CC(C)(C)Cl", 0),
       "CH3+": ("[CH3+]", 1), "C2H5+": ("C[CH2+]", 1), "iPr+": ("C[CH+]C", 1), "tBu+": ("C[C+](C)C", 1), "Cl-": ("[Cl-]", -1)}
MAPS = {"methyl_cation": "[CH3+]", "ethyl_cation": "C[CH2+]", "isopropyl_cation": "C[CH+]C", "tbutyl_cation": "C[C+](C)C"}

def ks(mol, xc="b3lyp", grid=3):
    mf = dft.RKS(mol).density_fit(); mf.xc = xc; mf.conv_tol = 1e-10; mf.grids.level = grid
    if xc == "b3lyp": mf.disp = "d3bj"
    if xc == "wb97m_v": mf.nlc = "vv10"; mf.nlcgrids.level = 1
    return mf

def start(smi):
    m = Chem.AddHs(Chem.MolFromSmiles(smi)); sym = [a.GetSymbol() for a in m.GetAtoms()]
    if m.GetNumAtoms() == 1: return sym, np.zeros((1, 3)), Chem.GetFormalCharge(m)
    cids = list(AllChem.EmbedMultipleConfs(m, 20, randomSeed=11))
    try:
        res = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=2000); best = min(range(len(cids)), key=lambda i: res[i][1])
    except Exception: best = 0
    X = np.array(m.GetConformer(cids[best]).GetPositions()) + np.random.default_rng(5).normal(0, 0.01, (len(sym), 3))
    return sym, X, Chem.GetFormalCharge(m)

def species(key, smi, sp_basis):
    p = os.path.join(OUT, f"sp_{key}.json")
    if os.path.exists(p): return
    t0 = time.time(); sym, X, charge = start(smi)
    mol = gto.M(atom=list(zip(sym, X)), basis="6-31g*", charge=charge, unit="Ang", verbose=0)
    res = {"key": key, "smiles": smi, "charge": charge}
    if mol.natm > 1:
        mol = optimize(ks(mol), maxsteps=200)
        mf = ks(mol); e = mf.kernel(); assert mf.converged
        fr = thermo.harmonic_analysis(mol, mf.Hessian().kernel(), imaginary_freq=True)
        w = np.asarray(fr["freq_wavenumber"], dtype=complex)
        real = np.array([x for x in fr["freq_au"] if np.isreal(x) and np.real(x) > 0]).real
        th = thermo.thermo(mf, real, 298.15, 101325)
        res.update({"e_b3lyp_631gs": float(e), "h_corr": float(th["H_tot"][0] - th["E_elec"][0]), "g_corr": float(th["G_tot"][0] - th["E_elec"][0]),
                    "zpe": float(th["ZPE"][0]), "n_imag": int(np.sum(np.abs(w.imag) > 1)), "imag_cm": [float(abs(x.imag)) for x in w if abs(x.imag) > 1]})
    else:
        res.update({"h_corr": 2.5 * 8.314462618e-3 / HART * 298.15, "g_corr": None, "zpe": 0.0, "n_imag": 0})
    Xa = mol.atom_coords(unit="Ang")
    res["atoms"] = [{"el": s, "xyz": [round(float(v), 6) for v in x]} for s, x in zip(sym, Xa)]
    mf = ks(gto.M(atom=list(zip(sym, Xa)), basis=sp_basis, charge=charge, unit="Ang", verbose=0), "wb97m_v"); e = mf.kernel(); assert mf.converged
    res["e_wb97mv"] = float(e); res["sp_basis"] = sp_basis; res["seconds"] = round(time.time() - t0)
    json.dump(res, open(p, "w")); print(key, "imag", res["n_imag"], round(e, 6), res["seconds"], "s", flush=True)

def refine(key, sp_basis):
    """A species that optimized to a saddle point (one imaginary frequency, here a methyl torsion): step along that mode and redo it."""
    p = os.path.join(OUT, f"sp_{key}.json"); d = json.load(open(p))
    if d.get("n_imag", 0) == 0: return
    t0 = time.time(); sym = [a["el"] for a in d["atoms"]]; X = np.array([a["xyz"] for a in d["atoms"]])
    mol = gto.M(atom=list(zip(sym, X)), basis="6-31g*", charge=d["charge"], unit="Ang", verbose=0)
    mf = ks(mol); mf.kernel()
    fr = thermo.harmonic_analysis(mol, mf.Hessian().kernel(), imaginary_freq=True)
    w = np.asarray(fr["freq_wavenumber"], dtype=complex); i = int(np.argmax(np.abs(w.imag)))
    v = np.asarray(fr["norm_mode"][i]).reshape(-1, 3); v /= np.abs(v).max()
    mol = gto.M(atom=list(zip(sym, X + 0.25 * v)), basis="6-31g*", charge=d["charge"], unit="Ang", verbose=0)
    mol = optimize(ks(mol), maxsteps=200)
    mf = ks(mol); e = mf.kernel(); assert mf.converged
    fr = thermo.harmonic_analysis(mol, mf.Hessian().kernel(), imaginary_freq=True)
    w = np.asarray(fr["freq_wavenumber"], dtype=complex)
    real = np.array([x for x in fr["freq_au"] if np.isreal(x) and np.real(x) > 0]).real
    th = thermo.thermo(mf, real, 298.15, 101325)
    Xa = mol.atom_coords(unit="Ang")
    d.update({"e_b3lyp_631gs": float(e), "h_corr": float(th["H_tot"][0] - th["E_elec"][0]), "g_corr": float(th["G_tot"][0] - th["E_elec"][0]),
              "zpe": float(th["ZPE"][0]), "n_imag": int(np.sum(np.abs(w.imag) > 1)), "imag_cm": [float(abs(x.imag)) for x in w if abs(x.imag) > 1],
              "atoms": [{"el": s_, "xyz": [round(float(q), 6) for q in x]} for s_, x in zip(sym, Xa)], "refined_from_saddle": True})
    mf = ks(gto.M(atom=list(zip(sym, Xa)), basis=sp_basis, charge=d["charge"], unit="Ang", verbose=0), "wb97m_v"); d["e_wb97mv"] = float(mf.kernel()); assert mf.converged
    json.dump(d, open(p, "w")); print("refined", key, "imag", d["n_imag"], round(d["e_wb97mv"], 6), round(time.time() - t0), "s", flush=True)

def run_refine():
    for _ in range(3):   # one mode per round
        for k in HYD: refine(k, "def2-tzvp")
        for k in CAT: refine(k, "def2-tzvpd")

def run_hydrog():
    for k, s in HYD.items(): species(k, s, "def2-tzvp")

def run_cation():
    for k, (s, _) in CAT.items(): species(k, s, "def2-tzvpd")
    for k, s in MAPS.items():
        if not os.path.exists(os.path.join(OUT, k + ".json")): Q.run(k, s, OUT)

def run_twist():
    p = os.path.join(OUT, "twist.json")
    if os.path.exists(p): return
    d = json.load(open(os.path.join(OUT, "sp_ethylene.json")))
    sym = [a["el"] for a in d["atoms"]]; X = np.array([a["xyz"] for a in d["atoms"]])
    c = [i for i, s in enumerate(sym) if s == "C"]; ax = X[c[1]] - X[c[0]]; ax /= np.linalg.norm(ax)
    # the H atoms on the second carbon
    h2 = [i for i, s in enumerate(sym) if s == "H" and np.linalg.norm(X[i] - X[c[1]]) < 1.2]
    def rot(v, th):
        k = ax; return v * np.cos(th) + np.cross(k, v) * np.sin(th) + k * (k @ v) * (1 - np.cos(th))
    rows = []
    for deg in range(0, 91, 10):
        Y = X.copy()
        for i in h2: Y[i] = X[c[1]] + rot(X[i] - X[c[1]], np.radians(deg))
        mol = gto.M(atom=list(zip(sym, Y)), basis="cc-pvtz", unit="Ang", verbose=0)
        hf = scf.RHF(mol).run(conv_tol=1e-10)
        mc = mcscf.CASSCF(hf, 2, 2); mc.fix_spin_(ss=0)
        mc.kernel()   # fresh RHF guess at each angle: pi and pi* stay the HOMO and LUMO by symmetry
        e_nev = float(mc.e_tot + mrpt.NEVPT(mc).kernel())
        occ = mc.mo_occ[mc.ncore:mc.ncore + 2] if hasattr(mc, "mo_occ") and mc.mo_occ is not None else None
        rows.append({"deg": deg, "e_casscf": float(mc.e_tot), "e_nevpt2": e_nev, "pi_occ": [float(x) for x in (occ if occ is not None else [])]})
        print("twist", deg, round((rows[-1]["e_casscf"] - rows[0]["e_casscf"]) * HART, 1), round((e_nev - rows[0]["e_nevpt2"]) * HART, 1), rows[-1]["pi_occ"], flush=True)
    json.dump({"atoms": d["atoms"], "rows": rows, "level": "CASSCF(2,2) and SC-NEVPT2 / cc-pVTZ, rigid scan at the B3LYP-D3(BJ)/6-31G* planar geometry"}, open(p, "w"))


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    for part in sys.argv[1:] or ["hydrog", "cation", "twist"]:
        {"hydrog": run_hydrog, "cation": run_cation, "twist": run_twist, "refine": run_refine}[part]()
