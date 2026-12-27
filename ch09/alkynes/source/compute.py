"""Chapter 9 live figure: alkynes, computed. Writes ALK9_OUT/*.json.
  part maps    - charge maps (tools/qcspecies.py): acetylene and the secondary vinylic cation (CH2=C+-CH3), as in the book; and the
                 methyl, vinyl and acetylide anions (Section 9.7).
  part h2      - hydrogenation in two steps (Section 9.5): acetylene, propyne and 2-butyne; their alkenes and alkanes and H2 are
                 copied from the Chapter 7 run. B3LYP-D3(BJ)/6-31G* optimization and analytic frequencies; wB97M-V/def2-TZVP.
  part vinyl   - vinylic cations (Section 9.3): 2-chloropropene -> CH2=C+CH3 + Cl-, chloroethylene -> C2H3+ + Cl-, set beside the
                 Chapter 7 alkyl chlorides (same levels; wB97M-V/def2-TZVPD for ions and chlorides).
  part acid    - gas-phase acidity (Section 9.7): RH -> R- + H+ for methane, ethylene, acetylene and ammonia, all species at
                 wB97M-V/def2-TZVPD on B3LYP-D3(BJ)/6-31+G* geometries (diffuse functions for the anions).
Run: ALK9_OUT=dir python3 compute.py [parts]
"""
import json, os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.join(HERE, "..", "..", "..")
sys.path.insert(0, os.path.join(ROOT, "tools"))
import qcspecies as Q
from pyscf import gto, dft, lib
from pyscf.geomopt.geometric_solver import optimize
from pyscf.hessian import thermo
from rdkit import Chem
from rdkit.Chem import AllChem

OUT = os.environ.get("ALK9_OUT", "alk9_data")
lib.num_threads(int(os.environ.get("NTHREADS", "2")))
SEVEN = os.path.join(OUT, "..", "alk7_data")

def ks(mol, xc="b3lyp"):
    mf = dft.RKS(mol).density_fit(); mf.xc = xc; mf.conv_tol = 1e-10; mf.grids.level = 3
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
    X = np.array(m.GetConformer(cids[best]).GetPositions()) + np.random.default_rng(5).normal(0, 0.03, (len(sym), 3))
    return sym, X, Chem.GetFormalCharge(m)

def species(key, smi, opt_basis="6-31g*", sp_basis="def2-tzvp", geom=None):
    p = os.path.join(OUT, f"sp_{key}.json")
    if os.path.exists(p): return
    t0 = time.time(); sym, X, charge = start(smi)
    if geom is not None: sym, X = list(geom[0]), np.asarray(geom[1], float)
    mol = gto.M(atom=list(zip(sym, X)), basis=opt_basis, charge=charge, unit="Ang", verbose=0)
    res = {"key": key, "smiles": smi, "charge": charge, "opt_basis": opt_basis, "sp_basis": sp_basis}
    if mol.natm > 1:
        mol = optimize(ks(mol), maxsteps=200)
        mf = ks(mol); e = mf.kernel(); assert mf.converged
        fr = thermo.harmonic_analysis(mol, mf.Hessian().kernel(), imaginary_freq=True)
        w = np.asarray(fr["freq_wavenumber"], dtype=complex)
        real = np.array([x for x in fr["freq_au"] if np.isreal(x) and np.real(x) > 0]).real
        th = thermo.thermo(mf, real, 298.15, 101325)
        res.update({"e_b3lyp": float(e), "h_corr": float(th["H_tot"][0] - th["E_elec"][0]), "g_corr": float(th["G_tot"][0] - th["E_elec"][0]),
                    "n_imag": int(np.sum(np.abs(w.imag) > 1)), "imag_cm": [float(abs(x.imag)) for x in w if abs(x.imag) > 1]})
    else:
        res.update({"h_corr": 2.5 * 8.314462618e-3 / 2625.4996 * 298.15, "g_corr": None, "n_imag": 0})
    Xa = mol.atom_coords(unit="Ang")
    res["atoms"] = [{"el": s, "xyz": [round(float(v), 6) for v in x]} for s, x in zip(sym, Xa)]
    mf = ks(gto.M(atom=list(zip(sym, Xa)), basis=sp_basis, charge=charge, unit="Ang", verbose=0), "wb97m_v"); e = mf.kernel(); assert mf.converged
    res["e_wb97mv"] = float(e); res["seconds"] = round(time.time() - t0)
    json.dump(res, open(p, "w")); print(key, "imag", res["n_imag"], res.get("imag_cm"), round(e, 6), res["seconds"], "s", flush=True)

def copy7(keys):
    for k in keys:
        dst = os.path.join(OUT, f"sp_{k}.json"); src = os.path.join(SEVEN, f"sp_{k}.json")
        if not os.path.exists(dst) and os.path.exists(src): json.dump(json.load(open(src)), open(dst, "w"))

def refine(key):
    """a species that optimized to a saddle point: step along the imaginary mode and redo it (as in Chapter 7)"""
    p = os.path.join(OUT, f"sp_{key}.json"); d = json.load(open(p))
    if d.get("n_imag", 0) == 0: return
    t0 = time.time(); sym = [a["el"] for a in d["atoms"]]; X = np.array([a["xyz"] for a in d["atoms"]]); ob = d.get("opt_basis", "6-31g*")
    mol = gto.M(atom=list(zip(sym, X)), basis=ob, charge=d["charge"], unit="Ang", verbose=0); mf = ks(mol); mf.kernel()
    fr = thermo.harmonic_analysis(mol, mf.Hessian().kernel(), imaginary_freq=True)
    w = np.asarray(fr["freq_wavenumber"], dtype=complex); i = int(np.argmax(np.abs(w.imag)))
    v = np.asarray(fr["norm_mode"][i]).reshape(-1, 3); v /= np.abs(v).max()
    mol = optimize(ks(gto.M(atom=list(zip(sym, X + 0.25 * v)), basis=ob, charge=d["charge"], unit="Ang", verbose=0)), maxsteps=200)
    mf = ks(mol); e = mf.kernel(); assert mf.converged
    fr = thermo.harmonic_analysis(mol, mf.Hessian().kernel(), imaginary_freq=True); w = np.asarray(fr["freq_wavenumber"], dtype=complex)
    real = np.array([x for x in fr["freq_au"] if np.isreal(x) and np.real(x) > 0]).real; th = thermo.thermo(mf, real, 298.15, 101325)
    Xa = mol.atom_coords(unit="Ang")
    d.update({"e_b3lyp": float(e), "h_corr": float(th["H_tot"][0] - th["E_elec"][0]), "g_corr": float(th["G_tot"][0] - th["E_elec"][0]),
              "n_imag": int(np.sum(np.abs(w.imag) > 1)), "imag_cm": [float(abs(x.imag)) for x in w if abs(x.imag) > 1],
              "atoms": [{"el": s_, "xyz": [round(float(q), 6) for q in x]} for s_, x in zip(sym, Xa)], "refined_from_saddle": True})
    mf = ks(gto.M(atom=list(zip(sym, Xa)), basis=d["sp_basis"], charge=d["charge"], unit="Ang", verbose=0), "wb97m_v"); d["e_wb97mv"] = float(mf.kernel())
    json.dump(d, open(p, "w")); print("refined", key, "imag", d["n_imag"], round(d["e_wb97mv"], 6), round(time.time() - t0), "s", flush=True)

def run_refine():
    for _ in range(3):
        for f in sorted(os.listdir(OUT)):
            if f.startswith("sp_") and f.endswith(".json") and "_from_ch7" not in f:
                k = f[3:-5]
                if json.load(open(os.path.join(OUT, f))).get("sp_basis"): refine(k)

def run_maps():
    for k, s in (("acetylene", "C#C"), ("vinyl_cation_2", "C=[C+]C"), ("methyl_anion", "[CH3-]"), ("vinyl_anion", "C=[CH-]"), ("acetylide", "C#[C-]")):
        if not os.path.exists(os.path.join(OUT, k + ".json")): Q.run(k, s, OUT)

def run_h2():
    copy7(["H2", "ethylene", "ethane", "propene", "propane", "cis2butene", "trans2butene", "butane"])
    for k, s in (("acetylene", "C#C"), ("propyne", "C#CC"), ("2butyne", "CC#CC")): species(k, s)

def run_vinyl():
    copy7(["CH3Cl", "C2H5Cl", "iPrCl", "tBuCl", "CH3+", "C2H5+", "iPr+", "tBu+", "Cl-"])
    for k, s in (("2chloropropene", "C=C(C)Cl"), ("chloroethylene", "C=CCl"), ("propen2yl+", "C=[C+]C"), ("vinyl+", "C=[CH+]")):
        species(k, s, sp_basis="def2-tzvpd")

def run_fix():
    """review fixes (Dec 2026): the methyl anion map from a pyramidal start (the first run, from RDKit's planar start, stayed on
    the planar inversion saddle); a frequency check on every map structure; the bridged (nonclassical) vinyl cation."""
    old = os.path.join(OUT, "methyl_anion.json")
    if os.path.exists(old) and not json.load(open(old)).get("pyramidal_start"): os.replace(old, os.path.join(OUT, "methyl_anion_planar_old.json"))
    am = json.load(open(os.path.join(OUT, "sp_a_methyl-.json")))
    geo_ = ([a["el"] for a in am["atoms"]], [a["xyz"] for a in am["atoms"]])
    Q.run("methyl_anion", "[CH3-]", OUT, geom=geo_, freq=True, extra={"pyramidal_start": True})
    for k in ("acetylene", "vinyl_cation_2", "vinyl_anion", "acetylide"):
        p = os.path.join(OUT, k + ".json"); d = json.load(open(p))
        if "n_imag" in d: continue
        mol = gto.M(atom=[(a["el"], a["xyz"]) for a in d["atoms"]], basis=Q.OPT_BASIS, charge=d.get("charge", 0), unit="Ang", verbose=0)
        d.update(Q.imag_check(mol)); json.dump(d, open(p, "w")); print(k, "imag", d["n_imag"], d["imag_cm"], flush=True)
    # bridged C2H3+: the bridging H over the middle of the C-C bond, terminal H atoms bent away from it (C2v)
    sym = ["C", "C", "H", "H", "H"]
    X = [[-0.61, 0, 0], [0.61, 0, 0], [0.0, 1.12, 0.02], [-1.67, -0.18, 0], [1.67, -0.18, 0]]
    species("vinyl+_bridged", "C=[CH+]", sp_basis="def2-tzvpd", geom=(sym, X))

def run_acid():
    for k, s in (("a_methane", "C"), ("a_methyl-", "[CH3-]"), ("a_ethylene", "C=C"), ("a_vinyl-", "C=[CH-]"), ("a_acetylene", "C#C"),
                 ("a_acetylide-", "C#[C-]"), ("a_ammonia", "N"), ("a_amide-", "[NH2-]")):
        species(k, s, opt_basis="6-31+g*", sp_basis="def2-tzvpd")


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    for part in sys.argv[1:] or ["maps", "h2", "vinyl", "acid"]:
        {"maps": run_maps, "h2": run_h2, "vinyl": run_vinyl, "acid": run_acid, "refine": run_refine, "fix": run_fix}[part]()
