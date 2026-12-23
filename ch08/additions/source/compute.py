"""Chapter 8 live figure: alkene additions, computed. Writes ALK8_OUT/*.json.
  part thermo   - the energy of each addition to ethylene in the chapter (H2, Cl2, Br2, H2O; epoxidation by O2 and epoxide hydrolysis;
                  one polymerization step modelled as butane + ethylene -> hexane). Lowest MMFF94 conformers; B3LYP-D3(BJ)/6-31G*
                  (def2-SVP for bromine) optimization and analytic harmonic frequencies; single points at wB97M-V/def2-TZVP.
                  ethylene, ethane, H2 and butane are copied from the Chapter 7 run (same levels).
  part maps     - charge maps of dichlorocarbene beside the methyl cation (tools/qcspecies.py; the cation is copied from Chapter 7).
  part bromo    - bromonium ions of ethylene, propene and 2-methylpropene: B3LYP-D3(BJ)/def2-SVP optimization from a bridged start,
                  analytic frequencies, IAO charges; how lopsided the C-Br bonds become.
  part hbts     - hydroboration of propene by BH3: the two four-centre transition states (boron to C1 or to C2), located with geomeTRIC
                  at B3LYP-D3(BJ)/6-31G* from a numerical starting Hessian, checked by analytic frequencies; single points at
                  wB97M-V/def2-TZVP; IAO charges on the two alkene carbons.
Run: ALK8_OUT=dir python3 compute.py [parts]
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

OUT = os.environ.get("ALK8_OUT", "alk8_data")
lib.num_threads(int(os.environ.get("NTHREADS", "2")))
HART = 2625.4996

TH = {"Cl2": "ClCl", "Br2": "BrBr", "dichloroethane": "ClCCCl", "dibromoethane": "BrCCBr", "water": "O", "ethanol": "CCO",
      "O2": "O=O", "oxirane": "C1CO1", "ethylene_glycol": "OCCO", "hexane": "CCCCCC", "propene": "C=CC", "BH3": "B"}

def ks(mol, xc="b3lyp", grid=3):
    mf = (dft.UKS(mol) if mol.spin else dft.RKS(mol)).density_fit(); mf.xc = xc; mf.conv_tol = 1e-10; mf.grids.level = grid
    if xc == "b3lyp": mf.disp = "d3bj"
    if xc == "wb97m_v": mf.nlc = "vv10"; mf.nlcgrids.level = 1
    return mf

def start(smi, seed=11):
    m = Chem.AddHs(Chem.MolFromSmiles(smi)); sym = [a.GetSymbol() for a in m.GetAtoms()]
    if m.GetNumAtoms() == 1: return sym, np.zeros((1, 3)), Chem.GetFormalCharge(m)
    cids = list(AllChem.EmbedMultipleConfs(m, 30, randomSeed=seed))
    try:
        res = AllChem.MMFFOptimizeMoleculeConfs(m, maxIters=2000); best = min(range(len(cids)), key=lambda i: res[i][1])
    except Exception: best = 0
    X = np.array(m.GetConformer(cids[best]).GetPositions()) + np.random.default_rng(5).normal(0, 0.01, (len(sym), 3))
    return sym, X, Chem.GetFormalCharge(m)

def freqs(mol, mf):
    fr = thermo.harmonic_analysis(mol, mf.Hessian().kernel(), imaginary_freq=True)
    w = np.asarray(fr["freq_wavenumber"], dtype=complex)
    real = np.array([x for x in fr["freq_au"] if np.isreal(x) and np.real(x) > 0]).real
    th = thermo.thermo(mf, real, 298.15, 101325)
    return {"h_corr": float(th["H_tot"][0] - th["E_elec"][0]), "g_corr": float(th["G_tot"][0] - th["E_elec"][0]),
            "s_tot": float(th["S_tot"][0]), "zpe": float(th["ZPE"][0]), "n_imag": int(np.sum(np.abs(w.imag) > 1)),
            "imag_cm": [float(abs(x.imag)) for x in w if abs(x.imag) > 1], "real_au": [float(x) for x in real]}, fr

def species(key, smi, sym=None, X=None, charge=0, spin=0, sp=True):
    p = os.path.join(OUT, f"sp_{key}.json")
    if os.path.exists(p): return json.load(open(p))
    t0 = time.time()
    if sym is None: sym, X, charge = start(smi)
    ob = "def2-svp" if "Br" in sym else "6-31g*"
    mol = gto.M(atom=list(zip(sym, X)), basis=ob, charge=charge, spin=spin, unit="Ang", verbose=0)
    res = {"key": key, "smiles": smi, "charge": charge, "spin": spin, "opt_basis": ob}
    if mol.natm > 1:
        mol = optimize(ks(mol), maxsteps=200)
        mf = ks(mol); e = mf.kernel(); assert mf.converged
        f, _ = freqs(mol, mf); res.update(f); res["e_b3lyp"] = float(e)
        try: res["iao_charges"] = [round(float(v), 3) for v in Q.iao_charges(mol, mf)]
        except Exception: pass
    Xa = mol.atom_coords(unit="Ang")
    res["atoms"] = [{"el": s, "xyz": [round(float(v), 6) for v in x]} for s, x in zip(sym, Xa)]
    if sp:
        mf = ks(gto.M(atom=list(zip(sym, Xa)), basis="def2-tzvp", charge=charge, spin=spin, unit="Ang", verbose=0), "wb97m_v"); e = mf.kernel(); assert mf.converged
        res["e_wb97mv"] = float(e)
    res["seconds"] = round(time.time() - t0)
    json.dump(res, open(p, "w")); print(key, "imag", res.get("n_imag"), res.get("e_wb97mv"), res["seconds"], "s", flush=True)
    return res

def run_thermo():
    for k, s in TH.items(): species(k, s, spin=2 if k == "O2" else 0)

def run_maps():
    """singlet dichlorocarbene from a bent start (a straight start keeps the linear shape by symmetry)"""
    p = os.path.join(OUT, "dichlorocarbene.json")
    if os.path.exists(p) and json.load(open(p)).get("bent_start"): return
    if os.path.exists(p): os.remove(p)
    a = np.radians(110.0); g = [("C", (0.0, 0.0, 0.0)), ("Cl", (1.72 * np.sin(a / 2), 1.72 * np.cos(a / 2), 0.0)), ("Cl", (-1.72 * np.sin(a / 2), 1.72 * np.cos(a / 2), 0.03))]
    orig = Q.start; Q.start = lambda smi: (g, 0)
    try: Q.run("dichlorocarbene", "Cl[C]Cl", OUT)
    finally: Q.start = orig
    d = json.load(open(p)); d["bent_start"] = True; json.dump(d, open(p, "w"))

def alk(key):
    d = json.load(open(os.path.join(OUT, f"sp_{key}.json")))
    return [a["el"] for a in d["atoms"]], np.array([a["xyz"] for a in d["atoms"]])

def cc_frame(sym, X):
    """the C=C pair (shortest C-C bond) and the normal to the alkene plane"""
    cs = [i for i, s in enumerate(sym) if s == "C"]
    a, b = min(((i, j) for i in cs for j in cs if i < j), key=lambda p: np.linalg.norm(X[p[0]] - X[p[1]]))
    nb = [k for k in range(len(sym)) if k not in (a, b) and min(np.linalg.norm(X[k] - X[a]), np.linalg.norm(X[k] - X[b])) < 1.6]
    P = X[[a, b] + nb] - X[[a, b] + nb].mean(0); n = np.linalg.svd(P)[2][-1]
    return a, b, n / np.linalg.norm(n)

def run_bromo():
    for key, parent, smi in (("brom_ethylene", "ethylene", "C2H4Br+"), ("brom_propene", "propene", "C3H6Br+"), ("brom_isobutene", "isobutene", "C4H8Br+")):
        if parent == "isobutene" and not os.path.exists(os.path.join(OUT, "sp_isobutene.json")):
            src = os.path.join(OUT, "..", "alk7_data", "sp_isobutene.json")
            if os.path.exists(src): json.dump(json.load(open(src)), open(os.path.join(OUT, "sp_isobutene.json"), "w"))
            else: species("isobutene", "C=C(C)C")
        sym, X = alk(parent); a, b, n = cc_frame(sym, X)
        Br = (X[a] + X[b]) / 2 + 2.05 * n
        species(key, smi, sym=sym + ["Br"], X=np.vstack([X, Br]), charge=1, sp=False)

def ts_start(regio):
    """four-centre guess for BH3 + propene: boron over the carbon it bonds to, one of its H atoms over the other carbon"""
    sym, X = alk("propene"); a, b, n = cc_frame(sym, X)
    deg = lambda i: sum(1 for k, s in enumerate(sym) if s == "C" and k != i and np.linalg.norm(X[k] - X[i]) < 1.6)
    c1, c2 = (a, b) if deg(a) < deg(b) else (b, a)          # c1: terminal CH2, c2: CH bearing the methyl
    ct, co = (c1, c2) if regio == "anti" else (c2, c1)       # boron goes to ct
    B = X[ct] + 1.95 * n; Hm = X[co] + 1.55 * n
    u = (X[ct] - X[co]) / np.linalg.norm(X[ct] - X[co]); w = np.cross(n, u)
    Ha = B + 1.19 * (0.55 * n + 0.55 * u + 0.63 * w); Hb = B + 1.19 * (0.55 * n + 0.55 * u - 0.63 * w)
    return sym + ["B", "H", "H", "H"], np.vstack([X, B, Hm, Ha, Hb]), c1, c2

def run_hbts():
    """relaxed scan along the forming C...H distance (the B-H hydrogen moving to the carbon not bonded to boron), then a
    transition-state search from the highest point of the scan"""
    for regio in ("anti", "mark"):
        key = f"ts_hb_{regio}"; p = os.path.join(OUT, f"sp_{key}.json")
        if os.path.exists(p): continue
        t0 = time.time(); sym, X, c1, c2 = ts_start(regio)
        n = len(sym) - 4; B, Hm = n, n + 1
        co = c2 if regio == "anti" else c1            # carbon that receives the hydrogen
        ct = c1 if regio == "anti" else c2            # carbon that receives boron
        X = X.copy(); nb = X[ct] + (X[B] - X[ct]) / np.linalg.norm(X[B] - X[ct]) * 2.4   # start from a loose complex
        X[[n + 2, n + 3]] += nb - X[B]; X[B] = nb
        X[Hm] = X[B] + (X[co] - X[B]) / np.linalg.norm(X[co] - X[B]) * 1.22
        sc_path = os.path.join(OUT, f"_scan_{regio}.json")
        done = {round(r["d"], 3): r for r in json.load(open(sc_path))} if os.path.exists(sc_path) else {}
        scan = []
        for d in (2.5, 2.3, 2.1, 1.9, 1.75, 1.6, 1.45, 1.3):
            if round(d, 3) in done:
                r = done[round(d, 3)]; X = np.array(r["X"]); scan.append((d, r["e"], X.copy())); continue
            cf = os.path.join(OUT, f"_cons_{regio}.txt")
            open(cf, "w").write(f"$set\ndistance {co + 1} {Hm + 1} {d}\n")
            mol = gto.M(atom=list(zip(sym, X)), basis="6-31g*", unit="Ang", verbose=0)
            try: mol = optimize(ks(mol), maxsteps=100, constraints=cf)
            except Exception as e: print(key, "scan", d, "failed", e, flush=True); break
            mf = ks(mol); e = mf.kernel(); X = mol.atom_coords(unit="Ang"); scan.append((d, float(e), X.copy()))
            json.dump([{"d": a, "e": b, "X": c.tolist()} for a, b, c in scan], open(sc_path, "w"))
            print(key, "scan", d, round(float(e), 6), "B-C", round(float(np.linalg.norm(X[B] - X[ct])), 3), flush=True)
        if not scan: continue
        es = [e for _, e, _ in scan]
        j = int(np.argmin(es[:4]))                                   # the pi complex: lowest point on the loose side
        later = list(range(j + 1, len(scan)))
        i = max(later, key=lambda k: es[k]) if later else None      # highest point after it, on the way to the product
        if i is None or i == len(scan) - 1 or es[i] <= es[j]:
            json.dump({"key": key, "failed": "no barrier between the pi complex and the product on the scan", "scan": [(d, e_) for d, e_, _ in scan]}, open(p, "w")); print(key, "no barrier", flush=True); continue
        print(key, "pi complex at", scan[j][0], "barrier top near", scan[i][0], round((es[i] - es[j]) * HART, 2), "kJ/mol", flush=True)
        mol = gto.M(atom=list(zip(sym, scan[i][2])), basis="6-31g*", unit="Ang", verbose=0)
        try:
            mol = optimize(ks(mol), maxsteps=100, transition=True, hessian="first")
        except Exception as e:
            json.dump({"key": key, "failed": str(e)[:300], "scan": [(d, e_) for d, e_, _ in scan]}, open(p, "w")); print(key, "failed", e, flush=True); continue
        mf = ks(mol); e = mf.kernel(); f, _ = freqs(mol, mf)
        q = Q.iao_charges(mol, mf)
        Xa = mol.atom_coords(unit="Ang")
        res = {"key": key, "regio": regio, "charge": 0, "spin": 0, "e_b3lyp": float(e), "c1": c1, "c2": c2, **f, "scan": [(d, e_) for d, e_, _ in scan],
               "iao_charges": [round(float(v), 3) for v in q], "atoms": [{"el": s_, "xyz": [round(float(v), 6) for v in x]} for s_, x in zip(sym, Xa)]}
        mf2 = ks(gto.M(atom=list(zip(sym, Xa)), basis="def2-tzvp", unit="Ang", verbose=0), "wb97m_v"); res["e_wb97mv"] = float(mf2.kernel())
        res["seconds"] = round(time.time() - t0)
        json.dump(res, open(p, "w")); print(key, "imag", res["imag_cm"], res["e_wb97mv"], res["seconds"], "s", flush=True)

if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    for part in sys.argv[1:] or ["thermo", "maps", "bromo", "hbts"]:
        {"thermo": run_thermo, "maps": run_maps, "bromo": run_bromo, "hbts": run_hbts}[part]()
