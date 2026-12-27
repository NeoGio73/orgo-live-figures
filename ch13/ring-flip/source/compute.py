"""Chapter 13 ring flip: the records behind the barrier quoted in the figure.

Starts from the figure's own frames (path_data.js): frame 0 (chair), frame 6 (half-chair
transition state) and frame 12 (twist-boat). Each is re-optimized at B3LYP/6-31G* (PySCF,
geomeTRIC; the transition state with transition=True and the analytic Hessian supplied),
checked by an analytic Hessian (the chair and twist-boat with no imaginary frequency, the
transition state with one), and given a B3LYP/def2-TZVP single point. Thermal corrections at
298.15 K and 1 atm from the 6-31G* frequencies, unscaled.

Writes records/<key>.json and records/summary.json beside this file.
Run: python3 compute.py   (NTHREADS sets the thread count)
"""
import json, os, time
import numpy as np
from pyscf import gto, dft, lib
from pyscf.geomopt.geometric_solver import optimize
from pyscf.hessian import thermo

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "records")
HART = 2625.4996
lib.num_threads(int(os.environ.get("NTHREADS", "2")))


def ks(mol):
    mf = dft.RKS(mol).density_fit(); mf.xc = "b3lyp"; mf.conv_tol = 1e-10; mf.grids.level = 3
    return mf


def frames():
    s = open(os.path.join(HERE, "..", "path_data.js")).read()
    d = json.loads(s[s.find("{"):s.rfind("}") + 1])
    p = d["paths"][0] if isinstance(d["paths"], list) else d["paths"]
    return p["frames"]


def run(key, atoms, ts=False):
    path = os.path.join(OUT, key + ".json")
    if os.path.exists(path): return json.load(open(path))
    t0 = time.time()
    sym = [a[0] for a in atoms]; X = np.array([a[1:] for a in atoms], float)
    mol = gto.M(atom=list(zip(sym, X)), basis="6-31g*", unit="Ang", verbose=0)
    mol = optimize(ks(mol), maxsteps=200, transition=ts, hessian="first" if ts else False) if ts else optimize(ks(mol), maxsteps=200)
    mf = ks(mol); e = mf.kernel(); assert mf.converged
    fr = thermo.harmonic_analysis(mol, mf.Hessian().kernel(), imaginary_freq=True)
    w = np.asarray(fr["freq_wavenumber"], dtype=complex)
    real = np.array([x for x in fr["freq_au"] if np.isreal(x) and np.real(x) > 0]).real
    th = thermo.thermo(mf, real, 298.15, 101325)
    Xa = mol.atom_coords(unit="Ang")
    big = ks(gto.M(atom=list(zip(sym, Xa)), basis="def2-tzvp", unit="Ang", verbose=0)); eb = big.kernel(); assert big.converged
    r = {"key": key, "method": "B3LYP/6-31G* geometry and frequencies; B3LYP/def2-TZVP single point",
         "e_631gs": float(e), "e_tzvp": float(eb),
         "zpe": float(th["ZPE"][0]), "h_corr": float(th["H_tot"][0] - th["E_elec"][0]), "g_corr": float(th["G_tot"][0] - th["E_elec"][0]),
         "n_imag": int(np.sum(np.abs(w.imag) > 20)), "imag_cm": [round(float(abs(x.imag)), 1) for x in w if abs(x.imag) > 20],
         "atoms": [{"el": s_, "xyz": [round(float(v), 6) for v in x]} for s_, x in zip(sym, Xa)], "seconds": round(time.time() - t0)}
    json.dump(r, open(path, "w")); print(key, "imag", r["n_imag"], r["imag_cm"], r["seconds"], "s", flush=True)
    return r


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    F = frames()
    ch, ts, tb = run("chair", F[0]), run("ts_halfchair", F[6], ts=True), run("twistboat", F[12])
    def rel(a, b, f): return (f(b) - f(a)) * HART
    E = lambda r: r["e_tzvp"]; EZ = lambda r: r["e_tzvp"] + r["zpe"]; H = lambda r: r["e_tzvp"] + r["h_corr"]; G = lambda r: r["e_tzvp"] + r["g_corr"]
    dG = rel(ch, ts, G); kB, h, R, T = 1.380649e-23, 6.62607015e-34, 8.314462618e-3, 298.15
    s = {"barrier_E": rel(ch, ts, E), "barrier_E_zpe": rel(ch, ts, EZ), "barrier_H": rel(ch, ts, H), "barrier_G": dG,
         "twistboat_E_zpe": rel(ch, tb, EZ), "twistboat_H": rel(ch, tb, H), "twistboat_E_631gs": rel(ch, tb, lambda r: r["e_631gs"]),
         "ts_E_631gs": rel(ch, ts, lambda r: r["e_631gs"]), "k_298_per_s": kB * T / h * np.exp(-dG / (R * T)),
         "ts_imag_cm": ts["imag_cm"], "n_imag": {"chair": ch["n_imag"], "ts": ts["n_imag"], "twistboat": tb["n_imag"]}}
    json.dump(s, open(os.path.join(OUT, "summary.json"), "w"), indent=1)
    print(json.dumps(s, indent=1))
