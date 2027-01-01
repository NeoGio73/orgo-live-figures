"""Read the Chapter 25 ORCA results (run on the author's PC from orca/make_inputs.py) into one JSON per molecule.

Each ORCA job: B3LYP/6-31G* (RIJCOSX) gas-phase optimization (+ frequencies for the single-ring molecules), then
B3LYP/6-31+G* single points in the gas phase and in water (CPCM). For each molecule this records the three energies,
the optimized geometry, any imaginary frequencies, and whether the ring kept the chair and the axial/equatorial
pattern it started from (same tests as starts.py).
Run: ORCA_DIR=/path/with/the/outputs SUGAR25_OUT=/path/out python3 orca_import.py
"""
import json, os, re, sys
import numpy as np
from rdkit import Chem
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
from species25 import SP
import starts as S

ORCA = os.environ["ORCA_DIR"]; OUT = os.environ["SUGAR25_OUT"]; os.makedirs(OUT, exist_ok=True)
START = json.load(open(os.path.join(HERE, "orca", "starts.json")))
COV = {"H": 0.31, "C": 0.76, "O": 0.66}

def jobs(path):
    s = open(path).read()
    assert s.count("ORCA TERMINATED NORMALLY") >= 1, path
    parts = [p for p in re.split(r"\$+\s*JOB NUMBER\s+\d+", s) if "FINAL SINGLE POINT ENERGY" in p]   # drop the header before JOB NUMBER 1
    E = [float(re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", p)[-1]) for p in parts]
    imag = []
    if "VIBRATIONAL FREQUENCIES" in parts[0]:
        b = parts[0].split("VIBRATIONAL FREQUENCIES")[-1].split("NORMAL MODES")[0]
        imag = [float(x) for x in re.findall(r"^\s*\d+:\s+(-?\d+\.\d+) cm", b, re.M) if float(x) < 0]
    return E, imag, "VIBRATIONAL FREQUENCIES" in parts[0], "HURRAY" in parts[0]

def gcorr(path):
    """G − E(el) at 298.15 K from the frequency job, or None."""
    g = re.findall(r"G-E\(el\)\s+\.\.\.\s+(-?\d+\.\d+) Eh", open(path).read())
    return float(g[-1]) if g else None

for k, (smi, name, want) in SP.items():
    out = os.path.join(ORCA, k + ".out")
    if not os.path.exists(out): print("missing", k); continue
    E, imag, freq, conv = jobs(out)
    assert len(E) == 3, (k, E)
    L = open(os.path.join(ORCA, k + ".xyz")).read().splitlines(); n = int(L[0])
    sym = [l.split()[0] for l in L[2:2 + n]]; X = np.array([[float(v) for v in l.split()[1:4]] for l in L[2:2 + n]])
    m = Chem.AddHs(Chem.MolFromSmiles(smi))
    assert sym == [a.GetSymbol() for a in m.GetAtoms()], k
    ok, info = S.accept(k, m, X)
    X = X - X[[i for i, s in enumerate(sym) if s != "H"]].mean(0)
    bonds = [[i, j, round(float(np.linalg.norm(X[i] - X[j])), 4)] for i in range(n) for j in range(i + 1, n)
             if np.linalg.norm(X[i] - X[j]) < 1.25 * (COV[sym[i]] + COV[sym[j]])]
    res = {"key": k, "smiles": smi, "name": name, "charge": 0, "want": want,
           "energy_opt_basis_hartree": E[0], "energy_hartree": E[1], "energy_water_hartree": E[2],
           "imag_cm": imag, "freq_done": freq, "g_minus_eel_hartree": gcorr(out), "opt_converged": conv, "kept_ring_form": bool(ok),
           "subs_after": {f"{a}-{j}": v for r, sd in info.items() for (a, j), v in sd.items()},
           "subs_start": START[k]["subs"], "mmff_kcal": START[k]["mmff_kcal"],
           "atoms": [{"el": s, "xyz": [round(float(v), 4) for v in x]} for s, x in zip(sym, X)], "bonds": bonds,
           "method": "ORCA 6.1.1: B3LYP/6-31G* (RIJCOSX) gas-phase geometry; B3LYP/6-31+G* energies, gas and CPCM water"}
    json.dump(res, open(os.path.join(OUT, k + ".json"), "w"))
    print(f"{k:11s} conv {conv} imag {imag} kept {ok} subs {res['subs_after']}", flush=True)
