"""After the ORCA jobs (make_orca.py) come back from Omen: read their geometries and energies and add the
pieces done in PySCF at those geometries, writing NUC28_OUT/<key>.json for export.py.

  * Pairs (gc, at): ORCA's B3LYP-D3(BJ)/6-31+G* energies of the pair and of each base relaxed alone
    (gas and water); here, the counterpoise correction (Boys-Bernardi) at B3LYP/6-31+G* (no dispersion,
    which has no basis-set error): each base at its in-pair geometry in its own basis and with the
    partner's ghost basis functions; the same own-basis densities give each base's charge map.
  * Cations and alcohols (tr_cat, dmt_cat, tr_oh, dmt_oh): ORCA's energies; here, IAO charges and (cations)
    charge maps from B3LYP/6-31+G* at the ORCA geometry.
Run: ORCA_DIR=orca/ch28_orca NUC28_OUT=dir python3 counterpoise.py
"""
import glob, gzip, json, os, re, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE)
import compute as C
import qcspecies as Q
from pyscf import lib

D = os.environ.get("ORCA_DIR", os.path.join(HERE, "orca", "ch28_orca"))
S = json.load(open(os.path.join(HERE, "orca", "starts.json")))
KJ = 2625.4996

def orca(k):
    f = os.path.join(D, k + ".out")
    t = open(f, errors="replace").read() if os.path.exists(f) else gzip.open(f + ".gz", "rt", errors="replace").read()
    assert "ORCA TERMINATED NORMALLY" in t and "JOB NUMBER  3" in t, k + " did not finish"   # one line at the very end, after all three jobs
    assert "THE OPTIMIZATION HAS CONVERGED" in t, k + " optimization did not converge"
    e = [float(x) for x in re.findall(r"FINAL SINGLE POINT ENERGY\s+(-?\d+\.\d+)", t)]
    lines = open(os.path.join(D, k + ".xyz")).read().splitlines()
    n = int(lines[0]); at = [l.split() for l in lines[2:2 + n]]
    return {"e_opt": e[-3], "gas": e[-2], "water": e[-1], "sym": [a[0] for a in at], "xyz": np.array([[float(v) for v in a[1:4]] for a in at])}

def recs(sym, xyz): return [{"el": s, "xyz": [round(float(v), 4) for v in c]} for s, c in zip(sym, xyz)]

lib.num_threads(int(os.environ.get("NTHREADS", "2")))
for key, A, B in (("gc", "G", "C"), ("at", "A", "T")):
    if C.done(key): print("skip", key); continue
    t0 = time.time(); P, RA, RB = orca(key + "_pair"), orca(A), orca(B); nA = S[key + "_pair"]["n_first"]
    sym, xyz = P["sym"], Q.orient(P["xyz"], [i for i, s in enumerate(P["sym"]) if s != "H"])
    if xyz[:nA].mean(0)[0] > xyz[nA:].mean(0)[0]: xyz = xyz * np.array([-1, -1, 1])   # first base on the left
    sA, sB = sym[:nA], sym[nA:]
    eA, molA, mfA = C.energy(sA, xyz[:nA], C.SP, disp=False); eB, molB, mfB = C.energy(sB, xyz[nA:], C.SP, disp=False)
    eAg, _, _ = C.energy(sym, xyz, C.SP, disp=False, ghost=set(range(nA, len(sym))))
    eBg, _, _ = C.energy(sym, xyz, C.SP, disp=False, ghost=set(range(nA)))
    cp = (eA - eAg) + (eB - eBg)
    _, molP, mfP = C.energy(sym, xyz, C.SP, disp=False); qP = Q.iao_charges(molP, mfP)
    cA, cB = xyz[:nA].mean(0), xyz[nA:].mean(0)
    res = {"key": key, "bases": [A, B], "from": S[key + "_pair"]["name"],
           "method": "B3LYP-D3(BJ)/6-31G* geometries (ORCA 6.1.1, RIJCOSX; pair and each base, gas phase); B3LYP-D3(BJ)/6-31+G* energies in gas and water (CPCM); "
                     "counterpoise correction and charge maps from B3LYP/6-31+G* (PySCF) at the ORCA geometries",
           "orca": {"pair": P["gas"], "pair_water": P["water"], "A": RA["gas"], "A_water": RA["water"], "B": RB["gas"], "B_water": RB["water"]},
           "cp_hartree": cp, "binding_kj": round((P["gas"] - RA["gas"] - RB["gas"] + cp) * KJ, 1), "binding_nocp_kj": round((P["gas"] - RA["gas"] - RB["gas"]) * KJ, 1),
           "binding_water_kj": round((P["water"] - RA["water"] - RB["water"]) * KJ, 1), "cp_kj": round(cp * KJ, 1),
           "n_first": nA, "atoms": recs(sym, xyz), "hbonds": C.hbonds(sym, xyz, nA), "iao_charges": [round(float(v), 3) for v in qP],
           "base_A": {"atoms": recs(sA, xyz[:nA] - cA)},
           "base_B": {"atoms": recs(sB, xyz[nA:] - cB)}}
    # charge maps: recompute each base's density centered on itself (the potential and surface don't depend on where it sits)
    _, mA2, fA2 = C.energy(sA, xyz[:nA] - cA, C.SP, disp=False); _, mB2, fB2 = C.energy(sB, xyz[nA:] - cB, C.SP, disp=False)
    res["base_A"]["surface"] = C.esp_surface(mA2, fA2, xyz[:nA] - cA); res["base_B"]["surface"] = C.esp_surface(mB2, fB2, xyz[nA:] - cB)
    res["base_A"]["iao_charges"] = [round(float(v), 3) for v in Q.iao_charges(mA2, fA2)]; res["base_B"]["iao_charges"] = [round(float(v), 3) for v in Q.iao_charges(mB2, fB2)]
    res["seconds"] = round(time.time() - t0); C.save(key, res)
    print(key, res["binding_kj"], res["cp_kj"], res["binding_water_kj"], [h["d"] for h in res["hbonds"]], res["seconds"], "s", flush=True)
for key in ("tr_cat", "dmt_cat", "tr_oh", "dmt_oh"):
    if C.done(key): print("skip", key); continue
    t0 = time.time(); R = orca(key); q = S[key]["charge"]
    sym, xyz = R["sym"], Q.orient(R["xyz"], [i for i, s in enumerate(R["sym"]) if s != "H"])
    _, mol, mf = C.energy(sym, xyz, C.SP, q, disp=False)
    out = {"key": key, "name": S[key]["name"], "smiles": S[key]["smiles"], "charge": q,
           "method": "B3LYP-D3(BJ)/6-31G* geometry (ORCA 6.1.1, gas phase); B3LYP-D3(BJ)/6-31+G* energies in gas and water (CPCM); IAO charges"
                     + (" and charge map" if q else "") + " from B3LYP/6-31+G* (PySCF)",
           "energy_hartree": R["gas"], "energy_water_hartree": R["water"], "atoms": recs(sym, xyz),
           "bonds": [[i, j, round(float(np.linalg.norm(xyz[i] - xyz[j])), 4)] for i in range(len(sym)) for j in range(i + 1, len(sym)) if np.linalg.norm(xyz[i] - xyz[j]) < Q.bond_cut(sym[i], sym[j])],
           "iao_charges": [round(float(v), 3) for v in Q.iao_charges(mol, mf)]}
    if q: out.update(C.esp_surface(mol, mf, xyz))
    out["seconds"] = round(time.time() - t0); C.save(key, out); print(key, R["gas"], R["water"], out["seconds"], "s", flush=True)
