"""Stage B of the saddle-point fix: rebuild every record whose re-optimized geometry (stage A) is lower in energy.

For each stage-A result with dE below THRESH (kJ/mol), each record that used that structure (duplicates in other
chapters included) is rebuilt at the new geometry exactly as qcspecies.run (or, for Chapter 16's arenium records,
directing-effects/compute.run) builds a record, with the optimization step skipped: energies at B3LYP/6-31+G*
(6-31G* for Chapter 16), IEF-PCM water energy, IAO charges, bonds and the potential surface. Fields that the chapter
added itself (name, pKa, start, ...) are carried over. The old record is kept in BACKUP.
Run: CACHE=... SADDLE_OUT=... BACKUP=... python3 stageB.py
"""
import importlib.util, json, os, shutil, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, "..", ".."))
sys.path.insert(0, os.path.join(HERE, ".."))
import qcspecies as Q

CACHE = os.environ["CACHE"]; A = os.environ["SADDLE_OUT"]; BACKUP = os.environ["BACKUP"]
THRESH = float(os.environ.get("THRESH", "-0.1"))
STD = {"key", "smiles", "charge", "method", "energy_hartree", "energy_water_hartree", "atoms", "bonds", "iao_charges",
       "verts", "faces", "esp", "esp_min_au", "esp_max_au", "seconds", "n_imag", "imag_cm", "lowest_real_cm",
       "iao_charges_gas", "esp_min_gas", "esp_max_gas", "energy_water_check_hartree", "seconds_water_props",
       "lumo_water_ev", "homo_water_ev"}

jobs = json.load(open(os.environ.get("DISPLACED", os.path.join(HERE, "displaced.json"))))
log = []
for j in jobs:
    lead = j["dup_of"] or j["job"]
    pa = os.path.join(A, lead + ".json")
    if not os.path.exists(pa): continue
    a = json.load(open(pa))
    if a["dE_kJ"] >= THRESH: continue
    src = os.path.join(CACHE, j["src"]); old = json.load(open(src))
    if old.get("saddle_fix") and not os.environ.get("REFIX"): continue
    bdst = os.path.join(BACKUP, j["src"]); os.makedirs(os.path.dirname(bdst), exist_ok=True)
    if not os.path.exists(bdst): shutil.copy2(src, bdst)
    tmp = os.path.join(BACKUP, "_tmp"); os.makedirs(tmp, exist_ok=True)
    tp = os.path.join(tmp, old["key"] + ".json")
    if os.path.exists(tp): os.remove(tp)
    geom = (a["sym"], np.array(a["xyz_new"]))
    if j["src"].startswith("acid_data/"):
        spec = importlib.util.spec_from_file_location("acidcomp", os.path.join(ROOT, "ch17", "alcohols", "source", "compute.py"))
        ac = importlib.util.module_from_spec(spec); spec.loader.exec_module(ac)
        ac.OUT = tmp
        ac.optimize = lambda mf, **k: mf.mol
        ac.start = lambda smi: (list(zip(geom[0], geom[1])), old["charge"])
        ac.run(old["acid"], old["base"])
        new = json.load(open(tp))
    elif j["src"].startswith("dir_data/"):
        spec = importlib.util.spec_from_file_location("dircomp", os.path.join(ROOT, "ch16", "directing-effects", "source", "compute.py"))
        dc = importlib.util.module_from_spec(spec); spec.loader.exec_module(dc)
        dc.OUT = tmp
        dc.optimize = lambda mf, **k: mf.mol
        dc.starts = lambda smi, n: ([list(zip(geom[0], geom[1]))], old["charge"])
        dc.run(old["y"], old.get("site"))
        new = json.load(open(tp))
    else:
        Q.optimize = lambda mf, **k: mf.mol
        extra = {k: v for k, v in old.items() if k not in STD}
        new = Q.run(old["key"], old["smiles"], tmp, opt_water=j["water"], surface="verts" in old, extra=extra, geom=geom)
        if "lumo_water_ev" in old:
            mol = Q.gto.M(atom=[(x["el"], x["xyz"]) for x in new["atoms"]], basis=Q.SP_BASIS, charge=new["charge"], unit="Ang", verbose=0)
            mf = Q.water(Q.rks(mol)); mf.kernel(); e = mf.mo_energy; occ = mf.mo_occ
            new["lumo_water_ev"] = float(e[occ == 0][0] * 27.2114); new["homo_water_ev"] = float(e[occ > 0][-1] * 27.2114)
    if old.get("saddle_fix"): a = dict(a, imag_orca=old["saddle_fix"]["why"] + f"; recheck Jan 1: {a['imag_orca']}")
    new["saddle_fix"] = {"date": "2026-12-30" if not old.get("saddle_fix") else "2027-01-01", "why": f"ORCA frequency check found imaginary frequencies {a['imag_orca']} cm-1",
                         "dE_opt_level_kJ": round(a["dE_kJ"], 3), "old_energy_hartree": old.get("saddle_fix", {}).get("old_energy_hartree", old["energy_hartree"])}
    json.dump(new, open(src, "w"))
    d_e = (new["energy_hartree"] - old["energy_hartree"]) * 2625.4996
    log.append((j["job"], round(a["dE_kJ"], 2), round(d_e, 2)))
    print(f"{j['job']:26s} rebuilt; opt-level dE {a['dE_kJ']:+.2f}, record energy change {d_e:+.2f} kJ/mol", flush=True)
json.dump(log, open(os.path.join(BACKUP, "stageB_log.json"), "w"), indent=1)
