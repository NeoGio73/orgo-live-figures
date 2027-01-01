"""Check of the thioester enolate's long C–S bond with another functional (review, Dec 2026): the B3LYP/6-31G*
water geometry of thio_en has C–S 1.98 Å against 1.80 Å in the thioester. Here both the thioester and its enolate
are re-optimized with M06-2X/6-31+G* in water (IEF-PCM) from the B3LYP structures, and the C(acyl)–S distances
and the deprotonation energy relative to the ester pair are reported. Writes AMINO26_OUT/thio_check.json.
Run: AMINO26_OUT=dir python3 check_thio.py"""
import json, os, sys
import numpy as np
from pyscf import gto, dft, lib, solvent
from pyscf.geomopt.geometric_solver import optimize
lib.num_threads(int(os.environ.get("NTHREADS", "2")))
OUT = os.environ.get("AMINO26_OUT", "amino26_data")
HART = 2625.4996
def acyl_x(d, x_el):
    el = [a["el"] for a in d["atoms"]]; X = np.array([a["xyz"] for a in d["atoms"]])
    o = [i for i, e in enumerate(el) if e == "O"]
    # acyl carbon: a carbon near the heteroatom X that also carries the carbonyl (or enolate) oxygen
    xs = [i for i, e in enumerate(el) if e == x_el]
    best = min(((np.linalg.norm(X[i] - X[j]), i, j) for i, e in enumerate(el) if e == "C" for j in xs if any(np.linalg.norm(X[i] - X[k]) < 1.45 for k in o if k != j)))
    return best[1], best[2]
res = {}
for k, x_el in (("thio", "S"), ("thio_en", "S"), ("ester", "O"), ("ester_en", "O")):
    d = json.load(open(os.path.join(OUT, k + ".json")))
    mol = gto.M(atom=[(a["el"], a["xyz"]) for a in d["atoms"]], basis="6-31+g*", charge=d["charge"], unit="Ang", verbose=0)
    mf = dft.RKS(mol).density_fit(); mf.xc = "m062x"; mf.grids.level = 4
    mf = solvent.PCM(mf); mf.with_solvent.method = "IEF-PCM"; mf.with_solvent.eps = 78.3553
    m2 = optimize(mf, maxsteps=200)
    mf2 = dft.RKS(m2).density_fit(); mf2.xc = "m062x"; mf2.grids.level = 4
    mf2 = solvent.PCM(mf2); mf2.with_solvent.method = "IEF-PCM"; mf2.with_solvent.eps = 78.3553
    e = mf2.kernel()
    X = m2.atom_coords(unit="Ang"); c, s = acyl_x(d, x_el)
    res[k] = {"energy_water_hartree": float(e)}
    if x_el == "S":   # the C(acyl)–S distance (for the esters this finder would pick a C–O bond, so they get energies only)
        res[k].update({"C_X_A": float(np.linalg.norm(X[c] - X[s])), "C_X_b3lyp_A": float(np.linalg.norm(np.array(d["atoms"][c]["xyz"]) - np.array(d["atoms"][s]["xyz"])))})
    print(k, res[k], flush=True)
dd = ((res["thio_en"]["energy_water_hartree"] - res["thio"]["energy_water_hartree"]) - (res["ester_en"]["energy_water_hartree"] - res["ester"]["energy_water_hartree"])) * HART
res["thio_minus_ester_kJ"] = dd; res["method"] = "M06-2X/6-31+G* (density fitting), geometry optimized in water (IEF-PCM, eps 78.3553), from the B3LYP/6-31G* structures"
json.dump(res, open(os.path.join(OUT, "thio_check.json"), "w"), indent=1)
print("thioester enolate easier to form than ester enolate by", round(-dd, 1), "kJ/mol")
