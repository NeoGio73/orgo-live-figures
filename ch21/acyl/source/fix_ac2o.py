"""Acetic anhydride re-optimized from a twisted start (the first record was the planar
saddle point, one imaginary frequency). Each acetyl group is turned 35° about its C–O(bridge)
bond, in the same sense (a C2 start), then optimized and checked by frequencies; the old planar
records are kept as Ac2O_planar.json and Ac2O_planar_freq.json.
Run: ACYL21_OUT=dir python3 fix_ac2o.py"""
import json, os, sys, shutil
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "..", "tools")); sys.path.insert(0, HERE)
import qcspecies as Q
from pyscf import lib
from compute import freq
from species21 import SPECIES

def rot(X, idx, a, b, deg):
    k = X[b] - X[a]; k /= np.linalg.norm(k); t = np.radians(deg)
    for i in idx:
        v = X[i] - X[a]
        X[i] = X[a] + v * np.cos(t) + np.cross(k, v) * np.sin(t) + k * np.dot(k, v) * (1 - np.cos(t))

lib.num_threads(int(os.environ.get("NTHREADS", "2")))
out = os.environ.get("ACYL21_OUT", "acyl21_data")
old = json.load(open(os.path.join(out, "Ac2O.json")))
els = [a["el"] for a in old["atoms"]]; X = np.array([a["xyz"] for a in old["atoms"]], float)
assert "".join(els[:7]) == "CCOOCCO", els
rot(X, [0, 1, 2, 7, 8, 9], 3, 1, 35)        # left acetyl about O3–C1
rot(X, [4, 5, 6, 10, 11, 12], 3, 4, 35)     # right acetyl about O3–C4
for s in ("", "_freq"):
    p = os.path.join(out, f"Ac2O{s}.json")
    if os.path.exists(p): shutil.move(p, os.path.join(out, f"Ac2O_planar{s}.json"))
smi, name, surf, ow, fq = SPECIES["Ac2O"]
res = Q.run("Ac2O", smi, out, opt_water=ow, surface=surf, extra={"name": name}, geom=(els, X))
freq("Ac2O", smi, res, out)
r = json.load(open(os.path.join(out, "Ac2O_freq.json")))
print("n_imaginary", r["n_imaginary"], "lowest", r["all_real_freq_cm1"][:4])
