"""Water single points for the arenium-ion figure.

For every structure that compute.py optimized (DIR_OUT/<key>.json), the
B3LYP/6-31G* energy (density fitting) in water, IEF-PCM with eps = 78.3553, at
the gas-phase geometry. Writes SOLV_OUT/<key>.json {"key", "energy_water_hartree"};
finished ones are skipped on a rerun. export.py then gives dE both ways.
Run: DIR_OUT=... SOLV_OUT=... python3 solvent.py
"""
import json, os, sys, time
from pyscf import gto, dft, lib
from pyscf.solvent import pcm  # noqa: F401  (registers mf.PCM)

IN = os.environ.get("DIR_OUT", "dir_data")
OUT = os.environ.get("SOLV_OUT", "dir_water")


def run(key):
    path = os.path.join(OUT, key + ".json")
    if os.path.exists(path): return
    d = json.load(open(os.path.join(IN, key + ".json")))
    t0 = time.time()
    mol = gto.M(atom=[(a["el"], a["xyz"]) for a in d["atoms"]], basis="6-31g*", charge=d["charge"], spin=0, verbose=0)
    mf = dft.RKS(mol); mf.xc = "b3lyp"; mf = mf.density_fit(auxbasis="def2-universal-jkfit")
    mf = mf.PCM(); mf.with_solvent.method = "IEF-PCM"; mf.with_solvent.eps = 78.3553
    e = mf.kernel()
    if not mf.converged: raise RuntimeError(key + " did not converge")
    os.makedirs(OUT, exist_ok=True)
    json.dump({"key": key, "energy_water_hartree": e, "method": "B3LYP/6-31G* (density fitting), IEF-PCM water (eps 78.3553), at the gas-phase geometry"}, open(path, "w"))
    print(key, round(e, 6), round(time.time() - t0), "s", flush=True)


if __name__ == "__main__":
    lib.num_threads(int(os.environ.get("NTHREADS", "2")))
    keys = sys.argv[1:] or sorted(f[:-5] for f in os.listdir(IN) if f.endswith(".json"))
    for k in keys: run(k)
