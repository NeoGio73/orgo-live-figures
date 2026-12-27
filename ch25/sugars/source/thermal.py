"""Add ORCA's thermal correction to the free energy, G − E(el) at 298.15 K (B3LYP/6-31G* harmonic
frequencies; single-ring molecules only), from orca/<key>.out.gz to each SUGAR25_OUT/<key>.json as
g_minus_eel_hartree. orca_import.py records the same field when it is rerun.
Run: SUGAR25_OUT=/path python3 thermal.py"""
import gzip, json, os, re
HERE = os.path.dirname(os.path.abspath(__file__)); OUT = os.environ["SUGAR25_OUT"]
for f in sorted(os.listdir(os.path.join(HERE, "orca"))):
    if not f.endswith(".out.gz"): continue
    k = f[:-7]; s = gzip.open(os.path.join(HERE, "orca", f), "rt").read()
    g = re.findall(r"G-E\(el\)\s+\.\.\.\s+(-?\d+\.\d+) Eh", s)
    p = os.path.join(OUT, k + ".json")
    if not g or not os.path.exists(p): continue
    d = json.load(open(p)); d["g_minus_eel_hartree"] = float(g[-1]); json.dump(d, open(p, "w"))
    print(k, g[-1])
