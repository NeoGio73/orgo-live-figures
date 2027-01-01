"""Stage C of the saddle-point fix: the Z8 recheck package (orgo-recheck-z8.zip).

Frequency jobs (ORCA 6.1.1, same functional and basis as each record's optimization) for
  * every record rebuilt in stage B (marked "saddle_fix"), one job per distinct geometry;
  * all Chapter 17 acid_data records at B3LYP/6-31+G*, the level they were optimized at (the first check used 6-31G*).
Uses the orgo.py runner from tools/z8/orgo (no IRC jobs this time).
Run: python3 make_recheck.py /path/to/.cache
"""
import glob, json, os, shutil, sys, zipfile
HERE = os.path.dirname(os.path.abspath(__file__)); R = os.path.abspath(os.path.join(HERE, "..", ".."))
CACHE = sys.argv[1]
PKG = os.path.join(HERE, "recheck", "orgo-recheck"); shutil.rmtree(os.path.dirname(PKG), ignore_errors=True)
shutil.copytree(os.path.join(R, "tools", "z8", "orgo"), PKG)
os.makedirs(os.path.join(PKG, "inputs", "freq")); os.makedirs(os.path.join(PKG, "inputs", "test"))
st = open(os.path.join(PKG, "settings.txt")).read().replace("# Fixed by John's rules: do not change.", """# Recheck (Jan 1, 2027): processor 0 only, memory bound to its NUMA node, because a coupled-cluster ORCA job
# is running on processor 1. Other ORCA runs are allowed only if none of their processes may use processor-0 cores.
PROCESSOR=0
MEMBIND=yes
OTHER_ORCA=allow_on_other_processor

# Fixed by John's rules: do not change.""").replace("Leave CPUS empty: orgo.py then uses one hardware thread per physical core of processor 1 (package 1).", "Leave CPUS empty: orgo.py then uses one hardware thread per physical core of processor PROCESSOR.").replace("# Only if comet uses an explicit list, copy that list here (for example 18-35).", "# For this recheck leave it empty (the processor-0 cores are found automatically).")
open(os.path.join(PKG, "settings.txt"), "w").write(st)
shutil.copy2(os.path.join(R, "tools", "z8", "orgo-orca-z8.zip"), os.path.join(HERE, "recheck", "_orig.zip"))
with zipfile.ZipFile(os.path.join(HERE, "recheck", "_orig.zip")) as z:
    for n in z.namelist():
        if n.startswith("orgo/inputs/test/") or n.startswith("orgo/inputs/irc/claisen.xyz"):
            m = "orgo-recheck" + n[4:]
            dst = os.path.join(os.path.dirname(PKG), m)
            if n.endswith("/"): continue
            os.makedirs(os.path.dirname(dst), exist_ok=True); open(dst, "wb").write(z.read(n))
os.remove(os.path.join(HERE, "recheck", "_orig.zip"))
Z = {"H": 1, "C": 6, "N": 7, "O": 8, "F": 9, "P": 15, "S": 16, "Cl": 17, "Br": 35, "Si": 14, "Na": 11}
jobs, seen = [], set()
for f in sorted(glob.glob(os.path.join(CACHE, "*_data", "*.json"))):
    try: x = json.load(open(f))
    except Exception: continue
    if not isinstance(x, dict) or not isinstance(x.get("atoms"), list): continue
    folder = os.path.basename(os.path.dirname(f)); key = os.path.basename(f)[:-5]
    acid = folder == "acid_data"
    if not (x.get("saddle_fix") or (acid and len(x["atoms"]) > 1)): continue
    water = "optimized in water" in x.get("method", "")
    sig = (tuple(a["el"] for a in x["atoms"]), round(sum(abs(v) for a in x["atoms"] for v in a["xyz"]), 3), water, acid)
    if sig in seen: continue
    seen.add(sig)
    q = int(x["charge"]); ne = sum(Z[a["el"]] for a in x["atoms"]) - q
    name = f"{folder.replace('_data', '')}__{key}".replace("+", "p").replace("-", "m")
    basis = "6-31+G*" if acid else "6-31G*"
    head = f"! B3LYP {basis} RIJCOSX def2/J TightSCF Freq" + (" CPCM(Water)" if water else "")
    xyz = "\n".join(f"  {a['el']:2s} {a['xyz'][0]:12.6f} {a['xyz'][1]:12.6f} {a['xyz'][2]:12.6f}" for a in x["atoms"])
    open(os.path.join(PKG, "inputs", "freq", name + ".inp"), "w").write(
        f"# frequency recheck of {folder}/{key}.json ({'water' if water else 'gas'} geometry, {basis}), orgo-live-figures\n{head}\n%pal nprocs 8 end\n%maxcore 3000\n* xyz {q} {1 + ne % 2}\n{xyz}\n*\n")
    jobs.append({"job": name, "source": f"{folder}/{key}.json", "charge": q, "solvent": "water" if water else "gas", "natoms": len(x["atoms"]),
                 "why": "rebuilt Dec 30" if x.get("saddle_fix") else "Chapter 17 at its own level, 6-31+G*"})
jobs.sort(key=lambda j: (j["natoms"], j["job"]))
json.dump(jobs, open(os.path.join(PKG, "inputs", "freq", "manifest.json"), "w"), indent=0)
open(os.path.join(PKG, "README.txt"), "w").write(
    "orgo-live-figures recheck for the Z8 (December 31, 2026)\n\n"
    f"{len(jobs)} ORCA 6.1.1 frequency jobs with the same runner (orgo.py) as the December 30 run, no IRC jobs.\n"
    "This time on PROCESSOR 0 ONLY, with memory bound to processor 0's NUMA node (numactl), because a coupled-cluster\n"
    "ORCA job that cannot resume after a freeze is running on processor 1. orgo.py starts only if no other ORCA process\n"
    "may use processor-0 cores. Temperatures of both processors are logged; the run ends if either reaches 95 C.\n"
    "Jobs:\n"
    f"  * {sum(j['why'].startswith('rebuilt') for j in jobs)} structures that were re-optimized on Dec 30 after the first check found\n"
    "    imaginary frequencies (B3LYP/6-31G*, CPCM water where optimized in water);\n"
    f"  * {sum(not j['why'].startswith('rebuilt') for j in jobs)} Chapter 17 structures at B3LYP/6-31+G*, the level they were optimized at\n"
    "    (the first check wrongly used 6-31G* for them).\n"
    "Quick test: the same as before (Claisen single point plus three small frequency jobs).\n"
    "When finished, results/orgo-z8-results.zip holds every output; push the repository and copy the zip to ~/Downloads.\n")
os.chdir(os.path.dirname(PKG))
out = os.path.join(HERE, "recheck", "orgo-recheck-z8.zip")
with zipfile.ZipFile(out, "w", zipfile.ZIP_DEFLATED) as z:
    for root, _, files in os.walk("orgo-recheck"):
        for fn in files:
            if "__pycache__" in root: continue
            z.write(os.path.join(root, fn))
print(len(jobs), "jobs ->", out)
