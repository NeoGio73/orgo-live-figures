"""Frequency check of every stored DFT structure that was optimized without one (the review of Dec 26, 2026 found
saddle points among them: a planar CH3- in Chapter 9, a planar acetic anhydride in Chapter 21).

For each record in the cache folders (*_data/*.json) whose geometry is a B3LYP/6-31G* optimum from tools/qcspecies.py,
or the Chapter 16 and 17 B3LYP/6-31G* sets, and that has no frequencies yet, this writes an ORCA input:
  ! B3LYP 6-31G* RIJCOSX def2/J TightSCF Freq      (CPCM(water) when the geometry was optimized in water)
at the stored geometry. Same functional and basis set as the optimization (PySCF there, ORCA here), so a true minimum
shows no imaginary frequency beyond small noise; a saddle point shows a large one. Constrained scan points, xTB and
force-field geometries, and records that already carry frequencies are left out.

Writes tools/freqcheck/freqcheck_orca/ (inputs, manifest.json, run_all.bat, README.txt), smallest molecules first.
Run: python3 tools/make_freqcheck_orca.py /path/to/.cache
"""
import glob, json, os, shutil, sys
R = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
CACHE = sys.argv[1]
OUT = os.path.join(R, "tools", "freqcheck", "freqcheck_orca"); shutil.rmtree(OUT, ignore_errors=True); os.makedirs(OUT)
Z = {"H": 1, "B": 5, "C": 6, "N": 7, "O": 8, "F": 9, "Na": 11, "Mg": 12, "Si": 14, "P": 15, "S": 16, "Cl": 17, "K": 19, "Br": 35, "Li": 3, "I": 53}
SKIP_KEYS = ("constrained_dihedral", "planar_constraint", "scan", "r_ts", "freqs_cm", "real_au", "n_imag", "imag_cm", "imag")


def wanted(x):
    m = str(x.get("method", ""))
    if any(k in x for k in SKIP_KEYS): return None
    if "xTB" in m or "MMFF" in m or "constrained" in m or "scan" in m or "ORCA" in m: return None
    if "B3LYP/6-31G* geometries" in m: return "water" if "optimized in water" in m else "gas"
    if m.startswith("B3LYP/6-31G* (density fitting)") or "gas-phase geometry; water by IEF-PCM" in m: return "gas"
    return None


jobs = []
for f in sorted(glob.glob(os.path.join(CACHE, "*_data", "*.json"))):
    try: x = json.load(open(f))
    except Exception: continue
    if not isinstance(x, dict) or not isinstance(x.get("atoms"), list) or len(x["atoms"]) < 2: continue
    w = wanted(x)
    if not w: continue
    folder = os.path.basename(os.path.dirname(f)); key = os.path.basename(f)[:-5]
    q = int(x.get("charge", 0)); ne = sum(Z[a["el"]] for a in x["atoms"]) - q
    mult = 1 + (ne % 2)
    name = f"{folder.replace('_data', '')}__{key}".replace("+", "p").replace("-", "m").replace(" ", "_")
    jobs.append({"job": name, "source": f"{folder}/{key}.json", "charge": q, "mult": mult, "solvent": w, "natoms": len(x["atoms"]), "atoms": x["atoms"]})
jobs.sort(key=lambda j: (j["natoms"], j["job"]))
for j in jobs:
    head = "! B3LYP 6-31G* RIJCOSX def2/J TightSCF Freq" + (" CPCM(Water)" if j["solvent"] == "water" else "") + ("\n! UKS" if j["mult"] > 1 else "")
    xyz = "\n".join(f"  {a['el']:2s} {a['xyz'][0]:12.6f} {a['xyz'][1]:12.6f} {a['xyz'][2]:12.6f}" for a in j["atoms"])
    open(os.path.join(OUT, j["job"] + ".inp"), "w", newline="\r\n").write(
        f"# frequency check of {j['source']} ({j['solvent']} geometry), orgo-live-figures\n{head}\n%pal nprocs 8 end\n%maxcore 3000\n* xyz {j['charge']} {j['mult']}\n{xyz}\n*\n")
json.dump([{k: v for k, v in j.items() if k != "atoms"} for j in jobs], open(os.path.join(OUT, "manifest.json"), "w"), indent=0)
bat = ["@echo off", "rem Frequency checks for orgo-live-figures. Double-click to run; each finished job is skipped on a rerun.",
       "set ORCA=F:\\ORCA\\orca.exe", 'cd /d "%~dp0"']
for j in jobs:
    k = j["job"]
    bat += [f'findstr /c:"ORCA TERMINATED NORMALLY" "{k}.out" >nul 2>&1 && (echo {k} already done) || (', f"  echo Running {k} ...",
            f'  "%ORCA%" {k}.inp > {k}.out', f"  del /q {k}.gbw {k}.densities {k}.densitiesinfo {k}.tmp* 2>nul", ")"]
bat += ["echo.", "echo All frequency checks have finished. Zip this whole folder and send it to Claude.", "pause"]
open(os.path.join(OUT, "run_all.bat"), "w", newline="\r\n").write("\n".join(bat) + "\n")
open(os.path.join(OUT, "README.txt"), "w", newline="\r\n").write(
    f"Frequency checks for orgo-live-figures (Dec 26, 2026)\n\n"
    "1. Right-click the zip, Extract All, and open the freqcheck_orca folder (no spaces in the folder path).\n"
    f"2. Double-click run_all.bat. It runs {len(jobs)} small frequency jobs in turn with F:\\ORCA\\orca.exe on 8 cores,\n"
    "   smallest molecules first. You can stop it at any time (close the window) and double-click it again later:\n"
    "   finished jobs are skipped.\n"
    "3. When it says all have finished, zip the whole folder and attach it in the chat. A partly finished folder is\n"
    "   useful too.\n\n"
    "Each job computes the vibrational frequencies of one structure already used in a live figure, at the same\n"
    "B3LYP/6-31G* level it was optimized with, to confirm it is a true minimum and not a saddle point.\n")
print(len(jobs), "jobs; by solvent", {s: sum(j["solvent"] == s for j in jobs) for s in ("gas", "water")},
      "; radicals", sum(j["mult"] > 1 for j in jobs), "; atoms", sum(j["natoms"] for j in jobs) / len(jobs), "average, max", max(j["natoms"] for j in jobs))
