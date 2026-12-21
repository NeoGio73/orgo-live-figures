"""ORCA inputs for Chapter 28 (run on Omen with ORCA 6.1.1). Writes orca/ch28_orca/: one .inp per species,
run_all.bat and README.txt, from orca/starts.json (orca_starts.py).

Every job: B3LYP-D3(BJ)/6-31G* optimization in the gas phase (RIJCOSX), then B3LYP-D3(BJ)/6-31+G*
single points in the gas phase and in water (CPCM) at that geometry: the G.C and A.T pairs, each of the
four bases alone, and the trityl and DMT cations and alcohols. The counterpoise correction and the bases'
charge maps are computed afterward in PySCF at the returned geometries (counterpoise.py).
Run: python3 make_orca.py
"""
import json, os, shutil
HERE = os.path.dirname(os.path.abspath(__file__))
S = json.load(open(os.path.join(HERE, "orca", "starts.json")))
OUT = os.path.join(HERE, "orca", "ch28_orca"); shutil.rmtree(OUT, ignore_errors=True); os.makedirs(OUT)
HDR = "%pal nprocs 8 end\n%maxcore 4000\n"
ORDER = ["G", "C", "A", "T", "gc_pair", "at_pair", "tr_cat", "tr_oh", "dmt_cat", "dmt_oh"]
def xyz(atoms): return "\n".join(f"  {a['el']:2s} {a['xyz'][0]:12.6f} {a['xyz'][1]:12.6f} {a['xyz'][2]:12.6f}" for a in atoms)
def write(p, t): open(p, "w", newline="\r\n").write(t)
for k in ORDER:
    d = S[k]; q = d["charge"]
    t = (f"# Chapter 28, {d['name'].replace('·', '.')}: B3LYP-D3(BJ)/6-31G* optimization (gas), then B3LYP-D3(BJ)/6-31+G* in gas and water (CPCM)\n"
         f"# start: GFN2-xTB geometry ({'half of the pair from 1BNA' if 'from' in d else 'from 1BNA' if 'pair' in k else 'lowest of 12 conformers'})\n"
         f"! B3LYP D3BJ 6-31G* RIJCOSX def2/J TightSCF TightOpt\n{HDR}%geom MaxIter 300 end\n* xyz {q} 1\n{xyz(d['atoms'])}\n*\n\n"
         f"$new_job\n! B3LYP D3BJ 6-31+G* RIJCOSX def2/J TightSCF\n{HDR}* xyzfile {q} 1 {k}.xyz\n\n"
         f"$new_job\n! B3LYP D3BJ 6-31+G* RIJCOSX def2/J TightSCF CPCM(Water)\n{HDR}* xyzfile {q} 1 {k}.xyz\n")
    write(os.path.join(OUT, k + ".inp"), t)
bat = ["@echo off", "rem Chapter 28 calculations for orgo-live-figures. Double-click to run; each job is skipped once its .out says it finished.",
       "set ORCA=F:\\ORCA\\orca.exe", 'cd /d "%~dp0"']
for k in ORDER:
    bat += [f'findstr /c:"ORCA TERMINATED NORMALLY" "{k}.out" >nul 2>&1 && (echo {k} already done) || (', f"  echo Running {k} ...", f'  "%ORCA%" {k}.inp > {k}.out', ")"]
bat += ["echo.", "echo All Chapter 28 jobs have finished. Zip this whole folder and send it to Claude.", "pause"]
write(os.path.join(OUT, "run_all.bat"), "\n".join(bat) + "\n")
write(os.path.join(OUT, "README.txt"), "Chapter 28 ORCA jobs for orgo-live-figures (Dec 21, 2026)\n\n"
      "1. Right-click the zip, Extract All, and open the ch28_orca folder (no spaces in the folder path).\n"
      f"2. Double-click run_all.bat. It runs {len(ORDER)} jobs in turn with F:\\ORCA\\orca.exe on 8 cores.\n"
      "   If it stops or Omen restarts, double-click it again: finished jobs are skipped.\n"
      "3. When it says all jobs have finished, zip the whole ch28_orca folder and attach it in the chat.\n\n"
      "The four DNA bases (methylated where the sugar would be), the G.C and A.T base pairs, and the trityl and\n"
      "dimethoxytrityl cations and alcohols. B3LYP-D3(BJ)/6-31G* geometry, B3LYP-D3(BJ)/6-31+G* energies, gas and water.\n")
print(len(ORDER), "jobs:", {k: len(S[k]["atoms"]) for k in ORDER})
