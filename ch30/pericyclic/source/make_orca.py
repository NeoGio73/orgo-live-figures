"""ORCA inputs for Chapter 30 (run on Omen with ORCA 6.1.1). Writes orca/ch30_orca/ from orca/starts.json (ts_guesses.py).

Transition states (cope_chair, cope_boat, claisen, cb_conrot, dmcb_conrot):
  1. B3LYP-D3(BJ)/6-31G* OptTS from the xTB guess, with the exact Hessian at the start (and every 5 steps), then Freq;
  2. B3LYP-D3(BJ)/def2-TZVP single point at that geometry;
  3. IRC from the TS (both directions, the Hessian of step 1), which gives the frames of the animation.
Minima (hexadiene, cyclobutene, butadiene, dmcb, ez_hexadiene, ave, pentenal): Opt + Freq at
B3LYP-D3(BJ)/6-31G*, then the def2-TZVP single point. All gas phase, RIJCOSX.
Run: python3 make_orca.py
"""
import json, os, shutil
HERE = os.path.dirname(os.path.abspath(__file__))
S = json.load(open(os.path.join(HERE, "orca", "starts.json")))
OUT = os.path.join(HERE, "orca", "ch30_orca"); shutil.rmtree(OUT, ignore_errors=True); os.makedirs(OUT)
HDR = "%pal nprocs 8 end\n%maxcore 4000\n"
LO, HI = "B3LYP D3BJ 6-31G* RIJCOSX def2/J TightSCF", "B3LYP D3BJ def2-TZVP RIJCOSX def2/J TightSCF"
MIN = ["hexadiene", "cyclobutene", "butadiene", "dmcb", "ez_hexadiene", "ave", "pentenal"]
TS = ["cb_conrot", "dmcb_conrot", "cope_chair", "cope_boat", "claisen"]
def xyz(atoms): return "\n".join(f"  {a['el']:2s} {a['xyz'][0]:12.6f} {a['xyz'][1]:12.6f} {a['xyz'][2]:12.6f}" for a in atoms)
def write(p, t): open(p, "w", newline="\r\n").write(t)
for k in MIN:
    d = S[k]
    write(os.path.join(OUT, k + ".inp"),
          f"# Chapter 30, {d['name']}: B3LYP-D3(BJ)/6-31G* Opt + Freq, then def2-TZVP single point (start: GFN2-xTB, lowest of 12 conformers)\n"
          f"! {LO} Opt Freq\n{HDR}* xyz 0 1\n{xyz(d['atoms'])}\n*\n\n$new_job\n! {HI}\n{HDR}* xyzfile 0 1 {k}.xyz\n")
for k in TS:
    d = S[k]
    write(os.path.join(OUT, k + ".inp"),
          f"# Chapter 30, {d['name']}: B3LYP-D3(BJ)/6-31G* OptTS + Freq, def2-TZVP single point, then IRC (start: constrained GFN2-xTB guess)\n"
          f"! {LO} OptTS Freq\n{HDR}%geom\n  Calc_Hess true\n  Recalc_Hess 5\n  MaxIter 200\nend\n* xyz 0 1\n{xyz(d['atoms'])}\n*\n\n"
          f"$new_job\n! {HI}\n{HDR}* xyzfile 0 1 {k}.xyz\n\n"
          f"$new_job\n! {LO} IRC\n{HDR}%irc\n  MaxIter 80\n  InitHess read\n  Hess_Filename \"{k}.hess\"\nend\n* xyzfile 0 1 {k}.xyz\n")
ORDER = MIN + TS
bat = ["@echo off", "rem Chapter 30 calculations for orgo-live-figures. Double-click to run; each job is skipped once its .out says it finished.",
       "set ORCA=F:\\ORCA\\orca.exe", 'cd /d "%~dp0"']
for k in ORDER:
    n = 3 if k in TS else 2
    bat += [f'findstr /c:"ORCA TERMINATED NORMALLY" "{k}.out" >nul 2>&1 && (echo {k} already done) || (', f"  echo Running {k} ...", f'  "%ORCA%" {k}.inp > {k}.out', ")"]
bat += ["echo.", "echo All Chapter 30 jobs have finished. Zip this whole folder and send it to Claude.", "pause"]
write(os.path.join(OUT, "run_all.bat"), "\n".join(bat) + "\n")
write(os.path.join(OUT, "README.txt"), "Chapter 30 ORCA jobs for orgo-live-figures (Dec 21, 2026)\n\n"
      "Run these after the Chapter 28 jobs have finished.\n"
      "1. Right-click the zip, Extract All, and open the ch30_orca folder (no spaces in the folder path).\n"
      f"2. Double-click run_all.bat. It runs {len(ORDER)} jobs in turn with F:\\ORCA\\orca.exe on 8 cores.\n"
      "   If it stops or Omen restarts, double-click it again: finished jobs are skipped.\n"
      "3. When it says all jobs have finished, zip the whole ch30_orca folder and attach it in the chat.\n\n"
      "Pericyclic transition states: cyclobutene and cis-3,4-dimethylcyclobutene ring opening (conrotatory), the chair and boat\n"
      "Cope rearrangement of 1,5-hexadiene, and the Claisen rearrangement of allyl vinyl ether; plus their reactants and products.\n"
      "B3LYP-D3(BJ)/6-31G* geometries, frequencies and IRC paths; B3LYP-D3(BJ)/def2-TZVP energies.\n")
print(len(ORDER), "jobs:", {k: len(S[k]["atoms"]) for k in ORDER})
