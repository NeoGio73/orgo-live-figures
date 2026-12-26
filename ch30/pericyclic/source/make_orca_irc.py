"""ORCA reruns of the two Chapter 30 IRCs that stopped at the 80-step limit (Claisen both ways, cis-3,4-dimethylcyclobutene
forward). Each input restarts from the optimized transition state and its Hessian from the first run (key.xyz, key.hess):
  1. B3LYP-D3(BJ)/6-31G* IRC, both directions, MaxIter 500 (same method as before);
  2. and 3. Opt + Freq of each IRC end, so every path ends in a checked minimum (no imaginary frequency).
Writes orca/ch30_irc/ with the inputs, the two TS files each needs, run_all.bat and README.txt.
Run: python3 make_orca_irc.py /path/to/first-run/ch30_orca
"""
import os, shutil, sys
HERE = os.path.dirname(os.path.abspath(__file__))
FIRST = sys.argv[1]
OUT = os.path.join(HERE, "orca", "ch30_irc"); shutil.rmtree(OUT, ignore_errors=True); os.makedirs(OUT)
HDR = "%pal nprocs 8 end\n%maxcore 4000\n"
LO = "B3LYP D3BJ 6-31G* RIJCOSX def2/J TightSCF"
CASES = {"claisen": "Claisen rearrangement of allyl vinyl ether", "dmcb_conrot": "cis-3,4-dimethylcyclobutene conrotatory opening"}
def write(p, t): open(p, "w", newline="\r\n").write(t)
for k, name in CASES.items():
    for ext in (".xyz", ".hess"):
        shutil.copy(os.path.join(FIRST, k + ext), os.path.join(OUT, k + ext))
    j = k + "_irc"
    write(os.path.join(OUT, j + ".inp"),
          f"# Chapter 30, {name}: IRC rerun from the first run's TS ({k}.xyz, {k}.hess), MaxIter 500, then Opt + Freq of both ends\n"
          f"! {LO} IRC\n{HDR}%irc\n  MaxIter 500\n  Direction both\n  InitHess read\n  Hess_Filename \"{k}.hess\"\nend\n* xyzfile 0 1 {k}.xyz\n\n"
          f"$new_job\n! {LO} Opt Freq\n{HDR}%geom\n  MaxIter 300\nend\n* xyzfile 0 1 {j}_IRC_F.xyz\n\n"
          f"$new_job\n! {LO} Opt Freq\n{HDR}%geom\n  MaxIter 300\nend\n* xyzfile 0 1 {j}_IRC_B.xyz\n")
bat = ["@echo off", "rem Chapter 30 IRC reruns for orgo-live-figures. Double-click to run; a job is skipped once its .out says it finished.",
       "set ORCA=F:\\ORCA\\orca.exe", 'cd /d "%~dp0"']
for k in CASES:
    j = k + "_irc"
    bat += [f'findstr /c:"ORCA TERMINATED NORMALLY" "{j}.out" >nul 2>&1 && (echo {j} already done) || (', f"  echo Running {j} ...", f'  "%ORCA%" {j}.inp > {j}.out', ")"]
bat += ["echo.", "echo Both Chapter 30 IRC reruns have finished. Zip this whole folder and send it to Claude.", "pause"]
write(os.path.join(OUT, "run_all.bat"), "\n".join(bat) + "\n")
write(os.path.join(OUT, "README.txt"), "Chapter 30 IRC reruns for orgo-live-figures (Dec 26, 2026)\n\n"
      "1. Right-click the zip, Extract All, and open the ch30_irc folder (no spaces in the folder path).\n"
      "2. Double-click run_all.bat. It runs 2 jobs in turn with F:\\ORCA\\orca.exe on 8 cores.\n"
      "   If it stops or Omen restarts, double-click it again: a finished job is skipped.\n"
      "3. When it says both have finished, zip the whole ch30_irc folder and attach it in the chat.\n\n"
      "The first run's IRCs for the Claisen rearrangement (both directions) and the dimethylcyclobutene opening (forward)\n"
      "stopped at the 80-step limit. These restart from the same transition states with up to 500 steps, then optimize\n"
      "each end and check its frequencies. B3LYP-D3(BJ)/6-31G*, gas phase, RIJCOSX, as before.\n")
print("wrote", sorted(os.listdir(OUT)))
