"""ORCA inputs for Chapter 4 (run on Omen with ORCA 6.1.1). Writes orca/ch04_orca/ from orca/starts.json (orca_starts.py).
Every structure: <key>.inp, B3LYP-D3(BJ)/6-31G* Opt + Freq (zero-point energy, enthalpy and free energy at 298 K), then a
B3LYP-D3(BJ)/def2-TZVP single point; and <key>_cc.inp, a DLPNO-CCSD(T)/cc-pVTZ single point (RHF reference, frozen core,
NormalPNO) at the optimized geometry. The coupled-cluster step is a separate input because settings carry over between
$new_job steps in ORCA: the dispersion correction (which ORCA won't combine with coupled cluster) and the functional
(which would have made the reference a DFT determinant). Gas phase, RIJCOSX for the DFT steps.
Structures: axial and equatorial chairs of 11 monosubstituted cyclohexanes (Table 4.1), trans- and cis-1,2-dimethyl-
cyclohexane and cis-1-tert-butyl-4-chlorocyclohexane in both chairs, trans- and cis-decalin; cyclopropane to cyclooctane
and all-anti hexane, heptane and octane for the ring strain of Figure 4.4.
Also the cyclohexane twist-boat (start: the B3LYP/6-31G* twist-boat of the charge maps).
Run: python3 make_orca.py
"""
import json, os, shutil
HERE = os.path.dirname(os.path.abspath(__file__))
S = json.load(open(os.path.join(HERE, "orca", "starts.json")))
OUT = os.path.join(HERE, "orca", "ch04_orca"); shutil.rmtree(OUT, ignore_errors=True); os.makedirs(OUT)
HDR = "%pal nprocs 8 end\n%maxcore 4000\n"
LO = "B3LYP D3BJ 6-31G* RIJCOSX def2/J TightSCF TightOpt"
CC = "RHF DLPNO-CCSD(T) cc-pVTZ cc-pVTZ/C TightSCF"
HI = "B3LYP D3BJ def2-TZVP RIJCOSX def2/J TightSCF"
def xyz(atoms): return "\n".join(f"  {a['el']:2s} {a['xyz'][0]:12.6f} {a['xyz'][1]:12.6f} {a['xyz'][2]:12.6f}" for a in atoms)
def write(p, t): open(p, "w", newline="\r\n").write(t)
ORDER = sorted(S, key=lambda k: len(S[k]["atoms"]))
for k in ORDER:
    d = S[k]
    write(os.path.join(OUT, k + ".inp"),
          f"# Chapter 4, {d['name']}: B3LYP-D3(BJ)/6-31G* Opt + Freq, then a B3LYP-D3(BJ)/def2-TZVP single point (start: GFN2-xTB)\n"
          f"! {LO} Freq\n{HDR}%geom MaxIter 300 end\n* xyz 0 1\n{xyz(d['atoms'])}\n*\n\n"
          f"$new_job\n! {HI}\n{HDR}* xyzfile 0 1 {k}.xyz\n")
    write(os.path.join(OUT, k + "_cc.inp"),
          f"# Chapter 4, {d['name']}: DLPNO-CCSD(T)/cc-pVTZ single point at the B3LYP-D3(BJ)/6-31G* geometry from {k}.inp\n"
          f"! {CC}\n{HDR}* xyzfile 0 1 {k}.xyz\n")
bat = ["@echo off", "rem Chapter 4 calculations for orgo-live-figures. Double-click to run; each job is skipped once its .out says it finished.",
       "set ORCA=F:\\ORCA\\orca.exe", 'cd /d "%~dp0"']
for k in ORDER:
    bat += [f'findstr /c:"ORCA TERMINATED NORMALLY" "{k}.out" >nul 2>&1 && (echo {k} already done) || (', f"  echo Running {k} ...", f'  "%ORCA%" {k}.inp > {k}.out', ")"]
    bat += [f'findstr /c:"ORCA TERMINATED NORMALLY" "{k}_cc.out" >nul 2>&1 && (echo {k}_cc already done) || (', f"  echo Running {k}_cc ...", f'  "%ORCA%" {k}_cc.inp > {k}_cc.out', ")"]
bat += ["echo.", "echo All Chapter 4 jobs have finished. Zip this whole folder and send it to Claude.", "pause"]
write(os.path.join(OUT, "run_all.bat"), "\n".join(bat) + "\n")
write(os.path.join(OUT, "README.txt"), "Chapter 4 ORCA jobs for orgo-live-figures (Dec 24, 2026; replaces the Dec 22 set)\n\n"
      "Run these after the Chapter 30 jobs have finished.\n"
      "1. Right-click the zip, Extract All, and open the ch04_orca folder (no spaces in the folder path).\n"
      f"2. Double-click run_all.bat. It runs {len(ORDER)} structures, each a DFT job then a coupled-cluster job, with F:\\ORCA\\orca.exe on 8 cores, smallest first.\n"
      "   If it stops or Omen restarts, double-click it again: finished jobs are skipped.\n"
      "3. When it says all jobs have finished, zip the whole ch04_orca folder and attach it in the chat.\n\n"
      "Cyclohexane conformations (axial versus equatorial, Table 4.1; disubstituted cyclohexanes; decalins) and ring strain\n"
      "(cyclopropane to cyclooctane). B3LYP-D3(BJ)/6-31G* geometries and frequencies; DLPNO-CCSD(T)/cc-pVTZ and\n"
      "B3LYP-D3(BJ)/def2-TZVP energies.\n")
print(len(ORDER), "jobs:", {k: len(S[k]["atoms"]) for k in ORDER})
