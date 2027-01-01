"""ORCA inputs for Chapter 25 (run on Omen). Each job: B3LYP/6-31G* optimization in the gas phase
(with frequencies for the single sugars and model ethers, to confirm minima), then B3LYP/6-31+G*
single points in the gas phase and in water (CPCM). Starts: starts.json (lowest MMFF conformer of
the wanted chair). Writes ch25_orca/ with one .inp per molecule, run_all.bat and README.txt."""
import json, os, shutil
S = json.load(open("starts.json"))
OUT = "ch25_orca"; shutil.rmtree(OUT, ignore_errors=True); os.makedirs(OUT)
HDR = "%pal nprocs 8 end\n%maxcore 4000\n"
def xyz(atoms): return "\n".join(f"  {a['el']:2s} {a['xyz'][0]:12.6f} {a['xyz'][1]:12.6f} {a['xyz'][2]:12.6f}" for a in atoms)
def write(p, t): open(p, "w", newline="\r\n").write(t)
order = ["THPOMe_ax", "THPOMe_eq", "cyOMe_ax", "cyOMe_eq", "aGlc", "bGlc", "bGlc1C4", "bMan", "bGal", "bFruP", "bFruF",
         "lactose", "maltose", "cellobiose", "sucrose"]
for k in order:
    d = S[k]; big = len(d["atoms"]) > 30
    t = (f"# Chapter 25, {d['name'].replace('α','alpha').replace('β','beta')}: B3LYP/6-31G* optimization{'' if big else ' + frequencies'} (gas), then B3LYP/6-31+G* in gas and water (CPCM)\n"
         f"# start: lowest of 150 MMFF conformers in the wanted ring form ({d['want']})\n"
         f"! B3LYP 6-31G* RIJCOSX def2/J TightSCF TightOpt{'' if big else ' Freq'}\n{HDR}%geom MaxIter 300 end\n* xyz 0 1\n{xyz(d['atoms'])}\n*\n\n"
         f"$new_job\n! B3LYP 6-31+G* RIJCOSX def2/J TightSCF\n{HDR}* xyzfile 0 1 {k}.xyz\n\n"
         f"$new_job\n! B3LYP 6-31+G* RIJCOSX def2/J TightSCF CPCM(Water)\n{HDR}* xyzfile 0 1 {k}.xyz\n")
    write(f"{OUT}/{k}.inp", t)
bat = ["@echo off", "rem Chapter 25 calculations for orgo-live-figures. Double-click to run; each job is skipped once its .out says it finished.",
       "set ORCA=F:\\ORCA\\orca.exe", 'cd /d "%~dp0"']
for k in order:
    bat += [f'findstr /c:"ORCA TERMINATED NORMALLY" "{k}.out" >nul 2>&1 && (echo {k} already done) || (',
            f'  echo Running {k} ...', f'  "%ORCA%" {k}.inp > {k}.out', ')']
bat += ["echo.", "echo All Chapter 25 jobs have finished. Zip this whole folder and send it to Claude.", "pause"]
write(f"{OUT}/run_all.bat", "\n".join(bat) + "\n")
write(f"{OUT}/README.txt", "Chapter 25 ORCA jobs for orgo-live-figures (Dec 21, 2026)\n\n"
      "1. Right-click the zip, Extract All, and open the ch25_orca folder (no spaces in the folder path).\n"
      "2. Double-click run_all.bat. It runs 15 jobs in turn with F:\\ORCA\\orca.exe on 8 cores.\n"
      "   If it stops or Omen restarts, double-click it again: finished jobs are skipped.\n"
      "3. When it says all jobs have finished, zip the whole ch25_orca folder and attach it in the chat.\n\n"
      "Model ethers (anomeric effect), the glucose anomers and its flipped chair, mannose, galactose, fructose\n"
      "(pyranose and furanose), and four disaccharides. B3LYP/6-31G* geometry, B3LYP/6-31+G* energies, gas and water.\n")
json.dump({k: {kk: v for kk, v in S[k].items() if kk != "atoms"} for k in order}, open(f"{OUT}/starts_summary.json", "w"), indent=1, ensure_ascii=False)
print(len(order), "jobs")
