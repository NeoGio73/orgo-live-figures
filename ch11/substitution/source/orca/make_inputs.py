import json, os, numpy as np, shutil
from rdkit import Chem
from rdkit.Chem import AllChem
C="/root/claude-science-work/claude-042486f3/.cache"
OUT="ch11_orca"; shutil.rmtree(OUT,ignore_errors=True)
for d in ["sn2","chairs"]: os.makedirs(f"{OUT}/{d}")
HDR="%pal nprocs 8 end\n%maxcore 4000\n"
def xyzblock(atoms): return "\n".join(f"  {a['el']:2s} {a['xyz'][0]:12.6f} {a['xyz'][1]:12.6f} {a['xyz'][2]:12.6f}" for a in atoms)
def write(path, txt): open(path,"w",newline="\r\n").write(txt)
jobs=[]
# --- SN2: reactants (Cl-, R-Cl) and identity transition states, all at one level in ORCA
WATER="CPCM(Water)"
def opt_then_water(name, charge, atoms, ts=False):
    kw = "OptTS Freq" if ts else ("" if len(atoms)==1 else "Opt Freq")
    extra = "%geom\n  Calc_Hess true\n  Recalc_Hess 10\n  MaxIter 200\nend\n" if ts else ("" if len(atoms)==1 else "%geom MaxIter 200 end\n")
    txt=(f"# Chapter 11, {name}: B3LYP/6-31+G* {'transition state' if ts else 'minimum'} in the gas phase, then a water single point\n"
         f"! B3LYP 6-31+G* RIJCOSX def2/J TightSCF {('TightOpt '+kw) if kw else ''}\n{HDR}{extra}* xyz {charge} 1\n{xyzblock(atoms)}\n*\n\n" +
         (f"$new_job\n! B3LYP 6-31+G* RIJCOSX def2/J TightSCF {WATER}\n{HDR}* xyzfile {charge} 1 {name}.xyz\n" if len(atoms)>1 else f"$new_job\n! B3LYP 6-31+G* RIJCOSX def2/J TightSCF {WATER}\n{HDR}* xyz {charge} 1\n{xyzblock(atoms)}\n*\n"))
    write(f"{OUT}/sn2/{name}.inp", txt); jobs.append(("sn2",name))
sub=f"{C}/sub11_data"
opt_then_water("Cl_anion", -1, [{"el":"Cl","xyz":[0,0,0]}])
for k in ["MeCl","EtCl","iPrCl","tBuCl","neoCl"]:
    opt_then_water(k, 0, json.load(open(f"{sub}/{k}.json"))["atoms"])
for k in ["me","et","ipr","tbu","neo"]:
    opt_then_water(f"{k}_ts", -1, json.load(open(f"{C}/sn2ts11_data/{k}_ts.json"))["atoms"], ts=True)
# --- chairs: same conformer choice as compute.py (60 MMFF conformers, lowest chair with Cl axial / equatorial)
CHAIRS={"chlorocyclohexane":"ClC1CCCCC1","menthyl":"CC(C)[C@@H]1CC[C@@H](C)C[C@H]1Cl","neomenthyl":"CC(C)[C@@H]1CC[C@@H](C)C[C@@H]1Cl"}
def ring_info(m,X):
    ring=[r for r in m.GetRingInfo().AtomRings() if len(r)==6][0]
    P=X[list(ring)];c=P.mean(0);w,v=np.linalg.eigh((P-c).T@(P-c));nrm=v[:,0];tors=[]
    for k in range(6):
        a,b,cc,d=[X[ring[(k+j)%6]] for j in range(4)]
        b0,b1,b2=a-b,cc-b,d-cc;b1n=b1/np.linalg.norm(b1);vv=b0-(b0@b1n)*b1n;ww=b2-(b2@b1n)*b1n
        tors.append(np.degrees(np.arctan2(np.cross(b1n,vv)@ww,vv@ww)))
    chair=all(40<abs(t)<75 for t in tors) and all(np.sign(tors[k])!=np.sign(tors[(k+1)%6]) for k in range(6))
    return ring,nrm,chair
summary={}
for name,smi in CHAIRS.items():
    m=Chem.AddHs(Chem.MolFromSmiles(smi)); cids=list(AllChem.EmbedMultipleConfs(m,60,randomSeed=3))
    en=AllChem.MMFFOptimizeMoleculeConfs(m,maxIters=4000)
    cl=[a.GetIdx() for a in m.GetAtoms() if a.GetSymbol()=="Cl"][0]; ccl=m.GetAtomWithIdx(cl).GetNeighbors()[0].GetIdx()
    best={}
    for cid,(conv,e) in zip(cids,en):
        X=m.GetConformer(cid).GetPositions(); ring,nrm,chair=ring_info(m,X)
        if not chair: continue
        u=X[cl]-X[ccl];u/=np.linalg.norm(u); kind="ax" if abs(u@nrm)>0.8 else "eq"
        if kind not in best or e<best[kind][0]: best[kind]=(e,X.copy())
    for kind,(e,X) in best.items():
        atoms=[{"el":a.GetSymbol(),"xyz":list(map(float,X[i]))} for i,a in enumerate(m.GetAtoms())]
        nm=f"{name}_Cl{kind}"
        txt=(f"# Chapter 11, {nm}: B3LYP/6-31G* optimization in the gas phase (start: lowest MMFF chair of 60), then a B3LYP/6-31+G* single point\n"
             f"! B3LYP 6-31G* RIJCOSX def2/J TightSCF Opt\n{HDR}%geom MaxIter 200 end\n* xyz 0 1\n{xyzblock(atoms)}\n*\n\n" +
             f"$new_job\n! B3LYP 6-31+G* RIJCOSX def2/J TightSCF\n{HDR}* xyzfile 0 1 {nm}.xyz\n")
        write(f"{OUT}/chairs/{nm}.inp",txt); jobs.append(("chairs",nm)); summary[nm]={"mmff_kcal":round(float(e),2),"smiles":smi}
json.dump(summary,open(f"{OUT}/chairs/mmff_starts.json","w"),indent=1)
bat=["@echo off","rem Chapter 11 calculations for orgo-live-figures. Double-click to run; each job is skipped once its .out file says it finished.",
     'set ORCA=F:\\ORCA\\orca.exe','cd /d "%~dp0"']
for d,n in jobs:
    bat+=[f'findstr /c:"ORCA TERMINATED NORMALLY" "{d}\\{n}.out" >nul 2>&1 && (echo {n} already done) || (',
          f'  echo Running {n} ...', f'  pushd {d}', f'  "%ORCA%" {n}.inp > {n}.out', '  popd', ')']
bat+=["echo.","echo All Chapter 11 jobs have finished. Zip the sn2 and chairs folders and attach the zip in the chat.","pause"]
write(f"{OUT}/run_all.bat","\n".join(bat)+"\n")
write(f"{OUT}/README.txt","Chapter 11 ORCA jobs for orgo-live-figures (Dec 20, 2026)\n\n"
 "1. Unzip this folder somewhere of its own (for example your home folder), not inside Mechanism Animations.\n"
 "2. Double-click run_all.bat. It runs every job in turn with F:\\ORCA\\orca.exe on 8 cores.\n"
 "   If it stops or Omen restarts, double-click it again: finished jobs are skipped.\n"
 "3. When it says all jobs have finished, zip the sn2 and chairs folders (the .out and .xyz files are what matter)\n"
 "   and attach the zip in the chat.\n\n"
 "sn2:    Cl- and the five alkyl chlorides (optimized, then water by CPCM), and the five Cl- + R-Cl identity\n"
 "        transition states (OptTS with frequencies, then water). All B3LYP/6-31+G*.\n"
 "chairs: chlorocyclohexane, menthyl and neomenthyl chloride with Cl axial and Cl equatorial.\n"
 "        B3LYP/6-31G* optimization, then a B3LYP/6-31+G* single point.\n")
print(len(jobs), [n for d,n in jobs])
