@echo off
rem Frequency checks for orgo-live-figures. Double-click to run; each finished job is skipped on a rerun.
set ORCA=F:\ORCA\orca.exe
cd /d "%~dp0"
findstr /c:"ORCA TERMINATED NORMALLY" "acid__H2O_base.out" >nul 2>&1 && (echo acid__H2O_base already done) || (
  echo Running acid__H2O_base ...
  "%ORCA%" acid__H2O_base.inp > acid__H2O_base.out
  del /q acid__H2O_base.gbw acid__H2O_base.densities acid__H2O_base.densitiesinfo acid__H2O_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "pol2__NaCl.out" >nul 2>&1 && (echo pol2__NaCl already done) || (
  echo Running pol2__NaCl ...
  "%ORCA%" pol2__NaCl.inp > pol2__NaCl.out
  del /q pol2__NaCl.gbw pol2__NaCl.densities pol2__NaCl.densitiesinfo pol2__NaCl.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "react6__hcl.out" >nul 2>&1 && (echo react6__hcl already done) || (
  echo Running react6__hcl ...
  "%ORCA%" react6__hcl.inp > react6__hcl.out
  del /q react6__hcl.gbw react6__hcl.densities react6__hcl.densitiesinfo react6__hcl.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid__H2O.out" >nul 2>&1 && (echo acid__H2O already done) || (
  echo Running acid__H2O ...
  "%ORCA%" acid__H2O.inp > acid__H2O.out
  del /q acid__H2O.gbw acid__H2O.densities acid__H2O.densitiesinfo acid__H2O.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acyl21__H2O.out" >nul 2>&1 && (echo acyl21__H2O already done) || (
  echo Running acyl21__H2O ...
  "%ORCA%" acyl21__H2O.inp > acyl21__H2O.out
  del /q acyl21__H2O.gbw acyl21__H2O.densities acyl21__H2O.densitiesinfo acyl21__H2O.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk8__dichlorocarbene.out" >nul 2>&1 && (echo alk8__dichlorocarbene already done) || (
  echo Running alk8__dichlorocarbene ...
  "%ORCA%" alk8__dichlorocarbene.inp > alk8__dichlorocarbene.out
  del /q alk8__dichlorocarbene.gbw alk8__dichlorocarbene.densities alk8__dichlorocarbene.densitiesinfo alk8__dichlorocarbene.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk9__acetylide.out" >nul 2>&1 && (echo alk9__acetylide already done) || (
  echo Running alk9__acetylide ...
  "%ORCA%" alk9__acetylide.inp > alk9__acetylide.out
  del /q alk9__acetylide.gbw alk9__acetylide.densities alk9__acetylide.densitiesinfo alk9__acetylide.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__H2O.out" >nul 2>&1 && (echo alpha22__H2O already done) || (
  echo Running alpha22__H2O ...
  "%ORCA%" alpha22__H2O.inp > alpha22__H2O.out
  del /q alpha22__H2O.gbw alpha22__H2O.densities alpha22__H2O.densitiesinfo alpha22__H2O.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "bond1__H2O.out" >nul 2>&1 && (echo bond1__H2O already done) || (
  echo Running bond1__H2O ...
  "%ORCA%" bond1__H2O.inp > bond1__H2O.out
  del /q bond1__H2O.gbw bond1__H2O.densities bond1__H2O.densitiesinfo bond1__H2O.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "carb__H2O.out" >nul 2>&1 && (echo carb__H2O already done) || (
  echo Running carb__H2O ...
  "%ORCA%" carb__H2O.inp > carb__H2O.out
  del /q carb__H2O.gbw carb__H2O.densities carb__H2O.densitiesinfo carb__H2O.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "cond23__H2O.out" >nul 2>&1 && (echo cond23__H2O already done) || (
  echo Running cond23__H2O ...
  "%ORCA%" cond23__H2O.inp > cond23__H2O.out
  del /q cond23__H2O.gbw cond23__H2O.densities cond23__H2O.densitiesinfo cond23__H2O.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "pol2__CO2.out" >nul 2>&1 && (echo pol2__CO2 already done) || (
  echo Running pol2__CO2 ...
  "%ORCA%" pol2__CO2.inp > pol2__CO2.out
  del /q pol2__CO2.gbw pol2__CO2.densities pol2__CO2.densitiesinfo pol2__CO2.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "pol2__water.out" >nul 2>&1 && (echo pol2__water already done) || (
  echo Running pol2__water ...
  "%ORCA%" pol2__water.inp > pol2__water.out
  del /q pol2__water.gbw pol2__water.densities pol2__water.densitiesinfo pol2__water.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "react6__water.out" >nul 2>&1 && (echo react6__water already done) || (
  echo Running react6__water ...
  "%ORCA%" react6__water.inp > react6__water.out
  del /q react6__water.gbw react6__water.densities react6__water.densitiesinfo react6__water.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid20__HCOOH_base.out" >nul 2>&1 && (echo acid20__HCOOH_base already done) || (
  echo Running acid20__HCOOH_base ...
  "%ORCA%" acid20__HCOOH_base.inp > acid20__HCOOH_base.out
  del /q acid20__HCOOH_base.gbw acid20__HCOOH_base.densities acid20__HCOOH_base.densitiesinfo acid20__HCOOH_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk3__acetylene.out" >nul 2>&1 && (echo alk3__acetylene already done) || (
  echo Running alk3__acetylene ...
  "%ORCA%" alk3__acetylene.inp > alk3__acetylene.out
  del /q alk3__acetylene.gbw alk3__acetylene.densities alk3__acetylene.densitiesinfo alk3__acetylene.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk7__methyl_cation.out" >nul 2>&1 && (echo alk7__methyl_cation already done) || (
  echo Running alk7__methyl_cation ...
  "%ORCA%" alk7__methyl_cation.inp > alk7__methyl_cation.out
  del /q alk7__methyl_cation.gbw alk7__methyl_cation.densities alk7__methyl_cation.densitiesinfo alk7__methyl_cation.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk8__methyl_cation.out" >nul 2>&1 && (echo alk8__methyl_cation already done) || (
  echo Running alk8__methyl_cation ...
  "%ORCA%" alk8__methyl_cation.inp > alk8__methyl_cation.out
  del /q alk8__methyl_cation.gbw alk8__methyl_cation.densities alk8__methyl_cation.densitiesinfo alk8__methyl_cation.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk9__acetylene.out" >nul 2>&1 && (echo alk9__acetylene already done) || (
  echo Running alk9__acetylene ...
  "%ORCA%" alk9__acetylene.inp > alk9__acetylene.out
  del /q alk9__acetylene.gbw alk9__acetylene.densities alk9__acetylene.densitiesinfo alk9__acetylene.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk9__methyl_anion.out" >nul 2>&1 && (echo alk9__methyl_anion already done) || (
  echo Running alk9__methyl_anion ...
  "%ORCA%" alk9__methyl_anion.inp > alk9__methyl_anion.out
  del /q alk9__methyl_anion.gbw alk9__methyl_anion.densities alk9__methyl_anion.densitiesinfo alk9__methyl_anion.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__NH3.out" >nul 2>&1 && (echo amine24__NH3 already done) || (
  echo Running amine24__NH3 ...
  "%ORCA%" amine24__NH3.inp > amine24__NH3.out
  del /q amine24__NH3.gbw amine24__NH3.densities amine24__NH3.densitiesinfo amine24__NH3.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "bond1__NH3.out" >nul 2>&1 && (echo bond1__NH3 already done) || (
  echo Running bond1__NH3 ...
  "%ORCA%" bond1__NH3.inp > bond1__NH3.out
  del /q bond1__NH3.gbw bond1__NH3.densities bond1__NH3.densitiesinfo bond1__NH3.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "carb__HCHO.out" >nul 2>&1 && (echo carb__HCHO already done) || (
  echo Running carb__HCHO ...
  "%ORCA%" carb__HCHO.inp > carb__HCHO.out
  del /q carb__HCHO.gbw carb__HCHO.densities carb__HCHO.densitiesinfo carb__HCHO.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "pol2__BF3.out" >nul 2>&1 && (echo pol2__BF3 already done) || (
  echo Running pol2__BF3 ...
  "%ORCA%" pol2__BF3.inp > pol2__BF3.out
  del /q pol2__BF3.gbw pol2__BF3.densities pol2__BF3.densitiesinfo pol2__BF3.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "pol2__ammonia.out" >nul 2>&1 && (echo pol2__ammonia already done) || (
  echo Running pol2__ammonia ...
  "%ORCA%" pol2__ammonia.inp > pol2__ammonia.out
  del /q pol2__ammonia.gbw pol2__ammonia.densities pol2__ammonia.densitiesinfo pol2__ammonia.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "pol2__carbonate.out" >nul 2>&1 && (echo pol2__carbonate already done) || (
  echo Running pol2__carbonate ...
  "%ORCA%" pol2__carbonate.inp > pol2__carbonate.out
  del /q pol2__carbonate.gbw pol2__carbonate.densities pol2__carbonate.densitiesinfo pol2__carbonate.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "pol2__formaldehyde.out" >nul 2>&1 && (echo pol2__formaldehyde already done) || (
  echo Running pol2__formaldehyde ...
  "%ORCA%" pol2__formaldehyde.inp > pol2__formaldehyde.out
  del /q pol2__formaldehyde.gbw pol2__formaldehyde.densities pol2__formaldehyde.densitiesinfo pol2__formaldehyde.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "react6__ammonia.out" >nul 2>&1 && (echo react6__ammonia already done) || (
  echo Running react6__ammonia ...
  "%ORCA%" react6__ammonia.inp > react6__ammonia.out
  del /q react6__ammonia.gbw react6__ammonia.densities react6__ammonia.densitiesinfo react6__ammonia.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "react6__formaldehyde.out" >nul 2>&1 && (echo react6__formaldehyde already done) || (
  echo Running react6__formaldehyde ...
  "%ORCA%" react6__formaldehyde.inp > react6__formaldehyde.out
  del /q react6__formaldehyde.gbw react6__formaldehyde.densities react6__formaldehyde.densitiesinfo react6__formaldehyde.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "sub11__Mep.out" >nul 2>&1 && (echo sub11__Mep already done) || (
  echo Running sub11__Mep ...
  "%ORCA%" sub11__Mep.inp > sub11__Mep.out
  del /q sub11__Mep.gbw sub11__Mep.densities sub11__Mep.densitiesinfo sub11__Mep.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid20__HCOOH.out" >nul 2>&1 && (echo acid20__HCOOH already done) || (
  echo Running acid20__HCOOH ...
  "%ORCA%" acid20__HCOOH.inp > acid20__HCOOH.out
  del /q acid20__HCOOH.gbw acid20__HCOOH.densities acid20__HCOOH.densitiesinfo acid20__HCOOH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid__MeOH_base.out" >nul 2>&1 && (echo acid__MeOH_base already done) || (
  echo Running acid__MeOH_base ...
  "%ORCA%" acid__MeOH_base.inp > acid__MeOH_base.out
  del /q acid__MeOH_base.gbw acid__MeOH_base.densities acid__MeOH_base.densitiesinfo acid__MeOH_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid__MeSH_base.out" >nul 2>&1 && (echo acid__MeSH_base already done) || (
  echo Running acid__MeSH_base ...
  "%ORCA%" acid__MeSH_base.inp > acid__MeSH_base.out
  del /q acid__MeSH_base.gbw acid__MeSH_base.densities acid__MeSH_base.densitiesinfo acid__MeSH_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk3__chloromethane.out" >nul 2>&1 && (echo alk3__chloromethane already done) || (
  echo Running alk3__chloromethane ...
  "%ORCA%" alk3__chloromethane.inp > alk3__chloromethane.out
  del /q alk3__chloromethane.gbw alk3__chloromethane.densities alk3__chloromethane.densitiesinfo alk3__chloromethane.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk9__vinyl_anion.out" >nul 2>&1 && (echo alk9__vinyl_anion already done) || (
  echo Running alk9__vinyl_anion ...
  "%ORCA%" alk9__vinyl_anion.inp > alk9__vinyl_anion.out
  del /q alk9__vinyl_anion.gbw alk9__vinyl_anion.densities alk9__vinyl_anion.densitiesinfo alk9__vinyl_anion.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__MeCN_base.out" >nul 2>&1 && (echo alpha22__MeCN_base already done) || (
  echo Running alpha22__MeCN_base ...
  "%ORCA%" alpha22__MeCN_base.inp > alpha22__MeCN_base.out
  del /q alpha22__MeCN_base.gbw alpha22__MeCN_base.densities alpha22__MeCN_base.densitiesinfo alpha22__MeCN_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__MeOH_base.out" >nul 2>&1 && (echo alpha22__MeOH_base already done) || (
  echo Running alpha22__MeOH_base ...
  "%ORCA%" alpha22__MeOH_base.inp > alpha22__MeOH_base.out
  del /q alpha22__MeOH_base.gbw alpha22__MeOH_base.densities alpha22__MeOH_base.densitiesinfo alpha22__MeOH_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__NH4.out" >nul 2>&1 && (echo amine24__NH4 already done) || (
  echo Running amine24__NH4 ...
  "%ORCA%" amine24__NH4.inp > amine24__NH4.out
  del /q amine24__NH4.gbw amine24__NH4.densities amine24__NH4.densitiesinfo amine24__NH4.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "pol2__CH3Cl.out" >nul 2>&1 && (echo pol2__CH3Cl already done) || (
  echo Running pol2__CH3Cl ...
  "%ORCA%" pol2__CH3Cl.inp > pol2__CH3Cl.out
  del /q pol2__CH3Cl.gbw pol2__CH3Cl.densities pol2__CH3Cl.densitiesinfo pol2__CH3Cl.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "pol2__methane.out" >nul 2>&1 && (echo pol2__methane already done) || (
  echo Running pol2__methane ...
  "%ORCA%" pol2__methane.inp > pol2__methane.out
  del /q pol2__methane.gbw pol2__methane.densities pol2__methane.densitiesinfo pol2__methane.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "pol2__methoxide.out" >nul 2>&1 && (echo pol2__methoxide already done) || (
  echo Running pol2__methoxide ...
  "%ORCA%" pol2__methoxide.inp > pol2__methoxide.out
  del /q pol2__methoxide.gbw pol2__methoxide.densities pol2__methoxide.densitiesinfo pol2__methoxide.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "pol2__methyllithium.out" >nul 2>&1 && (echo pol2__methyllithium already done) || (
  echo Running pol2__methyllithium ...
  "%ORCA%" pol2__methyllithium.inp > pol2__methyllithium.out
  del /q pol2__methyllithium.gbw pol2__methyllithium.densities pol2__methyllithium.densitiesinfo pol2__methyllithium.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "react6__chloromethane.out" >nul 2>&1 && (echo react6__chloromethane already done) || (
  echo Running react6__chloromethane ...
  "%ORCA%" react6__chloromethane.inp > react6__chloromethane.out
  del /q react6__chloromethane.gbw react6__chloromethane.densities react6__chloromethane.densitiesinfo react6__chloromethane.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "react6__methyllithium.out" >nul 2>&1 && (echo react6__methyllithium already done) || (
  echo Running react6__methyllithium ...
  "%ORCA%" react6__methyllithium.inp > react6__methyllithium.out
  del /q react6__methyllithium.gbw react6__methyllithium.densities react6__methyllithium.densitiesinfo react6__methyllithium.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "sub11__MeCl.out" >nul 2>&1 && (echo sub11__MeCl already done) || (
  echo Running sub11__MeCl ...
  "%ORCA%" sub11__MeCl.inp > sub11__MeCl.out
  del /q sub11__MeCl.gbw sub11__MeCl.densities sub11__MeCl.densitiesinfo sub11__MeCl.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "sub11__MeCl_w.out" >nul 2>&1 && (echo sub11__MeCl_w already done) || (
  echo Running sub11__MeCl_w ...
  "%ORCA%" sub11__MeCl_w.inp > sub11__MeCl_w.out
  del /q sub11__MeCl_w.gbw sub11__MeCl_w.densities sub11__MeCl_w.densitiesinfo sub11__MeCl_w.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid__MeOH.out" >nul 2>&1 && (echo acid__MeOH already done) || (
  echo Running acid__MeOH ...
  "%ORCA%" acid__MeOH.inp > acid__MeOH.out
  del /q acid__MeOH.gbw acid__MeOH.densities acid__MeOH.densitiesinfo acid__MeOH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid__MeSH.out" >nul 2>&1 && (echo acid__MeSH already done) || (
  echo Running acid__MeSH ...
  "%ORCA%" acid__MeSH.inp > acid__MeSH.out
  del /q acid__MeSH.gbw acid__MeSH.densities acid__MeSH.densitiesinfo acid__MeSH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk3__acetonitrile.out" >nul 2>&1 && (echo alk3__acetonitrile already done) || (
  echo Running alk3__acetonitrile ...
  "%ORCA%" alk3__acetonitrile.inp > alk3__acetonitrile.out
  del /q alk3__acetonitrile.gbw alk3__acetonitrile.densities alk3__acetonitrile.densitiesinfo alk3__acetonitrile.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk3__ethylene.out" >nul 2>&1 && (echo alk3__ethylene already done) || (
  echo Running alk3__ethylene ...
  "%ORCA%" alk3__ethylene.inp > alk3__ethylene.out
  del /q alk3__ethylene.gbw alk3__ethylene.densities alk3__ethylene.densitiesinfo alk3__ethylene.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk3__methanethiol.out" >nul 2>&1 && (echo alk3__methanethiol already done) || (
  echo Running alk3__methanethiol ...
  "%ORCA%" alk3__methanethiol.inp > alk3__methanethiol.out
  del /q alk3__methanethiol.gbw alk3__methanethiol.densities alk3__methanethiol.densitiesinfo alk3__methanethiol.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk3__methanol.out" >nul 2>&1 && (echo alk3__methanol already done) || (
  echo Running alk3__methanol ...
  "%ORCA%" alk3__methanol.inp > alk3__methanol.out
  del /q alk3__methanol.gbw alk3__methanol.densities alk3__methanol.densitiesinfo alk3__methanol.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__AcCl_base.out" >nul 2>&1 && (echo alpha22__AcCl_base already done) || (
  echo Running alpha22__AcCl_base ...
  "%ORCA%" alpha22__AcCl_base.inp > alpha22__AcCl_base.out
  del /q alpha22__AcCl_base.gbw alpha22__AcCl_base.densities alpha22__AcCl_base.densitiesinfo alpha22__AcCl_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__MeCHO_base.out" >nul 2>&1 && (echo alpha22__MeCHO_base already done) || (
  echo Running alpha22__MeCHO_base ...
  "%ORCA%" alpha22__MeCHO_base.inp > alpha22__MeCHO_base.out
  del /q alpha22__MeCHO_base.gbw alpha22__MeCHO_base.densities alpha22__MeCHO_base.densitiesinfo alpha22__MeCHO_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__MeCN.out" >nul 2>&1 && (echo alpha22__MeCN already done) || (
  echo Running alpha22__MeCN ...
  "%ORCA%" alpha22__MeCN.inp > alpha22__MeCN.out
  del /q alpha22__MeCN.gbw alpha22__MeCN.densities alpha22__MeCN.densitiesinfo alpha22__MeCN.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__MeOH.out" >nul 2>&1 && (echo alpha22__MeOH already done) || (
  echo Running alpha22__MeOH ...
  "%ORCA%" alpha22__MeOH.inp > alpha22__MeOH.out
  del /q alpha22__MeOH.gbw alpha22__MeOH.densities alpha22__MeOH.densitiesinfo alpha22__MeOH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "bond1__methanethiol.out" >nul 2>&1 && (echo bond1__methanethiol already done) || (
  echo Running bond1__methanethiol ...
  "%ORCA%" bond1__methanethiol.inp > bond1__methanethiol.out
  del /q bond1__methanethiol.gbw bond1__methanethiol.densities bond1__methanethiol.densitiesinfo bond1__methanethiol.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "bond1__methanol.out" >nul 2>&1 && (echo bond1__methanol already done) || (
  echo Running bond1__methanol ...
  "%ORCA%" bond1__methanol.inp > bond1__methanol.out
  del /q bond1__methanol.gbw bond1__methanol.densities bond1__methanol.densitiesinfo bond1__methanol.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "pol2__methanethiol.out" >nul 2>&1 && (echo pol2__methanethiol already done) || (
  echo Running pol2__methanethiol ...
  "%ORCA%" pol2__methanethiol.inp > pol2__methanethiol.out
  del /q pol2__methanethiol.gbw pol2__methanethiol.densities pol2__methanethiol.densitiesinfo pol2__methanethiol.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "pol2__methanol.out" >nul 2>&1 && (echo pol2__methanol already done) || (
  echo Running pol2__methanol ...
  "%ORCA%" pol2__methanol.inp > pol2__methanol.out
  del /q pol2__methanol.gbw pol2__methanol.densities pol2__methanol.densitiesinfo pol2__methanol.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "poly31__ethylene.out" >nul 2>&1 && (echo poly31__ethylene already done) || (
  echo Running poly31__ethylene ...
  "%ORCA%" poly31__ethylene.inp > poly31__ethylene.out
  del /q poly31__ethylene.gbw poly31__ethylene.densities poly31__ethylene.densitiesinfo poly31__ethylene.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "react6__ethylene.out" >nul 2>&1 && (echo react6__ethylene already done) || (
  echo Running react6__ethylene ...
  "%ORCA%" react6__ethylene.inp > react6__ethylene.out
  del /q react6__ethylene.gbw react6__ethylene.densities react6__ethylene.densitiesinfo react6__ethylene.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "react6__methanol.out" >nul 2>&1 && (echo react6__methanol already done) || (
  echo Running react6__methanol ...
  "%ORCA%" react6__methanol.inp > react6__methanol.out
  del /q react6__methanol.gbw react6__methanol.densities react6__methanol.densitiesinfo react6__methanol.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid20__AcOH_base.out" >nul 2>&1 && (echo acid20__AcOH_base already done) || (
  echo Running acid20__AcOH_base ...
  "%ORCA%" acid20__AcOH_base.inp > acid20__AcOH_base.out
  del /q acid20__AcOH_base.gbw acid20__AcOH_base.densities acid20__AcOH_base.densitiesinfo acid20__AcOH_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid20__TFA_base.out" >nul 2>&1 && (echo acid20__TFA_base already done) || (
  echo Running acid20__TFA_base ...
  "%ORCA%" acid20__TFA_base.inp > acid20__TFA_base.out
  del /q acid20__TFA_base.gbw acid20__TFA_base.densities acid20__TFA_base.densitiesinfo acid20__TFA_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acyl21__AcCl.out" >nul 2>&1 && (echo acyl21__AcCl already done) || (
  echo Running acyl21__AcCl ...
  "%ORCA%" acyl21__AcCl.inp > acyl21__AcCl.out
  del /q acyl21__AcCl.gbw acyl21__AcCl.densities acyl21__AcCl.densitiesinfo acyl21__AcCl.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acyl21__MeCHO.out" >nul 2>&1 && (echo acyl21__MeCHO already done) || (
  echo Running acyl21__MeCHO ...
  "%ORCA%" acyl21__MeCHO.inp > acyl21__MeCHO.out
  del /q acyl21__MeCHO.gbw acyl21__MeCHO.densities acyl21__MeCHO.densitiesinfo acyl21__MeCHO.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk3__acetaldehyde.out" >nul 2>&1 && (echo alk3__acetaldehyde already done) || (
  echo Running alk3__acetaldehyde ...
  "%ORCA%" alk3__acetaldehyde.inp > alk3__acetaldehyde.out
  del /q alk3__acetaldehyde.gbw alk3__acetaldehyde.densities alk3__acetaldehyde.densitiesinfo alk3__acetaldehyde.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk3__acetylchloride.out" >nul 2>&1 && (echo alk3__acetylchloride already done) || (
  echo Running alk3__acetylchloride ...
  "%ORCA%" alk3__acetylchloride.inp > alk3__acetylchloride.out
  del /q alk3__acetylchloride.gbw alk3__acetylchloride.densities alk3__acetylchloride.densitiesinfo alk3__acetylchloride.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk3__methylamine.out" >nul 2>&1 && (echo alk3__methylamine already done) || (
  echo Running alk3__methylamine ...
  "%ORCA%" alk3__methylamine.inp > alk3__methylamine.out
  del /q alk3__methylamine.gbw alk3__methylamine.densities alk3__methylamine.densitiesinfo alk3__methylamine.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk7__ethyl_cation.out" >nul 2>&1 && (echo alk7__ethyl_cation already done) || (
  echo Running alk7__ethyl_cation ...
  "%ORCA%" alk7__ethyl_cation.inp > alk7__ethyl_cation.out
  del /q alk7__ethyl_cation.gbw alk7__ethyl_cation.densities alk7__ethyl_cation.densitiesinfo alk7__ethyl_cation.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__AcCl.out" >nul 2>&1 && (echo alpha22__AcCl already done) || (
  echo Running alpha22__AcCl ...
  "%ORCA%" alpha22__AcCl.inp > alpha22__AcCl.out
  del /q alpha22__AcCl.gbw alpha22__AcCl.densities alpha22__AcCl.densitiesinfo alpha22__AcCl.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__AcOH_base.out" >nul 2>&1 && (echo alpha22__AcOH_base already done) || (
  echo Running alpha22__AcOH_base ...
  "%ORCA%" alpha22__AcOH_base.inp > alpha22__AcOH_base.out
  del /q alpha22__AcOH_base.gbw alpha22__AcOH_base.densities alpha22__AcOH_base.densitiesinfo alpha22__AcOH_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__C2H6_base.out" >nul 2>&1 && (echo alpha22__C2H6_base already done) || (
  echo Running alpha22__C2H6_base ...
  "%ORCA%" alpha22__C2H6_base.inp > alpha22__C2H6_base.out
  del /q alpha22__C2H6_base.gbw alpha22__C2H6_base.densities alpha22__C2H6_base.densitiesinfo alpha22__C2H6_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__MeCHO.out" >nul 2>&1 && (echo alpha22__MeCHO already done) || (
  echo Running alpha22__MeCHO ...
  "%ORCA%" alpha22__MeCHO.inp > alpha22__MeCHO.out
  del /q alpha22__MeCHO.gbw alpha22__MeCHO.densities alpha22__MeCHO.densitiesinfo alpha22__MeCHO.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__MeCHO_enol.out" >nul 2>&1 && (echo alpha22__MeCHO_enol already done) || (
  echo Running alpha22__MeCHO_enol ...
  "%ORCA%" alpha22__MeCHO_enol.inp > alpha22__MeCHO_enol.out
  del /q alpha22__MeCHO_enol.gbw alpha22__MeCHO_enol.densities alpha22__MeCHO_enol.densitiesinfo alpha22__MeCHO_enol.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__MeNH2.out" >nul 2>&1 && (echo amine24__MeNH2 already done) || (
  echo Running amine24__MeNH2 ...
  "%ORCA%" amine24__MeNH2.inp > amine24__MeNH2.out
  del /q amine24__MeNH2.gbw amine24__MeNH2.densities amine24__MeNH2.densitiesinfo amine24__MeNH2.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amino26__MeNH2.out" >nul 2>&1 && (echo amino26__MeNH2 already done) || (
  echo Running amino26__MeNH2 ...
  "%ORCA%" amino26__MeNH2.inp > amino26__MeNH2.out
  del /q amino26__MeNH2.gbw amino26__MeNH2.densities amino26__MeNH2.densitiesinfo amino26__MeNH2.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "bond1__methylamine.out" >nul 2>&1 && (echo bond1__methylamine already done) || (
  echo Running bond1__methylamine ...
  "%ORCA%" bond1__methylamine.inp > bond1__methylamine.out
  del /q bond1__methylamine.gbw bond1__methylamine.densities bond1__methylamine.densitiesinfo bond1__methylamine.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "carb__HCHO_h.out" >nul 2>&1 && (echo carb__HCHO_h already done) || (
  echo Running carb__HCHO_h ...
  "%ORCA%" carb__HCHO_h.inp > carb__HCHO_h.out
  del /q carb__HCHO_h.gbw carb__HCHO_h.densities carb__HCHO_h.densitiesinfo carb__HCHO_h.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "carb__MeCHO.out" >nul 2>&1 && (echo carb__MeCHO already done) || (
  echo Running carb__MeCHO ...
  "%ORCA%" carb__MeCHO.inp > carb__MeCHO.out
  del /q carb__MeCHO.gbw carb__MeCHO.densities carb__MeCHO.densitiesinfo carb__MeCHO.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "cond23__MeCHO.out" >nul 2>&1 && (echo cond23__MeCHO already done) || (
  echo Running cond23__MeCHO ...
  "%ORCA%" cond23__MeCHO.inp > cond23__MeCHO.out
  del /q cond23__MeCHO.gbw cond23__MeCHO.densities cond23__MeCHO.densitiesinfo cond23__MeCHO.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "cond23__MeCHO_enol.out" >nul 2>&1 && (echo cond23__MeCHO_enol already done) || (
  echo Running cond23__MeCHO_enol ...
  "%ORCA%" cond23__MeCHO_enol.inp > cond23__MeCHO_enol.out
  del /q cond23__MeCHO_enol.gbw cond23__MeCHO_enol.densities cond23__MeCHO_enol.densitiesinfo cond23__MeCHO_enol.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "eth__EO.out" >nul 2>&1 && (echo eth__EO already done) || (
  echo Running eth__EO ...
  "%ORCA%" eth__EO.inp > eth__EO.out
  del /q eth__EO.gbw eth__EO.densities eth__EO.densitiesinfo eth__EO.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "pol2__acetate.out" >nul 2>&1 && (echo pol2__acetate already done) || (
  echo Running pol2__acetate ...
  "%ORCA%" pol2__acetate.inp > pol2__acetate.out
  del /q pol2__acetate.gbw pol2__acetate.densities pol2__acetate.densitiesinfo pol2__acetate.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "pol2__methylamine.out" >nul 2>&1 && (echo pol2__methylamine already done) || (
  echo Running pol2__methylamine ...
  "%ORCA%" pol2__methylamine.inp > pol2__methylamine.out
  del /q pol2__methylamine.gbw pol2__methylamine.densities pol2__methylamine.densitiesinfo pol2__methylamine.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "poly31__acrylonitrile.out" >nul 2>&1 && (echo poly31__acrylonitrile already done) || (
  echo Running poly31__acrylonitrile ...
  "%ORCA%" poly31__acrylonitrile.inp > poly31__acrylonitrile.out
  del /q poly31__acrylonitrile.gbw poly31__acrylonitrile.densities poly31__acrylonitrile.densitiesinfo poly31__acrylonitrile.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "poly31__ethyl_cat.out" >nul 2>&1 && (echo poly31__ethyl_cat already done) || (
  echo Running poly31__ethyl_cat ...
  "%ORCA%" poly31__ethyl_cat.inp > poly31__ethyl_cat.out
  del /q poly31__ethyl_cat.gbw poly31__ethyl_cat.densities poly31__ethyl_cat.densitiesinfo poly31__ethyl_cat.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "sub11__Etp.out" >nul 2>&1 && (echo sub11__Etp already done) || (
  echo Running sub11__Etp ...
  "%ORCA%" sub11__Etp.inp > sub11__Etp.out
  del /q sub11__Etp.gbw sub11__Etp.densities sub11__Etp.densitiesinfo sub11__Etp.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid20__AcOH.out" >nul 2>&1 && (echo acid20__AcOH already done) || (
  echo Running acid20__AcOH ...
  "%ORCA%" acid20__AcOH.inp > acid20__AcOH.out
  del /q acid20__AcOH.gbw acid20__AcOH.densities acid20__AcOH.densitiesinfo acid20__AcOH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid20__EtOH_base.out" >nul 2>&1 && (echo acid20__EtOH_base already done) || (
  echo Running acid20__EtOH_base ...
  "%ORCA%" acid20__EtOH_base.inp > acid20__EtOH_base.out
  del /q acid20__EtOH_base.gbw acid20__EtOH_base.densities acid20__EtOH_base.densitiesinfo acid20__EtOH_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid20__TFA.out" >nul 2>&1 && (echo acid20__TFA already done) || (
  echo Running acid20__TFA ...
  "%ORCA%" acid20__TFA.inp > acid20__TFA.out
  del /q acid20__TFA.gbw acid20__TFA.densities acid20__TFA.densitiesinfo acid20__TFA.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid20__acryl_base.out" >nul 2>&1 && (echo acid20__acryl_base already done) || (
  echo Running acid20__acryl_base ...
  "%ORCA%" acid20__acryl_base.inp > acid20__acryl_base.out
  del /q acid20__acryl_base.gbw acid20__acryl_base.densities acid20__acryl_base.densitiesinfo acid20__acryl_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid20__glyc_base.out" >nul 2>&1 && (echo acid20__glyc_base already done) || (
  echo Running acid20__glyc_base ...
  "%ORCA%" acid20__glyc_base.inp > acid20__glyc_base.out
  del /q acid20__glyc_base.gbw acid20__glyc_base.densities acid20__glyc_base.densitiesinfo acid20__glyc_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid__EtOH_base.out" >nul 2>&1 && (echo acid__EtOH_base already done) || (
  echo Running acid__EtOH_base ...
  "%ORCA%" acid__EtOH_base.inp > acid__EtOH_base.out
  del /q acid__EtOH_base.gbw acid__EtOH_base.densities acid__EtOH_base.densitiesinfo acid__EtOH_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid__TFE_base.out" >nul 2>&1 && (echo acid__TFE_base already done) || (
  echo Running acid__TFE_base ...
  "%ORCA%" acid__TFE_base.inp > acid__TFE_base.out
  del /q acid__TFE_base.gbw acid__TFE_base.densities acid__TFE_base.densitiesinfo acid__TFE_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acyl21__AcOH.out" >nul 2>&1 && (echo acyl21__AcOH already done) || (
  echo Running acyl21__AcOH ...
  "%ORCA%" acyl21__AcOH.inp > acyl21__AcOH.out
  del /q acyl21__AcOH.gbw acyl21__AcOH.densities acyl21__AcOH.densitiesinfo acyl21__AcOH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk3__acetic.out" >nul 2>&1 && (echo alk3__acetic already done) || (
  echo Running alk3__acetic ...
  "%ORCA%" alk3__acetic.inp > alk3__acetic.out
  del /q alk3__acetic.gbw alk3__acetic.densities alk3__acetic.densitiesinfo alk3__acetic.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk9__vinyl_cation_2.out" >nul 2>&1 && (echo alk9__vinyl_cation_2 already done) || (
  echo Running alk9__vinyl_cation_2 ...
  "%ORCA%" alk9__vinyl_cation_2.inp > alk9__vinyl_cation_2.out
  del /q alk9__vinyl_cation_2.gbw alk9__vinyl_cation_2.densities alk9__vinyl_cation_2.densitiesinfo alk9__vinyl_cation_2.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__AcOH.out" >nul 2>&1 && (echo alpha22__AcOH already done) || (
  echo Running alpha22__AcOH ...
  "%ORCA%" alpha22__AcOH.inp > alpha22__AcOH.out
  del /q alpha22__AcOH.gbw alpha22__AcOH.densities alpha22__AcOH.densitiesinfo alpha22__AcOH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__C2H6.out" >nul 2>&1 && (echo alpha22__C2H6 already done) || (
  echo Running alpha22__C2H6 ...
  "%ORCA%" alpha22__C2H6.inp > alpha22__C2H6.out
  del /q alpha22__C2H6.gbw alpha22__C2H6.densities alpha22__C2H6.densitiesinfo alpha22__C2H6.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__MeNH3.out" >nul 2>&1 && (echo amine24__MeNH3 already done) || (
  echo Running amine24__MeNH3 ...
  "%ORCA%" amine24__MeNH3.inp > amine24__MeNH3.out
  del /q amine24__MeNH3.gbw amine24__MeNH3.densities amine24__MeNH3.densitiesinfo amine24__MeNH3.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "carb__acro.out" >nul 2>&1 && (echo carb__acro already done) || (
  echo Running carb__acro ...
  "%ORCA%" carb__acro.inp > carb__acro.out
  del /q carb__acro.gbw carb__acro.densities carb__acro.densitiesinfo carb__acro.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "cond23__EtOH_base.out" >nul 2>&1 && (echo cond23__EtOH_base already done) || (
  echo Running cond23__EtOH_base ...
  "%ORCA%" cond23__EtOH_base.inp > cond23__EtOH_base.out
  del /q cond23__EtOH_base.gbw cond23__EtOH_base.densities cond23__EtOH_base.densitiesinfo cond23__EtOH_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "pol2__acetic.out" >nul 2>&1 && (echo pol2__acetic already done) || (
  echo Running pol2__acetic ...
  "%ORCA%" pol2__acetic.inp > pol2__acetic.out
  del /q pol2__acetic.gbw pol2__acetic.densities pol2__acetic.densitiesinfo pol2__acetic.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "pol2__ethane.out" >nul 2>&1 && (echo pol2__ethane already done) || (
  echo Running pol2__ethane ...
  "%ORCA%" pol2__ethane.inp > pol2__ethane.out
  del /q pol2__ethane.gbw pol2__ethane.densities pol2__ethane.densitiesinfo pol2__ethane.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "sub11__EtCl.out" >nul 2>&1 && (echo sub11__EtCl already done) || (
  echo Running sub11__EtCl ...
  "%ORCA%" sub11__EtCl.inp > sub11__EtCl.out
  del /q sub11__EtCl.gbw sub11__EtCl.densities sub11__EtCl.densitiesinfo sub11__EtCl.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "sub11__EtCl_w.out" >nul 2>&1 && (echo sub11__EtCl_w already done) || (
  echo Running sub11__EtCl_w ...
  "%ORCA%" sub11__EtCl_w.inp > sub11__EtCl_w.out
  del /q sub11__EtCl_w.gbw sub11__EtCl_w.densities sub11__EtCl_w.densitiesinfo sub11__EtCl_w.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "sub11__allylp.out" >nul 2>&1 && (echo sub11__allylp already done) || (
  echo Running sub11__allylp ...
  "%ORCA%" sub11__allylp.inp > sub11__allylp.out
  del /q sub11__allylp.gbw sub11__allylp.densities sub11__allylp.densitiesinfo sub11__allylp.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid20__EtOH.out" >nul 2>&1 && (echo acid20__EtOH already done) || (
  echo Running acid20__EtOH ...
  "%ORCA%" acid20__EtOH.inp > acid20__EtOH.out
  del /q acid20__EtOH.gbw acid20__EtOH.densities acid20__EtOH.densitiesinfo acid20__EtOH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid20__acryl.out" >nul 2>&1 && (echo acid20__acryl already done) || (
  echo Running acid20__acryl ...
  "%ORCA%" acid20__acryl.inp > acid20__acryl.out
  del /q acid20__acryl.gbw acid20__acryl.densities acid20__acryl.densitiesinfo acid20__acryl.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid20__glyc.out" >nul 2>&1 && (echo acid20__glyc already done) || (
  echo Running acid20__glyc ...
  "%ORCA%" acid20__glyc.inp > acid20__glyc.out
  del /q acid20__glyc.gbw acid20__glyc.densities acid20__glyc.densitiesinfo acid20__glyc.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid__EtOH.out" >nul 2>&1 && (echo acid__EtOH already done) || (
  echo Running acid__EtOH ...
  "%ORCA%" acid__EtOH.inp > acid__EtOH.out
  del /q acid__EtOH.gbw acid__EtOH.densities acid__EtOH.densitiesinfo acid__EtOH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid__TFE.out" >nul 2>&1 && (echo acid__TFE already done) || (
  echo Running acid__TFE ...
  "%ORCA%" acid__TFE.inp > acid__TFE.out
  del /q acid__TFE.gbw acid__TFE.densities acid__TFE.densitiesinfo acid__TFE.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acyl21__AcNH2.out" >nul 2>&1 && (echo acyl21__AcNH2 already done) || (
  echo Running acyl21__AcNH2 ...
  "%ORCA%" acyl21__AcNH2.inp > acyl21__AcNH2.out
  del /q acyl21__AcNH2.gbw acyl21__AcNH2.densities acyl21__AcNH2.densitiesinfo acyl21__AcNH2.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk3__acetamide.out" >nul 2>&1 && (echo alk3__acetamide already done) || (
  echo Running alk3__acetamide ...
  "%ORCA%" alk3__acetamide.inp > alk3__acetamide.out
  del /q alk3__acetamide.gbw alk3__acetamide.densities alk3__acetamide.densitiesinfo alk3__acetamide.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk3__dimethylether.out" >nul 2>&1 && (echo alk3__dimethylether already done) || (
  echo Running alk3__dimethylether ...
  "%ORCA%" alk3__dimethylether.inp > alk3__dimethylether.out
  del /q alk3__dimethylether.gbw alk3__dimethylether.densities alk3__dimethylether.densitiesinfo alk3__dimethylether.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk3__dimethylsulfide.out" >nul 2>&1 && (echo alk3__dimethylsulfide already done) || (
  echo Running alk3__dimethylsulfide ...
  "%ORCA%" alk3__dimethylsulfide.inp > alk3__dimethylsulfide.out
  del /q alk3__dimethylsulfide.gbw alk3__dimethylsulfide.densities alk3__dimethylsulfide.densitiesinfo alk3__dimethylsulfide.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__Me2CO_base.out" >nul 2>&1 && (echo alpha22__Me2CO_base already done) || (
  echo Running alpha22__Me2CO_base ...
  "%ORCA%" alpha22__Me2CO_base.inp > alpha22__Me2CO_base.out
  del /q alpha22__Me2CO_base.gbw alpha22__Me2CO_base.densities alpha22__Me2CO_base.densitiesinfo alpha22__Me2CO_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__propene.out" >nul 2>&1 && (echo alpha22__propene already done) || (
  echo Running alpha22__propene ...
  "%ORCA%" alpha22__propene.inp > alpha22__propene.out
  del /q alpha22__propene.gbw alpha22__propene.densities alpha22__propene.densitiesinfo alpha22__propene.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__AcNH2.out" >nul 2>&1 && (echo amine24__AcNH2 already done) || (
  echo Running amine24__AcNH2 ...
  "%ORCA%" amine24__AcNH2.inp > amine24__AcNH2.out
  del /q amine24__AcNH2.gbw amine24__AcNH2.densities amine24__AcNH2.densitiesinfo amine24__AcNH2.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__imidazole.out" >nul 2>&1 && (echo amine24__imidazole already done) || (
  echo Running amine24__imidazole ...
  "%ORCA%" amine24__imidazole.inp > amine24__imidazole.out
  del /q amine24__imidazole.gbw amine24__imidazole.densities amine24__imidazole.densitiesinfo amine24__imidazole.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "bond1__dimethylsulfide.out" >nul 2>&1 && (echo bond1__dimethylsulfide already done) || (
  echo Running bond1__dimethylsulfide ...
  "%ORCA%" bond1__dimethylsulfide.inp > bond1__dimethylsulfide.out
  del /q bond1__dimethylsulfide.gbw bond1__dimethylsulfide.densities bond1__dimethylsulfide.densitiesinfo bond1__dimethylsulfide.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "bond1__methylphosphate.out" >nul 2>&1 && (echo bond1__methylphosphate already done) || (
  echo Running bond1__methylphosphate ...
  "%ORCA%" bond1__methylphosphate.inp > bond1__methylphosphate.out
  del /q bond1__methylphosphate.gbw bond1__methylphosphate.densities bond1__methylphosphate.densitiesinfo bond1__methylphosphate.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "cond23__EtOH.out" >nul 2>&1 && (echo cond23__EtOH already done) || (
  echo Running cond23__EtOH ...
  "%ORCA%" cond23__EtOH.inp > cond23__EtOH.out
  del /q cond23__EtOH.gbw cond23__EtOH.densities cond23__EtOH.densitiesinfo cond23__EtOH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "cond23__propene.out" >nul 2>&1 && (echo cond23__propene already done) || (
  echo Running cond23__propene ...
  "%ORCA%" cond23__propene.inp > cond23__propene.out
  del /q cond23__propene.gbw cond23__propene.densities cond23__propene.densitiesinfo cond23__propene.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "eth__Me2O.out" >nul 2>&1 && (echo eth__Me2O already done) || (
  echo Running eth__Me2O ...
  "%ORCA%" eth__Me2O.inp > eth__Me2O.out
  del /q eth__Me2O.gbw eth__Me2O.densities eth__Me2O.densitiesinfo eth__Me2O.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "eth__Me2S.out" >nul 2>&1 && (echo eth__Me2S already done) || (
  echo Running eth__Me2S ...
  "%ORCA%" eth__Me2S.inp > eth__Me2S.out
  del /q eth__Me2S.gbw eth__Me2S.densities eth__Me2S.densitiesinfo eth__Me2S.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "pol2__dimethylether.out" >nul 2>&1 && (echo pol2__dimethylether already done) || (
  echo Running pol2__dimethylether ...
  "%ORCA%" pol2__dimethylether.inp > pol2__dimethylether.out
  del /q pol2__dimethylether.gbw pol2__dimethylether.densities pol2__dimethylether.densitiesinfo pol2__dimethylether.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "pol2__enolate.out" >nul 2>&1 && (echo pol2__enolate already done) || (
  echo Running pol2__enolate ...
  "%ORCA%" pol2__enolate.inp > pol2__enolate.out
  del /q pol2__enolate.gbw pol2__enolate.densities pol2__enolate.densitiesinfo pol2__enolate.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "poly31__propene.out" >nul 2>&1 && (echo poly31__propene already done) || (
  echo Running poly31__propene ...
  "%ORCA%" poly31__propene.inp > poly31__propene.out
  del /q poly31__propene.gbw poly31__propene.densities poly31__propene.densitiesinfo poly31__propene.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "ring4__cyclopropane.out" >nul 2>&1 && (echo ring4__cyclopropane already done) || (
  echo Running ring4__cyclopropane ...
  "%ORCA%" ring4__cyclopropane.inp > ring4__cyclopropane.out
  del /q ring4__cyclopropane.gbw ring4__cyclopropane.densities ring4__cyclopropane.densitiesinfo ring4__cyclopropane.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "sub11__allylCl_w.out" >nul 2>&1 && (echo sub11__allylCl_w already done) || (
  echo Running sub11__allylCl_w ...
  "%ORCA%" sub11__allylCl_w.inp > sub11__allylCl_w.out
  del /q sub11__allylCl_w.gbw sub11__allylCl_w.densities sub11__allylCl_w.densitiesinfo sub11__allylCl_w.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid20__EtCOOH_base.out" >nul 2>&1 && (echo acid20__EtCOOH_base already done) || (
  echo Running acid20__EtCOOH_base ...
  "%ORCA%" acid20__EtCOOH_base.inp > acid20__EtCOOH_base.out
  del /q acid20__EtCOOH_base.gbw acid20__EtCOOH_base.densities acid20__EtCOOH_base.densitiesinfo acid20__EtCOOH_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acyl21__AcCl_h.out" >nul 2>&1 && (echo acyl21__AcCl_h already done) || (
  echo Running acyl21__AcCl_h ...
  "%ORCA%" acyl21__AcCl_h.inp > acyl21__AcCl_h.out
  del /q acyl21__AcCl_h.gbw acyl21__AcCl_h.densities acyl21__AcCl_h.densitiesinfo acyl21__AcCl_h.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acyl21__Me2CO.out" >nul 2>&1 && (echo acyl21__Me2CO already done) || (
  echo Running acyl21__Me2CO ...
  "%ORCA%" acyl21__Me2CO.inp > acyl21__Me2CO.out
  del /q acyl21__Me2CO.gbw acyl21__Me2CO.densities acyl21__Me2CO.densitiesinfo acyl21__Me2CO.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk3__acetone.out" >nul 2>&1 && (echo alk3__acetone already done) || (
  echo Running alk3__acetone ...
  "%ORCA%" alk3__acetone.inp > alk3__acetone.out
  del /q alk3__acetone.gbw alk3__acetone.densities alk3__acetone.densitiesinfo alk3__acetone.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk3__dimethyldisulfide.out" >nul 2>&1 && (echo alk3__dimethyldisulfide already done) || (
  echo Running alk3__dimethyldisulfide ...
  "%ORCA%" alk3__dimethyldisulfide.inp > alk3__dimethyldisulfide.out
  del /q alk3__dimethyldisulfide.gbw alk3__dimethyldisulfide.densities alk3__dimethyldisulfide.densitiesinfo alk3__dimethyldisulfide.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk7__isopropyl_cation.out" >nul 2>&1 && (echo alk7__isopropyl_cation already done) || (
  echo Running alk7__isopropyl_cation ...
  "%ORCA%" alk7__isopropyl_cation.inp > alk7__isopropyl_cation.out
  del /q alk7__isopropyl_cation.gbw alk7__isopropyl_cation.densities alk7__isopropyl_cation.densitiesinfo alk7__isopropyl_cation.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__AcSMe_base.out" >nul 2>&1 && (echo alpha22__AcSMe_base already done) || (
  echo Running alpha22__AcSMe_base ...
  "%ORCA%" alpha22__AcSMe_base.inp > alpha22__AcSMe_base.out
  del /q alpha22__AcSMe_base.gbw alpha22__AcSMe_base.densities alpha22__AcSMe_base.densitiesinfo alpha22__AcSMe_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__Me2CO.out" >nul 2>&1 && (echo alpha22__Me2CO already done) || (
  echo Running alpha22__Me2CO ...
  "%ORCA%" alpha22__Me2CO.inp > alpha22__Me2CO.out
  del /q alpha22__Me2CO.gbw alpha22__Me2CO.densities alpha22__Me2CO.densitiesinfo alpha22__Me2CO.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__Me2CO_enol.out" >nul 2>&1 && (echo alpha22__Me2CO_enol already done) || (
  echo Running alpha22__Me2CO_enol ...
  "%ORCA%" alpha22__Me2CO_enol.inp > alpha22__Me2CO_enol.out
  del /q alpha22__Me2CO_enol.gbw alpha22__Me2CO_enol.densities alpha22__Me2CO_enol.densitiesinfo alpha22__Me2CO_enol.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__EtNH2.out" >nul 2>&1 && (echo amine24__EtNH2 already done) || (
  echo Running amine24__EtNH2 ...
  "%ORCA%" amine24__EtNH2.inp > amine24__EtNH2.out
  del /q amine24__EtNH2.gbw amine24__EtNH2.densities amine24__EtNH2.densitiesinfo amine24__EtNH2.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__imidazoleH.out" >nul 2>&1 && (echo amine24__imidazoleH already done) || (
  echo Running amine24__imidazoleH ...
  "%ORCA%" amine24__imidazoleH.inp > amine24__imidazoleH.out
  del /q amine24__imidazoleH.gbw amine24__imidazoleH.densities amine24__imidazoleH.densitiesinfo amine24__imidazoleH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__pyrimidine.out" >nul 2>&1 && (echo amine24__pyrimidine already done) || (
  echo Running amine24__pyrimidine ...
  "%ORCA%" amine24__pyrimidine.inp > amine24__pyrimidine.out
  del /q amine24__pyrimidine.gbw amine24__pyrimidine.densities amine24__pyrimidine.densitiesinfo amine24__pyrimidine.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__pyrrole.out" >nul 2>&1 && (echo amine24__pyrrole already done) || (
  echo Running amine24__pyrrole ...
  "%ORCA%" amine24__pyrrole.inp > amine24__pyrrole.out
  del /q amine24__pyrrole.gbw amine24__pyrrole.densities amine24__pyrrole.densitiesinfo amine24__pyrrole.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amino26__ester_en.out" >nul 2>&1 && (echo amino26__ester_en already done) || (
  echo Running amino26__ester_en ...
  "%ORCA%" amino26__ester_en.inp > amino26__ester_en.out
  del /q amino26__ester_en.gbw amino26__ester_en.densities amino26__ester_en.densitiesinfo amino26__ester_en.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amino26__gly_n_g.out" >nul 2>&1 && (echo amino26__gly_n_g already done) || (
  echo Running amino26__gly_n_g ...
  "%ORCA%" amino26__gly_n_g.inp > amino26__gly_n_g.out
  del /q amino26__gly_n_g.gbw amino26__gly_n_g.densities amino26__gly_n_g.densitiesinfo amino26__gly_n_g.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amino26__gly_n_w.out" >nul 2>&1 && (echo amino26__gly_n_w already done) || (
  echo Running amino26__gly_n_w ...
  "%ORCA%" amino26__gly_n_w.inp > amino26__gly_n_w.out
  del /q amino26__gly_n_w.gbw amino26__gly_n_w.densities amino26__gly_n_w.densitiesinfo amino26__gly_n_w.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amino26__gly_zw_g.out" >nul 2>&1 && (echo amino26__gly_zw_g already done) || (
  echo Running amino26__gly_zw_g ...
  "%ORCA%" amino26__gly_zw_g.inp > amino26__gly_zw_g.out
  del /q amino26__gly_zw_g.gbw amino26__gly_zw_g.densities amino26__gly_zw_g.densitiesinfo amino26__gly_zw_g.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amino26__gly_zw_w.out" >nul 2>&1 && (echo amino26__gly_zw_w already done) || (
  echo Running amino26__gly_zw_w ...
  "%ORCA%" amino26__gly_zw_w.inp > amino26__gly_zw_w.out
  del /q amino26__gly_zw_w.gbw amino26__gly_zw_w.densities amino26__gly_zw_w.densitiesinfo amino26__gly_zw_w.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amino26__thio_en.out" >nul 2>&1 && (echo amino26__thio_en already done) || (
  echo Running amino26__thio_en ...
  "%ORCA%" amino26__thio_en.inp > amino26__thio_en.out
  del /q amino26__thio_en.gbw amino26__thio_en.densities amino26__thio_en.densitiesinfo amino26__thio_en.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "carb__Me2CO.out" >nul 2>&1 && (echo carb__Me2CO already done) || (
  echo Running carb__Me2CO ...
  "%ORCA%" carb__Me2CO.inp > carb__Me2CO.out
  del /q carb__Me2CO.gbw carb__Me2CO.densities carb__Me2CO.densitiesinfo carb__Me2CO.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "carb__MeCHO_h.out" >nul 2>&1 && (echo carb__MeCHO_h already done) || (
  echo Running carb__MeCHO_h ...
  "%ORCA%" carb__MeCHO_h.inp > carb__MeCHO_h.out
  del /q carb__MeCHO_h.gbw carb__MeCHO_h.densities carb__MeCHO_h.densitiesinfo carb__MeCHO_h.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "cond23__Me2CO.out" >nul 2>&1 && (echo cond23__Me2CO already done) || (
  echo Running cond23__Me2CO ...
  "%ORCA%" cond23__Me2CO.inp > cond23__Me2CO.out
  del /q cond23__Me2CO.gbw cond23__Me2CO.densities cond23__Me2CO.densitiesinfo cond23__Me2CO.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "meta29__acetone.out" >nul 2>&1 && (echo meta29__acetone already done) || (
  echo Running meta29__acetone ...
  "%ORCA%" meta29__acetone.inp > meta29__acetone.out
  del /q meta29__acetone.gbw meta29__acetone.densities meta29__acetone.densitiesinfo meta29__acetone.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "pol2__DMSO.out" >nul 2>&1 && (echo pol2__DMSO already done) || (
  echo Running pol2__DMSO ...
  "%ORCA%" pol2__DMSO.inp > pol2__DMSO.out
  del /q pol2__DMSO.gbw pol2__DMSO.densities pol2__DMSO.densitiesinfo pol2__DMSO.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "pol2__acetone.out" >nul 2>&1 && (echo pol2__acetone already done) || (
  echo Running pol2__acetone ...
  "%ORCA%" pol2__acetone.inp > pol2__acetone.out
  del /q pol2__acetone.gbw pol2__acetone.densities pol2__acetone.densitiesinfo pol2__acetone.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "poly31__ipr_cat.out" >nul 2>&1 && (echo poly31__ipr_cat already done) || (
  echo Running poly31__ipr_cat ...
  "%ORCA%" poly31__ipr_cat.inp > poly31__ipr_cat.out
  del /q poly31__ipr_cat.gbw poly31__ipr_cat.densities poly31__ipr_cat.densitiesinfo poly31__ipr_cat.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "sub11__iPrp.out" >nul 2>&1 && (echo sub11__iPrp already done) || (
  echo Running sub11__iPrp ...
  "%ORCA%" sub11__iPrp.inp > sub11__iPrp.out
  del /q sub11__iPrp.gbw sub11__iPrp.densities sub11__iPrp.densitiesinfo sub11__iPrp.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid20__EtCOOH.out" >nul 2>&1 && (echo acid20__EtCOOH already done) || (
  echo Running acid20__EtCOOH ...
  "%ORCA%" acid20__EtCOOH.inp > acid20__EtCOOH.out
  del /q acid20__EtCOOH.gbw acid20__EtCOOH.densities acid20__EtCOOH.densitiesinfo acid20__EtCOOH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acyl21__AcOH_h.out" >nul 2>&1 && (echo acyl21__AcOH_h already done) || (
  echo Running acyl21__AcOH_h ...
  "%ORCA%" acyl21__AcOH_h.inp > acyl21__AcOH_h.out
  del /q acyl21__AcOH_h.gbw acyl21__AcOH_h.densities acyl21__AcOH_h.densitiesinfo acyl21__AcOH_h.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acyl21__AcOMe.out" >nul 2>&1 && (echo acyl21__AcOMe already done) || (
  echo Running acyl21__AcOMe ...
  "%ORCA%" acyl21__AcOMe.inp > acyl21__AcOMe.out
  del /q acyl21__AcOMe.gbw acyl21__AcOMe.densities acyl21__AcOMe.densitiesinfo acyl21__AcOMe.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acyl21__AcSMe.out" >nul 2>&1 && (echo acyl21__AcSMe already done) || (
  echo Running acyl21__AcSMe ...
  "%ORCA%" acyl21__AcSMe.inp > acyl21__AcSMe.out
  del /q acyl21__AcSMe.gbw acyl21__AcSMe.densities acyl21__AcSMe.densitiesinfo acyl21__AcSMe.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk3__methylacetate.out" >nul 2>&1 && (echo alk3__methylacetate already done) || (
  echo Running alk3__methylacetate ...
  "%ORCA%" alk3__methylacetate.inp > alk3__methylacetate.out
  del /q alk3__methylacetate.gbw alk3__methylacetate.densities alk3__methylacetate.densitiesinfo alk3__methylacetate.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk3__thioester.out" >nul 2>&1 && (echo alk3__thioester already done) || (
  echo Running alk3__thioester ...
  "%ORCA%" alk3__thioester.inp > alk3__thioester.out
  del /q alk3__thioester.gbw alk3__thioester.densities alk3__thioester.densitiesinfo alk3__thioester.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__AcSMe.out" >nul 2>&1 && (echo alpha22__AcSMe already done) || (
  echo Running alpha22__AcSMe ...
  "%ORCA%" alpha22__AcSMe.inp > alpha22__AcSMe.out
  del /q alpha22__AcSMe.gbw alpha22__AcSMe.densities alpha22__AcSMe.densitiesinfo alpha22__AcSMe.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__EtNH3.out" >nul 2>&1 && (echo amine24__EtNH3 already done) || (
  echo Running amine24__EtNH3 ...
  "%ORCA%" amine24__EtNH3.inp > amine24__EtNH3.out
  del /q amine24__EtNH3.gbw amine24__EtNH3.densities amine24__EtNH3.densitiesinfo amine24__EtNH3.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__pyridine.out" >nul 2>&1 && (echo amine24__pyridine already done) || (
  echo Running amine24__pyridine ...
  "%ORCA%" amine24__pyridine.inp > amine24__pyridine.out
  del /q amine24__pyridine.gbw amine24__pyridine.densities amine24__pyridine.densitiesinfo amine24__pyridine.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__pyrimidineH.out" >nul 2>&1 && (echo amine24__pyrimidineH already done) || (
  echo Running amine24__pyrimidineH ...
  "%ORCA%" amine24__pyrimidineH.inp > amine24__pyrimidineH.out
  del /q amine24__pyrimidineH.gbw amine24__pyrimidineH.densities amine24__pyrimidineH.densitiesinfo amine24__pyrimidineH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__pyrroleC2H.out" >nul 2>&1 && (echo amine24__pyrroleC2H already done) || (
  echo Running amine24__pyrroleC2H ...
  "%ORCA%" amine24__pyrroleC2H.inp > amine24__pyrroleC2H.out
  del /q amine24__pyrroleC2H.gbw amine24__pyrroleC2H.densities amine24__pyrroleC2H.densitiesinfo amine24__pyrroleC2H.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__pyrroleC3H.out" >nul 2>&1 && (echo amine24__pyrroleC3H already done) || (
  echo Running amine24__pyrroleC3H ...
  "%ORCA%" amine24__pyrroleC3H.inp > amine24__pyrroleC3H.out
  del /q amine24__pyrroleC3H.gbw amine24__pyrroleC3H.densities amine24__pyrroleC3H.densitiesinfo amine24__pyrroleC3H.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__pyrroleNH.out" >nul 2>&1 && (echo amine24__pyrroleNH already done) || (
  echo Running amine24__pyrroleNH ...
  "%ORCA%" amine24__pyrroleNH.inp > amine24__pyrroleNH.out
  del /q amine24__pyrroleNH.gbw amine24__pyrroleNH.densities amine24__pyrroleNH.densitiesinfo amine24__pyrroleNH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amino26__ester.out" >nul 2>&1 && (echo amino26__ester already done) || (
  echo Running amino26__ester ...
  "%ORCA%" amino26__ester.inp > amino26__ester.out
  del /q amino26__ester.gbw amino26__ester.densities amino26__ester.densitiesinfo amino26__ester.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amino26__thio.out" >nul 2>&1 && (echo amino26__thio already done) || (
  echo Running amino26__thio ...
  "%ORCA%" amino26__thio.inp > amino26__thio.out
  del /q amino26__thio.gbw amino26__thio.densities amino26__thio.densitiesinfo amino26__thio.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "chir5__propanoic.out" >nul 2>&1 && (echo chir5__propanoic already done) || (
  echo Running chir5__propanoic ...
  "%ORCA%" chir5__propanoic.inp > chir5__propanoic.out
  del /q chir5__propanoic.gbw chir5__propanoic.densities chir5__propanoic.densitiesinfo chir5__propanoic.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "cond23__MVK.out" >nul 2>&1 && (echo cond23__MVK already done) || (
  echo Running cond23__MVK ...
  "%ORCA%" cond23__MVK.inp > cond23__MVK.out
  del /q cond23__MVK.gbw cond23__MVK.densities cond23__MVK.densitiesinfo cond23__MVK.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "cond23__crotonal.out" >nul 2>&1 && (echo cond23__crotonal already done) || (
  echo Running cond23__crotonal ...
  "%ORCA%" cond23__crotonal.inp > cond23__crotonal.out
  del /q cond23__crotonal.gbw cond23__crotonal.densities cond23__crotonal.densitiesinfo cond23__crotonal.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "sub11__iPrCl.out" >nul 2>&1 && (echo sub11__iPrCl already done) || (
  echo Running sub11__iPrCl ...
  "%ORCA%" sub11__iPrCl.inp > sub11__iPrCl.out
  del /q sub11__iPrCl.gbw sub11__iPrCl.densities sub11__iPrCl.densitiesinfo sub11__iPrCl.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "sub11__iPrCl_w.out" >nul 2>&1 && (echo sub11__iPrCl_w already done) || (
  echo Running sub11__iPrCl_w ...
  "%ORCA%" sub11__iPrCl_w.inp > sub11__iPrCl_w.out
  del /q sub11__iPrCl_w.gbw sub11__iPrCl_w.densities sub11__iPrCl_w.densitiesinfo sub11__iPrCl_w.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid__PhOH_base.out" >nul 2>&1 && (echo acid__PhOH_base already done) || (
  echo Running acid__PhOH_base ...
  "%ORCA%" acid__PhOH_base.inp > acid__PhOH_base.out
  del /q acid__PhOH_base.gbw acid__PhOH_base.densities acid__PhOH_base.densitiesinfo acid__PhOH_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid__pCl_base.out" >nul 2>&1 && (echo acid__pCl_base already done) || (
  echo Running acid__pCl_base ...
  "%ORCA%" acid__pCl_base.inp > acid__pCl_base.out
  del /q acid__pCl_base.gbw acid__pCl_base.densities acid__pCl_base.densitiesinfo acid__pCl_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acyl21__AcNH2_h.out" >nul 2>&1 && (echo acyl21__AcNH2_h already done) || (
  echo Running acyl21__AcNH2_h ...
  "%ORCA%" acyl21__AcNH2_h.inp > acyl21__AcNH2_h.out
  del /q acyl21__AcNH2_h.gbw acyl21__AcNH2_h.densities acyl21__AcNH2_h.densitiesinfo acyl21__AcNH2_h.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acyl21__NMA.out" >nul 2>&1 && (echo acyl21__NMA already done) || (
  echo Running acyl21__NMA ...
  "%ORCA%" acyl21__NMA.inp > acyl21__NMA.out
  del /q acyl21__NMA.gbw acyl21__NMA.densities acyl21__NMA.densitiesinfo acyl21__NMA.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk3__benzene.out" >nul 2>&1 && (echo alk3__benzene already done) || (
  echo Running alk3__benzene ...
  "%ORCA%" alk3__benzene.inp > alk3__benzene.out
  del /q alk3__benzene.gbw alk3__benzene.densities alk3__benzene.densitiesinfo alk3__benzene.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__pyC2.out" >nul 2>&1 && (echo amine24__pyC2 already done) || (
  echo Running amine24__pyC2 ...
  "%ORCA%" amine24__pyC2.inp > amine24__pyC2.out
  del /q amine24__pyC2.gbw amine24__pyC2.densities amine24__pyC2.densitiesinfo amine24__pyC2.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__pyC3.out" >nul 2>&1 && (echo amine24__pyC3 already done) || (
  echo Running amine24__pyC3 ...
  "%ORCA%" amine24__pyC3.inp > amine24__pyC3.out
  del /q amine24__pyC3.gbw amine24__pyC3.densities amine24__pyC3.densitiesinfo amine24__pyC3.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__pyC4.out" >nul 2>&1 && (echo amine24__pyC4 already done) || (
  echo Running amine24__pyC4 ...
  "%ORCA%" amine24__pyC4.inp > amine24__pyC4.out
  del /q amine24__pyC4.gbw amine24__pyC4.densities amine24__pyC4.densitiesinfo amine24__pyC4.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__pyridineH.out" >nul 2>&1 && (echo amine24__pyridineH already done) || (
  echo Running amine24__pyridineH ...
  "%ORCA%" amine24__pyridineH.inp > amine24__pyridineH.out
  del /q amine24__pyridineH.gbw amine24__pyridineH.densities amine24__pyridineH.densitiesinfo amine24__pyridineH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amino26__mim.out" >nul 2>&1 && (echo amino26__mim already done) || (
  echo Running amino26__mim ...
  "%ORCA%" amino26__mim.inp > amino26__mim.out
  del /q amino26__mim.gbw amino26__mim.densities amino26__mim.densitiesinfo amino26__mim.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "chir5__lactic_R.out" >nul 2>&1 && (echo chir5__lactic_R already done) || (
  echo Running chir5__lactic_R ...
  "%ORCA%" chir5__lactic_R.inp > chir5__lactic_R.out
  del /q chir5__lactic_R.gbw chir5__lactic_R.densities chir5__lactic_R.densitiesinfo chir5__lactic_R.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__Br.out" >nul 2>&1 && (echo dir__Br already done) || (
  echo Running dir__Br ...
  "%ORCA%" dir__Br.inp > dir__Br.out
  del /q dir__Br.gbw dir__Br.densities dir__Br.densitiesinfo dir__Br.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__Cl.out" >nul 2>&1 && (echo dir__Cl already done) || (
  echo Running dir__Cl ...
  "%ORCA%" dir__Cl.inp > dir__Cl.out
  del /q dir__Cl.gbw dir__Cl.densities dir__Cl.densitiesinfo dir__Cl.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__H.out" >nul 2>&1 && (echo dir__H already done) || (
  echo Running dir__H ...
  "%ORCA%" dir__H.inp > dir__H.out
  del /q dir__H.gbw dir__H.densities dir__H.densitiesinfo dir__H.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "pol2__benzene.out" >nul 2>&1 && (echo pol2__benzene already done) || (
  echo Running pol2__benzene ...
  "%ORCA%" pol2__benzene.inp > pol2__benzene.out
  del /q pol2__benzene.gbw pol2__benzene.densities pol2__benzene.densitiesinfo pol2__benzene.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "poly31__acrylate.out" >nul 2>&1 && (echo poly31__acrylate already done) || (
  echo Running poly31__acrylate ...
  "%ORCA%" poly31__acrylate.inp > poly31__acrylate.out
  del /q poly31__acrylate.gbw poly31__acrylate.densities poly31__acrylate.densitiesinfo poly31__acrylate.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "poly31__isobutylene.out" >nul 2>&1 && (echo poly31__isobutylene already done) || (
  echo Running poly31__isobutylene ...
  "%ORCA%" poly31__isobutylene.inp > poly31__isobutylene.out
  del /q poly31__isobutylene.gbw poly31__isobutylene.densities poly31__isobutylene.densitiesinfo poly31__isobutylene.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "ring4__cyclobutane.out" >nul 2>&1 && (echo ring4__cyclobutane already done) || (
  echo Running ring4__cyclobutane ...
  "%ORCA%" ring4__cyclobutane.inp > ring4__cyclobutane.out
  del /q ring4__cyclobutane.gbw ring4__cyclobutane.densities ring4__cyclobutane.densitiesinfo ring4__cyclobutane.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "sub11__1mbutene.out" >nul 2>&1 && (echo sub11__1mbutene already done) || (
  echo Running sub11__1mbutene ...
  "%ORCA%" sub11__1mbutene.inp > sub11__1mbutene.out
  del /q sub11__1mbutene.gbw sub11__1mbutene.densities sub11__1mbutene.densitiesinfo sub11__1mbutene.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "sub11__cm2mbutene.out" >nul 2>&1 && (echo sub11__cm2mbutene already done) || (
  echo Running sub11__cm2mbutene ...
  "%ORCA%" sub11__cm2mbutene.inp > sub11__cm2mbutene.out
  del /q sub11__cm2mbutene.gbw sub11__cm2mbutene.densities sub11__cm2mbutene.densitiesinfo sub11__cm2mbutene.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "sub11__tm2mbutene.out" >nul 2>&1 && (echo sub11__tm2mbutene already done) || (
  echo Running sub11__tm2mbutene ...
  "%ORCA%" sub11__tm2mbutene.inp > sub11__tm2mbutene.out
  del /q sub11__tm2mbutene.gbw sub11__tm2mbutene.densities sub11__tm2mbutene.densitiesinfo sub11__tm2mbutene.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid__PhOH.out" >nul 2>&1 && (echo acid__PhOH already done) || (
  echo Running acid__PhOH ...
  "%ORCA%" acid__PhOH.inp > acid__PhOH.out
  del /q acid__PhOH.gbw acid__PhOH.densities acid__PhOH.densitiesinfo acid__PhOH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid__pCl.out" >nul 2>&1 && (echo acid__pCl already done) || (
  echo Running acid__pCl ...
  "%ORCA%" acid__pCl.inp > acid__pCl.out
  del /q acid__pCl.gbw acid__pCl.densities acid__pCl.densitiesinfo acid__pCl.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acyl21__Ac2O.out" >nul 2>&1 && (echo acyl21__Ac2O already done) || (
  echo Running acyl21__Ac2O ...
  "%ORCA%" acyl21__Ac2O.inp > acyl21__Ac2O.out
  del /q acyl21__Ac2O.gbw acyl21__Ac2O.densities acyl21__Ac2O.densitiesinfo acyl21__Ac2O.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acyl21__Me2CO_h.out" >nul 2>&1 && (echo acyl21__Me2CO_h already done) || (
  echo Running acyl21__Me2CO_h ...
  "%ORCA%" acyl21__Me2CO_h.inp > acyl21__Me2CO_h.out
  del /q acyl21__Me2CO_h.gbw acyl21__Me2CO_h.densities acyl21__Me2CO_h.densitiesinfo acyl21__Me2CO_h.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk7__tbutyl_cation.out" >nul 2>&1 && (echo alk7__tbutyl_cation already done) || (
  echo Running alk7__tbutyl_cation ...
  "%ORCA%" alk7__tbutyl_cation.inp > alk7__tbutyl_cation.out
  del /q alk7__tbutyl_cation.gbw alk7__tbutyl_cation.densities alk7__tbutyl_cation.densitiesinfo alk7__tbutyl_cation.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__EtOAc_base.out" >nul 2>&1 && (echo alpha22__EtOAc_base already done) || (
  echo Running alpha22__EtOAc_base ...
  "%ORCA%" alpha22__EtOAc_base.inp > alpha22__EtOAc_base.out
  del /q alpha22__EtOAc_base.gbw alpha22__EtOAc_base.densities alpha22__EtOAc_base.densitiesinfo alpha22__EtOAc_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__NMe3.out" >nul 2>&1 && (echo amine24__NMe3 already done) || (
  echo Running amine24__NMe3 ...
  "%ORCA%" amine24__NMe3.inp > amine24__NMe3.out
  del /q amine24__NMe3.gbw amine24__NMe3.densities amine24__NMe3.densitiesinfo amine24__NMe3.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amino26__mimH.out" >nul 2>&1 && (echo amino26__mimH already done) || (
  echo Running amino26__mimH ...
  "%ORCA%" amino26__mimH.inp > amino26__mimH.out
  del /q amino26__mimH.gbw amino26__mimH.densities amino26__mimH.densitiesinfo amino26__mimH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amino26__mimH_bad.out" >nul 2>&1 && (echo amino26__mimH_bad already done) || (
  echo Running amino26__mimH_bad ...
  "%ORCA%" amino26__mimH_bad.inp > amino26__mimH_bad.out
  del /q amino26__mimH_bad.gbw amino26__mimH_bad.densities amino26__mimH_bad.densitiesinfo amino26__mimH_bad.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "carb__Me2CO_h.out" >nul 2>&1 && (echo carb__Me2CO_h already done) || (
  echo Running carb__Me2CO_h ...
  "%ORCA%" carb__Me2CO_h.inp > carb__Me2CO_h.out
  del /q carb__Me2CO_h.gbw carb__Me2CO_h.densities carb__Me2CO_h.densitiesinfo carb__Me2CO_h.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__Br_m.out" >nul 2>&1 && (echo dir__Br_m already done) || (
  echo Running dir__Br_m ...
  "%ORCA%" dir__Br_m.inp > dir__Br_m.out
  del /q dir__Br_m.gbw dir__Br_m.densities dir__Br_m.densitiesinfo dir__Br_m.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__Br_o.out" >nul 2>&1 && (echo dir__Br_o already done) || (
  echo Running dir__Br_o ...
  "%ORCA%" dir__Br_o.inp > dir__Br_o.out
  del /q dir__Br_o.gbw dir__Br_o.densities dir__Br_o.densitiesinfo dir__Br_o.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__Br_p.out" >nul 2>&1 && (echo dir__Br_p already done) || (
  echo Running dir__Br_p ...
  "%ORCA%" dir__Br_p.inp > dir__Br_p.out
  del /q dir__Br_p.gbw dir__Br_p.densities dir__Br_p.densitiesinfo dir__Br_p.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__CN.out" >nul 2>&1 && (echo dir__CN already done) || (
  echo Running dir__CN ...
  "%ORCA%" dir__CN.inp > dir__CN.out
  del /q dir__CN.gbw dir__CN.densities dir__CN.densitiesinfo dir__CN.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__Cl_m.out" >nul 2>&1 && (echo dir__Cl_m already done) || (
  echo Running dir__Cl_m ...
  "%ORCA%" dir__Cl_m.inp > dir__Cl_m.out
  del /q dir__Cl_m.gbw dir__Cl_m.densities dir__Cl_m.densitiesinfo dir__Cl_m.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__Cl_o.out" >nul 2>&1 && (echo dir__Cl_o already done) || (
  echo Running dir__Cl_o ...
  "%ORCA%" dir__Cl_o.inp > dir__Cl_o.out
  del /q dir__Cl_o.gbw dir__Cl_o.densities dir__Cl_o.densitiesinfo dir__Cl_o.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__Cl_p.out" >nul 2>&1 && (echo dir__Cl_p already done) || (
  echo Running dir__Cl_p ...
  "%ORCA%" dir__Cl_p.inp > dir__Cl_p.out
  del /q dir__Cl_p.gbw dir__Cl_p.densities dir__Cl_p.densitiesinfo dir__Cl_p.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__H_p.out" >nul 2>&1 && (echo dir__H_p already done) || (
  echo Running dir__H_p ...
  "%ORCA%" dir__H_p.inp > dir__H_p.out
  del /q dir__H_p.gbw dir__H_p.densities dir__H_p.densitiesinfo dir__H_p.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__OH.out" >nul 2>&1 && (echo dir__OH already done) || (
  echo Running dir__OH ...
  "%ORCA%" dir__OH.inp > dir__OH.out
  del /q dir__OH.gbw dir__OH.densities dir__OH.densitiesinfo dir__OH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "eth__DMO.out" >nul 2>&1 && (echo eth__DMO already done) || (
  echo Running eth__DMO ...
  "%ORCA%" eth__DMO.inp > eth__DMO.out
  del /q eth__DMO.gbw eth__DMO.densities eth__DMO.densitiesinfo eth__DMO.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "eth__Me3S.out" >nul 2>&1 && (echo eth__Me3S already done) || (
  echo Running eth__Me3S ...
  "%ORCA%" eth__Me3S.inp > eth__Me3S.out
  del /q eth__Me3S.gbw eth__Me3S.densities eth__Me3S.densitiesinfo eth__Me3S.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "nuc28__phosphate.out" >nul 2>&1 && (echo nuc28__phosphate already done) || (
  echo Running nuc28__phosphate ...
  "%ORCA%" nuc28__phosphate.inp > nuc28__phosphate.out
  del /q nuc28__phosphate.gbw nuc28__phosphate.densities nuc28__phosphate.densitiesinfo nuc28__phosphate.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "pol2__BF3_OMe2.out" >nul 2>&1 && (echo pol2__BF3_OMe2 already done) || (
  echo Running pol2__BF3_OMe2 ...
  "%ORCA%" pol2__BF3_OMe2.inp > pol2__BF3_OMe2.out
  del /q pol2__BF3_OMe2.gbw pol2__BF3_OMe2.densities pol2__BF3_OMe2.densitiesinfo pol2__BF3_OMe2.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "poly31__cyanoacrylate.out" >nul 2>&1 && (echo poly31__cyanoacrylate already done) || (
  echo Running poly31__cyanoacrylate ...
  "%ORCA%" poly31__cyanoacrylate.inp > poly31__cyanoacrylate.out
  del /q poly31__cyanoacrylate.gbw poly31__cyanoacrylate.densities poly31__cyanoacrylate.densitiesinfo poly31__cyanoacrylate.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "poly31__tbu_cat.out" >nul 2>&1 && (echo poly31__tbu_cat already done) || (
  echo Running poly31__tbu_cat ...
  "%ORCA%" poly31__tbu_cat.inp > poly31__tbu_cat.out
  del /q poly31__tbu_cat.gbw poly31__tbu_cat.densities poly31__tbu_cat.densitiesinfo poly31__tbu_cat.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "sub11__tBup.out" >nul 2>&1 && (echo sub11__tBup already done) || (
  echo Running sub11__tBup ...
  "%ORCA%" sub11__tBup.inp > sub11__tBup.out
  del /q sub11__tBup.gbw sub11__tBup.densities sub11__tBup.densitiesinfo sub11__tBup.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid20__PhCOOH_base.out" >nul 2>&1 && (echo acid20__PhCOOH_base already done) || (
  echo Running acid20__PhCOOH_base ...
  "%ORCA%" acid20__PhCOOH_base.inp > acid20__PhCOOH_base.out
  del /q acid20__PhCOOH_base.gbw acid20__PhCOOH_base.densities acid20__PhCOOH_base.densitiesinfo acid20__PhCOOH_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid20__pCl_base.out" >nul 2>&1 && (echo acid20__pCl_base already done) || (
  echo Running acid20__pCl_base ...
  "%ORCA%" acid20__pCl_base.inp > acid20__pCl_base.out
  del /q acid20__pCl_base.gbw acid20__pCl_base.densities acid20__pCl_base.densitiesinfo acid20__pCl_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid__TMSCl.out" >nul 2>&1 && (echo acid__TMSCl already done) || (
  echo Running acid__TMSCl ...
  "%ORCA%" acid__TMSCl.inp > acid__TMSCl.out
  del /q acid__TMSCl.gbw acid__TMSCl.densities acid__TMSCl.densitiesinfo acid__TMSCl.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid__pNH2_base.out" >nul 2>&1 && (echo acid__pNH2_base already done) || (
  echo Running acid__pNH2_base ...
  "%ORCA%" acid__pNH2_base.inp > acid__pNH2_base.out
  del /q acid__pNH2_base.gbw acid__pNH2_base.densities acid__pNH2_base.densitiesinfo acid__pNH2_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid__pNO2_base.out" >nul 2>&1 && (echo acid__pNO2_base already done) || (
  echo Running acid__pNO2_base ...
  "%ORCA%" acid__pNO2_base.inp > acid__pNO2_base.out
  del /q acid__pNO2_base.gbw acid__pNO2_base.densities acid__pNO2_base.densitiesinfo acid__pNO2_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid__tBuCl.out" >nul 2>&1 && (echo acid__tBuCl already done) || (
  echo Running acid__tBuCl ...
  "%ORCA%" acid__tBuCl.inp > acid__tBuCl.out
  del /q acid__tBuCl.gbw acid__tBuCl.densities acid__tBuCl.densitiesinfo acid__tBuCl.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid__tBuOH_base.out" >nul 2>&1 && (echo acid__tBuOH_base already done) || (
  echo Running acid__tBuOH_base ...
  "%ORCA%" acid__tBuOH_base.inp > acid__tBuOH_base.out
  del /q acid__tBuOH_base.gbw acid__tBuOH_base.densities acid__tBuOH_base.densitiesinfo acid__tBuOH_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acyl21__AcOMe_h.out" >nul 2>&1 && (echo acyl21__AcOMe_h already done) || (
  echo Running acyl21__AcOMe_h ...
  "%ORCA%" acyl21__AcOMe_h.inp > acyl21__AcOMe_h.out
  del /q acyl21__AcOMe_h.gbw acyl21__AcOMe_h.densities acyl21__AcOMe_h.densitiesinfo acyl21__AcOMe_h.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acyl21__AcSMe_h.out" >nul 2>&1 && (echo acyl21__AcSMe_h already done) || (
  echo Running acyl21__AcSMe_h ...
  "%ORCA%" acyl21__AcSMe_h.inp > acyl21__AcSMe_h.out
  del /q acyl21__AcSMe_h.gbw acyl21__AcSMe_h.densities acyl21__AcSMe_h.densitiesinfo acyl21__AcSMe_h.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acyl21__EtOAc.out" >nul 2>&1 && (echo acyl21__EtOAc already done) || (
  echo Running acyl21__EtOAc ...
  "%ORCA%" acyl21__EtOAc.inp > acyl21__EtOAc.out
  del /q acyl21__EtOAc.gbw acyl21__EtOAc.densities acyl21__EtOAc.densitiesinfo acyl21__EtOAc.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acyl21__PhCOCl.out" >nul 2>&1 && (echo acyl21__PhCOCl already done) || (
  echo Running acyl21__PhCOCl ...
  "%ORCA%" acyl21__PhCOCl.inp > acyl21__PhCOCl.out
  del /q acyl21__PhCOCl.gbw acyl21__PhCOCl.densities acyl21__PhCOCl.densitiesinfo acyl21__PhCOCl.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__DMA_base.out" >nul 2>&1 && (echo alpha22__DMA_base already done) || (
  echo Running alpha22__DMA_base ...
  "%ORCA%" alpha22__DMA_base.inp > alpha22__DMA_base.out
  del /q alpha22__DMA_base.gbw alpha22__DMA_base.densities alpha22__DMA_base.densitiesinfo alpha22__DMA_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__EtOAc.out" >nul 2>&1 && (echo alpha22__EtOAc already done) || (
  echo Running alpha22__EtOAc ...
  "%ORCA%" alpha22__EtOAc.inp > alpha22__EtOAc.out
  del /q alpha22__EtOAc.gbw alpha22__EtOAc.densities alpha22__EtOAc.densitiesinfo alpha22__EtOAc.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__EtOAc_enol.out" >nul 2>&1 && (echo alpha22__EtOAc_enol already done) || (
  echo Running alpha22__EtOAc_enol ...
  "%ORCA%" alpha22__EtOAc_enol.inp > alpha22__EtOAc_enol.out
  del /q alpha22__EtOAc_enol.gbw alpha22__EtOAc_enol.densities alpha22__EtOAc_enol.densitiesinfo alpha22__EtOAc_enol.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__acac_base.out" >nul 2>&1 && (echo alpha22__acac_base already done) || (
  echo Running alpha22__acac_base ...
  "%ORCA%" alpha22__acac_base.inp > alpha22__acac_base.out
  del /q alpha22__acac_base.gbw alpha22__acac_base.densities alpha22__acac_base.densitiesinfo alpha22__acac_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__aniline.out" >nul 2>&1 && (echo amine24__aniline already done) || (
  echo Running amine24__aniline ...
  "%ORCA%" amine24__aniline.inp > amine24__aniline.out
  del /q amine24__aniline.gbw amine24__aniline.densities amine24__aniline.densitiesinfo amine24__aniline.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__pCl.out" >nul 2>&1 && (echo amine24__pCl already done) || (
  echo Running amine24__pCl ...
  "%ORCA%" amine24__pCl.inp > amine24__pCl.out
  del /q amine24__pCl.gbw amine24__pCl.densities amine24__pCl.densitiesinfo amine24__pCl.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__pyrrolidine.out" >nul 2>&1 && (echo amine24__pyrrolidine already done) || (
  echo Running amine24__pyrrolidine ...
  "%ORCA%" amine24__pyrrolidine.inp > amine24__pyrrolidine.out
  del /q amine24__pyrrolidine.gbw amine24__pyrrolidine.densities amine24__pyrrolidine.densitiesinfo amine24__pyrrolidine.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "carb__PhCHO.out" >nul 2>&1 && (echo carb__PhCHO already done) || (
  echo Running carb__PhCHO ...
  "%ORCA%" carb__PhCHO.inp > carb__PhCHO.out
  del /q carb__PhCHO.gbw carb__PhCHO.densities carb__PhCHO.densitiesinfo carb__PhCHO.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "cond23__EtOAc.out" >nul 2>&1 && (echo cond23__EtOAc already done) || (
  echo Running cond23__EtOAc ...
  "%ORCA%" cond23__EtOAc.inp > cond23__EtOAc.out
  del /q cond23__EtOAc.gbw cond23__EtOAc.densities cond23__EtOAc.densitiesinfo cond23__EtOAc.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "cond23__MeCHO_ald.out" >nul 2>&1 && (echo cond23__MeCHO_ald already done) || (
  echo Running cond23__MeCHO_ald ...
  "%ORCA%" cond23__MeCHO_ald.inp > cond23__MeCHO_ald.out
  del /q cond23__MeCHO_ald.gbw cond23__MeCHO_ald.densities cond23__MeCHO_ald.densitiesinfo cond23__MeCHO_ald.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "cond23__enamine.out" >nul 2>&1 && (echo cond23__enamine already done) || (
  echo Running cond23__enamine ...
  "%ORCA%" cond23__enamine.inp > cond23__enamine.out
  del /q cond23__enamine.gbw cond23__enamine.densities cond23__enamine.densitiesinfo cond23__enamine.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__CHO.out" >nul 2>&1 && (echo dir__CHO already done) || (
  echo Running dir__CHO ...
  "%ORCA%" dir__CHO.inp > dir__CHO.out
  del /q dir__CHO.gbw dir__CHO.densities dir__CHO.densitiesinfo dir__CHO.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__CN_m.out" >nul 2>&1 && (echo dir__CN_m already done) || (
  echo Running dir__CN_m ...
  "%ORCA%" dir__CN_m.inp > dir__CN_m.out
  del /q dir__CN_m.gbw dir__CN_m.densities dir__CN_m.densitiesinfo dir__CN_m.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__CN_o.out" >nul 2>&1 && (echo dir__CN_o already done) || (
  echo Running dir__CN_o ...
  "%ORCA%" dir__CN_o.inp > dir__CN_o.out
  del /q dir__CN_o.gbw dir__CN_o.densities dir__CN_o.densitiesinfo dir__CN_o.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__CN_p.out" >nul 2>&1 && (echo dir__CN_p already done) || (
  echo Running dir__CN_p ...
  "%ORCA%" dir__CN_p.inp > dir__CN_p.out
  del /q dir__CN_p.gbw dir__CN_p.densities dir__CN_p.densitiesinfo dir__CN_p.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__NO2.out" >nul 2>&1 && (echo dir__NO2 already done) || (
  echo Running dir__NO2 ...
  "%ORCA%" dir__NO2.inp > dir__NO2.out
  del /q dir__NO2.gbw dir__NO2.densities dir__NO2.densitiesinfo dir__NO2.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__OH_m.out" >nul 2>&1 && (echo dir__OH_m already done) || (
  echo Running dir__OH_m ...
  "%ORCA%" dir__OH_m.inp > dir__OH_m.out
  del /q dir__OH_m.gbw dir__OH_m.densities dir__OH_m.densitiesinfo dir__OH_m.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__OH_o.out" >nul 2>&1 && (echo dir__OH_o already done) || (
  echo Running dir__OH_o ...
  "%ORCA%" dir__OH_o.inp > dir__OH_o.out
  del /q dir__OH_o.gbw dir__OH_o.densities dir__OH_o.densitiesinfo dir__OH_o.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__OH_p.out" >nul 2>&1 && (echo dir__OH_p already done) || (
  echo Running dir__OH_p ...
  "%ORCA%" dir__OH_p.inp > dir__OH_p.out
  del /q dir__OH_p.gbw dir__OH_p.densities dir__OH_p.densitiesinfo dir__OH_p.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "eth__DMOH.out" >nul 2>&1 && (echo eth__DMOH already done) || (
  echo Running eth__DMOH ...
  "%ORCA%" eth__DMOH.inp > eth__DMOH.out
  del /q eth__DMOH.gbw eth__DMOH.densities eth__DMOH.densitiesinfo eth__DMOH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "lipid27__prenyl_cation.out" >nul 2>&1 && (echo lipid27__prenyl_cation already done) || (
  echo Running lipid27__prenyl_cation ...
  "%ORCA%" lipid27__prenyl_cation.inp > lipid27__prenyl_cation.out
  del /q lipid27__prenyl_cation.gbw lipid27__prenyl_cation.densities lipid27__prenyl_cation.densitiesinfo lipid27__prenyl_cation.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "meta29__thz_ylide.out" >nul 2>&1 && (echo meta29__thz_ylide already done) || (
  echo Running meta29__thz_ylide ...
  "%ORCA%" meta29__thz_ylide.inp > meta29__thz_ylide.out
  del /q meta29__thz_ylide.gbw meta29__thz_ylide.densities meta29__thz_ylide.densitiesinfo meta29__thz_ylide.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "pol2__acac.out" >nul 2>&1 && (echo pol2__acac already done) || (
  echo Running pol2__acac ...
  "%ORCA%" pol2__acac.inp > pol2__acac.out
  del /q pol2__acac.gbw pol2__acac.densities pol2__acac.densitiesinfo pol2__acac.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "sub11__Bnp.out" >nul 2>&1 && (echo sub11__Bnp already done) || (
  echo Running sub11__Bnp ...
  "%ORCA%" sub11__Bnp.inp > sub11__Bnp.out
  del /q sub11__Bnp.gbw sub11__Bnp.densities sub11__Bnp.densitiesinfo sub11__Bnp.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "sub11__tBuCl.out" >nul 2>&1 && (echo sub11__tBuCl already done) || (
  echo Running sub11__tBuCl ...
  "%ORCA%" sub11__tBuCl.inp > sub11__tBuCl.out
  del /q sub11__tBuCl.gbw sub11__tBuCl.densities sub11__tBuCl.densitiesinfo sub11__tBuCl.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "sub11__tBuCl_w.out" >nul 2>&1 && (echo sub11__tBuCl_w already done) || (
  echo Running sub11__tBuCl_w ...
  "%ORCA%" sub11__tBuCl_w.inp > sub11__tBuCl_w.out
  del /q sub11__tBuCl_w.gbw sub11__tBuCl_w.densities sub11__tBuCl_w.densitiesinfo sub11__tBuCl_w.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid20__PhCOOH.out" >nul 2>&1 && (echo acid20__PhCOOH already done) || (
  echo Running acid20__PhCOOH ...
  "%ORCA%" acid20__PhCOOH.inp > acid20__PhCOOH.out
  del /q acid20__PhCOOH.gbw acid20__PhCOOH.densities acid20__PhCOOH.densitiesinfo acid20__PhCOOH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid20__pCN_base.out" >nul 2>&1 && (echo acid20__pCN_base already done) || (
  echo Running acid20__pCN_base ...
  "%ORCA%" acid20__pCN_base.inp > acid20__pCN_base.out
  del /q acid20__pCN_base.gbw acid20__pCN_base.densities acid20__pCN_base.densitiesinfo acid20__pCN_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid20__pCl.out" >nul 2>&1 && (echo acid20__pCl already done) || (
  echo Running acid20__pCl ...
  "%ORCA%" acid20__pCl.inp > acid20__pCl.out
  del /q acid20__pCl.gbw acid20__pCl.densities acid20__pCl.densitiesinfo acid20__pCl.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid__pMe_base.out" >nul 2>&1 && (echo acid__pMe_base already done) || (
  echo Running acid__pMe_base ...
  "%ORCA%" acid__pMe_base.inp > acid__pMe_base.out
  del /q acid__pMe_base.gbw acid__pMe_base.densities acid__pMe_base.densitiesinfo acid__pMe_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid__pNH2.out" >nul 2>&1 && (echo acid__pNH2 already done) || (
  echo Running acid__pNH2 ...
  "%ORCA%" acid__pNH2.inp > acid__pNH2.out
  del /q acid__pNH2.gbw acid__pNH2.densities acid__pNH2.densitiesinfo acid__pNH2.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid__pNO2.out" >nul 2>&1 && (echo acid__pNO2 already done) || (
  echo Running acid__pNO2 ...
  "%ORCA%" acid__pNO2.inp > acid__pNO2.out
  del /q acid__pNO2.gbw acid__pNO2.densities acid__pNO2.densitiesinfo acid__pNO2.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid__tBuOH.out" >nul 2>&1 && (echo acid__tBuOH already done) || (
  echo Running acid__tBuOH ...
  "%ORCA%" acid__tBuOH.inp > acid__tBuOH.out
  del /q acid__tBuOH.gbw acid__tBuOH.densities acid__tBuOH.densitiesinfo acid__tBuOH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acyl21__AcOP.out" >nul 2>&1 && (echo acyl21__AcOP already done) || (
  echo Running acyl21__AcOP ...
  "%ORCA%" acyl21__AcOP.inp > acyl21__AcOP.out
  del /q acyl21__AcOP.gbw acyl21__AcOP.densities acyl21__AcOP.densitiesinfo acyl21__AcOP.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acyl21__DMA.out" >nul 2>&1 && (echo acyl21__DMA already done) || (
  echo Running acyl21__DMA ...
  "%ORCA%" acyl21__DMA.inp > acyl21__DMA.out
  del /q acyl21__DMA.gbw acyl21__DMA.densities acyl21__DMA.densitiesinfo acyl21__DMA.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__DMA.out" >nul 2>&1 && (echo alpha22__DMA already done) || (
  echo Running alpha22__DMA ...
  "%ORCA%" alpha22__DMA.inp > alpha22__DMA.out
  del /q alpha22__DMA.gbw alpha22__DMA.densities alpha22__DMA.densitiesinfo alpha22__DMA.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__acac.out" >nul 2>&1 && (echo alpha22__acac already done) || (
  echo Running alpha22__acac ...
  "%ORCA%" alpha22__acac.inp > alpha22__acac.out
  del /q alpha22__acac.gbw alpha22__acac.densities alpha22__acac.densitiesinfo alpha22__acac.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__acac_enol.out" >nul 2>&1 && (echo alpha22__acac_enol already done) || (
  echo Running alpha22__acac_enol ...
  "%ORCA%" alpha22__acac_enol.inp > alpha22__acac_enol.out
  del /q alpha22__acac_enol.gbw alpha22__acac_enol.densities alpha22__acac_enol.densitiesinfo alpha22__acac_enol.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__1mpentene.out" >nul 2>&1 && (echo amine24__1mpentene already done) || (
  echo Running amine24__1mpentene ...
  "%ORCA%" amine24__1mpentene.inp > amine24__1mpentene.out
  del /q amine24__1mpentene.gbw amine24__1mpentene.densities amine24__1mpentene.densitiesinfo amine24__1mpentene.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__E2mpentene.out" >nul 2>&1 && (echo amine24__E2mpentene already done) || (
  echo Running amine24__E2mpentene ...
  "%ORCA%" amine24__E2mpentene.inp > amine24__E2mpentene.out
  del /q amine24__E2mpentene.gbw amine24__E2mpentene.densities amine24__E2mpentene.densitiesinfo amine24__E2mpentene.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__anilineH.out" >nul 2>&1 && (echo amine24__anilineH already done) || (
  echo Running amine24__anilineH ...
  "%ORCA%" amine24__anilineH.inp > amine24__anilineH.out
  del /q amine24__anilineH.gbw amine24__anilineH.densities amine24__anilineH.densitiesinfo amine24__anilineH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__pCN.out" >nul 2>&1 && (echo amine24__pCN already done) || (
  echo Running amine24__pCN ...
  "%ORCA%" amine24__pCN.inp > amine24__pCN.out
  del /q amine24__pCN.gbw amine24__pCN.densities amine24__pCN.densitiesinfo amine24__pCN.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__pClH.out" >nul 2>&1 && (echo amine24__pClH already done) || (
  echo Running amine24__pClH ...
  "%ORCA%" amine24__pClH.inp > amine24__pClH.out
  del /q amine24__pClH.gbw amine24__pClH.densities amine24__pClH.densitiesinfo amine24__pClH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__pyrrolidineH.out" >nul 2>&1 && (echo amine24__pyrrolidineH already done) || (
  echo Running amine24__pyrrolidineH ...
  "%ORCA%" amine24__pyrrolidineH.inp > amine24__pyrrolidineH.out
  del /q amine24__pyrrolidineH.gbw amine24__pyrrolidineH.densities amine24__pyrrolidineH.densitiesinfo amine24__pyrrolidineH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "cond23__cpe.out" >nul 2>&1 && (echo cond23__cpe already done) || (
  echo Running cond23__cpe ...
  "%ORCA%" cond23__cpe.inp > cond23__cpe.out
  del /q cond23__cpe.gbw cond23__cpe.densities cond23__cpe.densitiesinfo cond23__cpe.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "cond23__mcpone.out" >nul 2>&1 && (echo cond23__mcpone already done) || (
  echo Running cond23__mcpone ...
  "%ORCA%" cond23__mcpone.inp > cond23__mcpone.out
  del /q cond23__mcpone.gbw cond23__mcpone.densities cond23__mcpone.densitiesinfo cond23__mcpone.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__CH3.out" >nul 2>&1 && (echo dir__CH3 already done) || (
  echo Running dir__CH3 ...
  "%ORCA%" dir__CH3.inp > dir__CH3.out
  del /q dir__CH3.gbw dir__CH3.densities dir__CH3.densitiesinfo dir__CH3.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__CHO_m.out" >nul 2>&1 && (echo dir__CHO_m already done) || (
  echo Running dir__CHO_m ...
  "%ORCA%" dir__CHO_m.inp > dir__CHO_m.out
  del /q dir__CHO_m.gbw dir__CHO_m.densities dir__CHO_m.densitiesinfo dir__CHO_m.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__CHO_o.out" >nul 2>&1 && (echo dir__CHO_o already done) || (
  echo Running dir__CHO_o ...
  "%ORCA%" dir__CHO_o.inp > dir__CHO_o.out
  del /q dir__CHO_o.gbw dir__CHO_o.densities dir__CHO_o.densitiesinfo dir__CHO_o.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__CHO_p.out" >nul 2>&1 && (echo dir__CHO_p already done) || (
  echo Running dir__CHO_p ...
  "%ORCA%" dir__CHO_p.inp > dir__CHO_p.out
  del /q dir__CHO_p.gbw dir__CHO_p.densities dir__CHO_p.densitiesinfo dir__CHO_p.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__COOH.out" >nul 2>&1 && (echo dir__COOH already done) || (
  echo Running dir__COOH ...
  "%ORCA%" dir__COOH.inp > dir__COOH.out
  del /q dir__COOH.gbw dir__COOH.densities dir__COOH.densitiesinfo dir__COOH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__NO2_m.out" >nul 2>&1 && (echo dir__NO2_m already done) || (
  echo Running dir__NO2_m ...
  "%ORCA%" dir__NO2_m.inp > dir__NO2_m.out
  del /q dir__NO2_m.gbw dir__NO2_m.densities dir__NO2_m.densitiesinfo dir__NO2_m.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__NO2_o.out" >nul 2>&1 && (echo dir__NO2_o already done) || (
  echo Running dir__NO2_o ...
  "%ORCA%" dir__NO2_o.inp > dir__NO2_o.out
  del /q dir__NO2_o.gbw dir__NO2_o.densities dir__NO2_o.densitiesinfo dir__NO2_o.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__NO2_p.out" >nul 2>&1 && (echo dir__NO2_p already done) || (
  echo Running dir__NO2_p ...
  "%ORCA%" dir__NO2_p.inp > dir__NO2_p.out
  del /q dir__NO2_p.gbw dir__NO2_p.densities dir__NO2_p.densitiesinfo dir__NO2_p.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "meta29__iminium.out" >nul 2>&1 && (echo meta29__iminium already done) || (
  echo Running meta29__iminium ...
  "%ORCA%" meta29__iminium.inp > meta29__iminium.out
  del /q meta29__iminium.gbw meta29__iminium.densities meta29__iminium.densitiesinfo meta29__iminium.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "meta29__imz_ylide.out" >nul 2>&1 && (echo meta29__imz_ylide already done) || (
  echo Running meta29__imz_ylide ...
  "%ORCA%" meta29__imz_ylide.inp > meta29__imz_ylide.out
  del /q meta29__imz_ylide.gbw meta29__imz_ylide.densities meta29__imz_ylide.densitiesinfo meta29__imz_ylide.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "meta29__thz.out" >nul 2>&1 && (echo meta29__thz already done) || (
  echo Running meta29__thz ...
  "%ORCA%" meta29__thz.inp > meta29__thz.out
  del /q meta29__thz.gbw meta29__thz.densities meta29__thz.densitiesinfo meta29__thz.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "ring4__cyclopentane.out" >nul 2>&1 && (echo ring4__cyclopentane already done) || (
  echo Running ring4__cyclopentane ...
  "%ORCA%" ring4__cyclopentane.inp > ring4__cyclopentane.out
  del /q ring4__cyclopentane.gbw ring4__cyclopentane.densities ring4__cyclopentane.densitiesinfo ring4__cyclopentane.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "sub11__2M1B.out" >nul 2>&1 && (echo sub11__2M1B already done) || (
  echo Running sub11__2M1B ...
  "%ORCA%" sub11__2M1B.inp > sub11__2M1B.out
  del /q sub11__2M1B.gbw sub11__2M1B.densities sub11__2M1B.densitiesinfo sub11__2M1B.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "sub11__2M2B.out" >nul 2>&1 && (echo sub11__2M2B already done) || (
  echo Running sub11__2M2B ...
  "%ORCA%" sub11__2M2B.inp > sub11__2M2B.out
  del /q sub11__2M2B.gbw sub11__2M2B.densities sub11__2M2B.densitiesinfo sub11__2M2B.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "sub11__BnCl_w.out" >nul 2>&1 && (echo sub11__BnCl_w already done) || (
  echo Running sub11__BnCl_w ...
  "%ORCA%" sub11__BnCl_w.inp > sub11__BnCl_w.out
  del /q sub11__BnCl_w.gbw sub11__BnCl_w.densities sub11__BnCl_w.densitiesinfo sub11__BnCl_w.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid20__pCN.out" >nul 2>&1 && (echo acid20__pCN already done) || (
  echo Running acid20__pCN ...
  "%ORCA%" acid20__pCN.inp > acid20__pCN.out
  del /q acid20__pCN.gbw acid20__pCN.densities acid20__pCN.densitiesinfo acid20__pCN.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid20__pNO2_base.out" >nul 2>&1 && (echo acid20__pNO2_base already done) || (
  echo Running acid20__pNO2_base ...
  "%ORCA%" acid20__pNO2_base.inp > acid20__pNO2_base.out
  del /q acid20__pNO2_base.gbw acid20__pNO2_base.densities acid20__pNO2_base.densitiesinfo acid20__pNO2_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid__pMe.out" >nul 2>&1 && (echo acid__pMe already done) || (
  echo Running acid__pMe ...
  "%ORCA%" acid__pMe.inp > acid__pMe.out
  del /q acid__pMe.gbw acid__pMe.densities acid__pMe.densitiesinfo acid__pMe.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acyl21__Ac2O_h.out" >nul 2>&1 && (echo acyl21__Ac2O_h already done) || (
  echo Running acyl21__Ac2O_h ...
  "%ORCA%" acyl21__Ac2O_h.inp > acyl21__Ac2O_h.out
  del /q acyl21__Ac2O_h.gbw acyl21__Ac2O_h.densities acyl21__Ac2O_h.densitiesinfo acyl21__Ac2O_h.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acyl21__PhCONH2.out" >nul 2>&1 && (echo acyl21__PhCONH2 already done) || (
  echo Running acyl21__PhCONH2 ...
  "%ORCA%" acyl21__PhCONH2.inp > acyl21__PhCONH2.out
  del /q acyl21__PhCONH2.gbw acyl21__PhCONH2.densities acyl21__PhCONH2.densitiesinfo acyl21__PhCONH2.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__Et2NH.out" >nul 2>&1 && (echo amine24__Et2NH already done) || (
  echo Running amine24__Et2NH ...
  "%ORCA%" amine24__Et2NH.inp > amine24__Et2NH.out
  del /q amine24__Et2NH.gbw amine24__Et2NH.densities amine24__Et2NH.densitiesinfo amine24__Et2NH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__pCNH.out" >nul 2>&1 && (echo amine24__pCNH already done) || (
  echo Running amine24__pCNH ...
  "%ORCA%" amine24__pCNH.inp > amine24__pCNH.out
  del /q amine24__pCNH.gbw amine24__pCNH.densities amine24__pCNH.densitiesinfo amine24__pCNH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__pNH2.out" >nul 2>&1 && (echo amine24__pNH2 already done) || (
  echo Running amine24__pNH2 ...
  "%ORCA%" amine24__pNH2.inp > amine24__pNH2.out
  del /q amine24__pNH2.gbw amine24__pNH2.densities amine24__pNH2.densitiesinfo amine24__pNH2.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__pNO2.out" >nul 2>&1 && (echo amine24__pNO2 already done) || (
  echo Running amine24__pNO2 ...
  "%ORCA%" amine24__pNO2.inp > amine24__pNO2.out
  del /q amine24__pNO2.gbw amine24__pNO2.densities amine24__pNO2.densitiesinfo amine24__pNO2.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__CH3_m.out" >nul 2>&1 && (echo dir__CH3_m already done) || (
  echo Running dir__CH3_m ...
  "%ORCA%" dir__CH3_m.inp > dir__CH3_m.out
  del /q dir__CH3_m.gbw dir__CH3_m.densities dir__CH3_m.densitiesinfo dir__CH3_m.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__CH3_o.out" >nul 2>&1 && (echo dir__CH3_o already done) || (
  echo Running dir__CH3_o ...
  "%ORCA%" dir__CH3_o.inp > dir__CH3_o.out
  del /q dir__CH3_o.gbw dir__CH3_o.densities dir__CH3_o.densitiesinfo dir__CH3_o.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__CH3_p.out" >nul 2>&1 && (echo dir__CH3_p already done) || (
  echo Running dir__CH3_p ...
  "%ORCA%" dir__CH3_p.inp > dir__CH3_p.out
  del /q dir__CH3_p.gbw dir__CH3_p.densities dir__CH3_p.densitiesinfo dir__CH3_p.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__COOH_m.out" >nul 2>&1 && (echo dir__COOH_m already done) || (
  echo Running dir__COOH_m ...
  "%ORCA%" dir__COOH_m.inp > dir__COOH_m.out
  del /q dir__COOH_m.gbw dir__COOH_m.densities dir__COOH_m.densitiesinfo dir__COOH_m.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__COOH_o.out" >nul 2>&1 && (echo dir__COOH_o already done) || (
  echo Running dir__COOH_o ...
  "%ORCA%" dir__COOH_o.inp > dir__COOH_o.out
  del /q dir__COOH_o.gbw dir__COOH_o.densities dir__COOH_o.densitiesinfo dir__COOH_o.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "dir__COOH_p.out" >nul 2>&1 && (echo dir__COOH_p already done) || (
  echo Running dir__COOH_p ...
  "%ORCA%" dir__COOH_p.inp > dir__COOH_p.out
  del /q dir__COOH_p.gbw dir__COOH_p.densities dir__COOH_p.densitiesinfo dir__COOH_p.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "lipid27__isoprenol.out" >nul 2>&1 && (echo lipid27__isoprenol already done) || (
  echo Running lipid27__isoprenol ...
  "%ORCA%" lipid27__isoprenol.inp > lipid27__isoprenol.out
  del /q lipid27__isoprenol.gbw lipid27__isoprenol.densities lipid27__isoprenol.densitiesinfo lipid27__isoprenol.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "lipid27__prenol.out" >nul 2>&1 && (echo lipid27__prenol already done) || (
  echo Running lipid27__prenol ...
  "%ORCA%" lipid27__prenol.inp > lipid27__prenol.out
  del /q lipid27__prenol.gbw lipid27__prenol.densities lipid27__prenol.densitiesinfo lipid27__prenol.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "meta29__imz.out" >nul 2>&1 && (echo meta29__imz already done) || (
  echo Running meta29__imz ...
  "%ORCA%" meta29__imz.inp > meta29__imz.out
  del /q meta29__imz.gbw meta29__imz.densities meta29__imz.densitiesinfo meta29__imz.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid20__pMe_base.out" >nul 2>&1 && (echo acid20__pMe_base already done) || (
  echo Running acid20__pMe_base ...
  "%ORCA%" acid20__pMe_base.inp > acid20__pMe_base.out
  del /q acid20__pMe_base.gbw acid20__pMe_base.densities acid20__pMe_base.densitiesinfo acid20__pMe_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid20__pNO2.out" >nul 2>&1 && (echo acid20__pNO2 already done) || (
  echo Running acid20__pNO2 ...
  "%ORCA%" acid20__pNO2.inp > acid20__pNO2.out
  del /q acid20__pNO2.gbw acid20__pNO2.densities acid20__pNO2.densitiesinfo acid20__pNO2.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk3__isopentane.out" >nul 2>&1 && (echo alk3__isopentane already done) || (
  echo Running alk3__isopentane ...
  "%ORCA%" alk3__isopentane.inp > alk3__isopentane.out
  del /q alk3__isopentane.gbw alk3__isopentane.densities alk3__isopentane.densitiesinfo alk3__isopentane.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk3__neopentane.out" >nul 2>&1 && (echo alk3__neopentane already done) || (
  echo Running alk3__neopentane ...
  "%ORCA%" alk3__neopentane.inp > alk3__neopentane.out
  del /q alk3__neopentane.gbw alk3__neopentane.densities alk3__neopentane.densitiesinfo alk3__neopentane.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk3__pentane.out" >nul 2>&1 && (echo alk3__pentane already done) || (
  echo Running alk3__pentane ...
  "%ORCA%" alk3__pentane.inp > alk3__pentane.out
  del /q alk3__pentane.gbw alk3__pentane.densities alk3__pentane.densitiesinfo alk3__pentane.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__chx.out" >nul 2>&1 && (echo alpha22__chx already done) || (
  echo Running alpha22__chx ...
  "%ORCA%" alpha22__chx.inp > alpha22__chx.out
  del /q alpha22__chx.gbw alpha22__chx.densities alpha22__chx.densitiesinfo alpha22__chx.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__chx_enol.out" >nul 2>&1 && (echo alpha22__chx_enol already done) || (
  echo Running alpha22__chx_enol ...
  "%ORCA%" alpha22__chx_enol.inp > alpha22__chx_enol.out
  del /q alpha22__chx_enol.gbw alpha22__chx_enol.densities alpha22__chx_enol.densitiesinfo alpha22__chx_enol.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__Et2NH2.out" >nul 2>&1 && (echo amine24__Et2NH2 already done) || (
  echo Running amine24__Et2NH2 ...
  "%ORCA%" amine24__Et2NH2.inp > amine24__Et2NH2.out
  del /q amine24__Et2NH2.gbw amine24__Et2NH2.densities amine24__Et2NH2.densitiesinfo amine24__Et2NH2.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__pMe.out" >nul 2>&1 && (echo amine24__pMe already done) || (
  echo Running amine24__pMe ...
  "%ORCA%" amine24__pMe.inp > amine24__pMe.out
  del /q amine24__pMe.gbw amine24__pMe.densities amine24__pMe.densitiesinfo amine24__pMe.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__pNH2H.out" >nul 2>&1 && (echo amine24__pNH2H already done) || (
  echo Running amine24__pNH2H ...
  "%ORCA%" amine24__pNH2H.inp > amine24__pNH2H.out
  del /q amine24__pNH2H.gbw amine24__pNH2H.densities amine24__pNH2H.densitiesinfo amine24__pNH2H.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__pNO2H.out" >nul 2>&1 && (echo amine24__pNO2H already done) || (
  echo Running amine24__pNO2H ...
  "%ORCA%" amine24__pNO2H.inp > amine24__pNO2H.out
  del /q amine24__pNO2H.gbw amine24__pNO2H.densities amine24__pNO2H.densitiesinfo amine24__pNO2H.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "carb__PhCHO_h.out" >nul 2>&1 && (echo carb__PhCHO_h already done) || (
  echo Running carb__PhCHO_h ...
  "%ORCA%" carb__PhCHO_h.inp > carb__PhCHO_h.out
  del /q carb__PhCHO_h.gbw carb__PhCHO_h.densities carb__PhCHO_h.densitiesinfo carb__PhCHO_h.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "cond23__PhAcH.out" >nul 2>&1 && (echo cond23__PhAcH already done) || (
  echo Running cond23__PhAcH ...
  "%ORCA%" cond23__PhAcH.inp > cond23__PhAcH.out
  del /q cond23__PhAcH.gbw cond23__PhAcH.densities cond23__PhAcH.densitiesinfo cond23__PhAcH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "cond23__chx.out" >nul 2>&1 && (echo cond23__chx already done) || (
  echo Running cond23__chx ...
  "%ORCA%" cond23__chx.inp > cond23__chx.out
  del /q cond23__chx.gbw cond23__chx.densities cond23__chx.densitiesinfo cond23__chx.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "cond23__mesityl.out" >nul 2>&1 && (echo cond23__mesityl already done) || (
  echo Running cond23__mesityl ...
  "%ORCA%" cond23__mesityl.inp > cond23__mesityl.out
  del /q cond23__mesityl.gbw cond23__mesityl.densities cond23__mesityl.densitiesinfo cond23__mesityl.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "lipid27__tert_cation.out" >nul 2>&1 && (echo lipid27__tert_cation already done) || (
  echo Running lipid27__tert_cation ...
  "%ORCA%" lipid27__tert_cation.inp > lipid27__tert_cation.out
  del /q lipid27__tert_cation.gbw lipid27__tert_cation.densities lipid27__tert_cation.densitiesinfo lipid27__tert_cation.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "sub11__neoCl.out" >nul 2>&1 && (echo sub11__neoCl already done) || (
  echo Running sub11__neoCl ...
  "%ORCA%" sub11__neoCl.inp > sub11__neoCl.out
  del /q sub11__neoCl.gbw sub11__neoCl.densities sub11__neoCl.densitiesinfo sub11__neoCl.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid20__pMe.out" >nul 2>&1 && (echo acid20__pMe already done) || (
  echo Running acid20__pMe ...
  "%ORCA%" acid20__pMe.inp > acid20__pMe.out
  del /q acid20__pMe.gbw acid20__pMe.densities acid20__pMe.densitiesinfo acid20__pMe.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid20__pOMe_base.out" >nul 2>&1 && (echo acid20__pOMe_base already done) || (
  echo Running acid20__pOMe_base ...
  "%ORCA%" acid20__pOMe_base.inp > acid20__pOMe_base.out
  del /q acid20__pOMe_base.gbw acid20__pOMe_base.densities acid20__pOMe_base.densitiesinfo acid20__pOMe_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acyl21__AcOP_h.out" >nul 2>&1 && (echo acyl21__AcOP_h already done) || (
  echo Running acyl21__AcOP_h ...
  "%ORCA%" acyl21__AcOP_h.inp > acyl21__AcOP_h.out
  del /q acyl21__AcOP_h.gbw acyl21__AcOP_h.densities acyl21__AcOP_h.densitiesinfo acyl21__AcOP_h.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__EAA_base.out" >nul 2>&1 && (echo alpha22__EAA_base already done) || (
  echo Running alpha22__EAA_base ...
  "%ORCA%" alpha22__EAA_base.inp > alpha22__EAA_base.out
  del /q alpha22__EAA_base.gbw alpha22__EAA_base.densities alpha22__EAA_base.densitiesinfo alpha22__EAA_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__pMeH.out" >nul 2>&1 && (echo amine24__pMeH already done) || (
  echo Running amine24__pMeH ...
  "%ORCA%" amine24__pMeH.inp > amine24__pMeH.out
  del /q amine24__pMeH.gbw amine24__pMeH.densities amine24__pMeH.densitiesinfo amine24__pMeH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__pOMe.out" >nul 2>&1 && (echo amine24__pOMe already done) || (
  echo Running amine24__pOMe ...
  "%ORCA%" amine24__pOMe.inp > amine24__pOMe.out
  del /q amine24__pOMe.gbw amine24__pOMe.densities amine24__pOMe.densitiesinfo amine24__pOMe.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "cond23__EAA_base.out" >nul 2>&1 && (echo cond23__EAA_base already done) || (
  echo Running cond23__EAA_base ...
  "%ORCA%" cond23__EAA_base.inp > cond23__EAA_base.out
  del /q cond23__EAA_base.gbw cond23__EAA_base.densities cond23__EAA_base.densitiesinfo cond23__EAA_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "cond23__cbe.out" >nul 2>&1 && (echo cond23__cbe already done) || (
  echo Running cond23__cbe ...
  "%ORCA%" cond23__cbe.inp > cond23__cbe.out
  del /q cond23__cbe.gbw cond23__cbe.densities cond23__cbe.densitiesinfo cond23__cbe.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "cond23__hexd.out" >nul 2>&1 && (echo cond23__hexd already done) || (
  echo Running cond23__hexd ...
  "%ORCA%" cond23__hexd.inp > cond23__hexd.out
  del /q cond23__hexd.gbw cond23__hexd.densities cond23__hexd.densitiesinfo cond23__hexd.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "cond23__mchone.out" >nul 2>&1 && (echo cond23__mchone already done) || (
  echo Running cond23__mchone ...
  "%ORCA%" cond23__mchone.inp > cond23__mchone.out
  del /q cond23__mchone.gbw cond23__mchone.densities cond23__mchone.densitiesinfo cond23__mchone.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "ring4__cyclohexane.out" >nul 2>&1 && (echo ring4__cyclohexane already done) || (
  echo Running ring4__cyclohexane ...
  "%ORCA%" ring4__cyclohexane.inp > ring4__cyclohexane.out
  del /q ring4__cyclohexane.gbw ring4__cyclohexane.densities ring4__cyclohexane.densitiesinfo ring4__cyclohexane.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acid20__pOMe.out" >nul 2>&1 && (echo acid20__pOMe already done) || (
  echo Running acid20__pOMe ...
  "%ORCA%" acid20__pOMe.inp > acid20__pOMe.out
  del /q acid20__pOMe.gbw acid20__pOMe.densities acid20__pOMe.densitiesinfo acid20__pOMe.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__EAA.out" >nul 2>&1 && (echo alpha22__EAA already done) || (
  echo Running alpha22__EAA ...
  "%ORCA%" alpha22__EAA.inp > alpha22__EAA.out
  del /q alpha22__EAA.gbw alpha22__EAA.densities alpha22__EAA.densitiesinfo alpha22__EAA.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__pOMeH.out" >nul 2>&1 && (echo amine24__pOMeH already done) || (
  echo Running amine24__pOMeH ...
  "%ORCA%" amine24__pOMeH.inp > amine24__pOMeH.out
  del /q amine24__pOMeH.gbw amine24__pOMeH.densities amine24__pOMeH.densitiesinfo amine24__pOMeH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "cond23__EAA.out" >nul 2>&1 && (echo cond23__EAA already done) || (
  echo Running cond23__EAA ...
  "%ORCA%" cond23__EAA.inp > cond23__EAA.out
  del /q cond23__EAA.gbw cond23__EAA.densities cond23__EAA.densitiesinfo cond23__EAA.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "ring4__norbornane.out" >nul 2>&1 && (echo ring4__norbornane already done) || (
  echo Running ring4__norbornane ...
  "%ORCA%" ring4__norbornane.inp > ring4__norbornane.out
  del /q ring4__norbornane.gbw ring4__norbornane.densities ring4__norbornane.densitiesinfo ring4__norbornane.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "sub11__1MCH.out" >nul 2>&1 && (echo sub11__1MCH already done) || (
  echo Running sub11__1MCH ...
  "%ORCA%" sub11__1MCH.inp > sub11__1MCH.out
  del /q sub11__1MCH.gbw sub11__1MCH.densities sub11__1MCH.densitiesinfo sub11__1MCH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "sub11__MCH.out" >nul 2>&1 && (echo sub11__MCH already done) || (
  echo Running sub11__MCH ...
  "%ORCA%" sub11__MCH.inp > sub11__MCH.out
  del /q sub11__MCH.gbw sub11__MCH.densities sub11__MCH.densitiesinfo sub11__MCH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "cond23__Me2CO_ald.out" >nul 2>&1 && (echo cond23__Me2CO_ald already done) || (
  echo Running cond23__Me2CO_ald ...
  "%ORCA%" cond23__Me2CO_ald.inp > cond23__Me2CO_ald.out
  del /q cond23__Me2CO_ald.gbw cond23__Me2CO_ald.densities cond23__Me2CO_ald.densitiesinfo cond23__Me2CO_ald.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "acyl21__PhCO2Et.out" >nul 2>&1 && (echo acyl21__PhCO2Et already done) || (
  echo Running acyl21__PhCO2Et ...
  "%ORCA%" acyl21__PhCO2Et.inp > acyl21__PhCO2Et.out
  del /q acyl21__PhCO2Et.gbw acyl21__PhCO2Et.densities acyl21__PhCO2Et.densitiesinfo acyl21__PhCO2Et.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__iPr2NH_base.out" >nul 2>&1 && (echo alpha22__iPr2NH_base already done) || (
  echo Running alpha22__iPr2NH_base ...
  "%ORCA%" alpha22__iPr2NH_base.inp > alpha22__iPr2NH_base.out
  del /q alpha22__iPr2NH_base.gbw alpha22__iPr2NH_base.densities alpha22__iPr2NH_base.densitiesinfo alpha22__iPr2NH_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "cond23__heptd.out" >nul 2>&1 && (echo cond23__heptd already done) || (
  echo Running cond23__heptd ...
  "%ORCA%" cond23__heptd.inp > cond23__heptd.out
  del /q cond23__heptd.gbw cond23__heptd.densities cond23__heptd.densitiesinfo cond23__heptd.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__DEM_base.out" >nul 2>&1 && (echo alpha22__DEM_base already done) || (
  echo Running alpha22__DEM_base ...
  "%ORCA%" alpha22__DEM_base.inp > alpha22__DEM_base.out
  del /q alpha22__DEM_base.gbw alpha22__DEM_base.densities alpha22__DEM_base.densitiesinfo alpha22__DEM_base.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__iPr2NH.out" >nul 2>&1 && (echo alpha22__iPr2NH already done) || (
  echo Running alpha22__iPr2NH ...
  "%ORCA%" alpha22__iPr2NH.inp > alpha22__iPr2NH.out
  del /q alpha22__iPr2NH.gbw alpha22__iPr2NH.densities alpha22__iPr2NH.densitiesinfo alpha22__iPr2NH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__Et3N.out" >nul 2>&1 && (echo amine24__Et3N already done) || (
  echo Running amine24__Et3N ...
  "%ORCA%" amine24__Et3N.inp > amine24__Et3N.out
  del /q amine24__Et3N.gbw amine24__Et3N.densities amine24__Et3N.densitiesinfo amine24__Et3N.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alpha22__DEM.out" >nul 2>&1 && (echo alpha22__DEM already done) || (
  echo Running alpha22__DEM ...
  "%ORCA%" alpha22__DEM.inp > alpha22__DEM.out
  del /q alpha22__DEM.gbw alpha22__DEM.densities alpha22__DEM.densitiesinfo alpha22__DEM.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "amine24__Et3NH.out" >nul 2>&1 && (echo amine24__Et3NH already done) || (
  echo Running amine24__Et3NH ...
  "%ORCA%" amine24__Et3NH.inp > amine24__Et3NH.out
  del /q amine24__Et3NH.gbw amine24__Et3NH.densities amine24__Et3NH.densitiesinfo amine24__Et3NH.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk3__isooctane.out" >nul 2>&1 && (echo alk3__isooctane already done) || (
  echo Running alk3__isooctane ...
  "%ORCA%" alk3__isooctane.inp > alk3__isooctane.out
  del /q alk3__isooctane.gbw alk3__isooctane.densities alk3__isooctane.densitiesinfo alk3__isooctane.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "alk3__octane.out" >nul 2>&1 && (echo alk3__octane already done) || (
  echo Running alk3__octane ...
  "%ORCA%" alk3__octane.inp > alk3__octane.out
  del /q alk3__octane.gbw alk3__octane.densities alk3__octane.densitiesinfo alk3__octane.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "ring4__camphor.out" >nul 2>&1 && (echo ring4__camphor already done) || (
  echo Running ring4__camphor ...
  "%ORCA%" ring4__camphor.inp > ring4__camphor.out
  del /q ring4__camphor.gbw ring4__camphor.densities ring4__camphor.densitiesinfo ring4__camphor.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "lipid27__cisdec.out" >nul 2>&1 && (echo lipid27__cisdec already done) || (
  echo Running lipid27__cisdec ...
  "%ORCA%" lipid27__cisdec.inp > lipid27__cisdec.out
  del /q lipid27__cisdec.gbw lipid27__cisdec.densities lipid27__cisdec.densitiesinfo lipid27__cisdec.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "lipid27__transdec.out" >nul 2>&1 && (echo lipid27__transdec already done) || (
  echo Running lipid27__transdec ...
  "%ORCA%" lipid27__transdec.inp > lipid27__transdec.out
  del /q lipid27__transdec.gbw lipid27__transdec.densities lipid27__transdec.densitiesinfo lipid27__transdec.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "cond23__chx_enone.out" >nul 2>&1 && (echo cond23__chx_enone already done) || (
  echo Running cond23__chx_enone ...
  "%ORCA%" cond23__chx_enone.inp > cond23__chx_enone.out
  del /q cond23__chx_enone.gbw cond23__chx_enone.densities cond23__chx_enone.densitiesinfo cond23__chx_enone.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "chir5__ibuprofen_S.out" >nul 2>&1 && (echo chir5__ibuprofen_S already done) || (
  echo Running chir5__ibuprofen_S ...
  "%ORCA%" chir5__ibuprofen_S.inp > chir5__ibuprofen_S.out
  del /q chir5__ibuprofen_S.gbw chir5__ibuprofen_S.densities chir5__ibuprofen_S.densitiesinfo chir5__ibuprofen_S.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "cond23__PhAcH_ald.out" >nul 2>&1 && (echo cond23__PhAcH_ald already done) || (
  echo Running cond23__PhAcH_ald ...
  "%ORCA%" cond23__PhAcH_ald.inp > cond23__PhAcH_ald.out
  del /q cond23__PhAcH_ald.gbw cond23__PhAcH_ald.densities cond23__PhAcH_ald.densitiesinfo cond23__PhAcH_ald.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "cond23__chx_ald.out" >nul 2>&1 && (echo cond23__chx_ald already done) || (
  echo Running cond23__chx_ald ...
  "%ORCA%" cond23__chx_ald.inp > cond23__chx_ald.out
  del /q cond23__chx_ald.gbw cond23__chx_ald.densities cond23__chx_ald.densitiesinfo cond23__chx_ald.tmp* 2>nul
)
findstr /c:"ORCA TERMINATED NORMALLY" "lipid27__laurate.out" >nul 2>&1 && (echo lipid27__laurate already done) || (
  echo Running lipid27__laurate ...
  "%ORCA%" lipid27__laurate.inp > lipid27__laurate.out
  del /q lipid27__laurate.gbw lipid27__laurate.densities lipid27__laurate.densitiesinfo lipid27__laurate.tmp* 2>nul
)
echo.
echo All frequency checks have finished. Zip this whole folder and send it to Claude.
pause
