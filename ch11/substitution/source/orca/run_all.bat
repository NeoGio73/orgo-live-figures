@echo off
rem Chapter 11 calculations for orgo-live-figures. Double-click to run; each job is skipped once its .out file says it finished.
set ORCA=F:\ORCA\orca.exe
cd /d "%~dp0"
findstr /c:"ORCA TERMINATED NORMALLY" "sn2\Cl_anion.out" >nul 2>&1 && (echo Cl_anion already done) || (
  echo Running Cl_anion ...
  pushd sn2
  "%ORCA%" Cl_anion.inp > Cl_anion.out
  popd
)
findstr /c:"ORCA TERMINATED NORMALLY" "sn2\MeCl.out" >nul 2>&1 && (echo MeCl already done) || (
  echo Running MeCl ...
  pushd sn2
  "%ORCA%" MeCl.inp > MeCl.out
  popd
)
findstr /c:"ORCA TERMINATED NORMALLY" "sn2\EtCl.out" >nul 2>&1 && (echo EtCl already done) || (
  echo Running EtCl ...
  pushd sn2
  "%ORCA%" EtCl.inp > EtCl.out
  popd
)
findstr /c:"ORCA TERMINATED NORMALLY" "sn2\iPrCl.out" >nul 2>&1 && (echo iPrCl already done) || (
  echo Running iPrCl ...
  pushd sn2
  "%ORCA%" iPrCl.inp > iPrCl.out
  popd
)
findstr /c:"ORCA TERMINATED NORMALLY" "sn2\tBuCl.out" >nul 2>&1 && (echo tBuCl already done) || (
  echo Running tBuCl ...
  pushd sn2
  "%ORCA%" tBuCl.inp > tBuCl.out
  popd
)
findstr /c:"ORCA TERMINATED NORMALLY" "sn2\neoCl.out" >nul 2>&1 && (echo neoCl already done) || (
  echo Running neoCl ...
  pushd sn2
  "%ORCA%" neoCl.inp > neoCl.out
  popd
)
findstr /c:"ORCA TERMINATED NORMALLY" "sn2\me_ts.out" >nul 2>&1 && (echo me_ts already done) || (
  echo Running me_ts ...
  pushd sn2
  "%ORCA%" me_ts.inp > me_ts.out
  popd
)
findstr /c:"ORCA TERMINATED NORMALLY" "sn2\et_ts.out" >nul 2>&1 && (echo et_ts already done) || (
  echo Running et_ts ...
  pushd sn2
  "%ORCA%" et_ts.inp > et_ts.out
  popd
)
findstr /c:"ORCA TERMINATED NORMALLY" "sn2\ipr_ts.out" >nul 2>&1 && (echo ipr_ts already done) || (
  echo Running ipr_ts ...
  pushd sn2
  "%ORCA%" ipr_ts.inp > ipr_ts.out
  popd
)
findstr /c:"ORCA TERMINATED NORMALLY" "sn2\tbu_ts.out" >nul 2>&1 && (echo tbu_ts already done) || (
  echo Running tbu_ts ...
  pushd sn2
  "%ORCA%" tbu_ts.inp > tbu_ts.out
  popd
)
findstr /c:"ORCA TERMINATED NORMALLY" "sn2\neo_ts.out" >nul 2>&1 && (echo neo_ts already done) || (
  echo Running neo_ts ...
  pushd sn2
  "%ORCA%" neo_ts.inp > neo_ts.out
  popd
)
findstr /c:"ORCA TERMINATED NORMALLY" "chairs\chlorocyclohexane_Clax.out" >nul 2>&1 && (echo chlorocyclohexane_Clax already done) || (
  echo Running chlorocyclohexane_Clax ...
  pushd chairs
  "%ORCA%" chlorocyclohexane_Clax.inp > chlorocyclohexane_Clax.out
  popd
)
findstr /c:"ORCA TERMINATED NORMALLY" "chairs\chlorocyclohexane_Cleq.out" >nul 2>&1 && (echo chlorocyclohexane_Cleq already done) || (
  echo Running chlorocyclohexane_Cleq ...
  pushd chairs
  "%ORCA%" chlorocyclohexane_Cleq.inp > chlorocyclohexane_Cleq.out
  popd
)
findstr /c:"ORCA TERMINATED NORMALLY" "chairs\menthyl_Cleq.out" >nul 2>&1 && (echo menthyl_Cleq already done) || (
  echo Running menthyl_Cleq ...
  pushd chairs
  "%ORCA%" menthyl_Cleq.inp > menthyl_Cleq.out
  popd
)
findstr /c:"ORCA TERMINATED NORMALLY" "chairs\menthyl_Clax.out" >nul 2>&1 && (echo menthyl_Clax already done) || (
  echo Running menthyl_Clax ...
  pushd chairs
  "%ORCA%" menthyl_Clax.inp > menthyl_Clax.out
  popd
)
findstr /c:"ORCA TERMINATED NORMALLY" "chairs\neomenthyl_Clax.out" >nul 2>&1 && (echo neomenthyl_Clax already done) || (
  echo Running neomenthyl_Clax ...
  pushd chairs
  "%ORCA%" neomenthyl_Clax.inp > neomenthyl_Clax.out
  popd
)
findstr /c:"ORCA TERMINATED NORMALLY" "chairs\neomenthyl_Cleq.out" >nul 2>&1 && (echo neomenthyl_Cleq already done) || (
  echo Running neomenthyl_Cleq ...
  pushd chairs
  "%ORCA%" neomenthyl_Cleq.inp > neomenthyl_Cleq.out
  popd
)
echo.
echo All Chapter 11 jobs have finished. Zip the sn2 and chairs folders and attach the zip in the chat.
pause
