@echo off
rem Chapter 30 calculations for orgo-live-figures. Double-click to run; each job is skipped once its .out says it finished.
set ORCA=F:\ORCA\orca.exe
cd /d "%~dp0"
findstr /c:"ORCA TERMINATED NORMALLY" "hexadiene.out" >nul 2>&1 && (echo hexadiene already done) || (
  echo Running hexadiene ...
  "%ORCA%" hexadiene.inp > hexadiene.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "cyclobutene.out" >nul 2>&1 && (echo cyclobutene already done) || (
  echo Running cyclobutene ...
  "%ORCA%" cyclobutene.inp > cyclobutene.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "butadiene.out" >nul 2>&1 && (echo butadiene already done) || (
  echo Running butadiene ...
  "%ORCA%" butadiene.inp > butadiene.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "dmcb.out" >nul 2>&1 && (echo dmcb already done) || (
  echo Running dmcb ...
  "%ORCA%" dmcb.inp > dmcb.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "ez_hexadiene.out" >nul 2>&1 && (echo ez_hexadiene already done) || (
  echo Running ez_hexadiene ...
  "%ORCA%" ez_hexadiene.inp > ez_hexadiene.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "ave.out" >nul 2>&1 && (echo ave already done) || (
  echo Running ave ...
  "%ORCA%" ave.inp > ave.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "pentenal.out" >nul 2>&1 && (echo pentenal already done) || (
  echo Running pentenal ...
  "%ORCA%" pentenal.inp > pentenal.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "cb_conrot.out" >nul 2>&1 && (echo cb_conrot already done) || (
  echo Running cb_conrot ...
  "%ORCA%" cb_conrot.inp > cb_conrot.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "dmcb_conrot.out" >nul 2>&1 && (echo dmcb_conrot already done) || (
  echo Running dmcb_conrot ...
  "%ORCA%" dmcb_conrot.inp > dmcb_conrot.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "cope_chair.out" >nul 2>&1 && (echo cope_chair already done) || (
  echo Running cope_chair ...
  "%ORCA%" cope_chair.inp > cope_chair.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "cope_boat.out" >nul 2>&1 && (echo cope_boat already done) || (
  echo Running cope_boat ...
  "%ORCA%" cope_boat.inp > cope_boat.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "claisen.out" >nul 2>&1 && (echo claisen already done) || (
  echo Running claisen ...
  "%ORCA%" claisen.inp > claisen.out
)
echo.
echo All Chapter 30 jobs have finished. Zip this whole folder and send it to Claude.
pause
