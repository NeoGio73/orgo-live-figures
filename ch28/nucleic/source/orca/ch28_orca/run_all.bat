@echo off
rem Chapter 28 calculations for orgo-live-figures. Double-click to run; each job is skipped once its .out says it finished.
set ORCA=F:\ORCA\orca.exe
cd /d "%~dp0"
findstr /c:"ORCA TERMINATED NORMALLY" "G.out" >nul 2>&1 && (echo G already done) || (
  echo Running G ...
  "%ORCA%" G.inp > G.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "C.out" >nul 2>&1 && (echo C already done) || (
  echo Running C ...
  "%ORCA%" C.inp > C.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "A.out" >nul 2>&1 && (echo A already done) || (
  echo Running A ...
  "%ORCA%" A.inp > A.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "T.out" >nul 2>&1 && (echo T already done) || (
  echo Running T ...
  "%ORCA%" T.inp > T.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "gc_pair.out" >nul 2>&1 && (echo gc_pair already done) || (
  echo Running gc_pair ...
  "%ORCA%" gc_pair.inp > gc_pair.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "at_pair.out" >nul 2>&1 && (echo at_pair already done) || (
  echo Running at_pair ...
  "%ORCA%" at_pair.inp > at_pair.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "tr_cat.out" >nul 2>&1 && (echo tr_cat already done) || (
  echo Running tr_cat ...
  "%ORCA%" tr_cat.inp > tr_cat.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "tr_oh.out" >nul 2>&1 && (echo tr_oh already done) || (
  echo Running tr_oh ...
  "%ORCA%" tr_oh.inp > tr_oh.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "dmt_cat.out" >nul 2>&1 && (echo dmt_cat already done) || (
  echo Running dmt_cat ...
  "%ORCA%" dmt_cat.inp > dmt_cat.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "dmt_oh.out" >nul 2>&1 && (echo dmt_oh already done) || (
  echo Running dmt_oh ...
  "%ORCA%" dmt_oh.inp > dmt_oh.out
)
echo.
echo All Chapter 28 jobs have finished. Zip this whole folder and send it to Claude.
pause
