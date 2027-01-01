@echo off
rem Chapter 25 calculations for orgo-live-figures. Double-click to run; each job is skipped once its .out says it finished.
set ORCA=F:\ORCA\orca.exe
cd /d "%~dp0"
findstr /c:"ORCA TERMINATED NORMALLY" "THPOMe_ax.out" >nul 2>&1 && (echo THPOMe_ax already done) || (
  echo Running THPOMe_ax ...
  "%ORCA%" THPOMe_ax.inp > THPOMe_ax.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "THPOMe_eq.out" >nul 2>&1 && (echo THPOMe_eq already done) || (
  echo Running THPOMe_eq ...
  "%ORCA%" THPOMe_eq.inp > THPOMe_eq.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "cyOMe_ax.out" >nul 2>&1 && (echo cyOMe_ax already done) || (
  echo Running cyOMe_ax ...
  "%ORCA%" cyOMe_ax.inp > cyOMe_ax.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "cyOMe_eq.out" >nul 2>&1 && (echo cyOMe_eq already done) || (
  echo Running cyOMe_eq ...
  "%ORCA%" cyOMe_eq.inp > cyOMe_eq.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "aGlc.out" >nul 2>&1 && (echo aGlc already done) || (
  echo Running aGlc ...
  "%ORCA%" aGlc.inp > aGlc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "bGlc.out" >nul 2>&1 && (echo bGlc already done) || (
  echo Running bGlc ...
  "%ORCA%" bGlc.inp > bGlc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "bGlc1C4.out" >nul 2>&1 && (echo bGlc1C4 already done) || (
  echo Running bGlc1C4 ...
  "%ORCA%" bGlc1C4.inp > bGlc1C4.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "bMan.out" >nul 2>&1 && (echo bMan already done) || (
  echo Running bMan ...
  "%ORCA%" bMan.inp > bMan.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "bGal.out" >nul 2>&1 && (echo bGal already done) || (
  echo Running bGal ...
  "%ORCA%" bGal.inp > bGal.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "bFruP.out" >nul 2>&1 && (echo bFruP already done) || (
  echo Running bFruP ...
  "%ORCA%" bFruP.inp > bFruP.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "bFruF.out" >nul 2>&1 && (echo bFruF already done) || (
  echo Running bFruF ...
  "%ORCA%" bFruF.inp > bFruF.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "lactose.out" >nul 2>&1 && (echo lactose already done) || (
  echo Running lactose ...
  "%ORCA%" lactose.inp > lactose.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "maltose.out" >nul 2>&1 && (echo maltose already done) || (
  echo Running maltose ...
  "%ORCA%" maltose.inp > maltose.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "cellobiose.out" >nul 2>&1 && (echo cellobiose already done) || (
  echo Running cellobiose ...
  "%ORCA%" cellobiose.inp > cellobiose.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "sucrose.out" >nul 2>&1 && (echo sucrose already done) || (
  echo Running sucrose ...
  "%ORCA%" sucrose.inp > sucrose.out
)
echo.
echo All Chapter 25 jobs have finished. Zip this whole folder and send it to Claude.
pause
