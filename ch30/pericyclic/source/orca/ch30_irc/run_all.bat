@echo off
rem Chapter 30 IRC reruns for orgo-live-figures. Double-click to run; a job is skipped once its .out says it finished.
set ORCA=F:\ORCA\orca.exe
cd /d "%~dp0"
findstr /c:"ORCA TERMINATED NORMALLY" "claisen_irc.out" >nul 2>&1 && (echo claisen_irc already done) || (
  echo Running claisen_irc ...
  "%ORCA%" claisen_irc.inp > claisen_irc.out
)
findstr /c:"ORCA TERMINATED NORMALLY" "dmcb_conrot_irc.out" >nul 2>&1 && (echo dmcb_conrot_irc already done) || (
  echo Running dmcb_conrot_irc ...
  "%ORCA%" dmcb_conrot_irc.inp > dmcb_conrot_irc.out
)
echo.
echo Both Chapter 30 IRC reruns have finished. Zip this whole folder and send it to Claude.
pause
