@echo off
cd /d "%~dp0"
echo Running ORCA on beta-carotene. Leave this window open until it says Done.
"F:\ORCA\orca.exe" carotene_td.inp > carotene_td.out
echo Done. Send carotene_td.out back to Claude.
pause
