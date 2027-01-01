Frequency checks for orgo-live-figures (Dec 26, 2026)

1. Right-click the zip, Extract All, and open the freqcheck_orca folder (no spaces in the folder path).
2. Double-click run_all.bat. It runs 371 small frequency jobs in turn with F:\ORCA\orca.exe on 8 cores,
   smallest molecules first. You can stop it at any time (close the window) and double-click it again later:
   finished jobs are skipped.
3. When it says all have finished, zip the whole folder and attach it in the chat. A partly finished folder is
   useful too.

Each job computes the vibrational frequencies of one structure already used in a live figure, at the same
B3LYP/6-31G* level it was optimized with, to confirm it is a true minimum and not a saddle point.
