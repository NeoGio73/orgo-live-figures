orgo-live-figures checks for the Z8 (December 30, 2026)

What this is
  Two sets of ORCA 6.1.1 calculations for John Picione's open organic chemistry companion (orgo-live-figures):
  1. Chapter 30 IRC reruns (2 jobs). The first run's reaction paths for the Claisen rearrangement and the
     dimethylcyclobutene ring opening stopped at their 80-step limit on Omen. These restart from the same
     transition states (claisen.xyz/.hess, dmcb_conrot.xyz/.hess) with up to 500 steps per direction, then optimize
     both ends and compute their frequencies. B3LYP-D3(BJ)/6-31G*, RIJCOSX, gas phase.
  2. Frequency checks (371 small jobs). Each computes the vibrational frequencies of one structure already used in
     a live figure, at the B3LYP/6-31G* level it was optimized with (CPCM water where it was optimized in water),
     to confirm it is a true minimum and not a saddle point. Largest molecule: 37 atoms.

Files
  orgo.py         the runner (status, test, run, stop); see the top of the file
  settings.txt    the ORCA path and the fixed rules
  inputs/         the ORCA inputs (irc/, freq/ with manifest.json, test/)
  work/           created by orgo.py: one folder per job, with its output
  results/        temperatures.csv, jobs.csv, quick-test.txt, summary.csv, orgo-z8-results.zip
  CHANGES.txt     any keyword spelling fix made on the Z8

Rules built into orgo.py
  * Every ORCA job is pinned (taskset) to cores of processor 1 only, one hardware thread per core.
    The two IRC jobs get IRC_CORES cores each; the frequency checks run one core each on the rest.
  * %maxcore is set to 2500 in every input. orgo.py never touches the power limit or the fans.
  * Processor temperatures are logged to results/temperatures.csv every 30 s. At 95 C every job of this project
    is ended and results/STOPPED_HOT.txt is written; orgo.py then refuses to start again until John decides.
  * orgo.py refuses to start while any other ORCA run (such as comet's) is running on the machine.
  * Nothing is deleted. Finished jobs are skipped when the runner is started again; an unfinished job's old output
    is kept as .out.attemptN and the job starts over.

Quick test (python3 orgo.py test)
  Four jobs: a single point at the Claisen transition state on IRC_CORES cores, which must reproduce the Omen
  energy (-270.308189082 Eh) to within 2e-5 Eh, and three one-core frequency checks (methanol, chloromethane in
  water, cyclohexane) used to time the full run. results/quick-test.txt has the table, the highest temperature and
  a rough time prediction.

When the full run is finished
  results/orgo-z8-results.zip holds every output, structure and log. John attaches it in the Claude chat for the
  orgo-live-figures project.
