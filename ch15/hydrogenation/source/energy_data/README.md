# Energy records for Chapters 13–15

One JSON file per molecule or path, written by `../compute.py` (PySCF, B3LYP/6-31G* geometries and
frequencies, B3LYP/def2-TZVP single points), recomputed in full on 27 December 2026.

- Heats of hydrogenation and the HBr adducts (Chapter 15 figure, Chapter 14 dienes): read by `../export.py`.
- `da_ts.json`, `butadiene_scis.json`, `ethylene.json`, `butadiene_scan.json`: the Diels–Alder
  transition state (one imaginary frequency, 525i cm⁻¹), its two downhill paths, and the
  s-trans/s-cis scan; read by `ch14/diels-alder-ts/source/export.py`, which caches its frame
  single points in `da_ts_frames.json`.

The cyclohexane ring flip is not here: its records are in `ch13/ring-flip/source/records`.
Both exports reproduce the published figure data to within rounding.
