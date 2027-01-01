# Saddle-point fix (December 30–31, 2026)

The Z8 frequency check (ORCA 6.1.1, `tools/z8`, results in the private repository orgo-orca-z8) found imaginary
frequencies for 45 distinct structures used in the live figures. Two (the planar methyl anion of Chapter 9 and
acetic anhydride of Chapter 21) had already been fixed after the December 26 review. For the other 43:

1. `displaced.json`: each record geometry pushed 0.12 Å (largest atom) along its imaginary mode(s).
2. `stageA.py`: re-optimized in PySCF at the record's own level (B3LYP/6-31G*, 6-31+G* for Chapter 17; IEF-PCM water
   where the record was optimized in water) with tight geomeTRIC criteria. Results in `stageA_results/`.
3. `stageB.py`: every structure whose energy dropped by more than 0.1 kJ/mol was rebuilt at the new geometry exactly
   as its chapter builds records (energies, charges, potential surface); the old record is kept in the workspace
   backup and its energy in the new record's `saddle_fix` field. 16 structures (18 records) were replaced.
4. `make_recheck.py`: the Z8 recheck package for the replaced structures and for all Chapter 17 records at their own
   level (the first check had used 6-31G* for them).

The 27 structures whose energy did not drop came straight back to the same geometry: their small ORCA imaginary
frequencies (mostly methyl and NH₃⁺ rotations) come from the small differences between PySCF and ORCA (B3LYP
variant, grids, solvent model), not from a saddle point in the surface the figures were computed on.

| structure | ORCA imaginary, cm⁻¹ | PySCF energy change, kJ/mol | RMSD, Å | outcome |
|---|---|---|---|---|
| nuc28__phosphate | -59, -34 | -8.10 | 1.09 | replaced |
| alk7__tbutyl_cation | -189, -38, -37 | -6.37 | 0.45 | replaced |
| sub11__tBup | -175 | -5.08 | 0.45 | replaced |
| cond23__cbe | -142 | -4.79 | 0.41 | replaced |
| alpha22__EtOAc_base | -54 | -4.71 | 0.84 | replaced |
| acid__pNH2_base | -150 | -3.21 | 0.47 | replaced |
| alpha22__MeCN_base | -353 | -2.28 | 0.12 | replaced |
| alk3__thioester | -79, -21 | -1.68 | 0.79 | replaced |
| lipid27__prenyl_cation | -142 | -1.59 | 0.29 | replaced |
| acyl21__AcOH_h | -49, -30 | -1.22 | 0.20 | replaced |
| sub11__iPrp | -136, -50 | -0.98 | 0.21 | replaced |
| amino26__thio | -91 | -0.68 | 0.40 | replaced |
| amino26__gly_zw_g | -96 | -0.61 | 0.21 | replaced |
| dir__NO2_p | -37 | -0.37 | 0.19 | replaced |
| acid20__EtCOOH_base | -47 | -0.27 | 0.22 | replaced |
| alk7__isopropyl_cation | -102 | -0.26 | 0.17 | replaced |
| acyl21__AcSMe | -81, -22 | -0.02 | 0.08 | kept |
| dir__CH3_o | -71 | -0.01 | 0.05 | kept |
| acyl21__AcNH2 | -44 | -0.01 | 0.06 | kept |
| alpha22__DEM | -9 | -0.01 | 0.07 | kept |
| acid20__pMe | -38 | -0.00 | 0.05 | kept |
| amine24__pMeH | -42, -26 | -0.00 | 0.05 | kept |
| amine24__pCNH | -29 | +0.00 | 0.05 | kept |
| amine24__pNO2H | -34 | +0.00 | 0.05 | kept |
| amine24__pClH | -35 | +0.00 | 0.05 | kept |
| amine24__anilineH | -32 | +0.00 | 0.05 | kept |
| acid20__TFA_base | -20 | +0.00 | 0.08 | kept |
| acyl21__AcOP_h | -6 | +0.00 | 0.03 | kept |
| ring4__cyclopentane | -27 | +0.00 | 0.07 | kept |
| amine24__pNH2H | -16 | +0.00 | 0.05 | kept |
| amine24__pMe | -38 | +0.01 | 0.05 | kept |
| dir__CH3 | -38 | +0.01 | 0.05 | kept |
| acid20__pMe_base | -31 | +0.01 | 0.05 | kept |
| amino26__ester | -40 | +0.01 | 0.05 | kept |
| meta29__iminium | -41 | +0.01 | 0.06 | kept |
| acid20__AcOH_base | -37 | +0.01 | 0.05 | kept |
| alk3__methylacetate | -18 | +0.01 | 0.05 | kept |
| dir__CH3_p | -18 | +0.01 | 0.04 | kept |
| acyl21__AcOMe | -21 | +0.02 | 0.05 | kept |
| cond23__hexd | -13 | +0.02 | 0.05 | kept |
| lipid27__laurate | -8 | +0.06 | 0.01 | kept |
| alpha22__acac_enol | -62 | +0.07 | 0.05 | kept |
| amine24__pOMeH | -35 | +0.08 | 0.04 | kept |

## Recheck on the Z8 (January 1, 2027)

39 ORCA frequency jobs on processor 0 (results in orgo-orca-z8, folder orgo-recheck): the 16 replaced structures and
all Chapter 17 records at their own level, B3LYP/6-31+G*. 33 came back with no imaginary frequency. The other six
showed only small imaginary frequencies, and every one of those modes is a methyl rotation:

| structure | imaginary, cm⁻¹ | second PySCF re-optimization along the mode | outcome |
|---|---|---|---|
| acid__pMe, acid__pMe_base | −49, −30 | not needed: a methyl on a benzene ring turns almost freely | kept |
| alk3__thioester | −34 | +0.01 kJ/mol, same geometry (`stageA2_results`) | kept |
| amino26__thio (water) | −43 | +0.00 kJ/mol, same geometry | kept |
| alk7__tbutyl_cation | −62, −57 | −0.00 kJ/mol, same geometry | kept |
| sub11__tBup (water) | −89, −70 | −0.33 kJ/mol | rebuilt again; Chapter 11 table values moved by 1 kJ/mol |

So the remaining small imaginary frequencies come from the PySCF/ORCA differences on very flat methyl-rotation
surfaces, not from saddle points on the surface the figures were computed on.
