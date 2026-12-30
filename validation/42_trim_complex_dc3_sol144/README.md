# 42 static aeroelastic trim - full aircraft (DC-3, DLR LoadsKernel public model)

| nz | FLAAP flexible alpha | Nastran SOL144 flexible | LoadsKernel flexible | FLAAP - SOL144 |
|---|---|---|---|---|
| 1.0 | 1.625 deg | 1.639 deg | 1.614 deg | -0.014 deg |
| -1.0 | -8.849 deg | -8.845 deg | -8.823 deg | -0.004 deg |
| 2.5 | 9.481 deg | 9.502 deg | 9.517 deg | -0.021 deg |

- Reference values: `input/reference_msc_nastran_sol144_loadskernel_dc3.txt` (read from the tutorial figure; Carvalho 2024 thesis Table 5.1.1 is cited with the same numbers).
- Aero deck: `input/dc3_aero_trim.bdf` = public CAERO1/AESURF/AELIST + SPLINE1 + AESTAT/TRIM (TAS 70 m/s, M 0.2057, q 3001.25 Pa) + DMI W2GJ (jig camber/twist). AELINK was removed (FLAAP refuses a linked control as a trim variable); the two elevators then give a minimum-deflection solution (equal deflections).
- Without the W2GJ camber/twist alpha comes out 5.24 deg: the camber is essential.
- No rigid column: FLAAP static trim needs at least one elastic mode.

## Note (2026-12-16)
Cases 31 and 21 reuse this deck with the 32 monitoring stations and AELINK cards added (`31_maneuver_complex_dc3/input/dc3_aero_loads.bdf`) and the AIC Mach of the JCL (0.27). With mach 0.27 the elevator of the level trim is 0.2477 deg vs 0.2370 (SOL144, +4.5 %); the 0.2057 runs here give 0.3092 (+30.5 %), see the "왜 안 맞는가" table of 31.
