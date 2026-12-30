# 14 Linear DLM flutter of a complete aircraft (DC-3, DLR LoadsKernel public model)

Capability validated: Nastran structure + DLM on the whole aircraft + PK flutter (`model flutter`, `mode pk`).
Reference level: **other code** (DLR LoadsKernel run on this computer; MSC Nastran SOL145 and LoadsKernel from a paper). No experiment is public for this aircraft.

| quantity | FLAAP | LoadsKernel (own run) | % | LoadsKernel notebook | Nastran SOL145 (paper) | LoadsKernel (paper) |
|---|---|---|---|---|---|---|
| first flutter speed [m/s] | 209.43 | 204.27 | **+2.5** | 205 (+2.2 %) | 203 (+3.2 %) | 195 (+7.4 %) |
| its frequency [Hz] | 9.153 | 9.254 | **-1.1** | - | - | - |
| second flutter speed [m/s] | 258.80 | 249.98 | **+3.5** | - | - | - |
| its frequency [Hz] | 21.59 | 22.54 | **-4.2** | - | - | - |

## How to run
```
python FLAAP_main.py --config validation/14_flutter_subsonic_dc3_fullaircraft/input/config_dc3_flutter_pk.txt     # ~4 min
```

## Model
- Structure: Nastran SOL103 M3 deck (MGG/KGG equal to the public HDF5 matrices, rel. 1e-16): `../input_reselection_2026-12-11/derived/DC3_M3_structure.bdf`.
- Aero: `input/dc3_aero.bdf`, assembled by `input/build_aero.py` from the public CAERO1 / AESURF / AELIST files, one SPLINE1 per panel.
- DLM Mach 0.5, k up to 3, 21 elastic modes, 2 % modal damping, as in the public job `jcl_dc3_flutter.py`.
- LoadsKernel run: the public job with only the speed list refined from 20 to 57 values (`input/jcl_dc3_flutter_pk57.py`), LoadsKernel 2026.1.1, PanelAero 2025.8; V-g and V-f of the two flutter branches in `input/ref_flutter_loadskernel_pk57.csv` (written by `input/export_flutter.py`).

## What differs and why
| item | gap | cause | status |
|---|---|---|---|
| frequency, earlier figure -7.4 % | gone | the 9.88 Hz read from the notebook plot is the natural frequency of the mode at low speed (LoadsKernel 9.86 Hz at 20 m/s), not the flutter frequency. At flutter LoadsKernel gives 9.254 Hz | **confirmed** by the LoadsKernel run |
| second flutter was missing in FLAAP | fixed | below 60 m/s the reduced frequency of this mode (25 Hz) is above the table (k = 3); the PK iteration failed there and the branch stayed lost at all higher speeds. The solver now keeps the last good root and finds the branch again where it enters the table (`tests/test_pk_recover.py`). Check: tables up to k = 16, or speeds from 90 m/s, gave the same 258.8 m/s before the fix | **confirmed, fixed** |
| speeds +2.5 / +3.5 % | - | structure-to-panel coupling: surface spline per panel in FLAAP, nearest neighbour in LoadsKernel. Not tested here | candidate |
| LoadsKernel paper 195 m/s | +7.4 % | the paper's own value is 4.5 % below the value the public job gives today; the paper set-up is not published in detail | reference spread |

PK convergence: the run reports `flutter_pk_converged false` (88 PK roots did not converge, `output/run_dc3_flutter_pk/flutter_pk.txt`). They are in branches 18-21 (9 / 12 / 28 / 32 roots) and a few single points of branches 9-17. Both flutter points are Newton-converged (`flutter_pk_boundary.converged true`, residual 4e-16). Branch 21 (the second flutter) converges only from 180 m/s (k = 1.47, inside the table); why the iteration fails below that, where k is also inside the table above about 80 m/s, is not known. Branch 20 changes the sign of g between 55 and 65 m/s across non-converged roots at k = 5.7-7.3, beyond the GAF table (k = 3, extrapolated): not reported as flutter, not checked with a longer table.

Sensitivity: without modal damping FLAAP gives 181 m/s; 15 elastic modes give 256 m/s.
Not a matched point: the aerodynamics is Mach 0.5 (as in the reference) while 209 m/s is Mach 0.615.
License of the model: BSD-3 (DLR LoadsKernel).
