# 31 Trimmed maneuver loads of a complete aircraft (DC-3: level, push-down, pull-up, roll)

Capability validated: static aeroelastic trim of a free flexible aircraft and the net section loads (air + inertia) at 32 stations (`model trim`, `mode static`, `monitor_points auto`).
Test case: DLR LoadsKernel public DC-3 model, mass M3 (11 884 kg), 70 m/s, sea level; nz 1, -1, 2.5 and roll rate +/-0.349 rad/s.
Reference level: **other code**. Loads: LoadsKernel 2026.1.1 run on this computer with the public job (numbers for all stations). Trim angles: tables 5.1.1-5.1.5 of Carvalho 2024 (DLR-IB-AE-GO-2024-103; LoadsKernel and MSC Nastran SOL144).

## How to run
```
python FLAAP_main.py --config validation/31_maneuver_complex_dc3/input/config_dc3_pullup.txt     # ~1 min; also _level, _pushdown, _roll_right, _roll_left
python validation/31_maneuver_complex_dc3/input/compare_dc3_maneuver_lk.py                       # -> output/comparison_dc3_maneuver_loadskernel.txt
python validation/31_maneuver_complex_dc3/input/compare_dc3_maneuver.py                          # trim table
```

## Loads at the wing root (mean of left and right)
| case | Mx FLAAP [N m] | LoadsKernel | % | Fz % | My % | Mx, all stations, rms % of the root |
|---|---|---|---|---|---|---|
| level, nz 1 | 269 340 | 268 200 | **+0.43** | +0.34 | -1.1 | 0.16 |
| push-down, nz -1 | -249 880 | -249 900 | **-0.01** | -0.08 | -8.6 | 0.12 |
| pull-up, nz 2.5 | 658 760 | 655 200 | **+0.54** | +0.25 | -1.4 | 0.23 |
| roll right | 269 340 | 267 840 | **+0.56** | +0.53 | -1.1 | 0.21 |
| roll left | 269 340 | 267 850 | **+0.56** | +0.53 | -1.1 | 0.21 |

## Trim angles
| case | quantity | FLAAP | LoadsKernel | % | Nastran SOL144 | % |
|---|---|---|---|---|---|---|
| level | alpha [deg] | 1.566 | 1.614 | -3.0 | 1.639 | -4.4 |
| level | elevator [deg] | 0.248 | 0.241 | +2.8 | 0.237 | +4.5 |
| push-down | alpha | -8.789 | -8.823 | -0.4 | -8.845 | -0.6 |
| push-down | elevator | -7.699 | -7.687 | +0.2 | -7.691 | +0.1 |
| pull-up | alpha | 9.333 | 9.517 | -1.9 | 9.502 | -1.8 |
| pull-up | elevator | 6.208 | 6.209 | 0.0 | 6.183 | +0.4 |
Wing-tip deflection is within 0.5 % of SOL144; LoadsKernel and SOL144 differ from each other by 6.7 % in level flight.

## What differs and why
| item | gap | cause | status |
|---|---|---|---|
| shear at single stations, rms 2.4-2.7 %, up to 8 % at the root | - | LoadsKernel's nearest-neighbour spline: its left and right roots differ on a symmetric aircraft. Changing only that option to its RBF spline moves LoadsKernel's own shear by 4.8 % rms and its root bending moment by up to 9.3 %, more than any difference to FLAAP | **confirmed** by a second LoadsKernel run |
| torsion in the push-down -8.6 % | 870 N m | small value (a fifth of the level-flight torsion); the same absolute difference is 1-2 % in the other cases | explained by the size of the value |
| level alpha -3.0 / -4.4 % | 0.05-0.07 deg | DLM at k = 0 in FLAAP, VLM in the references; splines. Not tested | candidate |
| elevator in level flight, earlier figure +30 % | gone | first set-up used Mach 0.2057 for the aerodynamics; the public job uses 0.27 | **confirmed** |

## Model
DLM at k = 0 on the 16 CAERO1 of the model, Mach 0.27; jig twist and camber by the W2GJ DMI of the deck; 21 modes (71 modes change alpha by 0.1 %); two AELINK cards tie the elevators and the ailerons. In the roll cases FLAAP uses beta = 0, LoadsKernel trims a bank angle; the effect on the wing bending is below 0.6 %.
`input/ref_maneuver_loadskernel*.csv`: all six components at all stations (nearest-neighbour and RBF spline); `export_man.py`, `launch_job.py`, `patch_labels.py`, `loadskernel_freeze.txt`: how they were made. `ref_*_digitised.csv`, `digitise/`: the earlier comparison with the published pictures, superseded.
