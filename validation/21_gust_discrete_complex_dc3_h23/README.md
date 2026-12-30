# 21 Discrete 1-cos gust loads of a complete flexible aircraft (DC-3, H = 23 m)

Capability validated: discrete gust response of a free flexible aircraft with unsteady DLM aerodynamics and the section loads at 32 stations (`model gust`, `mode discrete`, `gust_method direct`, `monitor_points auto`).
Test case: DLR LoadsKernel public DC-3 model, mass M3, 70 m/s, sea level, CS-25 gust H = 23 m (12.1 m/s).
Reference level: **other code**, LoadsKernel 2026.1.1 run on this computer with the public job (`input/jcl_dc3_gust_H23.py`); numbers, no reading of pictures. No experiment is public for this aircraft.

## How to run
```
python FLAAP_main.py --config validation/21_gust_discrete_complex_dc3_h23/input/config_dc3_trim_level.txt    # 1 g loads (~1 min)
python FLAAP_main.py --config validation/21_gust_discrete_complex_dc3_h23/input/config_dc3_gust_H23.txt      # gust (~6 min)
python validation/21_gust_discrete_complex_dc3_h23/input/compare_dc3_gust_lk.py                             # -> output/comparison_dc3_gust_loadskernel.txt
```
FLAAP's gust output is the increment; the level-flight loads of the first run are added.

## Result (right wing; reference = LoadsKernel with 8 aerodynamic lag poles)
| quantity | difference |
|---|---|
| root bending moment, peak of the total | **+0.13 %** |
| root bending moment, peak of the gust increment | -1.0 % |
| root bending moment, minimum after the gust | 0.14 % of the peak-to-peak |
| root bending moment, RMS of the difference over 2 s | 0.58 % of the peak-to-peak |
| bending at stations WR01...WR27, peak of the total | mean +0.6 %, -1.1 ... +2.1 % |
| shear at WR01...WR27, peak of the total | mean +0.1 %, -5.0 ... +8.8 % |
| torsion at WR01...WR27, peak of the increment | mean +3 %, -7 ... +17 % |
Against LoadsKernel's default (4 poles): root peak -1.83 %, RMS 1.6 %, minimum +3.9 % of the peak-to-peak.

## What differs and why
| item | gap | cause | status |
|---|---|---|---|
| minimum after the gust, earlier figure +111 % | gone | **the reference itself**: LoadsKernel's minimum of the root bending moment depends on its lag poles: 37.0 (4 poles, its default and the published figure), 60.4 (8 poles), 70.8 (its frequency-domain solution), 96.4 kN m (linear equations of motion); FLAAP 65.7 | **confirmed** by four LoadsKernel runs |
| "growing root" warning of the old run | gone | rational-function fit on the coarse k list of the job (0.18 1/s); with k steps of 0.1 the root is 0.007 1/s | **confirmed** |
| `gust_x0 0` | - | LoadsKernel starts the gust at x = 0 at t = 0 (its source: s0 = T1 V with T1 = 0). It is the reference's definition, not a fitted value | **confirmed** |
| total torsion outboard +14 ... +107 % | small numbers | the total torsion there is the difference of the 1 g part and the gust part; as a share of the peak-to-peak the RMS difference is 2 ... 10 % | explained by the size of the value |
| shear at WR01 +8.8 %, WR05 -5.0 % (alternating) | - | the nearest-neighbour spline of LoadsKernel moves the load of a panel to one grid, a surface spline spreads it. In case 31 the change of that option alone moves LoadsKernel's own shear by 5 % rms | candidate |

`config_dc3_gust_H23_rfa.txt` is the same case in the time domain (Roger fit, k list of the job): root RMS 2.3 % instead of 0.58 %. The frequency-domain solution (`gust_method direct`) is the recommended one for a long aircraft and a short gust.

## Files
`ref_gust_H23_loadskernel_*.csv`: LoadsKernel histories of all stations (4 poles, 8 poles, frequency domain, linear EOM); `jcl_g_*.py`, `export_gust.py`, `launch_job.py`, `patch_labels.py`, `loadskernel_freeze.txt`: how they were made (two label strings of LoadsKernel had to be patched for the installed Python, no numerics).
`reference_*_digitised.csv`, `digitise/`, `compare_dc3_gust.py`: the earlier comparison with the published picture, superseded.
