# 23 Continuous turbulence loads of a complete flexible aircraft (DC-3)

Capability validated: von Karman turbulence loads in the frequency domain, design value A-bar x U_sigma at 32 stations (`model gust`, `mode continuous`, `turbulence_method direct`).
Test case: the aircraft and flight condition of case 21. L = 762 m, U_sigma = 27.43 m/s x F_g (0.91648) = 25.14 m/s (CS-25.341(b)).
Reference level: **other code**, LoadsKernel 2026.1.1 `limit_turbulence`, run on this computer (`input/ref_turbulence_loadskernel.csv`). No published result was found for a complete aircraft with public inputs.

## How to run
```
python FLAAP_main.py --config validation/23_gust_continuous_complex_dc3/input/config_dc3_turbulence.txt     # ~10 min
python validation/23_gust_continuous_complex_dc3/input/compare_turbulence.py                              # -> output/comparison_turbulence.txt
```

## Result (right wing, stations WR01...WR27)
| load | root WR01: FLAAP | LoadsKernel | % | mean over stations % | rms % |
|---|---|---|---|---|---|
| bending Mx [N m] | 327 840 | 327 810 | **+0.01** | -0.07 | 0.5 |
| shear Fz [N] | 40 490 | 37 190 | +8.9 | -0.6 | 3.6 |
| torsion My [N m] | 44 865 | 46 331 | -3.2 | -0.2 | 1.8 |
The outermost station WR31 carries 0.03 % of the root bending moment and differs by 41 to 48 %; WR29 is within 3 %.

## What differs and why
| item | gap | cause | status |
|---|---|---|---|
| torsion +109 %, bending rms 6.5 % with the rational-function method (`config_dc3_turbulence_rfa.txt`) | gone | the lifting surfaces extend over 14 m; between two k of the coarse list the gust phase turns by up to 8 rad over that length, and the fit is good at the listed k only. **FLAAP changed**: the loads are now taken from the tabulated aerodynamics, `turbulence_method auto` selects that method when the fit is poor between the listed k, and a warning tells when the k steps are too large | **confirmed, fixed** |
| torsion +20 %, root shear +39 % with k only up to 3 | gone | the turbulence excites the structure up to k = 8; the table now reaches 8 in steps of 0.1 (and station loads no longer use the fit) | **confirmed** (the two changes were made together) |
| root shear +8.9 %, alternating -5 ... +4 % at the next stations | - | LoadsKernel's nearest-neighbour spline; its own left and right roots differ by 18 % (44.0 and 37.2 kN) on a symmetric aircraft. FLAAP against their mean: -0.3 % | candidate, supported by the left / right difference |
| WR31 | 41 to 48 % | very small load at the wing tip (0.03 % of the root bending moment); which single grid the tip panels are attached to decides it | candidate |
