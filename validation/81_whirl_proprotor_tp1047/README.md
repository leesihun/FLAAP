# Proprotor whirl flutter with flapping blades (whirl route, mode forward, `rotor_flap hinged`)

**Reference level: experiment.** NASA TP-1047, Kvaternik & Kohn (1977), Langley TDT: a 3-blade windmilling proprotor model
(R 0.744 / 0.805 m, offset flapping hinges e/R 0.05 and 0.13, pitch-flap coupling delta3 6.75 ... 30 deg) on a pylon with
pitch and yaw springs. Table II lists **76 measured whirl-flutter points** (50 forward, 26 backward whirl). Table III lists
two published linear theories at the same points (ref. 15: gimballed rotor with an equivalent hub spring; ref. 1:
hinged blades). They are a secondary reference ("other code"); the test is the primary one.

Source: `validation/research/run_2026-12-16/dl/tp1047/tp1047.pdf` (NTRS copy), SHA-256
`e75001eb10e4c0a7b49c8c1e0c59458bf754db59d85bdd0997ce9e3f9e6043fd`. Table I = PDF p.37, Table II = p.38-40,
Table III = p.41-44 (printed page = PDF page - 2). Every number in `input/reference_tp1047.txt` was read off the page
images; the transcription script is `validation/research/run_2026-12-16/vtol_whirl/transcribe_tp1047.py`.

## What is compared

| Quantity | Test | FLAAP |
|---|---|---|
| Flutter inflow ratio V_F/(Omega R) | Table II | first speed at which a root of the test's whirl sense becomes unstable (`same`), or of any sense (`onset`) |
| Flutter frequency w_F/Omega | Table II | frequency of that root |
| Whirl direction | Table II (visual + traces) | sign of the whirl index of the unstable root |
| Same quantities, published theories | Table III | (secondary reference) |

The windmilling test is reproduced as in the test: rotor speed n fixed, tunnel speed increased, collective re-trimmed to
zero shaft torque at every speed (`rotor_torque 0`).

## Files

- `input/config_tp1047_run40_p26_forward.txt` - run 40 point 26 (forward whirl, e/R 0.05, delta3 20 deg). Opens in Studio.
- `input/config_tp1047_run43_p5_backward.txt` - run 43 point 5 (backward whirl, unsymmetric pylon).
- `input/config_tp1047_run53_p9_eR013.txt` - run 53 point 9 (e/R 0.13, backward whirl).
- `input/reference_tp1047.txt` - Table I, the theory inputs, all 76 Table II points and 170 Table III theory values.
- `input/run_tp1047.py` - runs all 76 points through the route's model builder (`whirl_routes.build_model`) and
  `flaap.whirl.whirl_sweep`; writes `output/tp1047_comparison_<tag>.txt` (per-point table, statistics) and
  `output/tp1047_vf_<tag>.png`. About 1 min with `--jobs 4`.
- `output/` - the `tp` run (the result below), the one-at-a-time runs (`sens_*`) and the aerodynamic-option runs (`aero_*`).

```
python -X utf8 FLAAP_main.py --config validation/81_whirl_proprotor_tp1047/input/config_tp1047_run40_p26_forward.txt
python -X utf8 validation/81_whirl_proprotor_tp1047/input/run_tp1047.py --jobs 4      # all 76 points, variant tp
python -X utf8 validation/81_whirl_proprotor_tp1047/input/run_tp1047.py --variant lag --tag lag
python -X utf8 validation/81_whirl_proprotor_tp1047/input/run_tp1047.py --tag sens_d3_p10 --set rotor_delta3_deg=*1.1
```

The three shipped configs sweep 0.2 ... 1.8 Omega R and give (route `summary.flutter_whirl`):

| Config | Test V_F/OmegaR, w_F/Omega | FLAAP | Error V_F, w_F |
|---|---|---|---|
| run 40 pt 26 (forward) | 0.78, 0.42 | 0.737, 0.449 (45.79 m/s, 5.98 Hz) | -5.6 %, +7.0 % |
| run 43 pt 5 (backward) | 1.12, 0.24 | 1.076, 0.291 (40.26 m/s, 2.33 Hz) | -3.9 %, +21.3 % |
| run 53 pt 9 (e/R 0.13, backward) | 0.73, 0.16 | 0.671, 0.184 (37.00 m/s, 2.00 Hz) | -8.1 %, +14.7 % |

The route warns "advance ratio above 0.5" for these points: the revolution-averaged quasi-steady loads are then only
indicative; the report's own theories make the same assumption.

## Results, all 76 points (error = (FLAAP - test) / test)

FLAAP variant `tp` (the inputs of the report's theory, see Assumptions), FLAAP unmodified except for the flapping model:

| Quantity | Mean | Mean abs | RMS | Range |
|---|---|---|---|---|
| V_F/OmegaR, FLAAP (same whirl sense as the test) | -1.4 % | 9.5 % | 11.4 % | -27.4 ... +27.4 % |
| V_F/OmegaR, FLAAP (first instability of any sense) | -1.6 % | 9.6 % | 11.5 % | -27.4 ... +27.4 % |
| V_F/OmegaR, theory ref. 15 (Table III) | -1.3 % | 10.8 % | 13.3 % | -29.6 ... +27.9 % |
| V_F/OmegaR, theory ref. 1 (Table III) | -2.4 % | 9.8 % | 12.1 % | -29.6 ... +25.0 % |
| w_F/Omega, FLAAP (same sense) | +6.8 % | 7.5 % | 9.9 % | -5.2 ... +26.0 % |
| w_F/Omega, theory ref. 15 | +5.8 % | 6.9 % | 9.6 % | -6.5 ... +26.1 % |
| w_F/Omega, theory ref. 1 | +7.0 % | 7.4 % | 9.6 % | -3.6 ... +23.1 % |

- **Whirl direction:** the first instability has the test's sense in 74 of 76 points; the test's sense is reached below 2 Omega R in 76 of 76.
  The two exceptions (run 48 pt 9, run 50 pt 11) are points where FLAAP finds a backward-whirl onset just below the forward one that was measured.
  The report says (p.14) that for runs 48, 50 and 65 "the analyses indicated that there were two flutter boundaries which were close to the measured flutter boundary".
  The forward boundary of FLAAP at those two points is -0.7 % and -1.7 % from the test.
- **By whirl sense (V_F, same sense):** forward (50 points) mean +2.1 %, mean abs 10.1 %; backward (26 points) mean -8.2 %, mean abs 8.3 %.
  Flutter frequency: forward mean +3.0 % (mean abs 4.0 %); backward mean +14.1 % (range +5.3 ... +26.0 %). Theory ref. 15 / ref. 1 give +14.0 % / +13.0 % for the backward points.
- **By hinge offset:** e/R 0.05 (68 points) mean -1.1 %; e/R 0.13 (8 points) mean -4.4 %, mean abs 4.4 %.
- **By delta3:** 20 deg (61 points) mean -1.2 %; 30 deg (10 points) mean -0.7 %, mean abs 5.7 %; 6.75 / 10.5 deg (5 points) mean -5.7 %.
- **FLAAP minus the published theory ref. 1 (same points, % of theory):** V_F mean +1.2 %, mean abs 2.6 %, rms 4.3 %; w_F mean -0.2 %, mean abs 1.6 %. (One point has +25.7 %, the others lie within -4.6 ... +7.4 %.)

So FLAAP reproduces the report's theory to within a few percent and shares its scatter against the test; the report's
"good to excellent agreement" corresponds to the mean abs error of 10 % in V_F found here.

![V_F comparison](output/tp1047_vf_tp.png)

## Model inputs and assumptions

- **Rotor:** 3 blades, chord 0.0902 m, R 0.744 m (e/R 0.05) / 0.805 m (0.13); hinge offset e; blade mass, static moment and inertia about the hinge from Table I; hinge spring 0, flap damping 0 (not measured; the report takes 0).
- **Aerodynamics as in the report's theory:** lift slope 5.73, rho 1.23 kg/m3, no profile drag, no induced flow (`rotor_inflow none`), 2D quasi-steady; lifting blade from 0.16 R (0.24 R for e/R 0.13) to 0.94 R (tip loss of half a chord). The twist is -23 deg, linear root to tip (p.9; the distribution is not given and the linear form is an assumption).
- **delta3:** constant, from Table II (pitch = collective - tan(delta3) * flap).
- **Windmilling trim:** collective re-trimmed to zero torque (steady coning is neglected, as in the report). With no profile drag, zero torque also means zero thrust, so the momentum inflow has no effect (checked: `rotor_inflow momentum` reproduces `tp` to every printed digit).
- **Pylon:** the spring of each axis is set so that the pylon frequency ratio w/Omega of Table II is reproduced with the total inertia (pylon + locked blades about the pivot), as the report does; pitch and yaw axes are at 0.320 m and 0.277 m behind the hub (separate keys `pivot_distance`, `pivot_distance_yaw`); the damping of each axis is the measured 2*zeta of Table II; hub spin inertia 0 (the blades supply N I_r).
- **Table II print inconsistencies (flag column of `reference_tp1047.txt`):**
  - run 48 pts 9, 11, 15: the printed fp0/fy0 contradict the printed w/Omega; w/Omega is used.
  - run 54 pt 7: printed w_p/Omega .410 contradicts fp0/n and Table III (.489); .489 is used.
  - run 57 pt 15: printed n 10.1 vs 11.1 implied by w/Omega; the printed n is used.
  - runs 62-68: the parenthesised Table I pylon values (pitch mass 3.46 kg, I 0.0526, cg 0.207 m) are used.
- **Variant `flaap`** (route defaults: lift slope 2 pi, c_d0 0.01, momentum inflow) is also in `output/` for comparison.

## 왜 안 맞는가

**Gaps larger than about 5 %:** V_F mean abs 9.6 % (individual points up to +27 % and -27 %), the backward-whirl flutter frequency +14 %, and two whirl-direction onsets (above). Mean errors are small (V_F -1.6 %), so the main gap is scatter between runs.

**Where the gap sits.** Points of the same run share the sign:

| Group | V_F error (FLAAP / ref. 15 / ref. 1) |
|---|---|
| runs 60, 62, 64 (forward) | +14 ... +27 % / +9 ... +28 % / +9 ... +25 % |
| runs 42, 65 (forward) | -12 ... -27 % / -10 ... -30 % / -13 ... -30 % |
| runs 43, 48, 58, 67 (backward) | -12 ... -15 % / -15 ... -23 % / -11 ... -15 % |

Runs 64 and 65 have the same damping and yaw frequency (3.96 Hz) and differ in pitch frequency (4.0 vs 4.6 Hz): the error changes sign (+14 ... +17 % vs -21 ... -27 %).

**Causes tested, one at a time (76 points, V_F mean error and mean abs error / w_F mean error; `output/tp1047_comparison_sens_*.txt`):**

| Change | V_F mean (mean abs) | w_F mean | Moved the V_F mean by |
|---|---|---|---|
| none (variant `tp`) | -1.6 % (9.6 %) | +6.6 % | - |
| lift slope 2 pi instead of 5.73 | -8.0 % (12.1 %) | +9.6 % | -6.4 |
| twist -29.5 deg instead of -23 deg | -1.1 % (9.7 %) | +6.4 % | +0.5 |
| profile drag c_d0 = 0.01 (windmill thrust != 0) | -2.2 % (9.7 %) | +6.9 % | -0.6 |
| momentum induced inflow | -1.6 % (9.6 %) | +6.6 % | 0 (thrust is 0) |
| flap-hinge damping zeta 0.02 (report: 0, not measured) | -14.4 % (15.4 %) | +10.0 % | -12.8 |
| pylon damping x 1.5 | +6.4 % (13.3 %) | +2.1 % | +8.0 |
| lifting blade to the tip (tip end 1.0 R instead of 0.94 R) | -10.8 % (14.0 %) | +14.1 % | -9.2 |
| delta3 x 0.9 | +4.1 % (11.6 %) | +4.4 % | +5.7 |
| delta3 x 1.1 | -6.8 % (9.9 %) | +8.0 % | -5.2 |
| hub spin inertia 0.01 kg m2 instead of 0 | -2.1 % (10.3 %) | +8.6 % | -0.5 |
| Theodorsen lift lag (variant `lag`) | -11.2 % (12.5 %) | +7.2 % | -9.6 |

Findings:

1. **No single input change closes the scatter.** None of the changes lowers the mean abs error below 9.5 %; the largest movers (flap damping, pylon damping, delta3, the blade tip end) are inputs that the report either did not measure or states only to about 5-10 %, and each moves the mean by much more than the mean error itself, while keeping the run-to-run scatter. Status: **unknown cause**; not a confirmed single cause.
2. **It is not a FLAAP implementation defect.** FLAAP agrees with the report's own hinged-blade theory (ref. 1) to a mean abs 2.6 % in V_F and 1.6 % in w_F, and the point-by-point V_F errors of FLAAP correlate with those of ref. 15 and ref. 1 with a coefficient of 0.95 and 0.96 (same sign at 63 and 70 of 76 points); the published codes show the same gap against the test (mean abs 10.8 % and 9.8 %; backward w_F +14.0 % / +13.0 %). The shared part is the **theory limit**: the report states that its theories neglect "the effects of the unsteady wake, pitching moment, noncirculatory lift, and profile drag" (p.3, p.16) and use 2D quasi-steady aerodynamics. FLAAP's blade element model has the same limits.
3. **The two direction-onset points** are the report's "two close flutter boundaries" (runs 48, 50); FLAAP and both theories find a backward boundary just below the forward one. Status: reference situation reproduced (no gap in the forward boundary: -0.7 % and -1.7 %).
4. **Backward-whirl w_F +14 %** (rotor-mode flutter near the low-frequency cyclic flap mode): shared with both published theories (+14.0 %, +13.0 %); a candidate cause is the quasi-steady aerodynamic flap stiffness (unsteady lift and wake neglected). Evidence for the candidate: the Theodorsen-lag + finite-span options of the whirl route (`rotor_aero theodorsen_lag`, `rotor_lift_slope_correction aspect_ratio`, lift slope 2 pi) change the w_F mean from +9.7 % (plain 2 pi) to -0.1 %, and V_F to -1.7 % (mean abs 10.9 %, so the scatter is not reduced). That is not a confirmation; what would settle it is a measured flap damping and steady coning, the actual blade section data and twist, and an unsteady-wake rotor theory.
5. **Input uncertainty that could matter:** the twist distribution (linear, -23 deg assumed), the flap-hinge damping (not measured; sensitivity above shows -12.8 % for zeta 0.02, with the destabilising sign reported by ref. 16 in the report), delta3 (+-10 % moves V_F by +-5 %) and the four print inconsistencies listed above.

## Cross-check of the rotor aerodynamics options (TN D-1807 and TP-1047, no fitted factor)

Question: is there a general set of rotor-section options that brings the forward-propeller case
(`80_whirl_forward_prop_tnd1807`, strip theory -29 %) and this proprotor case closer to test together? The options
already in the route were run on both experiments with the lift slope 2 pi (the route default; no value fitted to either test).
TN D-1807: 46 sting-mounted points, variant A of case 80 (`input/aero_grid_tnd1807.py`); TP-1047: all 76 points,
same sense as the test (`output/tp1047_comparison_aero_*.txt`). Derivative ratios = FLAAP / measured (Fig. 11), TN D-1807 only.

| Options (all with lift slope 2 pi) | TN D-1807 V_f mean (mean abs) | f_f mean | C\*m_theta, \|C\*n_theta\| ratio | TP-1047 V_F mean (mean abs) | w_F mean |
|---|---|---|---|---|---|
| strip theory (route default) | -29.0 % (29.0 %) | +3.4 % | 0.93, 1.90 | -7.8 % (11.9 %) | +9.7 % |
| `rotor_aero theodorsen_lag` | -15.4 % (15.4 %) | +2.9 % | 0.98, 1.27 | -14.9 % (15.4 %) | +6.3 % |
| `rotor_lift_slope_correction aspect_ratio` | -19.2 % (19.2 %) | +3.9 % | 0.59, 1.20 | +9.9 % (11.8 %) | +1.8 % |
| lag + aspect_ratio | **-3.7 % (7.2 %)** | +3.5 % | 0.62, 0.80 | **-1.7 % (10.9 %)** | **-0.1 %** |
| phase-only lag + aspect_ratio (`rotor_unsteady theodorsen_phase`) | -8.9 % (9.6 %) | +3.3 % | 0.73, 0.94 | -7.8 % (11.7 %) | +2.0 % |
| phase-only lag alone | -20.1 % (20.1 %) | +2.7 % | 1.15, 1.50 | not run | - |
| report theory inputs (lift slope 5.73, no options) | - | - | - | -1.4 % (9.5 %) | +6.8 % |

Momentum inflow changes nothing in these runs (collective at zero-lift angle or zero torque: no thrust).

- **Result:** the combination Theodorsen lift lag + finite-span lift-slope factor `A/(A+2)` is the only one that is within
  4 % of the mean on both independent experiments (-3.7 % and -1.7 %); strip theory alone is -29 % and -8 %.
  Each option alone fails on one of the two (lag alone: -15 % / -15 %; aspect ratio alone: -19 % / +10 %).
  The scatter (mean abs) is not smaller than that of the report's own input choice on TP-1047 (10.9 % vs 9.5 %) but is smaller on TN D-1807 (7.2 % vs 29 %).
- **Caveat (partial cancellation):** with lag + aspect ratio both TN D-1807 derivatives are *below* the measured ones (0.62, 0.80), so the good V_f is
  not a sign that each stiffness is right; the phase-only variant has the derivatives closest to 1 (0.73, 0.94) at -8.9 % V_f. TP-1047 has no measured derivatives.
- **Not done:** a new aerodynamic model (unsteady wake / Loewy function, Prandtl tip loss with the local inflow angle, dynamic inflow, Theodorsen evaluated at the whirl frequency itself). They need the induced-flow state of the rotor in the sweep, not only a factor; none was tried.
- **Recommendation:** keep the route defaults (changing them changes every shipped whirl result and test), but state in the route help and the Studio form that `theodorsen_lag` + `aspect_ratio` is the better-supported
  choice for propellers / proprotors (two independent experiments, both within about 4 % in the mean). The decision to switch the default is for the maintainer; the evidence above is what it rests on.

## Limits

- Quasi-steady, 2D blade-element loads averaged over the revolution; the route warns where the advance ratio mu = V/(Omega R) at the flutter point exceeds 0.5 (the test has V_F/(Omega R) from 0.34 to 1.36).
- Flap only (hinged or gimballed): no lag, no blade torsion, no steady coning in the linearisation base. The 4 DOF pylon + flap model has no wing or fuselage flexibility.
- Reference values from Table II are as printed (3 digits). Table III theory values are used only as a secondary reference.
- The benchmark registry (`validation/benchmarks.txt` in CLAUDE.md) is not in the tree at the time of writing; the three configs are not registered.
