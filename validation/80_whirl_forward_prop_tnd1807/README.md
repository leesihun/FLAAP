# Forward propeller whirl flutter (whirl route, mode forward)

**Reference level: experiment.** NASA TN D-1807, Bland & Bennett (1963): a 1/8-scale 4-blade windmilling
propeller on a gimballed mount (pitch and yaw springs). Table II lists 55 measured whirl-flutter points:

- 35 sting-mounted points at l0/R = 0.346
- 11 sting-mounted points at l0/R = 0.691
- 9 wing-mounted points

The source PDF is `validation/ppt_2026-12-10/sources/d1807.pdf`.

## What is compared

| Item | Test | FLAAP |
|---|---|---|
| Flutter speed V_f and frequency f_f | Table II | lowest g = 0 crossing of a backward-whirl branch |
| Total static derivatives C\*m_theta, C\*n_theta | Fig. 11 (faired curves) | strip-theory K_a at the measured V_f, n |

Every number taken from the report is in `input/reference_tnd1807.txt`, with page references and SI conversions:

- Table I (rig)
- Table II (all 55 points; the printed arrows, meaning "same as above", are resolved)
- Fig. 4 (blade angles)
- Fig. 11 (derivatives)

## Files

- `input/config_tnd1807_d1_beta35.txt`: Table II point 1 with `rotor_aero theodorsen_lag` and `rotor_lift_slope_correction aspect_ratio` (headline, variant D below; 30.924 m/s, 6.873 Hz). The Studio tutorial `80_whirl_forward_prop_tnd1807.pptx` (script: `build/build_tutorial.js`) uses it.
- `input/config_tnd1807_a1_beta35.txt`: the same point as a plain whirl/forward config with the default strip theory (comparison, variant A below). It opens in Studio.
- `input/run_tnd1807.py`: runs all 55 points through the route's model builder (`whirl_routes.build_model`) and `flaap.whirl.whirl_sweep`. It writes:
  - `output/tnd1807_comparison.txt`: per-point table, statistics and the derivative table
  - `output/tnd1807_vf.png`: test vs FLAAP V_f and f
  - `output/a1_beta35/`: the config run
  - takes about 3 min with `--jobs 6`

Run it with:

```
python -X utf8 validation/80_whirl_forward_prop_tnd1807/input/run_tnd1807.py --jobs 6
```

## Model inputs

- **Rotor:** R 0.2572 m; chord 0.0556 m; 4 blades; c_l_alpha 2π on the outer 3/4 of the radius (as in the report's theory); I_p from I_X.
- **Collective and twist:**
  - The collective is the zero-lift angle at 0.75R, β + 4.7°.
  - The twist is −45°, a linear fit of the Fig. 4 zero-lift angle.
- **Pylon:**
  - Pivot: l0.
  - Inertia: I_Y (a total; rotor_mass 0).
  - Stiffness: K = I_Y (2π f_θ,ψ)².
  - Damping: one ζ = (2ζθ + 2ζψ)/4. The report uses the same average.
- **Air density:** from Table II.

## Results (error = (FLAAP − test)/test)

**Headline: variant D** (`config_tnd1807_d1_beta35.txt`: `rotor_aero theodorsen_lag` + `rotor_lift_slope_correction aspect_ratio`). Over the 46 sting-mounted points V_f is on average **−3.7 %** (range −21.7 … +10.1 %, mean absolute error 7.2 %) and f_f +3.5 %. The default strip theory (variant A) is the comparison: V_f −29 %.

**Representative config, D (point 1, β 35°, l0/R 0.346):**

| | V_f [m/s] | f_f [Hz] |
|---|---|---|
| Test | 36.58 | 6.88 |
| FLAAP, D | 30.92 | 6.87 |
| Error | −15.5 % | −0.1 % |

The same point with the default strip theory (A, `config_tnd1807_a1_beta35.txt`): 24.99 m/s, 6.86 Hz, −31.7 % / −0.3 %.

**All variants (error = (FLAAP − test)/test):**

| Variant | V_f, 46 sting-mounted points: mean (min … max) | f_f, 46 sting-mounted points: mean (min … max) | V_f, all 55: mean | f_f, all 55: mean |
|---|---|---|---|---|
| D = A + `rotor_aero theodorsen_lag` + `rotor_lift_slope_correction aspect_ratio` (headline) | −3.7 % (−21.7 … +10.1) | +3.5 % (−0.8 … +10.0) | −3.6 % | +3.5 % |
| A route as shipped: strip theory, rpm fixed at the test value (comparison) | −29.0 % (−42.2 … −19.5) | +3.4 % (−0.8 … +9.5) | −28.8 % | +3.4 % |
| B windmilling: zero-torque collective, sweep at constant J | −32.1 % (−50.8 … −20.2) | +12.7 % (+5.4 … +29.6) | −32.0 % | +12.7 % |
| C = B with K_a from the measured Fig. 11 derivatives | +0.4 % (−17.9 … +25.6) | +1.5 % (−4.6 … +6.2) | −0.3 % | +1.8 % |

**Derivatives at the test points, FLAAP / test:**

| | C\*m_theta | \|C\*n_theta\| |
|---|---|---|
| Strip theory (A) | 0.93 (0.73 … 1.13) | 1.88 (1.54 … 2.67) |
| D options | 0.62 | 0.79 |

The good mean V_f of D partly comes from two errors that cancel: both stiffness terms (0.62 and 0.79 of the measured value) are too low, so the result is not evidence that the derivatives are right. The point-to-point scatter (−21.7 … +10.1 %, mean absolute 7.2 %) does not shrink, and its cause is not found. The same two options on the propeller-rotor test of case 81 (`81_whirl_proprotor_tp1047`) give a mean V_F of −1.7 % (mean absolute 10.9 %) against −7.8 % (11.9 %) for strip theory (see its README).

With strip theory (A) the low flutter speed comes from a cross-stiffness about twice the measured value (1.88), confirmed by variant C: with the measured derivatives the mean goes from −32.1 % (B) to +0.4 %.

The earlier README claims check out as follows:

- **Strip theory, −30 %:** reproduced at −29 %.
- **Strip theory, f +12 %:** matches the constant-J sweep (B, +12.7 %); with rpm held at the test value (A) f is +3 %.
- **Measured statics, +4 %:** this run gives +0.4 % mean, with a similar scatter (−18 … +26 %).
- **`theodorsen_lag` + `aspect_ratio`, −3.6 %:** reproduced.

## Limitations

- **Constant rpm in the route.** The route holds the rpm fixed over the speed sweep, but the test rotor windmills (its rpm rises with V). It also has no torque trim.
  - Variants B and C do both in the script: zero-torque collective, which comes out at β + 3.0° mean, and a constant-J fixed point.
  - A config / Studio run can only reproduce variant A.
- **Spurious critical points in variant A.** At points 38, 43 and 46 (l0/R 0.691) the route's own critical point (`summary.flutter_whirl`) is a weak low-speed forward-whirl hump (|g| < 0.003) of the constant-rpm sweep, not the backward-whirl flutter. Both are listed in the comparison file.
- **Damping and stiffness simplifications.** There is one damping ratio for both axes. The aerodynamic damping in variant C is still strip theory, because the report gives no measured C\*mq.
- **Wing-mounted points.** The 9 wing-mounted points are modelled as isolated, on a rigid pivot with no wing modes. They are included only in the "all 55" statistics.
- **Approximate figure data.** The Fig. 4 and Fig. 11 values are digitised from page images (Fig. 4 about ±0.3°). The report gives the measured derivatives as accurate to ±5 % (C\*m_theta) and ±10 % (C\*n_theta). The twist is linear.
- **Speed range.** The tests ran at M ≤ 0.25, so compressibility is left off.
