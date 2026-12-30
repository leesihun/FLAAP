# Open-loop flutter of a pitch-plunge-flap section (ASE route, flap locked)

## What is validated
Open-loop flutter speed and frequency of a small wind-tunnel model (rigid wing, plunge + pitch springs, flap locked)
for three centre-of-gravity positions, computed with `model ase` (Theodorsen 2-D section plant, Roger lag states).
Not validated: the closed loop (LQG) of the source; there is no reference for it in this folder.

## Reference
Level 1, experiment: measured flutter speed and frequency (flap locked, three cg positions).
Level 2, other code: the author's own MATLAB analysis (P method with structural damping, U-g method without).
Source: A.N. Sutherland, MSc dissertation, Wits 2011, Table 6.6 (printed p. 135), and ICAS 2010 paper 459.
All numbers with page, URL and SHA-256 are in `input/reference_icas_sutherland2010.txt`.

## Result (FLAAP, density 1.0062 kg/m3)

| cg case | FLAAP V_f [m/s] | experiment | diff | author's P analysis | diff |
|---|---|---|---|---|---|
| baseline | 23.42 | 23.01 | +1.8 % | 23.51 | -0.4 % |
| forward  | 20.08 | 21.40 | -6.2 % | 20.18 | -0.5 % |
| aft      | 29.73 | 30.00 | -0.9 % | 29.75 | -0.1 % |

| cg case | FLAAP f [Hz] | experiment | diff | P analysis | diff |
|---|---|---|---|---|---|
| baseline | 5.974 | 5.83 | +2.5 % | 5.98 | -0.1 % |
| forward  | 6.059 | 6.13 | -1.2 % | 6.06 | 0.0 % |
| aft      | 6.101 | 6.02 | +1.3 % | 6.12 | -0.3 % |

Before the correction (density 1.2 kg/m3) the flutter speeds were -6.6 / -13.1 / -8.8 % against the experiment.

## What was wrong, and the proof (confirmed)
The three configs used the sea-level density 1.2 kg/m3. The author's analysis code (thesis Appendix C, main program,
PDF page 197) uses `rho = 1.0062 kg/m3` ("ambient air density", the test site is at altitude). One change, the density,
moves the flutter speeds by +8.9 / +8.0 / +8.6 % and closes the gap to the author's P analysis from -8.6 / -7.9 / -8.0 %
to -0.4 / -0.5 / -0.1 %. This is the confirmed cause. The model data of the configs (masses, inertias, frequencies, damping
conversion zeta = c / (2 I omega) with the per-span values of the code) were checked line by line against thesis
Tables 6.3-6.5 and the `Aerofoil_Data` code and are correct. The forward-case flexible-flap inertia "45e-3" printed in
Table 6.4 is a misprint of 45e-6 (Table 6.3 and the code).

Independent checks (scratch, `validation/research/run_2026-12-16/ase_bact/scratch/`):
- A direct numpy transcription of the thesis state-space code (`icas_thesis_code.py`) at rho = 1.0062 gives
  23.43 / 20.15 / 29.84 m/s; FLAAP with the same two-term Wagner constants gives 23.42 / 20.15 / 29.83 m/s (0.03 %).
- With the FLAAP default lag constants (R.T. Jones 0.0455 / 0.3 instead of the thesis 0.041 / 0.320) the speeds change by
  at most 0.3 %.
- An own exact-Theodorsen k-method (2 DOF, zero damping, `icas_ug.py`) at rho = 1.2 gives 20.33 / 17.96 / 25.60 m/s,
  FLAAP with zero damping 20.08 / 17.81 / 25.40 (-1.2 %). FLAAP zero damping at rho = 1.0062 is 22.09 / 19.47 / 27.99, the
  author's U-g values (zero damping) are 21.70 / 19.58 / 27.87 (+1.8 / -0.6 / +0.4 %).

## Why the forward case is still -6.2 % from the experiment (rule 12)
- Size: -6.2 % in speed (20.08 vs 21.40 m/s); frequency -1.2 %.
- The author's own analysis has the same gap: P analysis 20.18 vs 21.40 = -5.7 %. FLAAP reproduces that analysis to 0.5 %,
  so this is not a FLAAP defect and not a limit that FLAAP adds; it is in the model data / the 2-D theory.
- Effects of single changes (forward case, speed change against the nominal 20.08 m/s):
  structural damping x0.5 / x2 / x3: -0.5 / +0.8 / +2.2 %; cg offset x_alpha -10 / +10 %: -1.3 / +1.6 %;
  pitch inertia -10 / +10 %: -2.0 / +1.9 %; plunge frequency -3 / +3 %: +11.3 / -7.8 %; pitch frequency -3 / +3 %: -10.7 / +14.3 %.
  The frequencies, the cg and the inertia were not measured exactly (thesis p. 136: "estimated from the CAD drawing";
  parameters were later adjusted within +-10 %). A 1-2 % change of a natural frequency alone moves the speed by more than
  the gap. Status: candidate (input uncertainty of the forward cg configuration and of the damping); not confirmed, because
  no single published parameter change is known that closes the gap, and the source gives no measured values to fix it.
- Not tested: a finite-span (3-D) correction (the model is a wing of aspect ratio about 3 in a tunnel; the source also uses
  an infinite-span section theory, so both share this limit), flap gap and sensor/added masses (not in the source model).

## Assumptions
- Section plant (`structure section`): Theodorsen 2-D aerodynamics with the thesis data; flap locked by the zero
  feedback gains (`feedback_gains 0`; the source's flap stiffness 100 Hz is practically locked).
- Density 1.0062 kg/m3 from the source code; the test density is not stated separately in the thesis text.
- Structural damping as diagonal modal ratios from the thesis c_h, c_a (per-span conversion as in its code).

## Limits
2-D strip theory, no tunnel-wall or finite-span effect, no flap gap, no measurement uncertainty from the source.
The experimental values have no stated uncertainty.

## Run
`python FLAAP_main.py --config validation/60_ase_icas_pitch_plunge_open_loop/input/config_icas_baseline.txt`
(also `_forward`, `_aft`; short runs; results in `output/<case>/`).
The deck `60_ase_icas_pitch_plunge_open_loop.pptx` and `output/gui_steps/` use the corrected density.
