# Closed-loop aeroservoelastic flutter suppression of a cantilever wing (ASE route)

## What is validated
Open-loop flutter speed and frequency, and the closed loop (accelerometer -> given controller -> servo actuator ->
trailing-edge flap) of a Goland-type cantilever wing: stability up to 190 m/s, flutter-mode damping, the effect of a slower
actuator and of two other sensor positions. FLAAP route `model ase`, DLM aerodynamics, Roger rational approximation.

## Reference
Level 2, other independent code (there is no experiment for this wing): DLR FlutterWing (DLMpro aerodynamics, MATLAB state
space), numbers from its `docs/TUTORIAL.md`. Every number with line and SHA-256 is in `input/reference_flutterwing.txt`.
The controller matrices (`input/controller_goland.npz`, decoded by `make_controller.py` from the project's
`Goland_Cont_nO4_lpf.mat`) and the wing data come from that GPL-3.0 project; whether they may be kept in this repo is the
repo owner's decision (see `input/ADAPTER.txt` for what was copied and what was changed).

## Result (FLAAP, current code)

| quantity | FLAAP | reference | diff |
|---|---|---|---|
| wind-off mode 1 / 2 [Hz] | 7.665 / 15.268 | 7.67 / 15.27 | -0.07 % / -0.01 % |
| open loop p-k flutter speed [m/s] | 164.02 | 164.50 (p-k) | -0.29 % |
| open loop p-k flutter frequency [Hz] | 11.334 | 11.344 | -0.09 % |
| open loop p-method (Roger) speed [m/s] | 163.95 | 164.83 | -0.53 % |
| open loop p-method (Roger) frequency [Hz] | 11.337 | 11.296 | +0.37 % |
| open loop speed vs UVLM of Murua et al. [m/s] | 164.02 | 165 | -0.59 % |
| closed loop, 32 Hz servo, accelerometer at the flap hinge | stable to 190 m/s (no root crosses) | stable to 190 m/s | same |
| flutter-mode damping at 190 m/s | 20.3 % | at least 20 % above 160 m/s | consistent |
| flutter-mode damping at 160 m/s | 18.1 % | at least 20 % "above 160" | -9.4 % (see below) |
| closed loop, 10 Hz servo: first instability [m/s] | 164.36 | 165.2 | -0.51 % |
| closed loop, 10 Hz servo: frequency [Hz] | 12.098 | 12.1 | -0.02 % |
| sensor 0.3 c forward: damping at 190 m/s | 18.1 % (10.52 Hz, tracked flutter branch) | about 5 % | not claimed: root correspondence unknown |
| sensor at mid span: damping at 190 m/s | 2.3 % (11.02 Hz root) | about 2 % | +15 % of a rounded number |

Run files: `output/ol_flutter`, `cl_flutter_suppression`, `cl_act10Hz`, `cl_imu_forward`, `cl_imu_midspan`.

## Why some numbers differ by more than 5 % (rule 12)
- Damping at 160 m/s, 18.1 % against "at least 20 %": the reference sentence says "above 160 m/s" and gives no value at
  160 m/s. FLAAP's flutter-mode damping passes 20 % at 166 m/s (19.8 % at 165 m/s, 20.1 % at 166 m/s, from g in
  `flutter_closed.txt`) and stays above it up to 190 m/s, so the statement is reproduced from 166 m/s on. Cause not tested: the other code uses a different rational approximation (no
  (ik)^2 term, different lag roots), a different DLM kernel (DLMpro) and a different structure-to-aero coupling (list in
  `input/ADAPTER.txt`). Status: unknown; one experiment that would settle it is a closed-loop run on the tabulated GAFs
  (`flutter_freq`, no rational approximation), not done here. The reference gives no value at 160 m/s, so a bigger
  comparison is not possible from the available text.
- Mid-span sensor 2.3 % vs "about 2 %": the reference numbers are rounded to one
  digit in the tutorial text (reference uncertainty about +-0.5 percentage points), so the relative differences are not
  meaningful. The correspondence of the FLAAP roots to the reference "flutter mode" for the forward sensor is not certain
  (FLAAP's tracked flutter branch has 18.1 % there, the reference says about 5 %), so the forward-sensor line is not claimed as agreement.

## Assumptions (all in `input/ADAPTER.txt`)
- Accelerometer sign and scale: FlutterWing reads along z down and divides by omega_1^2; FLAAP z is up, so the sensor gain is
  -1/omega_1^2 with FLAAP's own omega_1.
- Controller used as `u = +K y` (the tutorial's `feedback(G, -K)` convention); the sign decides stable or unstable, and the
  stable result above is the one of the stated convention.
- Servo model: second-order, K = 1, damping 0.9, 32 Hz (10 Hz in the experiment), no rate or deflection limits, as in the
  reference. Structural damping 0, as in the reference.
- Aerodynamic grid 5 x 10 as in the reference. FLAAP prints notice CFG-MESH-003 (nchord 5 is coarse for k up to 1.1); it was
  kept to stay on the reference grid and was not varied.

## Limits
Reference is another code, so agreement shows that two codes with the same linear model agree, not that the model is right.
No experiment. The roots of the closed loop are those of the rational-approximation state matrix (59 states).

## Run
`python FLAAP_main.py --config validation/62_ase_closed_loop_goland_flutterwing/input/config_ol_flutter.txt` (open loop) and
`config_cl_flutter_suppression.txt`, `config_cl_act10Hz.txt`, `config_cl_imu_forward.txt`, `config_cl_imu_midspan.txt`
(a minute or two each).
