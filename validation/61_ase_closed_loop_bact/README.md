# Closed-loop aeroservoelastic flutter suppression of a rigid wing on a pitch-plunge mount (ASE route)

## What is validated
A rigid NACA 0012 wing on a two-degree-of-freedom (plunge + pitch) mount with a trailing-edge control surface (the NASA BACT
wind-tunnel model, TDT, air and R-12 heavy gas). FLAAP route `model ase` (DLM, Roger lag states, actuator, sensors,
control-law elements) is compared with the experiment and with the published analyses for:
1. open-loop flutter dynamic pressure and frequency at Mach 0.38 (air), 0.63, 0.77, 0.80 (R-12) and 0.5 (air);
2. the steady aerodynamic derivatives of the model (Waszak Table 2) at Mach 0.77;
3. the published control law 3 (accelerometer difference -> anti-alias filter -> lag filters -> washout -> delay -> actuator)
   in closed loop: stability up to the tunnel limit 200 psf, gain and phase variations, stability margins.

## Reference and its limit
Level 1, experiment: Waszak AIAA 96-3437 (model data, 148 psf flutter), Scott et al. NTRS 20040105534 (M 0.63 flutter point),
Mukhopadhyay IFASD 1999 (open-loop 158 psf at M 0.38, 142 psf at M 0.8; closed loop tested to 200 psf; gain 0.25-7 and phase
-90..+60 deg tested stable). Level 2, other code: the analyses in the same papers (Waszak's coefficient model 150.8 psf,
ISAC 156-163 psf, Mukhopadhyay's analysis 128 psf and sigma_min = 0.8). Every number with page and file is in
`input/reference_bact.txt`.

**The experiment gives only a lower bound for the closed loop**: it was stable up to the tunnel limit of 200 psf; no closed-loop
flutter point was measured. A calculated closed-loop flutter pressure above 200 psf can therefore not be checked, and the
FLAAP value (below) is a prediction, not a validated number.

## Model (all in `input/`)
Waszak Table 1 data: mass 6.08 slug, I_theta 2.80 slug-ft2, omega_h 21.01, omega_theta 32.72 rad/s, control-surface static moment
and inertia; two rigid modes (plunge, pitch about mid-chord) written by `make_bact_modes.py` into `bact_modes.txt`;
wing 0.4064 m chord x 0.8128 m semispan, symmetric (splitter plate), TE control 0.45-0.75 of the span, hinge at 0.75 c,
actuator of Table 3 (gain 1.02, zeta 0.56, 165.3 rad/s), accelerometers LEI / TEI at -0.599 / +0.433 ft from the shear
centre. Configs are written by `make_configs.py`. FLAAP sweeps speed at fixed density but a tunnel holds the Mach number and
raises the density; the driver `bact_tunnel_scan.py` runs a config once and re-builds the same plant at rho = 2 q / V0^2
(V0 = Mach x speed of sound) to follow the tunnel path (it uses FLAAP's `ASEModel` unchanged).

## Results (FLAAP, current code)

### 1. Open-loop flutter (`input/config_bact_open_*.txt`, density = flutter density of the tunnel path, Mach matched)

| Mach, gas | FLAAP q_f [psf], f [Hz] | reference | difference |
|---|---|---|---|
| 0.38 air | 150.2, 4.529 | 158 psf (Mukhopadhyay p.10) | -5.0 % |
| 0.63 R-12 | 158.7, 4.405 | 158 psf, 4.3 Hz (Scott p.9) | +0.4 %, +2.4 % |
| 0.77 R-12 | 166.5, 4.247 | about 148 psf (Waszak p.10); Waszak model 150.8 psf, 4.16 Hz | +12.5 %; +10.4 %, +2.1 % |
| 0.77 R-12, frequency | 4.247 | 4.0 or 4.33 Hz (not printed: Waszak p.10 gives his model 4.16 Hz as "a 4.0 percent difference", the sign is not stated) | +6.2 % or -1.9 % |
| 0.80 R-12 | 167.5, 4.204 | 142 psf (Mukhopadhyay p.10) | +18.0 % |
| 0.5 air | 157.5, 4.459 | Mukhopadhyay's own analysis 128 psf, 4.5 Hz (not an experiment) | +23.0 %, -0.9 % |
| 0.77 R-12, plant AIC-corrected to the measured CL_alpha and CM_alpha | 143.0, 4.250 | about 148 psf | -3.4 % (vs Waszak model: -5.2 %) |

### 2. Steady derivatives at Mach 0.77 (Waszak Table 2, per rad)

| | FLAAP DLM | measured | difference | after the AIC correction |
|---|---|---|---|---|
| CL_alpha | 4.596 | 4.584 | +0.3 % | 4.584 |
| CM_alpha (about mid-chord) | 1.287 | 1.490 | -13.6 % | 1.490 |
| CL_deltaTE | 0.9015 | 0.63 | +43.1 % | 0.657 (+4.3 %) |
| CM_deltaTE | -0.0393 | -0.0246 | +59.8 % | +0.0325 (sign changed) |

The damping derivatives of Table 2 were not compared (the offset l = -0.175 c has no stated sign convention).

### 3. Closed loop, control law 3 (`input/config_bact_law3_*.txt`, q = 200 psf, mode `margins`; tunnel-path scans in `output/law3_*/*_tunnel.txt`)

| quantity | FLAAP | reference | status |
|---|---|---|---|
| stable at the tunnel limit 200 psf, M 0.38 / 0.5 / 0.63 / 0.77 / 0.80 | stable, all five | stable (experiment) | consistent |
| first closed-loop instability, M 0.38 / 0.5 / 0.63 | none up to 450 psf | none measured (lower bound 200 psf) | no check possible |
| first closed-loop instability, M 0.77 / 0.80 | 360 psf (2.62 Hz) / 334 psf (2.71 Hz) | none measured | prediction only |
| open-loop growth at 200 psf, M 0.77 (largest real part) | +0.45 1/s (unstable) | unstable (open loop flutter 148 psf) | consistent |
| closed-loop least damped structural root, M 0.77, 200 psf | zeta 2.6 %, 3.85 Hz | not reported | - |
| gain variation tested stable 0.25 ... 7 (M 0.77, 200 psf) | stable 0.25 ... 5, unstable at 0.1 and 7 (gain margin +14.6 dB = x5.4, lower -17.6 dB = x0.13) | stable 0.25 ... 7 | upper limit x5.4 vs >= x7: -23 % |
| phase variation tested stable -90 ... +60 deg | stable -85 ... +70 deg (5 deg steps) | stable -90 ... +60 | lower end 5 deg short |
| the same two rows with CL_deltaTE scaled to the measured 0.63 (gain 0.699, `config_bact_law3_M077_r12_calCLd.txt`) | stable 0.25 ... 7 (upper x7.7 = +17.7 dB); phase -90 ... +60 | stable 0.25 ... 7; -90 ... +60 | consistent |
| wrong feedback sign (`..._wrongsign`) | unstable at 100 and 200 psf (largest real part +2.5 / +5.8 1/s) | Fig. 14 of Mukhopadhyay: "neg fb" | consistent with the sign used |
| sigma_min(I + KG), M 0.5 air, 225 psf | 0.737 | 0.8 (Mukhopadhyay p.6, his own plant) | -7.9 % |
| guaranteed phase / gain margin from sigma_min (M 0.5, 225 psf) | 43.3 deg; -4.8 ... +11.6 dB | +45 deg; -5 ... +12 dB | -3.9 %; -4 % / -3 % |

The calAC variant (`config_bact_*_M077_r12_calAC.txt`, plant AIC-corrected as above) is **unstable in closed loop already at
100 psf**: the correction changes the control-surface column too (CM_deltaTE changes sign), and the law, designed for the
other phase, no longer stabilises. So this variant reproduces the open loop but not the closed loop (see below).

## Why some numbers do not match (rule 12)
- **Open-loop q_f at Mach 0.77, +12.5 %: confirmed cause, DLM aerodynamic centre.** The DLM steady CM_alpha is -13.6 % from the
  measured one (centre of pressure at 0.220 c instead of 0.175 c; CL_alpha is within 0.3 %). Replacing only CM_alpha (and
  CL_alpha) by the two measured Table 2 values, with FLAAP's own strip-level AIC correction (`aic_correction pressure`, target
  `input/aic_target_bact_M077.txt` built from Table 2 only, not from any flutter result), moves q_f from 166.5 to 143.0 psf, -3.4 %
  from the experiment. An independent check with Waszak's own coefficient model (my re-derivation of his Eq. 9-17 with Tables 1-2
  gives 151.2 psf, 4.17 Hz, +0.3 % / +0.3 % from his 150.8 psf / 4.16 Hz) gives the same effect: CM_alpha 1.490 -> 1.287 raises
  it from 151.2 to 173.1 psf. Type: limit of the theory (linear potential flow misses the transonic shift of the aerodynamic
  centre of the NACA 0012 at M 0.77), not a FLAAP defect. Other linear codes show the same direction: ISAC gives 156-163 psf
  (+5 to +10 %, Waszak p.10). The measured value ("approximately 148 psf") has no stated uncertainty.
- **Open-loop q_f at Mach 0.80, +18.0 %: likely candidate, not tested: the transonic effect that linear theory lacks.** No Table 2 type data exist at M 0.8, so the AIC correction cannot be set; the
  experiment has "a transonic dip" near M 0.77-0.8 (Scott p.9) that a linear method does not have. What would settle it: steady
  CL_alpha / CM_alpha at M 0.8 (or a TSD / CFD calculation of them) and the same AIC correction.
- **Open-loop q_f at Mach 0.38, -5.0 %: unknown, borderline.** The reference value 158 psf is quoted rounded in the text;
  the cause (compressibility at low Mach, finite wing, splitter-plate boundary layer) was not separated. It is the only
  case where FLAAP is lower than the test.
- **Frequency at M 0.77, +6.2 % or -1.9 %: unknown.** The experimental frequency is not printed in the text (only a percentage to
  the model's 4.16 Hz, sign not stated), so the sign of the gap is not known. The AIC-corrected plant gives 4.250 Hz, the same
  as the uncorrected one, so the aerodynamic-centre error does not move the frequency. Waszak's model (4.16 Hz) and ISAC
  (4.22 Hz) are 2 % and 0.6 % below FLAAP. What would settle it: the measured flutter frequency at M 0.77 from the Scott database.
- **Mach 0.5, +23.0 % to Mukhopadhyay's 128 psf:** that analysis is itself 19 % below the measured 158 psf of the same paper
  (M 0.38) and below all tunnel data of Scott (158 psf at M 0.63), so it is not an experiment and FLAAP's 157.5 psf agrees better with the
  tunnel boundary (about 158 psf from M 0.38 to 0.63) than with that analysis. Status: reference uncertainty (other code's model).
- **CL_deltaTE +43 %, CM_deltaTE +60 %: candidate.** DLM has no hinge-gap or viscous effects and the paper's coefficients
  come from parameter estimation of wind-tunnel data (Waszak p.8), not a steady test. Calibrating the control gain to the
  measured CL_deltaTE (one change, 0.699) closes the closed-loop gain / phase window (above) which supports the lift part;
  CM_deltaTE was not calibrated. The strip AIC correction brings CL_deltaTE to +4.3 % as a side effect but flips CM_deltaTE.
- **Closed-loop upper gain limit x5.4 against tested 7 (-23 %): confirmed cause, control effectiveness.** One change, the CL_deltaTE
  calibration, gives x7.7. Phase window likewise. Type: limit of the theory (DLM control effectiveness), the calibration uses a
  separately measured quantity.
- **sigma_min 0.737 against 0.8 (-7.9 %): candidate.** Mukhopadhyay's plant has a flutter pressure 19 % lower than the measured one and was not
  built from the same model data, so equal q is not equal distance to flutter; no further test was made.
- **Closed loop with the AIC-corrected plant is unstable: candidate cause = the corrected control-surface column (CM_deltaTE sign).**
  Not confirmed; one test that would settle it is a correction that leaves the control column unchanged, which this FLAAP
  version does not offer (the correction acts on every column of the operator). The uncorrected plant reproduces the closed loop.

## Assumptions
- Structure: only the two rigid modes; the coupling S_theta (0.7 mm c.g. offset) is neglected; modal damping one scalar 0.0012
  (mean of 0.0014 and 0.0010, FLAAP takes a single value).
- Speed of sound in R-12 taken as 155.2 m/s (ideal-gas estimate at 311 K, gamma 1.127; not from a document). A change of +-5 %
  moves the flutter pressure at M 0.77 by +-0.1 % (166.4 / 166.7 psf for 147.4 / 163.0 m/s). Air: 340.3 m/s.
- Accelerometer outputs in g (1/9.80665 m/s2 per unit); the spanwise sensor position is irrelevant for rigid modes.
- Control law 3 as printed in Mukhopadhyay p.6 and p.10: x1 = 10/(s+10) (zte - 0.4 zle), x2 = 5/(s+5) x1, dte [deg] = 50 x1 + x2,
  25 Hz first-order anti-aliasing 157/(s+157), washout 5s/(s+5), first-order Pade delay 5 ms (400-s)/(400+s), conversion deg -> rad,
  negative feedback (Fig. 14); the wrong sign is unstable.
- Control-surface inertia: static moment 0.012811 kg m and inertia 0.000827 kg m2 from Table 1 values (S_deltaTE, S_theta,deltaTE with the
  mid-chord offset), hinge moments of the actuator not modelled.
- The gain / phase tests of the experiment are quoted without the Mach number and q; they are compared at M 0.77, 200 psf (assumption).
- The phase window is found by rotating the Nyquist locus in 5 deg steps (an exact count of encirclements, not a time-domain run).

## Limits
Linear DLM: no transonic dip, no shock or viscous effects, no nonlinear control-surface or actuator limits. The closed-loop
experiment is a lower bound only. Coefficients of Table 2 are valid at M 0.77 only, so the AIC-corrected variant exists only there.
The model is 2-DOF rigid: no wing bending or torsion modes.

## Run
From `input/`: `python ../../../FLAAP_main.py --config config_bact_open_M077_r12.txt` (open loop, about 1 min),
`config_bact_law3_M077_r12.txt` (closed loop, margins at 200 psf; results in `output/law3_M077_r12/`). Tunnel-path scan (about 7 min):
`python bact_tunnel_scan.py config_bact_law3_M077_r12.txt --tag M077_r12`; it writes `<tag>_tunnel.txt` and the figure
`<tag>_tunnel.png` (largest real part of the roots over q, open and closed loop). Configs of the five Mach numbers: `_M038_air`,
`_M050_air`, `_M063_r12`, `_M077_r12`, `_M080_r12`; variants `_calCLd`, `_calAC`, `_wrongsign` (all at M 0.77).
No third-party package was installed for this case.
