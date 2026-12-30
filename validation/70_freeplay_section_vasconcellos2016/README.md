# 70 Control-surface freeplay LCO of a typical section (Vasconcellos 2016 / Conner 1997 rig)

## What is validated
Control-surface (flap) freeplay limit-cycle oscillation (LCO) of the pitch-plunge-flap typical section of Conner et al. (1997) / Vasconcellos et al. (2016), with FLAAP's `model freeplay`, `structure section` (Theodorsen aerodynamics, exact piecewise-linear switching, describing function for the amplitude curve). Parameters: Table 1 of the paper (b 0.125 m, a -0.5, c 0.5, rho 1.0844 kg/m^3, m_W 1.51, m_T 3.67 kg, omega_h 30.72, omega_alpha 17.16, omega_beta 62.58 rad/s, x_alpha 0.66, x_beta 0.0028), which equal the FLAAP defaults of `flaap/models/typical_section.py`.

## Reference level and source
Vasconcellos, Abdelkefi, Hajj, Almeida, Marques, "Airfoil control surface discontinuous nonlinearity experimental assessment and numerical model validation", J. Vib. Control 22(6), 2016, 1633-1644. Open-access copy of the University of Sao Paulo repository, downloaded 2026-12-16 to `validation/research/run_2026-12-16/freeplay_sec/dl_vasc/vasc2016.pdf`; URL and SHA-256 in `input/reference_vasconcellos2016.txt`.
- **Experiment**: wind-tunnel rig with freeplay about 3.57 deg, flutter speed 15.2 m/s, LCO onset at about 0.9 U_f (text p.1638), bifurcation diagram of the control-surface RMS (Fig. 8a, p.1640).
- **The authors' own numerical model** (hyperbolic-tangent freeplay plus a 5th-order polynomial for the hardening pitch spring): flutter speed 15.1 m/s with the polynomial, 9.2 m/s without it (linear; Table 2); Fig. 8b.
- Important: the rig's pitch spring is hardening (Fig. 5, p.1639), its damping is a full measured matrix (p.1638), and FLAAP's section plant has neither: a linear pitch spring and diagonal damping ratios. Therefore the experiment-level LCO comparison is possible only with a calibrated surrogate (below) and is expected to fail in the points where hardening matters. This paper was not stored in the repo before; the old README note of this case ("not available") is out of date.

## How to run
From the repo root, one call each:
```
python -X utf8 FLAAP_main.py --config validation/70_freeplay_section_vasconcellos2016/input/config_section_df.txt            # Table 1 section, delta 1 deg, DF + time marching
python -X utf8 FLAAP_main.py --config validation/70_freeplay_section_vasconcellos2016/input/config_section_bifurcation.txt  # same, sweep up/down
python -X utf8 FLAAP_main.py --config validation/70_freeplay_section_vasconcellos2016/input/config_section_time.txt          # time history 6 m/s
python -X utf8 FLAAP_main.py --config validation/70_freeplay_section_vasconcellos2016/input/config_rig_calibrated_df.txt     # rig: delta 3.57, pitch stiffness calibrated to U_f 15.2
python -X utf8 FLAAP_main.py --config validation/70_freeplay_section_vasconcellos2016/input/config_rig_calibrated_bif.txt     # rig: sweep up/down (0.5 - 1.09 U_f)
python -X utf8 validation/70_freeplay_section_vasconcellos2016/compare.py     # -> output/compare.txt
python -X utf8 validation/70_freeplay_section_vasconcellos2016/why_rig.py     # -> output/why_rig.txt (one change at a time)
```
Everything was re-run with the current code on 2026-12-16 (outputs in `output/df`, `bifurcation`, `time`, `rig_df`, `rig_bif`). The three original configs are unchanged; `output/gui_steps`, the pptx and `build/` are kept.

## Results
### 1. Linear flutter speed (Table 1 section, no freeplay, `config_section_df`)
| quantity | FLAAP | reference | % | level |
|---|---|---|---|---|
| linear flutter speed [m/s] | 9.232 | 9.2 (paper's numerical model without the pitch polynomial, p.1637, Table 2) | +0.35 | other code (the authors' model, same equations) |
| same | 9.232 | 15.2 (experiment) | -39.3 | experiment (the rig has hardening) |

### 2. Uncalibrated section with freeplay (original configs, delta = 1 deg)
No reference exists for these (delta 1 deg is not the rig's gap). FLAAP: DF fold 1.875 m/s, flutter with zero stiffness inside the gap (K = 0) at 3.05 m/s, stable LCO from 1.875 to 9 m/s, amplitude 1.13 -> 1.66 delta, frequency 2.35 -> 2.98 Hz; time marching 4 / 6 / 8 m/s: LCO with peak 1.20 / 1.21 / 1.29 deg, 2.45 / 2.54 / 2.69 Hz; sweep up/down: LCO from 4 m/s, divergence at 9.5 and 10 m/s (the linear flutter speed 9.23). These are internal consistency (time marching = describing function within 4 %), not validation.

### 3. Rig surrogate: freeplay 3.57 deg, pitch stiffness calibrated to the measured U_f
Assumptions (list):
- C1. The pitch frequency is raised from 17.16 to 33.63 rad/s (5.3525 Hz) so that FLAAP's LINEAR flutter speed is the measured 15.2 m/s (calibration to a separately measured quantity; script not needed: the route reports V_f_linear = 15.200). Hardening is replaced by a linear stiffness 3.84 times larger.
- A2. Damping: diagonal Conner ratios (0.0113, 0.01626, 0.0115), not the measured full matrix of p.1638.
- A3. "Freeplay of about 3.57 deg" is taken as the half gap delta (Eq. 17 of the paper uses a boundary +-delta). Fixed before any comparison; the other reading (full gap) is tested below.
- A4. FLAAP RMS = rms of the flap rotation relative to the wing, mean removed, last 40 % of a 60 s record from a flap start of 2 delta; the paper does not define its RMS record.
- A5. Fig. 8 values: read from the page image at 400 dpi, +-0.01 in U/U_f, +-0.05 deg.

| quantity | FLAAP | experiment | % | paper's numerical model | % |
|---|---|---|---|---|---|
| linear flutter speed (U_f) | 15.200 (by calibration) | 15.2 | 0 (not a validation) | 15.1 | +0.7 |
| lowest speed of the LCO, decreasing-speed path [U/U_f] | 0.906 (time marching, step 0.012; DF fold 0.905) | 0.902 | +0.5 | 0.935 | -3.1 |
| first speed of the LCO, increasing-speed path [U/U_f] | 0.918 | 1.00 (jump 0.99 - 1.00) | **-8.2** | 1.00 | **-8.2** |
| flap RMS at U/U_f = 0.92 [deg] | 2.66 | 2.47 (interpolated, Fig. 8a) | +7.7 | | |
| flap RMS at 0.95 [deg] | 3.02 | 2.75 (interpolated) | **+9.8** | 3.03 at 0.935 | |
| flap RMS at 0.98 [deg] | 4.00 | 2.93 | **+36.5** | 3.25 at 1.00 | |
| LCO at U/U_f 1.00 - 1.09 | no bounded LCO: amplitude grows without limit from 15.23 m/s (1.002 U_f) | bounded LCO, RMS 3.1 - 3.4 deg up to 1.2 U_f | not comparable | bounded | |
| LCO at U/U_f 0.33 - 0.79 | **LCO exists** (DF 5 - 12 m/s, time marching 7.6 - 12.1 m/s) | none (RMS 0 between 0.5 and 0.9) | not comparable | none | |

Reading from `output/compare.txt` (time-marching windows: up 13.96 - 15.05 m/s, down 13.78 - 15.05 m/s; hysteresis width 0.012 U_f against about 0.09 in the experiment).

## Limits
- The hardening pitch spring and the full damping matrix of the rig cannot be given to FLAAP's section plant (one nonlinear element, diagonal damping). A linear surrogate calibrated to U_f reproduces the lower edge of the LCO (0.906 vs 0.902 U_f) but not the upper limit, the hysteresis width and the low-speed behaviour.
- No LCO amplitude of the paper exists apart from Fig. 8 (RMS of beta only, no frequency); no pitch or plunge amplitude is compared.
- The agreement of the lower edge is partly a consequence of calibrating U_f (the edge sits at about 0.9 U_f in many freeplay systems); it is not an independent confirmation of the physics.
- `validation/benchmarks.txt` is not in this working tree; no row added.

## 왜 안 맞는가
Rule: every compared quantity off by more than about 5 %.

### 1. Uncalibrated linear flutter speed -39 % vs the experiment (reference mismatch, confirmed by the paper)
The paper itself gives 9.2 m/s for the section without the pitch polynomial and 15.1 m/s with it (Table 2); FLAAP's 9.232 m/s matches the polynomial-free model (+0.35 %). The gap to the experiment is the missing hardening spring. Status: **confirmed by the paper (+64 % flutter speed due to hardening, p.1642); a missing physical input of FLAAP's section plant, not a numerical defect.** What would settle it in FLAAP: a section plant with a polynomial pitch stiffness together with the flap freeplay.

### 2. LCO at low speed (0.33 - 0.79 U_f) where the experiment has none; no bounded LCO above 1.00 U_f where the experiment has one up to 1.2 U_f
- Size: qualitative (existence).
- Cause candidates tested one at a time (`output/why_rig.txt`, DF windows [m/s]): baseline 5.0-12.0 and 13.75-14.75; damping x 0.5: one window 5.0-14.5 (LCO everywhere); damping x 2: windows 5.0-7.75 and 14.5-14.75 (low-speed LCO shrinks, upper window almost gone, V_f 15.31); f_alpha calibrated to 15.1: unchanged 5.0-12.0, upper edge 14.5; delta 1.785: unchanged windows; no calibration (Table 1): 5.0-9.0.
- None of these removes the low-speed LCO or bounds the amplitude above U_f. The mechanism: with the zero-stiffness gap the section flutters at V_f0 = 9.88 m/s (0.65 U_f); a linear pitch spring cannot limit the growth above U_f = 15.2. The experiment's pitch hardening (amplitude-dependent stiffness) changes both. Status: **candidate (hardening); not tested in FLAAP because the plant has one nonlinear element.** Is it a FLAAP defect? No, it is a model limit (missing input). Does the authors' own model with the polynomial reproduce the experiment? Yes: Fig. 8b has no low-speed LCO and a bounded LCO.

### 3. Increasing-path onset 0.918 vs 1.00 U_f (-8.2 %), hysteresis width 0.012 vs 0.09 U_f
- The start of the increasing sweep matters: the first LCO of the upward sweep from a flap start of 2 delta is at 0.918 (13.96 m/s); the decreasing path keeps the LCO to 0.906. The experiment's jump at 0.99 - 1.00 and the authors' own model (1.00) show a much wider subcritical window. Not tested: other start amplitudes (the sweep is continuation with the previous state). Status: **unknown**; probably linked to the hardening (candidate 2). What would settle it: the plant with hardening, or the experiment's start amplitude.

### 4. RMS +9.8 % at 0.95 U_f and +36.5 % at 0.98 U_f (and +7.7 % at 0.92)
- One change at a time (RMS at 0.92 / 0.95 / 0.98 U_f, baseline 2.66 / 3.02 / 4.00): delta 1.785 (3.57 as the FULL gap): 1.33 / 1.51 / 2.00 (RMS is proportional to delta; this would be -45 % vs the experiment, so the half-gap reading is the one consistent with the data, but my choice of the half gap was made before the comparison and is not independent proof); f_alpha calibrated to 15.1: 2.71 / 3.05 / 4.04 (+1 to +2 %); damping x 2: decay / 0.54 growing / 3.27 (the LCO nearly disappears); damping x 0.5: 2.88 / 3.26 / 4.49 (+8 to +12 %); no calibration: 2.95 / 3.09 / 3.39.
- The growth of RMS towards U_f in FLAAP (3.02 -> 4.00 -> unbounded) against a nearly flat experiment (2.75 -> 2.93 -> 3.1) is again the linear pitch spring near its own flutter speed (candidate 2). The relative flap RMS is used as the rig's RVDT measures the relative angle; the absolute angle (alpha + beta) at 0.95 U_f is 5.81 deg (+111 %), so it is not what the paper plots. Status: **candidate (hardening), damping unknown** (the damping x 0.5 / x 2 changes of the LCO are as large as the gap; the measured damping matrix is full and its off-diagonal terms cannot be given to FLAAP).

### 5. The root README row ("LCO vanishes at U/U_f 0.88 vs 0.90 test, appears at 0.94 vs 0.99")
These numbers are not reproduced by the current code and I found no script that produced them: current values are vanishes at 0.894 - 0.906 U_f (decreasing path; 0.882 decays), appears at 0.918 U_f. The main session should update that README row.
