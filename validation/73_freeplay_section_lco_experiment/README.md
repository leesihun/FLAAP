# 73 Freeplay LCO of a typical section against experimental and published LCO data

## What is validated
The limit-cycle oscillation (LCO) caused by freeplay in a typical wing section (plunge-pitch-flap or plunge-pitch), computed with FLAAP's `model freeplay`, `structure section` (Theodorsen aerodynamics in Roger/Jones lag form, exact piecewise-linear switching in time, describing function for the amplitude curve).
Two sources:

| part | what | reference level |
|---|---|---|
| A. Tang & Dowell 2016 (Aerospace 3(2):12, sect. 3.1) | NACA 0012 wing with flap, **flap** freeplay, Duke wind tunnel | **Experiment** (test) and the authors' own theory (Peters finite-state 2-D aerodynamics, "Duke code"). ZAERO curves in the paper are not used. |
| B. Wang, Wu & Yang 2021 (Appl. Sci. 11(2):741) | plunge-pitch section, **pitch** freeplay, 2-D LCO and 3-D LCO | **Another numerical code** (their state-space-iterating scheme SSI and Henon-RK45 integration of a minimum-state model). **Not an experiment.** |

Inputs, page numbers, SHA-256 of the two PDFs and the reading uncertainty of every figure value are in `input/reference_*.txt` and the two `reference_*_digitized.csv`. Reference numbers are typed only there; `scripts/compare.py` reads them back.

## How to run
From the repo root (each one call; all configs also open in Studio):
```
python -X utf8 FLAAP_main.py --config validation/73_freeplay_section_lco_experiment/input/config_tang_df.txt     # DF + time marching 6..25 m/s
python -X utf8 FLAAP_main.py --config validation/73_freeplay_section_lco_experiment/input/config_tang_bif.txt    # sweep up/down 1-30 m/s
python -X utf8 FLAAP_main.py --config validation/73_freeplay_section_lco_experiment/input/config_tang_onset.txt  # fine sweep 3-5.5 m/s
python -X utf8 FLAAP_main.py --config validation/73_freeplay_section_lco_experiment/input/config_tang_df_mh3625.txt   # input sensitivity (also _rho1180)
python -X utf8 FLAAP_main.py --config validation/73_freeplay_section_lco_experiment/input/config_wang_df.txt     # DF + 2-D LCO time marching (alpha0 = delta)
python -X utf8 FLAAP_main.py --config validation/73_freeplay_section_lco_experiment/input/config_wang_3d.txt     # 3-D LCO time marching (alpha0 = 5 delta)
python -X utf8 FLAAP_main.py --config validation/73_freeplay_section_lco_experiment/input/config_wang_time.txt   # 20 m/s time history
python -X utf8 validation/73_freeplay_section_lco_experiment/scripts/tang_linear.py     # flutter frequency, vacuum frequencies (Python API, same plant)
python -X utf8 validation/73_freeplay_section_lco_experiment/scripts/run_tang_api.py main fresh_h      # plunge-start sweep, all three DOF (API; also: main fresh_beta)
python -X utf8 validation/73_freeplay_section_lco_experiment/scripts/compare.py         # -> output/compare.txt, output/figures/compare_*.png
python -X utf8 validation/73_freeplay_section_lco_experiment/scripts/why_tang.py        # -> output/why_tang.txt  (one input change at a time)
python -X utf8 validation/73_freeplay_section_lco_experiment/scripts/why_wang_2d.py     # -> output/why_wang_2d.txt
```
All results below are from the current code (2026-12-16, with the 2026-12-14 freeplay fixes: pitch freeplay keys `freeplay_dof alpha`, `section_flap false`, flap rms output `flap_abs_rms_deg` / `flap_rel_rms_deg`). Full numbers: `output/compare.txt`.

## A. Tang & Dowell 2016 (experiment + their theory)

Input: Table 4 (p.12) per unit span, delta = 2.12 deg (half gap, p.11), freeplay zero stiffness inside the gap, K_beta 2.586 N m/rad outside.

| quantity | FLAAP | theory (paper) | % | test (paper) | % |
|---|---|---|---|---|---|
| coupled vacuum freq. plunge / pitch / flap [Hz] (Table 5) | 4.370 / 8.359 / 17.590 | 4.37 / 8.32 / 17.64 | 0.0 / +0.5 / -0.3 | 4.45 / 8.45 / 17.37 | -1.8 / -1.1 / +1.3 |
| linear flutter speed [m/s] | 27.68 | 27.3 | +1.4 | 26.5 | +4.4 |
| flutter frequency [Hz] | 6.03 | 6.05 | -0.4 | 6.25 | -3.5 |
| LCO onset [m/s], flap or plunge start, speed sweep down, step 0.1 | 4.0 (3.9 decays) | text 4.55; Fig. 5 points: none at 3.93, LCO at 4.38 | -12.1 vs text; inside the figure window | text 4.67; Fig. 5: LCO at 4.52, none at 4.38 | -14.3 vs text; -8.7 ... -11.5 vs figure |
| jump plunge -> flap branch [m/s], plunge start at each speed (API) | 14.0 - 14.25 | 14.1 | +0.2 (mid) | 13.26 | +6.5 (mid) |
| same, flap start 2 delta at each speed (API) | 12 - 13 | 14.1 | -11 (mid) | 13.26 | -6 (mid) |
| same, continuation up in speed (`config_tang_bif`) | 22.5 - 23.0 (hysteresis; drop back at 10.5 - 11.0 coming down) | 14.1 | +60 | 13.26 | +72 |
| flap-branch frequency 20 m/s [Hz] | 9.29 | 9.41 (Fig. 5 step) | -1.3 | 10.46 | -11.2 |
| plunge-branch frequency 6 / 10 m/s [Hz] | 4.50 / 4.68 | 4.46 / 4.76 | +0.9 / -1.6 | 4.46 / 4.71 | +0.9 / -0.6 |

Flap rms amplitude / (2 delta), paper normalisation (p.11), mean removed, last 40 % of 40 s, `config_tang_df` time marching from a flap start. Flap angle taken as the **absolute** angle alpha + beta (the 2026-12-14 correction); the relative angle beta is given for completeness. Theory/test values are read from the vector drawing of Fig. 5 (+-0.005, interpolated).

| V [m/s] | FLAAP abs | FLAAP rel | theory | % abs | % rel | test | % abs | % rel |
|---|---|---|---|---|---|---|---|---|
| 6 | 0.425 | 0.413 | 0.408 | +4.1 | +1.0 | 0.375 | +13.4 | +10.0 |
| 10 | 0.502 | 0.461 | 0.458 | +9.7 | +0.8 | 0.386 | +30.1 | +19.6 |
| 13 | 0.498 | 0.510 | 0.498 | -0.1 | +2.4 | 0.436 | +14.2 | +17.1 |
| 15 | 0.540 | 0.528 | 0.534 | +1.2 | -1.0 | 0.562 | -3.9 | -6.0 |
| 20 | 0.596 | 0.532 | 0.578 | +3.2 | -7.8 | 0.618 | -3.6 | -13.8 |
| 25 | 0.604 | 0.495 | 0.585 | +3.3 | -15.5 | 0.639 | -5.5 | -22.6 |

Mean |difference|: abs vs theory 3.6 %, rel vs theory 4.8 %; abs vs test 11.8 %, rel vs test 14.9 %. In the flap-dominated range (V >= 15): abs vs theory 2.6 %, vs test 4.3 %; rel vs theory 8.1 %, vs test 14.2 %.

Plunge and pitch rms (API run `run_tang_api.py main fresh_h`, plunge / (2 delta b), pitch / (2 delta)), FLAAP | theory | test:

| V | plunge | % theory / % test | pitch | % theory / % test |
|---|---|---|---|---|
| 10 | 0.312 / 0.279 / 0.252 | +11.8 / +23.8 | 0.062 / 0.058 / 0.020 | +6.9 / +210 |
| 20 | 0.056 / 0.058 / 0.093 | -3.4 / -39.8 | 0.128 / 0.127 / 0.068 | +0.8 / +88 |
| 25 | 0.120 / 0.139 / 0.153 | -13.7 / -21.6 | 0.172 / 0.186 / 0.142 | -7.5 / +21.1 |

Figure: `output/figures/compare_tang_fig5.png`.

Not comparable: above the linear flutter speed FLAAP (small start) keeps a bounded 9 Hz LCO up to 30 m/s (flap rms 0.60), the paper's theory and test grow without bound ("catastrophic") at 27.4 / 25.6 m/s. FLAAP's model is bistable there (small start: bounded LCO; large start: divergence), so the result depends on the start and the paper does not give its start. Not a validated quantity.

### Assumptions (A1-A9 of the data collection, summary)
1. Pitching mass per span m_W = 1.73 kg/m (Table 4); total plunging mass 3.525 kg/m, not the printed 3.625: the components of Table 4 add to 3.525 and only this value gives the coupled plunge frequency 4.370 Hz = Table 5 (4.37). The printed 3.625 is run as a sensitivity (flutter 28.41 m/s, +7.2 % vs test).
2. Air density is not given: 1.225 kg/m^3. rho 1.18 gives 28.11, 1.20 gives 27.91 m/s.
3. Damping: Table 4 half-power ratios on the diagonal (how the paper's code applies them is not stated).
4. Freeplay: zero stiffness inside the gap, K_beta outside (leaf spring stiffness outside the gap taken as the Table 4 value), no preload; plunge limiter and tunnel walls not modelled.
5. Aerodynamics: 2-D Theodorsen in Jones 2-lag form (incompressible); the paper's theory is Peters finite state. Not adjusted.
6. alpha0 = 0 only; the nonzero alpha0 results of the paper (its Fig. 6) are not an input of the section plant and were not run.
7. Time marching starts: `config_tang_*` use a flap start of 2 delta; the paper does not say which start its theory used.
Nothing was tuned to a compared quantity.

## B. Wang, Wu & Yang 2021 (another code, not experiment)

Input: Table A1 (p.23-24) divided by the span L = 0.4 m (eq. 13: structure per unit span), rho = 1.225, half gap delta = 0.05 deg (2 delta = 0.1 deg), pitch freeplay, damping as dashpots converted to ratios, only the pitch angle non-zero initially. Amplitude = half peak-to-peak of the pitch angle / delta (the paper does not define "non-dimensional amplitude"; this definition reproduces its 3-D value). "3-D LCO" = the motion crosses the whole gap and both outer spring regions; "2-D LCO" = two stiffness regions only.

| quantity | FLAAP | paper | % |
|---|---|---|---|
| linear flutter speed [m/s] (paper reads the 3-D LCO end, p.21; no printed linear value) | 26.167 | about 26.0 | +0.6 |
| LCO frequency at 26 m/s [Hz] (DF) | 5.245 | 5.22 | +0.5 |
| 3-D LCO onset [m/s] (DF fold, step 0.25) | 12.5 | 12.4 | +0.8 |
| 3-D amplitude at the fold | 3.02 | 2.48 - 2.85 (depends on start) | +6 ... +22 |
| 3-D amplitude 20 m/s, time marching alpha0 = 5 delta | 7.378 | 7.22 - 7.27 (text); Fig. 24: 7.27 | +1.5 ... +2.2 |
| 3-D frequency 20 m/s [Hz] | 4.991 | 4.98 | +0.2 |
| 2-D amplitude 20 m/s | 0.3252 | text **0.46**; **Fig. 24 (SSI): 0.322** | **-29.3 vs text**; **+1.1 vs Fig. 24** |
| 2-D frequency 20 m/s [Hz] | 4.249 | 4.26 | -0.3 |
| 2-D amplitude at 23 m/s (end of the branch) | 0.4924 (kind "irregular") | text 0.487 (23.0 m/s) | +1.1 |
| 2-D frequency at 23 m/s [Hz] | 4.200 | text 3.76 | +11.7 |
| lowest speed with a 2-D LCO [m/s] | 13.0 (12.5 decays, alpha0 = delta) | 12.2 | +6.6 |

Amplitude versus speed against Fig. 24 (SSI curves read from the vector drawing, about 2 %; `reference_wang2021_fig24_digitized.csv`):

| V [m/s] | 3-D FLAAP time marching | 3-D FLAAP DF | 3-D Fig. 24 (upper / lower) | % TM | % DF | 2-D FLAAP | 2-D Fig. 24 | % |
|---|---|---|---|---|---|---|---|---|
| 13 | start fell to the 2-D LCO (0.113) | 3.301 | 3.34 / 3.02 | n/a | +4.0 (vs mean) | 0.1132 | 0.1195 | -5.3 |
| 14 | 3.750 | 3.687 | 3.72 / 3.72 | +0.9 | -0.8 | 0.1395 | 0.1371 | +1.7 |
| 16 | 4.552 | 4.487 | 4.55 / 4.45 | +1.2 | -0.3 | 0.1948 | 0.1919 | +1.5 |
| 18 | 5.641 | 5.575 | 5.56 / 5.56 | +1.5 | +0.3 | 0.2567 | 0.2510 | +2.3 |
| 20 | 7.378 | 7.312 | 7.27 / 7.27 | +1.5 | +0.6 | 0.3252 | 0.3215 | +1.1 |
| 22 | 10.735 | 10.670 | 10.48 / 10.48 | +2.5 | +1.9 | 0.3994 | 0.3949 | +1.1 |
| 24 | 20.235 | 20.172 | 19.18 / 19.18 | +5.5 | +5.2 | | | |
| 25.5 | | 64.6 | 54.5 | | +18.5 | | | |
| 26.0 | | 257 | 123 | | +109 | | | |

Figure: `output/figures/compare_wang_fig24.png`. The paper's own text value 0.46 and its Fig. 24 disagree with each other; the Fig. 24 value is the one FLAAP matches (see below).

Assumptions: Wang inputs W1-W6 (span division by L, sign of S, damping as dashpots, delta = 0.05 deg). Aerodynamics: FLAAP Theodorsen (Jones 2-lag), the paper uses its own minimum-state fit. 20 s records, window t > 14 s. The paper's frequency figure (Fig. 25) cannot be calibrated (tick labels are offset from the curves), so only the text frequencies are used. Fig. 24 uncertainty is about 2 % (log axis).

## Limits
- Part A: the plunge limiter and tunnel effects of the rig are not modelled; the flap angle definition of the paper's theory (absolute or relative) is not stated; the start used for the theory curves is not stated; the amplitude comparison for plunge and pitch is by API runs of the same plant, not by a config (the route writes only the hinge amplitude and the flap rms).
- Part A: Fig. 5 values are read from a vector drawing (+-0.005); the frequency panel is a staircase (+-0.1 Hz). Nonzero alpha0, the all-movable tail (Tang sect. 3.2) are not run (inputs missing; see `validation/research/run_2026-12-13/freeplay_exp/FINDINGS.md`).
- Part B is a comparison with another code. A match within 2 % shows that FLAAP reproduces the published numerical solution of the same equations; it does not show agreement with an experiment.
- `validation/benchmarks.txt` and `validation/_benchmarks.py` are not in this working tree, so no benchmark rows were added. Nothing was registered in `validation/_layout.py`.

## 왜 안 맞는가
Rule: every compared quantity off by more than about 5 %.

### 1. Wang 2-D amplitude at 20 m/s: -29.3 % vs text 0.46 (resolved: reference problem), +1.1 % vs Fig. 24
- Size: 0.325 (FLAAP) vs 0.46 (text p.20) and 0.322 (Fig. 24, p.22).
- Reference check: I rendered Fig. 24 (page 22) at 200 dpi: the 2-D curve crosses 20 m/s about halfway between 10^-1 and 10^0 (about 0.3); the vector extraction gives 0.322, and its end points match the text values 0.082 (12.2 m/s) and 0.487 (23.0 m/s). 0.46 contradicts the paper's own figure. Status: **confirmed reference inconsistency** (the value that FLAAP matches is the figure value). Candidate for the origin of 0.46: confusion with the fixed point x_{0,4} about 0.45 deg/s of the same paragraph (guess, not verified).
- Amplitude-definition candidates on the same FLAAP time history (`output/why_wang_2d.txt`, alpha / delta, window t > 14 s): half peak-to-peak 0.325, max-mean 0.370, mean-min 0.280, rms (mean removed) 0.228, first harmonic 0.209, max |alpha| 1.322, rms with mean 0.979. None gives 0.46 (nearest, max-mean 0.370, is still -20 %).
- Other candidates, one change each (20 m/s): start 0.5 delta or 2 delta: 0.325 (no change); t_end 40 s or dt 0.0005: 0.325; rho 1.18 / 1.30: 0.312 / 0.346 (-4 % / +6.5 %); damping x 2: 0.298 (-8.4 %); zero damping: 0.444 but the response is "irregular" (not a clean 2-D LCO) and the paper has dashpots (Table A1); c.g. offset x_alpha 0.05 or 0.15: the 2-D LCO decays. None of these is the paper's setup, so none is a cause.
- Earlier run (2026-12-14, not repeated now): the paper's own Table 2 aerodynamic matrices in a custom model give 0.319 at 20 m/s and 3-D 7.228, i.e. also not 0.46.
- Other published codes: none available. Classification: **reference uncertainty / misprint in the text, not a FLAAP defect.**

### 2. Wang 3-D amplitude near the end of the branch: +5.5 % at 24 m/s, +18.5 % at 25.5, +109 % at 26.0 (DF)
- The amplitude grows without bound as the speed approaches the flutter speed. FLAAP's linear flutter speed is 26.17, the paper's is about 26.0 (+0.6 %). Diagnostic (not an input change): compare at equal distance from each model's own flutter speed (FLAAP at V - 0.17): -2.4 / -3.6 / -2.9 % at 24.5 / 25.0 / 25.5 m/s; +25 % at 26.0. So the gap is a **sensitivity to a 0.6 % flutter-speed difference** (aerodynamic fit: Jones 2-lag vs the paper's Roger/Karpel fit) and the paper's lag poles are not even consistent (-0.08 / -0.06, p.12 vs Fig. 10). Status: candidate (equal-distance diagnostic closes all but the last point); limit of a steep branch, not a defect.
- At 13 m/s and in the fold the 3-D amplitude depends on the start (the paper says so, 12.2 - 13.5 m/s); with alpha0 = 5 delta FLAAP falls into the 2-D LCO at 13 m/s. DF fold amplitude 3.02 vs 2.48 - 2.85: **start / onset sensitivity**.

### 3. Wang 2-D frequency at 23 m/s: +11.7 % vs 3.76 Hz; 2-D onset 13.0 vs 12.2 m/s (+6.6 %); 13 m/s amplitude -5.3 %
- These are at the two ends of the 2-D branch, where the LCO is about to disappear (FLAAP classifies 23 m/s as "irregular"; 12.5 m/s decays). The paper's frequency drops steeply at 23.0 (3.76 Hz) while FLAAP's is 4.20 Hz up to 22 m/s and 4.20 at 23. Status: **unknown**. Not tested: the paper's text frequencies at the ends cannot be separated from the iteration scheme of the paper. What would settle it: Wang's Fig. 25 calibrated (tick labels offset) or the raw data.

### 4. Tang LCO onset: -12 % vs text 4.55 (theory), -14 % vs 4.67 (test); -9 ... -11 % vs the test points of Fig. 5
- FLAAP 4.0 m/s (sweep down; the DF fold is also 4.0). The paper's text contradicts its own Fig. 5 (theory flap rms 0.005 at 3.93 m/s and 0.38 at 4.38 m/s, so the theory onset is inside 3.93 - 4.38, and FLAAP is inside that window). Reference problem **partly confirmed** (text vs figure). The experiment starts at 4.38 - 4.52 (figure), i.e. above the paper's own theory: a theory-vs-test gap that FLAAP shares.
- Start dependence (my runs): plunge start gives LCO from 4.0, flap start from 5.1 (sweep up, step 0.1), sweep down from the flap branch keeps the LCO to 4.0. The paper does not give the start of its theory.
- Input changes (`output/why_tang.txt`, DF fold): Mh 3.625, rho 1.18/1.30, K_beta, f_alpha, f_h changes: fold stays 4.0; flap damping x 2: 4.5; flap damping 0: 3.0; all damping 0: 1.0. Only damping moves the onset (-75 % ... +12 %). Status: **candidate: how the paper's code applies the damping** (not stated; 5 damping definitions earlier tested on the 25 m/s amplitude, not on the onset).

### 5. Tang jump plunge -> flap branch: depends on the start (14.0-14.25 / 12-13 / 22.5-23)
- The jump speed is not a unique number in a bistable system: plunge start gives 14.1 (+0.2 % vs theory 14.1, +6.5 % vs test 13.26); flap start 12 - 13; continuation of the plunge LCO up in speed 22.5 - 23. The paper does not describe its test procedure for this transition nor the start of its theory. Status: **start sensitivity, unknown which one the paper used.** Not a FLAAP defect. What would settle it: the paper's procedure (Duke technical report).

### 6. Tang flap rms: +9.7 % (10 m/s) vs theory and +13 ... +30 % at 6, 10, 13 m/s vs test (abs)
- With the absolute angle the flap-dominated range (V >= 15) is within 1.2 ... 3.3 % of the theory and -3.6 ... -5.5 % of the test at 15 - 25 m/s. In the plunge-dominated range (V <= 13) the relative angle fits the theory better (+0.8 ... +2.4 %) than the absolute (+9.7 % at 10 m/s). So neither angle definition fits the whole curve; status of the "absolute angle" cause: **confirmed only for V >= 15** (the change closes the 25 m/s gap: relative -15.5 % -> absolute +3.3 %), **open for V <= 13**.
- The test curve in the plunge-dominated range is 20 - 30 % below the paper's own theory (0.386 vs 0.458 at 10 m/s): a **theory-vs-test gap of the paper itself**.
- One change at a time (`output/why_tang.txt`, A10 / A20 / A25 baseline 0.502 / 0.596 / 0.604): flap natural frequency x 1.1: 0.477 / 0.555 / 0.571; x 0.9: 0.535 / 0.657 / 0.652; Mh 3.625: 0.496 / 0.602 / 0.612; rho 1.18: 0.503 / 0.594 / 0.604; pitch frequency x 1.05: 0.486 / 0.620 / 0.634. None reaches 0.386 at 10 m/s. Flap damping 0 gives 0.385 at 10 m/s but the state is a decayed / 7.1 Hz response, not the 4.7 Hz LCO: a coincidence, not a match. Earlier (2026-12-14, not repeated): Peters finite-state aerodynamics N 4 - 10, 4-lag fit, five damping definitions, integrator and record length did not move the 25 m/s relative amplitude out of 0.49 - 0.52.

### 7. Tang pitch and plunge rms vs test: pitch +88 % (20 m/s), +210 % (10 m/s); plunge -40 % (20 m/s), +24 % (10 m/s)
- The paper's own theory shows the same gaps against its test (pitch 0.127 vs test 0.068 at 20 m/s; plunge 0.058 vs 0.093); FLAAP matches the theory within 0.8 - 14 % (pitch: +6.9 / +0.8 / -7.5 %; plunge: +11.8 / -3.4 / -13.7 %). So these gaps are a **theory-vs-test gap of the paper (rig effects such as the plunge limiter or pitch spring non-linearity are not modelled by either)**. Status: unknown cause; what would settle it: the rig description of the Duke tunnel (limiter stiffness) and a model with that limiter.

### 8. Tang flap-branch frequency: -11.2 % vs test (20 m/s; -12.8 % at 25 m/s)
- The paper's own theory gives 9 - 9.5 Hz against 10 - 10.5 Hz in the test (-9 %), and FLAAP matches the theory (-1.3 %). Input changes move FLAAP's 20 m/s frequency by at most +5.5 %: pitch frequency x 1.05 -> 9.80 Hz; flap damping 0 -> 9.78 Hz; Mh 3.625 -> 9.30; rho 1.18 -> 9.30; flap frequency x 1.1 / x 0.9 -> 9.24 / 9.33. None reaches 10.46 Hz. Status: **unknown; theory limit shared with the paper's own theory.** What would settle it: a measured flap-branch pitch frequency in the test or the effective flap stiffness of the leaf spring in contact (not in the paper).

### 9. Tang linear flutter speed +4.4 % vs test (within 5 %, for the record)
- Input uncertainty: Mh 3.625: 28.41 (+7.2 %); rho 1.18: 28.11 (+6.1 %); rho 1.30: 27.01 (+1.9 %). The paper's own theory is +3.0 % above its test. Not a defect; input uncertainty of the order of +-0.5 m/s plus the theory's own gap.
