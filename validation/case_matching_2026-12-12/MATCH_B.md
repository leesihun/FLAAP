# MATCH_B - input / reference matching, slots B1-B6 (2026-12-12)

Slots (B1-B6 = brief slots 1-6): B1 discrete gust, B2 continuous gust, B3 trim (with control reversal and divergence), B4 maneuver loads, B5 whirl flutter forward propeller disk, B6 whirl flutter VTOL.
Each slot has a simple and a complex entry. **Nothing was run**: no solver was started. Every FLAAP number below was already on disk (path given); every reference number is copied from a repo file (path and line/page given). DC3 reference numbers are the one exception in form: they exist only as PNG tables, transcribed by eye, and are marked as such.

Status words: VALIDATED-experiment, VALIDATED-other-code, BETA-feature-exists-no-validation, NO-INPUT. "Validated" here means: a real input, a reference number from a repo file, and a recorded FLAAP result with the error computed from the two. It says nothing about whether the error is acceptable.

## 0. Read first (caveats for every row)

1. **The worktree is not clean and the registry is gone.** `validation/benchmarks.txt`, `validation/_layout.py`, `validation/report.py` and the old per-case script folders (`validation/bah_wing`, `validation/propeller_whirl`, `validation/nasa_tp1685`, `validation/fsw_airplane`, ...) are not in the tree. Scripts quoted in `README.md` (e.g. `bah_gust_ha146a.py`, `tnd1807_whirl.py`) cannot be re-run. Where a README number has no script and no deck behind it, it is quoted as a README statement, not as a reproducible result. Nothing was registered in `benchmarks.txt` (file absent, and not requested).
2. **HA146 naming corrected.** The 2026-12-11 hand-off labelled HA146B/C the other way round. Per the MSC guide (`validation/gui_2026-12-10/sources/msc_aeroelastic_2023_1.pdf`): HA146A = discrete (square-edge) gust on the BAH wing, HA146B = transient roll due to aileron, HA146C = random (continuous) gust.
3. **MSC examples exist only as printed listings.** The HA146 decks are not in the repo as bulk files. HA144A / HA144D decks in `configs/trim/ex15`, `ex16` were written from the guide's listings by a script that is no longer in the tree; transcription errors cannot be excluded (agreement of the trim values is the check).
4. **Private data excluded.** `validation/muav`, `G:\MUAV`: not used, not copied.
5. **No ppt was built.** `ppt/` holds only `.gitkeep`; `output/` is empty (`.gitkeep`) in all new folders because no solver was run. The results quoted are earlier runs in the repo `output/`.
6. **Divergence is not control reversal.** Divergence (static, TP-1685 experiment) and reversal are different roots; see section 3.

## 1. Summary table

Studio location for all rows: http://127.0.0.1:8765/#job, task cards from `flaap/launcher/specs.py:2968` (TASKS).

| # | slot | entry | status | input (new folder) | reference (level) | FLAAP on disk | error | Studio task / method |
|---|---|---|---|---|---|---|---|---|
| B1s | discrete gust, simple | BAH wing, MSC HA146A (SOL 146, 1-cos/square gust) | NO-INPUT (no runnable deck; pointer only) | `validation/20_gust_discrete_simple_ha146a/` | peak R3 at POINT-ID 11 (SPC force) 2.757133E+08 in-lb at 0.425 s, MSC guide Listing 9-3 PDF p.678-681 (other code) | none on disk. README.md:397 claims -0.3 % but script and deck are gone, not reproducible | not computable here | Gust: gust / discrete |
| B1c | discrete gust, complex | DLR LoadsKernel DC-3, mass M3, H = 23 m 1-cos gust | BETA-feature-exists-no-validation (input real, reference figure-only) | `validation/21_gust_discrete_complex_dc3_h23/` | none numeric. Mx(t) only as PNG of LoadsKernel itself; CS-25 U_ds table is an input | none (no FLAAP DC3 aero config, no run) | not computable | Gust: gust / discrete |
| B2s | continuous gust, simple | pyNastran BAH monpnt3, SOL 146 random gust, GUST 3002, 10 frequencies | BETA / blocked (input and f06 reference present; FLAAP cannot import it) | `validation/22_gust_continuous_simple_bah_monpnt3/` | f06 integrated loads AEROSG2D CZ, 0-10 Hz, e.g. 5 Hz GUST column real -2.789152E+04 / imag -7.010097E+04 (other code) | none | not computable. Blocker: MONPNT3 rotated ACSID not supported (`input_reselection_2026-12-11/README.md` lines 25, 55); PSD / RMS only in the binary op2 | Gust: gust / continuous |
| B2s' | continuous gust, simple (alternative) | MSC HA146C random gust, BAH wing | NO-INPUT (deck only in the PDF) | no folder (see section 4) | RMS bending A-bar 20,502 lb-sec, N0 1.620 Hz (PDF listing text, lines ~2335-2345 of extraction; XY summary RMS 2.050194E+04, 1.620235 Hz) (other code) | none | not computable | Gust: gust / continuous |
| B2c | continuous gust, complex | - | NO-INPUT | - | - | - | - | - |
| B3s | trim, simple | FSW airplane HA144A (SOL 144), 1 g level flight, M 0.9, q 40 and 1200 psf | VALIDATED-other-code (trim alpha / elevator) | `validation/40_trim_static_ha144a_sol144/` | q 40: ANGLEA 1.691910E-01 rad (9.693930 deg), ELEV 4.924567E-01 rad (28.215691 deg); q 1200: ANGLEA 1.373015E-03 rad (0.078668 deg), ELEV 1.932495E-02 rad (1.107238 deg); guide Listing 7-2, PDF p.235 / 243 (other code) | q 40: alpha 9.695502, elev 28.20912 deg; q 1200: alpha 0.0800863, elev 1.100406 deg (`output/studio_gui_20261210_T_2_TRIM40_125418/results.txt`, `..._TRIM1200_125446/results.txt`) | q 40: alpha +0.016 %, elev -0.023 %; q 1200: alpha +1.80 % (of 0.079 deg), elev -0.617 % | Trim: trim / static (+ trim / derivatives) |
| B3s2 | trim, simple (steady roll) | FSW airplane with fin, HA144D steady-roll trim, M 0.9, q 1200 | VALIDATED-other-code | `validation/41_trim_steady_roll_ha144d_sol144/` | SIDES -1.823546E-02 rad, ROLL 2.600432E-01, AILERON 4.363320E-01, RUDDER 2.058725E-02 (Listing 7-17, PDF p.310) (other code) | rudder 0.02057208, beta -0.01857746, roll rate 0.2603025 (`output/bench_ha144d_trim1_rudder/results.txt` lines 109-113) | rudder -0.074 %, roll rate +0.100 %, beta -1.88 % | Trim: trim / static |
| B3d | divergence | NASA TP-1685 swept plate wings A4 / A8, sweep -15 / -30 deg | BETA-feature-exists-no-validation (input and experiment reference matched; FLAAP over-predicts; not claimed validated) | `validation/50_divergence_static_nasa_tp1685/` | q_D exp 3.20 / 1.60 / 2.50 / 1.20 kPa (experiment, quoted from `output/bench_nasa_div_A4_m15/script.log` lines 39-52; NASA report not in repo) | 3.357 / 1.832 / 2.738 / 1.356 kPa (`output/studio_nasa_tp1685_*`) | +4.9 / +14.5 / +9.5 / +13.0 % | Trim: trim / divergence |
| B3r | control reversal | - | NO-INPUT with an experiment. Only analytic / consistency checks exist (`validation/check_reversal.py`, S-R-D demo) | - | - | - | - | Trim: trim / control |
| B3c | trim, complex | DLR LoadsKernel DC-3, M3, TAS 70 m/s, FL000, nz 1 / -1 / 2.5 | BETA-feature-exists-no-validation (input real, reference table real but figure-only; no FLAAP aero/trim run) | `validation/42_trim_complex_dc3_sol144/` | Nastran SOL144 vs LoadsKernel trim alpha table (deg, transcribed by eye from `alpha_trim.png`); e.g. nz 1 rigid 1.271 (NA) / 1.275 (LK), flexible 1.639 / 1.614 (other code) | none. Only the structure (MGG / KGG / GM) matches the public matrices to 1e-16 (`input_reselection_2026-12-11/configs/config_DC3-M3-modal.txt`) | not computable | Trim: trim / static (+ trim / loads for nz case) |
| B4s | maneuver loads, simple | BAH wing aileron transient roll, MSC HA146B (and static HA144B) | NO-INPUT (deck only in the PDF) | `validation/30_maneuver_simple_ha146b/` | pb/2Va 0.197 (HA146B dynamic) vs 0.203 (HA144B static), guide text (other code) | none (no config, no run) | not computable | Maneuver: maneuver / abrupt or Trim: trim / static (roll) |
| B4c | maneuver loads, complex | DLR LoadsKernel DC-3 maneuvers JCL: level, pushdown nz -1, pullup 2.5, roll right / left p = +-0.349 rad/s | BETA-feature-exists-no-validation (input real; reference for nz states shared with B3c; none for loads / roll) | `validation/31_maneuver_complex_dc3/` | alpha for the three nz states (as B3c); Mx / My envelopes figure-only; roll cases: no reference | none | not computable | Trim: trim / loads (trimmed nz states are static cases; FLAAP `maneuver` is the CS-25.331 time-domain route, not the same thing) |
| B5s | whirl forward, simple | NASA TN D-1807 gimballed propeller | NO-INPUT (experiment exists, no runnable input in the tree) | - | experiment exists; numbers only as README aggregates | README.md:363, 395 only | README claims: strip theory V_f -30 % mean (-49 ... -20 %), f +12 %; with measured statics V_f +4 %. Not reproducible: `validation/propeller_whirl` and its script are gone | Whirl: whirl / forward |
| B5c | whirl forward, complex | - | NO-INPUT | - | - | - | - | Whirl: whirl / forward or airframe |
| B6s | whirl VTOL, simple | tilt-rotor / VTOL, rotor axis upward | NO-INPUT (feature exists, no reference) | - | none for `mode upward` (README.md:395: "No tilt-rotor experiment compared") | - | - | Whirl: whirl / upward |
| B6c | whirl VTOL, complex | - | NO-INPUT | - | - | - | - | Whirl: whirl / airframe |

## 2. Per-row notes

### B1 Discrete gust
- **B1s (HA146A).** Input is a printed listing only (Listing 9-1 / 9-2, PDF pp.673-681). I did not transcribe the bulk data: an invented-by-hand deck without the original would silently become a "reference deck". Reference recorded in the folder. Caveat on the reference quantity: the row at t = 0.425 s is in the table "FORCES OF SINGLE-POINT CONSTRAINT, POINT-ID 11" (columns T1..R3); reading R3 as the wing-root bending moment follows README.md:397 and was not re-read in the guide's prose. The README's "-0.3 %" (FLAAP 2.750e8) is not reproducible because `validation/bah_wing/bah_gust_ha146a.py` is absent; it is not counted as a FLAAP result.
- **B1c (DC3 H23).** `jcl_dc3_gust_H23.py` is a real, complete load-case definition (CS-25 limit gust H = 23 m, U_ds from the CS-25 table, dt 0.01 s, t_final 2 s). The reference in the repo is a PNG of Loads Kernel's own Mx(t); no MSC Nastran SOL146 result for DC3 exists in the repo. So even a finished FLAAP run could only be compared code-to-LoadsKernel, by reading a plot.

### B2 Continuous gust
- **B2s (BAH monpnt3)**: the only complete public input with a Nastran SOL 146 f06 next to it that is already secured. The f06 carries frequency-domain integrated aero loads (not PSD / RMS). FLAAP's Nastran aero import refuses the rotated ACSID, so no run is possible without a code change, which this pass must not do. The excerpt in the folder is lines 794-826 of the f06.
- **B2s' (HA146C)**: the more informative reference (A-bar 20,502 lb-sec, N0 1.620 Hz) but the deck is again only in the PDF; no folder was created.
- **B2c**: no separate complex continuous-gust model exists; DC3 would need a Loads Kernel continuous-gust JCL, and none is in the secured set (only the H23 discrete one).

### B3 Trim, divergence, reversal
- B3s / B3s2 are the only rows in this batch that meet the "validated" definition above: real input in the repo, reference from the guide's printed results, FLAAP numbers on disk. They are code-to-code against a transcribed deck; not an experiment.
- Restrained / inertial derivatives and the M 1.3 elevator (-10 %) are known gaps recorded in README.md lines 366 / 398 and in `40_trim_static_ha144a_sol144/input/reference_msc_nastran_ha144a.txt`; the trim-alpha agreement says nothing about them.
- B3d is classed BETA even though an experiment exists, because: E = 71 GPa is assumed (README.md:392), the NASA report is not in the repo (values read from a validation log, 2-3 digits), the geometry configs here were reconstructed (preflight-checked, not run), and the error is systematic (+5 ... +15 %).
- B3r: **no control-reversal experiment** in the repo. `validation/check_reversal.py` checks root-search logic ("a divergence pole is not a control-reversal zero"); it is explicitly not an aerodynamic accuracy test.
- B3c: only the DC3 structure is verified in FLAAP. The aero set (CAERO1, W2GJ DMI, AESURF) was never imported. The alpha table gives a Nastran-vs-LoadsKernel agreement of 0.004 deg (rigid nz 1) ... 0.025 deg (flexible nz 1), by-eye transcription from the PNG.

### B4 Maneuver loads
- HA146B is a dynamic transient roll; the closest FLAAP route is the static roll trim (HA144B-like), and the pb/2Va numbers are the only quantity in the guide's text. No config ships for it.
- The shipped `configs/maneuver/ex1`, `ex2` are consistency demos with no external reference; they were not substituted.
- DC3 maneuver cases (LoadsKernel) are quasi-steady trimmed states. They need `trim / loads` rather than the CS-25.331 `maneuver` route.

### B5-B6 Whirl flutter
- Forward (D-1807): the experiment is real (55 flutter points in the published paper) and README.md:363 / 395 state FLAAP's accuracy, but the table of the 55 points, the case script and the model parameters are not in the tree, so no matching input / reference pair can be built without invention. `configs/whirl/ex1..ex6` are illustrative, no reference.
- VTOL / `mode upward`: README.md:395 says plainly that no tilt-rotor experiment was compared. Airplane-mode proprotor references (TP-1047 / WRATS) have no input files in the repo. Studio card Whirl exists; nothing to match.
- No complex entry exists for either: `mode airframe` has no reference.

## 3. Folders created (`validation/`)

Each has `input/`, `output/` (`.gitkeep`), `ppt/` (`.gitkeep`):

| folder | what input/ holds |
|---|---|
| `40_trim_static_ha144a_sol144` | ha144a.bdf, config trim1 q40, trim2 q1200, derivatives q40, reference_msc_nastran_ha144a.txt |
| `41_trim_steady_roll_ha144d_sol144` | ha144d.bdf, config trim1 steady roll, derivs q1200, reference_msc_nastran_ha144d.txt |
| `50_divergence_static_nasa_tp1685` | 4 divergence configs (A4/A8 x 15/30 deg), reference_nasa_tp1685.txt |
| `42_trim_complex_dc3_sol144` | jcl_dc3_trim.py, INPUT_SOURCE.txt, reference text + 2 PNG |
| `21_gust_discrete_complex_dc3_h23` | jcl_dc3_gust_H23.py, INPUT_SOURCE.txt, reference text + 2 PNG |
| `31_maneuver_complex_dc3` | jcl_dc3_maneuvers.py, INPUT_SOURCE.txt, reference text |
| `20_gust_discrete_simple_ha146a` | INPUT_SOURCE.txt (pointer, NO-INPUT), reference text |
| `22_gust_continuous_simple_bah_monpnt3` | .bdf, 3 .dat, f06 excerpt, INPUT_SOURCE.txt (blocked), reference text |
| `30_maneuver_simple_ha146b` | INPUT_SOURCE.txt (pointer, NO-INPUT), reference text |

Checks performed: config preflight (`--check`) passed for HA144A trim1 / trim2, HA144D trim1, and all four TP-1685 divergence configs. Nothing else was run.

## 4. Not done / open

- No folder for B2s' (HA146C), B3r, B5s, B6s: no input exists; the rows above say why.
- DC3 alpha table is transcribed by eye from a PNG; re-read against `validation/input_reselection_2026-12-11/sources/dc3_loadskernel/doc/tutorials/images/alpha_trim.png` before using in a report.
- Transcribing Listing 9-2 (HA146A) and the HA146B / C decks from the PDF, writing a FLAAP DC3 aero/trim config, and lifting the ACSID restriction for BAH monpnt3 are the three steps that would turn the NO-INPUT / blocked rows into real comparisons. None was started.
- `flaap/` and `configs/` were not modified; `benchmarks.txt` was not touched.
