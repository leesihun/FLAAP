# MATCH_A - input / reference matching, slots 1-5 (2026-12-12)

Slots: 1 subsonic flutter, 2 transonic flutter, 3 supersonic flutter, 4 ASE, 5 freeplay LCO.
Each slot has a simple and a complex entry. Nothing was run: no solver was started. Every FLAAP number below was already on disk (path given); every reference number is copied from a repo file (path and line given) or from the local mAEWing2 clone (path given). The only computations are the percent errors and the derived frequency `freq_ratio * 239.3 / 2 pi`. 한글 요약: 이 문서는 실행 입력과 기준값을 짝짓기만 한 것이며 새 계산은 없다. 기준값 없는 칸은 NO-INPUT 으로 표시했다.

Status words: VALIDATED-experiment, VALIDATED-other-code, BETA-feature-exists-no-validation, NO-INPUT.
"Validated" here means: a real input, a reference number from a repo file, and a recorded FLAAP result with the error computed from the two. It says nothing about whether the error is acceptable; where the error is large the row says so.

## 0. Read first (caveats that apply to every row)

1. **Worktree is not clean.** `validation/benchmarks.txt`, `validation/_layout.py`, `validation/report.py`, `validation/REPORT.md` and the per-case script folders (`validation/maewing2`, `validation/swept15_plate`, `validation/typical_section/*.py`, `validation/muav`) are not in the worktree (staged renames, then deleted: `git status` shows `RD`). Where this file cites `REPORT.md` it means the git-index copy (`git show :validation/REPORT.md`). The old registry results are read from `output/benchmark_summary.json` (232 rows, 2026-12-06), not from `benchmarks.txt`. Nothing was registered in `benchmarks.txt`.
2. **AGARD 445.6 inputs use measured frequencies and a corrected density.** All AGARD configs run `experimental_frequencies true` (measured GVT 9.60 / 38.10 / 50.70 / 98.50 Hz, `flaap/models/agard445.py:79-84`) and the density is test density x (model mass / test mass). The flutter speed index FSI = V / (b omega_alpha sqrt(mu)), b = 0.2793385 m, omega_alpha = 239.3 rad/s. A good V_f therefore does not validate FLAAP's own FE frequencies.
3. **Four accepted comparisons only** (`validation/input_reselection_2026-12-11/README.md`, `accepted_existing/README.md`): AGARD M0.499, M0.954 TSD, M1.141 and HA144A trim. HA144A trim is not in my slots. The 18 literature candidates in `validation/BENCHMARK_CANDIDATES_2026-12-10.md` have no input and are NO-INPUT here.
4. **Private data excluded.** `validation/muav`, `G:\MUAV`: not used, not copied.
5. **Frequency errors are not small** even where V_f is good: M0.499 +12.6 %, M0.954 -4.0 %, M1.141 +8.4 % (table 2).
6. **No ppt was built** for the new folders (the `ppt/` folders hold only `.gitkeep`). `output/` folders are empty (`.gitkeep`) because no solver was run; the results quoted below are the earlier runs in the repo `output/`.

## 1. Summary table

| # | slot | entry | status | input (new folder) | reference | FLAAP on disk | error |
|---|---|---|---|---|---|---|---|
| 1s | subsonic, simple | AGARD 445.6 M0.499 (DLM + PK) | VALIDATED-experiment (already delivered, not redone) | `validation/10_flutter_subsonic_agard445_M0499/` | V 172.46 m/s, f 20.387 Hz | V 174.4146 m/s, f 22.955 Hz | V +1.13 %, f +12.6 % |
| 1c | subsonic, complex | UMN mAEWing2 full aircraft, free-free, rigid modes, 14 CAERO1 panels | VALIDATED-other-code (code-to-code, single quantity, many caveats) | `validation/11_flutter_subsonic_mAEWing2_fullaircraft/` | Nastran SOL 145: V 40.353 m/s, f 3.632 Hz | coarse V 37.860 m/s, f 3.638 Hz; fine V 38.730 m/s, f 3.645 Hz | coarse V -6.18 %, f +0.17 %; fine V -4.02 %, f +0.37 % |
| 2s | transonic, simple | AGARD 445.6 M0.954 (TSD + PK) | VALIDATED-experiment | `validation/12_flutter_transonic_agard445_M0954_tsd/` | V 307.36 m/s, f 14.499 Hz | V 307.7884 m/s, f 13.914 Hz | V +0.14 %, f -4.04 % |
| 2c | transonic, complex | SCAT-15F full-aircraft wind-tunnel model (candidate F-T-2) | NO-INPUT | - | - | - | - |
| 3s | supersonic, simple | AGARD 445.6 M1.141 (Mach box; zona7) | VALIDATED-experiment, with a documented large deviation | `validation/13_flutter_supersonic_agard445_M1141/` | V 364.33 m/s, f 17.493 Hz | Mach box V 415.0548 m/s, f 18.968 Hz; zona7 V 393.8974 m/s | Mach box V +13.9 %, f +8.4 %; zona7 V +8.1 % |
| 3c | supersonic, complex | wing + horizontal tail + splitter body (candidate F-U-2) | NO-INPUT | - | - | - | - |
| 4s | ASE, simple | CSIR/Wits pitch-plunge-flap model, open-loop flutter, 3 c.g. cases | VALIDATED-experiment (open loop only) | `validation/60_ase_icas_pitch_plunge_open_loop/` | 23.01 / 21.40 / 30.00 m/s; 5.83 / 6.13 / 6.02 Hz | 21.499 / 18.593 / 27.366 m/s; 5.991 / 6.072 / 6.128 Hz | V -6.6 / -13.1 / -8.8 %; f +2.8 / -0.9 / +1.8 % |
| 4c | ASE, complex | NASA Active Flexible Wing full-span model (candidate A-2) | NO-INPUT | - | - | - | - |
| 5s | freeplay LCO, simple | Conner / Vasconcellos 3-DOF section | BETA-feature-exists-no-validation (LCO); only the linear flutter speed is compared (other code) | `validation/70_freeplay_section_vasconcellos2016/` | numerical linear V_f 9.2 m/s (no LCO number in the repo) | V_f linear 9.232202 m/s | +0.35 % (linear only) |
| 5c | freeplay LCO, complex | 3-D wing-aileron freeplay (candidate L-2) | NO-INPUT | - | - | - | - |

Additional entries that are not delivered as folders: see section 4.

## 2. Entry details

### 1s Subsonic flutter, simple - AGARD 445.6 M0.499 (already delivered)

- Input: `validation/10_flutter_subsonic_agard445_M0499/input/config_agard445_M0499_base.txt` (8x10 boxes), `..._fine.txt` (16x20), `reference_yates1987.txt`. Not touched.
- Reference: Yates 1987, NASA TM-100492 Table II, copied at `flaap/models/agard445.py:182`: V 172.46 m/s, FSI 0.4459, wf/wa 0.5353, mu 33.465.
- FLAAP on disk: `validation/gui_2026-12-10/comparisons.json` id `F-S-1`: V 174.4146, f 22.95507 Hz, FSI 0.45104; `F-S-1-FINE`: V 176.9041, f 22.59948 Hz. Same V in `output/benchmark_summary.json` row `agard445_dlm_M0499_vf` (computed 174.4146, `as documented`).
- Error: V +1.13 % (base; the json shows +1.15 % FSI error against its own 172.456 reference), fine mesh +2.6 %; frequency +12.6 % / +10.8 %. The frequency error is not explained by the repo; do not call it good.
- Studio: task card **Flutter**, method "PK method" (`model flutter`, `mode pk`).

### 1c Subsonic flutter, complex - mAEWing2 full aircraft

- Input: UMN mAEWing2 FEM v2.0 (public repo, MIT licence), free-free SOL 103 modal basis (6 rigid + 37 elastic modes, `nmodes 43`), DLM on 14 CAERO1 panels with per-panel splines from the Nastran SPLINE sets, `rigid_modes true`, Mach 0, rho 1.225.
  - Copied into `validation/11_flutter_subsonic_mAEWing2_fullaircraft/input/`: `config_maewing2_flutter_pk_coarse.txt` (from `studio_runs/maewing2_flutter_pk/config_maewing2_flutter_pk.txt`, with an `output_dir ../output/coarse` line added; the Studio config had none) and `sol145_FEMv2p0.bdf` (6.7 KB, from `studio_runs/uploads/`).
  - **Not copied:** `studio_runs/uploads/pseudo145.f06` (30 MB, the modal basis in f06 form) and the 53 INCLUDE files of the FEM (local clone `C:\tmp\maewing2_repo\src\FEM\FEM v2.0\mAEWing2_FEM_v2p0_Free_model\`). The config still points by absolute path to `studio_runs/uploads/` (`bulk_file`, `structure_file`, `spline_bulk`), so it only starts on this machine. The only coarse (320 box) config is the one on disk; the fine (2046 box) config is not on disk (only its log).
  - The harness that produced the comparison (`validation/maewing2/maewing2_full_aircraft.py`) is missing from the worktree and the git index; `tools/gui_cases/cases.py:112-116` defines the Studio walk and `docs/gui_walkthrough/maewing2/flutter_pk/` holds its screenshots.
- Reference (other code): MSC Nastran SOL 145 PK, `C:\tmp\maewing2_repo\src\FEM\FEM v2.0\mAEWing2_FEM_v2p0_Free_model\sol145_femv2p0.f06` (FLUTTER SUMMARY from line 4745). The g = 0 numbers V 40.353 m/s, f 3.632 Hz (branch 7) are copied from the script log `C:\tmp\maewing2_run_log.txt:67-73` (coarse) and `C:\tmp\maewing2_fine_run.log:67-73`; I did not re-read them from the f06.
- FLAAP on disk: `output/studio_maewing2_flutter_pk/results.txt`: velocity 37.85994 m/s, freq 3.638251 Hz, mode 7, `flutter_pk_converged false`; logs: coarse 37.860 / 3.638, fine 38.730 / 3.645.
- Error: coarse V -6.18 % (f +0.17 %), fine V -4.02 % (f +0.37 %). `README.md:362` lists the same numbers.
- Caveats: no experiment (the public data hold only a ground vibration test; first two modes -4.7 / -1.5 % for the free model, `README.md:394`); the structural basis is the same FE as Nastran, so this compares the aerodynamic and flutter solver only; `README.md:394` states modes 9-12 diverge at high speed (cause not identified) and that SOL 103 lacks the 14.17 Hz mode that SOL 145 lists; `flutter_pk_converged false` in the result file; the repo clone used earlier was v1.2 in one place and v2.0 in another (`BENCHMARK_CANDIDATES_2026-12-10.md:48`) - this entry is v2.0 only. The upstream Nastran numbers are not under version control here.
- Studio: **Flutter**, method "PK method" (`flutter/pk`), structure type Nastran.

### 2s Transonic flutter, simple - AGARD 445.6 M0.954, TSD

- Input: `configs/tsd/ex2/config_agard_M0954_flutter.txt` copied to `validation/12_flutter_transonic_agard445_M0954_tsd/input/config_agard445_M0954_tsd.txt` (`structure agard445`, `mach 0.954`, `tsd_thickness naca65a004`, `density 0.05802`, `output_dir ../output/tsd_M0954`). Self-contained (no file keys). Preflight on the copy: PASSED (0 errors, 0 warnings).
- Reference: Yates 1987 Table II via `flaap/models/agard445.py:185`: V 307.36 m/s, FSI 0.3059, wf/wa 0.3807, mu 225.820 (file `reference_yates1987.txt`).
- FLAAP on disk: `output/tsd_agard_M0954_flutter/results.txt` (2026-11-30): V 307.7884 m/s, f 13.91391 Hz, 80 boxes; `validation/gui_2026-12-10/comparisons.json` `F-T-1`: FSI 0.30641.
- Error: V +0.14 % (against 307.36; +0.13 % against the rounded 307.4 in the config), FSI +0.17 %, f -4.04 % (reference 14.499 Hz derived).
- Caveats: one Mach point only; measured-frequency and density-corrected input; the stored GVT frequencies enter the result. A single V_f agreeing within 0.2 % does not establish the transonic-dip shape. The AIC-corrected DLM route (`configs/flutter/ex31`) is +8.7 % at the same point (`output/benchmark_summary.json` `agard445_aic_tsd_M0954_vf`), so the method matters.
- Studio: **Flutter**, method "transonic TSD + PK" (`model tsd`, `mode flutter`).

### 2c Transonic flutter, complex - none

SCAT-15F full-aircraft model (NASA TM-81962) is candidate F-T-2 in `BENCHMARK_CANDIDATES_2026-12-10.md:22`. A published experimental boundary exists but the repo has neither the FE deck nor an input; the present TSD is a single-plane half-wing solver. NO-INPUT. Nothing substituted.

### 3s Supersonic flutter, simple - AGARD 445.6 M1.141

- Input: `configs/flutter/ex8/config_agard_M1141_machbox.txt` -> `validation/13_flutter_supersonic_agard445_M1141/input/config_agard445_M1141_machbox.txt` (`aero_method machbox`, output `../output/machbox_M1141`); `configs/flutter/ex18/config_agard_M1141_zona7.txt` -> `config_agard445_M1141_zona7.txt` (`aero_method zona7`, output `../output/zona7_M1141`). Preflight PASSED on both copies.
- Reference: `flaap/models/agard445.py:188`: V 364.33 m/s, FSI 0.4031, wf/wa 0.4593, mu 182.740.
- FLAAP on disk: `output/flutter_agard_M1141_machbox/results.txt` (2026-11-30): V 415.0548 m/s, f 18.96767 Hz, 192 boxes, density 0.0717; `output/flutter_agard_M1141_zona7/results.txt` (2026-12-05): V 393.8974 m/s (240 boxes; `output/benchmark_summary.json` `agard445_zona7_M1141_vf`, +8.12 %). Comparison record: `comparisons.json` `S-U`: FSI 0.4593 vs 0.4031 (+13.9 %), f +8.44 %.
- Error: Mach box V +13.9 %, zona7 V +8.1 %, Mach box f +8.4 %. This is **a documented deviation**, not an accuracy claim; the registry rows record `as documented` (+13.9 %). The cause is not established in the repo.
- Studio: **Flutter**, method "PK method" with the aero method chosen as Mach box / ZONA51-type (zona7); supersonic is not a separate task card, it follows from the Mach number and the aero method.

### 3c Supersonic flutter, complex - none

Wing + horizontal tail + splitter fuselage model (candidate F-U-2, `BENCHMARK_CANDIDATES_2026-12-10.md:24`): no input. HA145Z (`validation/input_reselection_2026-12-11/sources/nastran_public/models/aero/ha145z.bdf`, Nastran ZONA51 PK at M 1.3, 15-degree swept half wing, "MODEL A OF NASA TN D-1824" in its header) is a real deck but is a wing, not an aircraft; it has no result file on disk (no `ha145z.f06` in the folder, only `pt145.f06`), and `input_reselection_2026-12-11/README.md` says OFFT support is under review and it is not counted. So there is no reference value and no FLAAP result: NO-INPUT. Do not mistake it for the +28.8 % swept-15 reference below.

### 4s ASE, simple - CSIR/Wits pitch-plunge-flap model, open-loop flutter

- Input: `configs/ase/ex4/config_icas_{baseline,forward,aft}.txt`, copied to `validation/60_ase_icas_pitch_plunge_open_loop/input/`, `output_dir` -> `../output/{baseline,forward,aft}`. `structure section` with all `section_*` values in the config (b 0.06 m, span 0.335 m, etc.), self-contained. Preflight PASSED (baseline checked).
- Reference: measured open-loop flutter, as quoted in line 2 of each config (copied to `reference_icas_sutherland2010.txt`): baseline 23.01 m/s, 5.83 Hz; forward 21.40 m/s, 6.13 Hz; aft 30.00 m/s, 6.02 Hz. The paper's own P-method values (23.51 / 20.18 / 29.75 m/s) are quoted at `tools/gui_cases/cases.py:100-109`. The primary paper (Sutherland, ICAS 2010; MSc Wits 2011) is not in the repo: the numbers are as the config transcribed them.
- FLAAP on disk: `output/ase_icas_baseline|forward|aft/results.txt` (2026-12-05): V 21.49947 / 18.59293 / 27.36555 m/s; f 5.990942 / 6.071998 / 6.128402 Hz.
- Error: V -6.6 / -13.1 / -8.8 %; f +2.8 / -0.9 / +1.8 % (`output/benchmark_summary.json` ids `icas_*_vf`, `icas_*_ff`, status `as documented`). All three are conservative (FLAAP flutters early) and the forward-cg case is -13 %, so the accuracy is moderate. Against the paper's own P-method FLAAP is also lower (e.g. baseline -8.6 % against 23.51).
- Caveats: only the **open-loop** flutter speed is compared. The paper's closed-loop LQG controller and its measured closed-loop results are **not reproduced** and no closed-loop reference is stored. `configs/ase/ex3` (Goland GLA) and ex5-ex9 are internal consistency checks with no reference (`output/benchmark_summary.json` levels `consistency` / `none`) and are not matched here.
- Studio: **ASE** card, method "open / closed-loop flutter" (`model ase`, `mode flutter_suppression`).

### 4c ASE, complex - none

NASA Active Flexible Wing full-span fighter (A-2, `BENCHMARK_CANDIDATES_2026-12-10.md:34`): no matching FE/controller package. NO-INPUT. The Goland-flap and BACT-type shipped examples have no external reference and must not be offered as a complex ASE validation. (The ICAS model above is a three-DOF section, not an aircraft.)

### 5s Freeplay LCO, simple - Conner / Vasconcellos section

- Input: `configs/freeplay/ex1/config_section_df.txt` (describing function, `freeplay_deg 1.0`), `ex2/config_section_time.txt`, `ex4/config_section_bifurcation.txt`, copied to `validation/70_freeplay_section_vasconcellos2016/input/` with `output_dir ../output/{df,time,bifurcation}`; `structure section` is the built-in plant `flaap/models/typical_section.py:vasconcellos2016()`. Preflight PASSED (df).
- Reference (other code): numerical linear flutter U_f 9.2 m/s, `flaap/models/typical_section.py:252-286` (`VASCONCELLOS2016_REFERENCE["U_f_linear"]`). The same file records the experimental rig's numbers (U_f 15.2 m/s experimental, 15.1 numerical, LCO onset about 0.9 U_f, freeplay +-3.57 deg, measured damping matrix, fitted 5th-order pitch-stiffness) and says FLAAP does **not** model them. Copied to `reference_vasconcellos2016.txt`.
- FLAAP on disk: `output/freeplay_section_df/results.txt` (2026-12-05): V_f linear 9.232202 m/s, V_f0 (K = 0) 3.051868 m/s, DF fold 1.875 m/s; `output/benchmark_summary.json` `freeplay_section_vf_linear`: 9.232202 vs 9.2, +0.35 %. Time-marching vs describing function agree to about 4 % in amplitude (`validation/typical_section/output/freeplay_results.txt` in the git index) - internal consistency only.
- Status: only the linear flutter speed matches a reference (other code). The LCO amplitude / onset / frequency have **no external reference in the repo**, and the shipped freeplay (1.0 deg half-gap) is not the rig's 3.57 deg. Feature exists, not validated against experiment. The Conner/Sun reproduction is incomplete. The calibrated experiment script `validation/typical_section/freeplay_experiment.py` is missing from the worktree.
- Studio: **Flutter** card, methods "freeplay LCO: describing function / time marching / bifurcation sweep" (`model freeplay`, `mode describing_function | time | bifurcation`).

### 5c Freeplay LCO, complex - none

Sun et al. 2022 3-D wing-aileron experiment (L-2, `BENCHMARK_CANDIDATES_2026-12-10.md:40`) and X-DIA full aircraft (line 55): no public FE / nonlinear-law package in the repo. NO-INPUT. The shipped FE hinge examples `configs/freeplay/ex7` and `ex8` (`bench_freeplay_ex7_*`, `ex8_*`) are demos with no external reference (`BENCHMARK_CANDIDATES_2026-12-10.md:76`: "not an external LCO comparison"); they must not stand in for this slot.

## 3. Studio task lookup (`flaap/launcher/specs.py:2968` TASKS)

| entry | task card | method row (model / mode) |
|---|---|---|
| 1s AGARD M0.499 | Flutter | flutter / pk |
| 1c mAEWing2 | Flutter | flutter / pk (structure nastran, rigid modes) |
| 2s AGARD M0.954 | Flutter | tsd / flutter |
| 3s AGARD M1.141 | Flutter | flutter / pk, aero method machbox or zona7 |
| 4s ICAS open loop | ASE | ase / flutter_suppression |
| 5s Vasconcellos section | Flutter (freeplay methods) | freeplay / describing_function, time, bifurcation |

Start from http://127.0.0.1:8765/#job, open the case (Open case / load config) and check the config before running.

## 4. Considered and not delivered

| candidate | status | why |
|---|---|---|
| Goland wing flutter | BETA/other-code, weak | `configs/flutter/ex1`, FLAAP 153.2855 m/s against a literature range "145-178" quoted in `configs/flutter/ex1/config_goland_pk.txt:2` (registry `goland_dlm_pk_vf`, level other code); a range is not a point reference. Not a slot entry. |
| AGARD M0.901 DLM | VALIDATED-experiment | `configs/flutter/ex3/config_agard_M0901_pk.txt`, V 300.6168 vs 296.7 (+1.32 %, `agard445_dlm_M0901_vf`). Extra subsonic/transonic-border point; same caveats as 1s. Not copied. |
| 15-degree swept plate (NACA RM L55E11), M 0.45 / 1.3 / 3.0 | NO-INPUT (input incomplete) | `configs/flutter/ex27-29,33,34` exist and quote the measured values (M 1.3: 390.1 m/s, 102 Hz; M 3.0: 618.7 m/s, 146 Hz; M 0.45: 150.9 m/s, 120 Hz, in the registry rows), and the recorded errors are large (ZONA7 M1.3 +28.8 %, piston M3 +13.3 %, M0.45 +10.1 %). But all of them read `validation/swept15_plate/input/swept15_al_modes.txt`, which is missing (and the folder is gone), so preflight fails; the FLAAP numbers exist only in `output/benchmark_summary.json`. It would be a supersonic **simple** alternative once the modes file is restored. |
| DC3 M3, BAH, NACA0012 2-mode flutter, HA145Z, pt145 | NO-INPUT for flutter | structure-only checks (`input_reselection_2026-12-11/README.md`). A real Nastran f06 for the NACA0012 2-mode PKNL flutter exists (`.../models/aero/2_mode_flutter/0012_flutter.f06`, FLUTTER SUMMARY, Mach 0.5), but no FLAAP flutter config or result was built and the 2-mode model has rigid modes and unusual units; I did not match it. |
| MUAV | excluded | private. |
