# FLAAP — Flutter and LCO Aeroelastic Analysis Program (Python edition)

FLAAP began as a Fortran program (Intel Visual Fortran + MKL, 2017–2018) for DLM-based flutter analysis. This repository now also contains a **complete Python port**, `flaap/`, with substantial extensions:

- DLM unsteady aerodynamics and a transonic small-disturbance (TSD) solver.
- **VLM / UVLM**: steady vortex lattice (CL, induced drag, span load), nonlinear time-domain UVLM (impulsive start, harmonic pitch / plunge, sharp-edged and 1-cos gusts, free wake) giving lift / drag / moment histories, and a linearised UVLM for GAFs and discrete-time state-space flutter.
- **Supersonic aerodynamics (M > 1)**: piston theory and a Mach-box method (Ackeret / Evvard limits) for supersonic flutter, and a ZONA51-type constant-pressure panel method for several interfering, non-coplanar surfaces (`aero_method zona7`, see below).
- **Mach 1 exactly**: a sonic panel method (`aero_method sonic`), the common limit of the subsonic and supersonic linear theories; `aero_method auto` picks it in Mach sweeps through 1.
- K, PK, p and g (damping perturbation) flutter methods with automatic flutter and divergence identification.
- RFA state-space models with discrete / continuous gust and CS-25 maneuver loads; control-input response of a free aircraft or a restrained wing.
- Static aerodynamics with the steady VLM (alpha + control deflection load cases, derivatives).
- Static aeroelastic trim, divergence, control effectiveness and reversal (with the deformed wing); general trim of a free flexible aircraft (any set of free / fixed variables among alpha, beta, rates, accelerations and controls, redundant controls with limits and weights, jig twist / incidence / camber as Nastran W2GJ), and rigid / restrained / unrestrained stability and control derivatives with neutral point and static margin (`trim` / `derivatives`, `derivatives.txt`).
- Load survey for structural sizing (`trim` / `survey`): the maneuver and gust V-n diagram or a list of flight cases, a flexible trim of each, and the critical load of every station with its case; applied forces, control schedules and load constraints in the trim; element and ply stresses of the trimmed loads and of gust, maneuver, transient and closed-loop responses (`element_stress`); ground effect (`ground_height`).
- Worst gust of each load by matched filter theory (`gust` / `matched_filter`), discrete gusts in the frequency domain without a rational approximation (`gust_method direct`), and actuator deflection and rate limits (`actuator_limit`, `actuator_rate_limit`) in gust load alleviation, applied forces / store ejection and the worst gust with the controller on.
- **Whirl flutter** of a propeller / rotor on a flexible nacelle, rotor axis forward or upward.
- **Control-surface freeplay LCO**: exact piecewise-linear time marching, describing function, harmonic balance (several harmonics, several elements, preload, steady angle of attack), bifurcation sweeps.
- **Aeroservoelasticity (ASE)**: actuator / sensor models, active flutter suppression, gust load alleviation, Nyquist / Bode margins, and the loads of an aircraft with its controller on: applied forces and store ejection (`force`) and the worst gust of each load (`matched_filter`).
- **Structures**: beam, MITC4 plate, flat shell (quad4 / tri3) and solid (tet4 / tet10) FE.
- **Model import**: legacy Fortran decks, MSC Nastran `.f06` or a **Nastran bulk/run deck solved by FLAAP's own shell FE** (CQUAD4/CTRIA3, PSHELL + MAT1/MAT2 with MID4 coupling, CONM2, RBE2/RBE3; modes and statics without Nastran), **ANSYS** modal results (MAPDL listings, PRNSOL, Workbench text, `.cdb`, `.rst`), **OpenRadioss / Radioss** starter decks and `/EIG` modal results (`anim_to_vtk` VTK files), **CalculiX** `*FREQUENCY` results (ASCII `.frd` + `.dat`), **STL / STEP geometry + material → FE modal analysis**, and a **gmsh mesher** (`.geo` scripts, `.msh` meshes, STEP → shell / solid FE with physical-group clamps and thicknesses), and **modes from other programs**: universal files (`.unv`), Nastran punch (`.pch`) and OP2, Abaqus `.dat`, and FLAAP's own `modes.txt` as the neutral format.
- **AI-CAE4ALL-style launcher**: plain `key value` config files with preflight diagnostics. Results are human-readable `key value` text files in the same grammar (`results.txt`, `modes.txt`, `flutter_*.txt`, …).
- **FLAAP Studio**: a local browser GUI to draw planforms CAD-style, run cases and view modes, ΔCp, V-g / V-f, time histories and curves.
- **White paper** ([docs/FLAAP_Whitepaper.pdf](docs/FLAAP_Whitepaper.pdf)): theory, capabilities and validation of every feature.
- **ZAERO coverage** ([docs/ZAERO_COVERAGE.md](docs/ZAERO_COVERAGE.md)): which FLAAP route does the job of each ZAERO module, how it was checked and what is missing.

The original Fortran sources, executable and inputs are kept unchanged. The previous README is kept as [README_fortran_original.md](README_fortran_original.md).

> 한국어 요약: 기존 Fortran FLAAP을 Python으로 완전히 포팅하고 다음을 추가했습니다.
> - DLM/TSD 공력, K/PK/p 플러터 자동 판별, RFA 시간영역 돌풍·기동 하중, 정적 트림/발산
> - VLM(정상)·UVLM(시간영역 양력/항력/모멘트: 급출발, 조화 피치/플런지, 돌풍, 자유후류)·선형 UVLM 플러터, 초음속 공력(피스톤 이론, Mach box, zona7 패널법), Mach 1 공력(sonic 패널법)
> - 조종면 freeplay LCO (시간적분 + 기술함수 + 분기 선도), ASE (능동 플러터 억제, 돌풍 하중 완화, 안정여유)
> - 쉘/고체 FE, Nastran·ANSYS·OpenRadioss(starter 덱 + /EIG 모달 결과)·CalculiX(.frd) 연동, STL/STEP 형상 + 물성 → 모달 해석 → 플러터, gmsh 메셔(.geo/.msh/STEP → 쉘·고체 FE, Physical 그룹 구속)
> - AI-CAE4ALL 형식 평문 설정 파일 + 사전검증 (`FLAAP_main.py --config ...`), 입력과 같은 key-value 문법의 사람이 읽기 쉬운 TXT 결과 파일
> - FLAAP Studio GUI (CAD형 평면도 편집, 모드 애니메이션, ΔCp, V-g/V-f, 시간응답)
> - 이론·검증 백서 PDF (`docs/FLAAP_Whitepaper.pdf`)

## Quick start

```bash
pip install numpy scipy matplotlib         # core
pip install gmsh trimesh                   # optional: STL / STEP geometry -> FE modal
pip install reportlab pillow pytest        # optional: white paper PDF, tests

# AI-CAE4ALL-style launcher (configs/<route>/exN/config_*.txt)
python FLAAP_main.py --config configs/flutter/ex1/config_goland_pk.txt
python FLAAP_main.py --config <cfg> --check          # preflight only (also --dry-run, --explain-config, --strict)
python FLAAP_main.py --list-models                   # tasks -> methods; routes: modal aero flutter gust trim maneuver tsd freeplay ase uvlm whirl transient
python FLAAP_main.py --describe freeplay             # keys, defaults and modes of one route
python tools/run_all_configs.py [--filter ase]       # run every shipped config -> output/run_all_summary.txt

python studio/start_studio.py                        # FLAAP Studio GUI at http://127.0.0.1:8765
python docs/whitepaper/build_whitepaper.py           # rebuild docs/FLAAP_Whitepaper.pdf from output/ + validation/

python -m pytest -q tests                            # regression / validation tests
python -X utf8 validation/report.py                 # validation/REPORT.md and README.md from the case.txt files
python -m flaap legacy legacy_fortran               # original Fortran deck (replaces FLAAP.exe) -> output/legacy_legacy_fortran
python -m flaap run configs/flutter/ex1/config_goland_pk.txt   # = FLAAP_main.py --config ...
python -m flaap mesh examples/gmsh/plate_wing.geo -o plate.msh  # gmsh mesher: element blocks + physical groups
```

A config file is one `key value` per line (`key = value` also works); `%` starts a comment line and `#` an inline comment (after whitespace). A value may be double-quoted (`structure_file "../my wing #2/model.f06"`); path keys keep their case and commas:

```text
% STL wing: geometry + material -> tet10 modal -> DLM + PK flutter
model        flutter
mode         pk
structure         stl
structure_file    ../../../examples/geometry/wing.stl
fe_type           solid
element           tet10
mesh_size         0.03
material          custom
young             0.4e9
poisson           0.3
material_density  120
clamp             y, 0.0
mach              0.3
bref              0.1625
velocities        10, 300, 146
surface1          wing, 0, 0, 0, 0.40, 0.2116, 1.2, 0, 0.25, 8, 12
```

Every key, default and diagnostic code is documented in [docs/CONFIGURATION.md](docs/CONFIGURATION.md) (generated by `tools/gen_config_doc.py`); the output files (`results.txt`, `modes.txt`, `cp.txt`, `flutter_*.txt`, `timehist_*.txt`, `curves_*.txt`, read back with `flaap.io.results_txt.read_result`) in [docs/OUTPUT_FORMAT.md](docs/OUTPUT_FORMAT.md). Studio usage is in [studio/README.md](studio/README.md). Every validation case rebuilt step by step through the Studio GUI, with a screenshot per step (Korean): [docs/gui_walkthrough/README.md](docs/gui_walkthrough/README.md) (regenerate with `python tools/gui_cases/run_case.py` then `python tools/gui_doc.py`; needs Playwright).

**Post-processing and matrix export.** Any route can add the key `export` with one or more of `vtk, tecplot,
unv, op4, mat, npz, nastran_aero` (or `all`). The run then also writes `<output_dir>/export/`, which holds:
- ParaView (legacy VTK + `.vtk.series`), Tecplot ASCII and I-DEAS universal files of the aero boxes, mode shapes on both meshes,
  ΔCp per mode and k, the flutter mode animated over one cycle, the trim deformation and box loads, and
  time-history frames;
- Nastran OUTPUT4 ASCII matrices (MHH, KHH, BHH, QHH(k), QHG(k)) with an index file;
- MATLAB / numpy files with the same matrices plus the RFA, modal data, V-g-f tables and the route's state space
  A, B, C, D;
- a Nastran SOL 145 aero bulk fragment.

Only what the route computed is exported; everything else is logged as a skip. See the "export/" section of
[docs/OUTPUT_FORMAT.md](docs/OUTPUT_FORMAT.md) and `configs/flutter/ex17/config_goland_export.txt`.
(내보내기: `export` 키로 ParaView/Tecplot 후처리 파일과 OP4/MAT/NPZ 행렬, Nastran 공력 카드를 `export/` 폴더에 씁니다.)

**Transient loads and store ejection.** (With the flight controller on: `model ase`, `mode force`, same load and store keys.) `model transient` (ZAERO ELOADS / Nastran SOL 146 DAREA-TLOAD
counterpart) integrates the Roger-RFA aeroelastic state space (or the in-vacuo modal system, `in_vacuo true`)
under force / moment histories at structural nodes:
`loadN node=21 dof=fz shape=half_sine amp=20000 t0=0 dur=0.05` (shapes step, pulse, half_sine, triangle,
one_minus_cos, ramp, table with inline `points=` or `load_file`). Mode `eject` adds stores (`store_*` keys or
`storeN node=11 mass=250 cg=0.1,0,0 inertia=0,60,0 t_release=0.1`): at the release the store's mass is removed
from (or, with `in_model false`, was added to) the generalized mass through the pre-release mode basis and its
weight n_z g m_s is applied as a step; the displacements, velocities and lag states are continuous. The run
writes `timehist_transient.txt` (forces, displacement / velocity / acceleration of the response nodes, load
factor, monitor-station loads by summation of forces and by mode displacement), the peaks and the static values
in `results.txt`, and a mode-basis convergence check of the store mass change.
No experiment or other-code reference yet.
(과도 하중: 절점 하중 시간이력과 외부 장착물 투하(질량·중량 해제)에 대한 공탄성 과도 응답, 가속도, 단면 하중을 계산합니다.)

**Net structural loads.** With `loads_output true` the maneuver, transient, gust and trim routes also write
`loads_<run>.txt`: loads at the `stationN` cuts as aerodynamic + inertia (`-M Phi eta''` on the nodal mass model), recovered
by force summation (`loads_method fsm`), mode displacement (`mdm`) or mode acceleration (`mam`), with the peaks, the correlated
load sets of each critical case and a comparison of the methods; `critical_load_sets` writes them back as nodal load sets
(`.bdf`). Columns and the limits the code prints are in [docs/OUTPUT_FORMAT.md](docs/OUTPUT_FORMAT.md).
(순 구조 하중: `loads_output true`로 공력+관성 단면 하중(FSM / MDM / MAM), 피크와 상관 하중 세트를 `loads_<run>.txt`에 씁니다.)

**Wing-body panels, AIC correction, stored GAF tables.** `aero_method zona6` with `bodyN` / `body_auto` adds body source panels to
the wing-body GAFs (the maneuver, transient and gust station loads include them; see OUTPUT_FORMAT for the trim and span-load
exceptions). `aic_correction pressure | downwash | additive` rescales the DLM influence matrix to a target steady loading
(file or FLAAP's TSD steady solution; Giesing-Kalman-Rodden / Nastran WKK-W2GJ type). With bodies (`zona6`, `zona7`) the target is a
file with the loading of the wing in the presence of the body; the wing boxes are corrected, the body sees the corrected wing pressures.
The target may be the loading of a pitch, a sideslip, a mode or a control deflection (`aic_correction_motion`), and the correction can be
limited to some motions (`aic_correction_modes elastic`, `1, 2`, `controls`, ...; example `configs/flutter/ex55`). `configs/flutter/ex57` corrects the AGARD 445.6 wing at M 0.954 to CFD strip loads and compares the flutter point with ZAERO. `gaf_save` writes the GAF tables Q(k)
to `gaf_tables.txt`; `gaf_file` reads them back in another route and is refused when the mode-shape hash, the mesh or `bref`
differs (`gaf_mach_interp` for a Mach number between stored tables).
`gaf_replace_file` puts your own generalized aerodynamic matrices (Nastran OUTPUT4 text / binary, DMI, or a text table) in the
place of the computed ones: the modal block `QHH`, the control columns `QHC`, the gust column `QHG`, each alone or together, at the
reduced frequencies `gaf_replace_k` (and Mach numbers `gaf_replace_mach`). What the file does not hold stays computed; box
pressures and station loads also stay computed (example: `configs/ase/ex16`).
Wing / store flutter is checked against 16 wind-tunnel models with a store on a pitch spring at Mach 0.78 to 0.90
(NTRS 19640020185, `tests/test_store_pitch_flutter_reference.py`). With the store as a `bodyN` attached to its grid
(`body_method zona6`) the flutter dynamic pressure of 14 models lies between 22 % below and 8 % above the test (12 of them
within 14 %); for two of them FLAAP finds another mode first (5R139: 339 Hz, test 67 Hz; 8F67: 48 Hz, test 250 Hz). Not reproduced: the softest rearward store (1R31: static divergence of the
store, test flutter at 55 Hz) and 8F58 (a weak 44 Hz instability, no flutter in the test). Without the body the
models with a stiff spring (139 Hz and more) agree within 16 %, but soft rearward stores come out up to 76 % too high: the
moment of the air on the store is then as large as that of the spring.
(동체 패널 · AIC 보정 · GAF 표 저장 · 직접 준 공력 행렬: `bodyN`, `aic_correction`, `gaf_save` / `gaf_file`, `gaf_replace_file`.)

**Gust shapes and lateral gust.** `gust_shape 1-cos | sharp | ramp | sine | table` (with `gust_ncycles`, `gust_profile_file`),
`gust_psd vonkarman | dryden` and `gust_direction vertical | lateral | gx, gy, gz` (side gust on fins) extend the discrete and
continuous gust routes; the CS-25 gust load factor F_g and the turbulence band keys are described in OUTPUT_FORMAT.
The net root bending moment is checked against the rough-air flight tests of three airplanes in NACA Report 1181
(`tests/test_gust_load_reference.py`): the amplification by wing flexibility is 1.13 / 1.20 / 1.35 against 1.05 / 1.205 / 1.31
measured, at two times the rms stress; the report leaves this stress level open to interpretation.
(돌풍: 형상, PSD(von Karman / Dryden), 수직·횡방향 돌풍.)

**Whirl flutter on an elastic airframe; nonlinear flutter and ASE on a general FE.** `model whirl` with `mode airframe` puts
`rotorN` rotors on nodes of an elastic airframe (gyroscopics and quasi-steady propeller hub derivatives in the modal basis,
coupled with the wing GAFs; `whirl_coupling full | rotor_aero_only | wing_aero_only | compare`, `rpm_range`, mount-stiffness
`map_scales`); the rotor section model is set with `rotor_aero`, `rotor_compressibility` and `rotor_unsteady`.
`model freeplay` accepts `nonlinearN` elements (freeplay, bilinear, preloaded, cubic, table, damper, each with optional viscous / quadratic damping `c` / `c2` and dry friction /
hysteresis `friction=`; on a control hinge, between two grids or on a CELAS) on any builder structure, and `model ase` runs on any structure with `controlN` surfaces, wired from
`actuatorN` / `sensorN` / `elementN` (modes flutter_suppression, margins, gla, mimo_margins, turbulence, response, statespace,
flutter_freq).
(탄성 기체 위의 휠 플러터, 일반 FE 구조의 비선형 플러터(LCO)와 ASE.)

**Nonlinear control elements.** `elementN` also takes `limit` (range and rate), `deadband`, `table` (output over input), `scale`
(a gain that follows a second signal) and `product` (two signals). ase gla, response, force and matched_filter march them in time and
give the results with them next to the linear loop; flutter speeds, margins and turbulence use the gain `slope` of each element.
They work together with `actuator_limit`, freeplay and hinge friction (example: `configs/ase/ex17`). There is no comparison with
another program yet; the tests check them against direct integration and analytic cases.
(제어 법칙 안의 비선형 요소: 제한, 불감대, 표, 가변 이득, 곱.)

**Nastran bulk deck as the structure.** `structure nastran` with a `.bdf` / `.dat` / `.nas` deck builds and solves the shell FE
in FLAAP (cards, MID4, `nastran_corner_thickness`, `unsupported_cards`, free-free runs): see
[examples/nastran_fe/README.md](examples/nastran_fe/README.md).

### Shipped example configs

A selection by route; the complete list with mode and title is [docs/EXAMPLES.md](docs/EXAMPLES.md).

| route | examples |
|---|---|
| `modal` | Goland beam, cantilever plate, AGARD 445.6, ANSYS listing, OpenRadioss deck, STL wing (tet10), Radioss /EIG results (ex7), CalculiX `.frd` + `.dat` (ex8), gmsh `.geo` plate quad4 (ex9) and OCC bar tet10 (ex10), imported modes of a swept plate from a universal file (ex11), Nastran punch (ex12), Nastran OP2 (ex13), Abaqus `.dat` (ex14) and FLAAP `modes.txt` (ex15), ground vibration test against the model (ex16) and model updating (ex17), both with a made-up test |
| `aero` (steady VLM, aerodynamic heating) | missile fin and body heating at Mach 4 and a blunted cone at Mach 10.6 (`mode heating`, ex11), plate wing aileron pair roll (antisymmetric, ex1), plate wing alpha + aileron load case with forces (ex2) |
| `flutter` | Goland PK / all methods, uniform beam wing from section values (`structure beam`, ex40; equals the Goland case), AGARD 445.6, plate, Nastran `.f06`, legacy deck, STL wing, AGARD 445.6 at M 1.141 (Mach box, ex8), plate at M 2 (piston theory vs Mach box, ex9), AGARD 445.6 at M 0.499 with measured frequencies (ex10), CalculiX `.frd` plate in mm-t-s (ex11), gmsh `.geo` plate (ex12), ZONA6 wing-body (ex13), hinge DOF (ex14), Goland DLM GAF table only (mode gaf, ex15), Goland g method with the divergence of an aerodynamic lag root (ex16), Goland PK + p with every `export` format (ex17), plate with modes from a universal file (ex23), AGARD 445.6 at M 1.141 with the supersonic panel method (`aero_method zona7`, ex18), AGARD 445.6 boundary through Mach 1 (DLM / sonic / zona7, ex44), parameter study of the plate over sweep and thickness (12 runs, ex42), Goland flutter altitude in a given atmosphere table (`atmosphere_file`, ex19) |
| `gust` | Goland discrete 1-cos envelope, continuous von Kármán turbulence, matched filter gust of the root loads (ex6), discrete gust in the frequency domain (ex7), discrete gust with aileron hinge freeplay (ex8) |
| `trim` | demo aircraft 1-g trim (ex1), Goland divergence (ex2), clamped plate wing aileron effectiveness / reversal / deformed wing (mode control, ex3), steady-roll trim of a free plate wing (alpha + roll rate free, ex5), redundant ailerons with limits (minimum-deflection trim, ex6), demo aircraft stability derivatives, neutral point and divergence vs speed (mode derivatives, ex7), the same at M 1.4 with `aero_method zona7` (ex8), load survey over the V-n diagram (ex17), thrust + elevator schedule + unknown tail force (ex18), dynamic derivatives (ex19), HA144A in free air and in ground effect (ex20), element stresses of a wing with a tip tank (ex21), 1-g trim with given (for example wind-tunnel) stability derivatives (`aero_derivativeN`, ex23), thrust and drag along the flight path for level flight or a given `nx`, also with a fuselage that has an engine inlet and a blunt base (`body_flowN`) (ex22) |
| `maneuver` | demo aircraft checked / abrupt / commanded pitch maneuvers (ex1-ex3), abrupt aileron step on a clamped plate wing (restrained, ex4), canard doublet of a free forward-swept-wing airplane with total root loads, compared with ZAERO (ex9) |
| `whirl` | propeller whirl flutter, rotor axis forward (ex1) and upward (ex2) |
| `transient` | Goland wing half-sine tip force in flight (mode force, ex1), Goland wing store ejection: ejector pulse + mass / weight release (mode eject, ex2), demo aircraft with two stores released at 0.1 s and 0.4 s (ex3), net station loads of the store ejection (ex4), frequency response to a harmonic tip force (ex5) and to a flap rotation (ex6), tip force pulse with aileron hinge freeplay (ex7), store ejection with a flap pulse (ex8), two stores leaving a free forward-swept-wing airplane, compared with ZAERO (ex9) |
| `tsd` | AGARD 445.6 steady M 0.954, TSD + PK flutter, NACA 0012 wing incidence sweep at M 0.8 (lifting mean flow: CL and shock positions vs alpha, ex3), AGARD 445.6 flutter about a lifting mean flow at alpha 1 deg (ex4), swept tapered wing with section files that change along the span (`tsd_sections`, ex7), ONERA M6 wing at 3.06 deg with the swept-flow terms and a refined nose (`tsd_coefficients nlr`, `tsd_le_refine 4`, ex13) |
| `freeplay` | typical-section DF + time marching, time history at 6 m/s, Goland wing + flap DF |
| `ase` | typical-section flutter suppression, loop margins, Goland + flap gust load alleviation, the same with actuator limits (ex11), store ejection with the load alleviation on (ex12), worst gust of each load with it (ex13), the load alleviation with freeplay in the flap drive (ex14) |
| `uvlm` | steady VLM rectangle (ex1), impulsive start (ex2), plunge thrust (ex3), 1-cos gust (ex5), Goland linear-UVLM flutter (ex6) |

**Tasks and methods.** A `model` / `mode` pair is a *method*; the analyses a user asks for are *tasks*, each with its methods (`--list-models` prints the table, Studio shows one card per task):

| task | methods (model / mode) |
|---|---|
| Modal | modal / analysis, correlation (ground vibration test against the model: frequency errors, MAC), update (fit model parameters to measured frequencies) |
| Flutter | flutter / pk, k, p, g, all, uq (scatter of the flutter speed for scattered inputs); tsd / flutter; uvlm / flutter; freeplay / describing_function, time, bifurcation (LCO) |
| Static aero | aero / steady (VLM load case); uvlm / steady (incidence sweep); tsd / steady (transonic) |
| Gust | gust / discrete, continuous, matched_filter; uvlm / gust |
| Trim / static aeroelastic | trim / static, survey, divergence, control, loads, derivatives |
| Maneuver | maneuver / checked, abrupt, command (free aircraft or restrained wing) |
| ASE | ase / flutter_suppression, margins, mimo_margins, gla, turbulence, matched_filter, force, response, statespace, flutter_freq, synthesis (controller design) |
| Whirl flutter | whirl / forward, upward, airframe |
| Transient loads | transient / force, eject |
| Unsteady aero (no structural feedback) | flutter / gaf, tsd / gaf (GAF tables); uvlm / impulsive, harmonic |

**Parameter study.** Every method can be repeated for several values of one or two settings: add `study_key` and
`study_values` (and `study_key2` / `study_values2`) to any config, or use the *Parameter study* card of the Run step in
Studio. One run is made per value or combination; `study.txt` and the figures compare the results, and each run keeps its
own result folder. Runs that share an aerodynamic matrix compute it once. See
[docs/CONFIGURATION.md](docs/CONFIGURATION.md) and `configs/flutter/ex42`.

Python API example (Goland wing):

```python
import numpy as np
from flaap.models.goland import goland_modal, goland_surface, CHORD
from flaap.geometry import build_mesh
from flaap.structures.spline import beam_spline
from flaap.aero.gaf import AeroModel, AeroModes
from flaap.flutter import pk_method
from flaap.aero.rfa import fit_roger
from flaap.timedomain import modal_system
from flaap import gust

mm   = goland_modal(4, damping=0.02)
mesh = build_mesh([goland_surface(6, 12)], "symmetric")
am   = AeroModel(mesh, AeroModes.from_spline(beam_spline(mesh, mm.nodes), mm.dof_vectors()), 0.0, CHORD / 2)
tab  = am.table(np.r_[0, np.geomspace(0.01, 2, 19)])          # GAFs Q(k) + gust column
res  = pk_method(mm.M, mm.K, tab, 1.225, np.linspace(60, 260, 101), C=mm.C())
print(res.summary())                                            # flutter ~153 m/s, 70.7 rad/s

sysm = modal_system(mm, fit_roger(tab, 4))                      # Roger RFA state space
ss   = sysm.state_space(100.0, 1.225)                           # inputs: w_g, w_g'
r    = gust.discrete_gust(ss, 100.0, H=20.0, Uds=10.0)          # 1-cos gust time history
```

**g method** (`flaap.flutter.g_method`, same arguments and result as `pk_method`; config `model flutter`, `mode g`, example
`configs/flutter/ex16/config_goland_g.txt`): the damping perturbation method of P. C. Chen (AIAA J. 38(9), 2000). With
s = (U/b)(γ + ik) the GAF is expanded to first order in the growth rate about the imaginary axis,
Q(γ + ik) ≈ Q(ik) + γ Q'(ik) with Q'(ik) = dQ/d(ik) = −i dQ/dk, which gives a quadratic eigenproblem in γ at every k:

```
[γ² (U/b)² M + γ (2ik (U/b)² M + (U/b) C − q Q'(ik)) + (−k² (U/b)² M + ik (U/b) C + K − q Q(ik))] η = 0
```

Roots are the points of a fine k sweep where Im γ = 0 (ω = kU/b, g = 2γ/k); real γ at k = 0 are aperiodic roots. The
flutter point is the PK one (the equations coincide at g = 0), the subcritical damping is correct to first order in g
(PK: zeroth order), and the number of roots is not limited to the number of modes: aerodynamic lag roots are kept in
`FlutterResult.extra_roots`, and a lag-root family that becomes unstable is reported as an extra branch `aero root i`
(the static divergence of the Goland wing at 298 m/s is such a root, which the PK sweep does not report). An aperiodic
root is written with f = 0, k = 0 and the sign placeholder g = ±1, so its crossing is located to one velocity step.

Flutter / divergence margins for a design loop (no output files; the spline, AIC and GAFs are cached, so a new
modal model on the same nodes costs about one PK sweep per envelope point):

```python
from flaap.margin import FlutterMarginAnalyzer
from flaap.io.calculix import read_calculix_modal
an  = FlutterMarginAnalyzer.from_config("configs/flutter/ex1/config_goland_pk.txt")
env = [(0.0, 0.0, 120.0), (3000.0, 0.0, 120.0)]                 # (altitude m, Mach, EAS m/s)
r   = an.evaluate(env)                                          # factor 1.15: r["margin"], r["compliant"]
print(r["V_flutter_eas"], r["V_divergence_eas"], r["timing"])
# r = an.evaluate(env, modal=read_calculix_modal("wb_s50.frd", deck="wb_s50.inp", nmodes=6))
```

A load case on a restrained wing, written as CalculiX nodal loads (`trim` / `mode loads`, or headless). The
incidence is solved for the lift n_z g `lift_mass` including the static elastic deformation. The box pressures are
mapped onto the structural nodes by the spline transpose, which does the same virtual work as the GAFs and
conserves total force and moment. The `*CLOAD` card is written in the deck's node ids, axes and units. It holds
aerodynamic loads only; the inertia relief goes in as a ccx `*DLOAD GRAV` line, which is given in the card's
comment. Example: `configs/trim/ex4/config_calculix_loads.txt`.

```python
from flaap.nodal_loads import NodalLoadAnalyzer
an = NodalLoadAnalyzer.from_config({"structure": "calculix", "structure_file": "wb_s100.frd",
                                    "bulk_file": "wb_s100.inp", "nmodes": 6, "mach": 0.5}, base="runs/check")
r  = an.load_case(velocity=160.0, density=1.225, nz=2.5, lift_mass=8000.0)   # or alpha_deg=...
print(r["alpha_deg"], r["lift"], r["check"]["force_rel_error"], r["timing"])
an.write_cload("cload_2p5g.inp", r)              # *CLOAD in the deck's ids / axes / units
# r = an.load_case(new_modal, ...)                # a new design on the same nodes: spline and AIC reused
```

## Aerodynamic heating (`model aero`, `mode heating`)

Heat flux and wall temperature of lifting surfaces and bodies at supersonic and hypersonic speed (`flaap.aero.heating`). Surfaces: shock-expansion pressure per side (thickness, camber, incidence, control deflection), the streamwise section where the shock leaves a sharp, much swept edge, reference-enthalpy flat plate along the chord, swept leading edge from its nose radius. Bodies (`bodyN`, `body_sectionsN`): streamlines of the inviscid surface flow with their spreading (axisymmetric analogue), laminar, turbulent or transition at a given Reynolds number, stagnation point, and the swallowing of the entropy layer of a blunt nose. The wall is held at a temperature or in radiation equilibrium. Calorically perfect air; no leeward separation, shock interference or wing-body interference. Against the turbulent heating measured on sharp flat delta wings of 60° and 70° sweep (Murray and Stallings, NASA, 1966, figures 16 and 17; Mach 2.98 and 4.44, 0° to 10°, windward side, given accuracy 15 %): between 5 % low and 14 % high in seven of the eight conditions compared, up to 19 % high in the other; vortices on the lee side of such wings are not in the method. Against the wind-tunnel heating of a 15° cone at Mach 10.6 (Cleary, NASA TN D-5450, tables I(b) and III(b), 1.2×10⁶ per foot): windward ray of the sharp cone within about 6 % at 5° and 10° incidence and 6 to 13 % high at 20°, ahead of transition; stagnation point 4 % below the reported theoretical value; cone with a blunt nose between 25 % low and 16 % high on the windward ray, low far behind the nose, where the Newtonian pressure stays below that of the cone. At 0.4×10⁶ per foot the calculated sharp-cone heating is 12 to 37 % high on the windward ray. Examples: `configs/aero/ex11`.

## Supersonic panel method (`aero_method zona7`)

`aero_method zona7` is a ZONA51-type constant-pressure panel method for M > 1 (`flaap.aero.supersonic_panel`): the DLM boxes and unknowns (one ΔCp per box), a supersonic doublet-sheet kernel integrated in closed form chordwise and as a finite part spanwise, so any number of interfering, non-coplanar surfaces (wing + tail, fin, dihedral, raked tips as extra surfaces) and the y = 0 image of half models work. Control points sit at mid-box behind supersonic leading edges and at 95 % behind subsonic ones (blended for edge Mach ratio 1 … 1.5); loads act at mid-box. The GAF table (with gust column), steady k = 0, splines and the flutter (pk / k / p / g), gust, trim and loads routes use it like the DLM. Preflight checks: M ≤ 1 is an error, M < 1.05 a warning, and CFG-ZONA7-003 … 006 report box size against the reduced frequency, slender strips behind subsonic edges and control points on side-edge wakes. Linear theory (no wing thickness unless `section_thickness` is given); `margin` / `NodalLoadAnalyzer` remain DLM-only. Examples: `configs/flutter/ex18`, `configs/trim/ex8`.

**Bodies from Mach 1 up** (`flaap.aero.supersonic_body`): `bodyN`, `body_auto` and CAERO2 bodies move with the structure in `sonic` and `zona7` (and `auto`) as they do in `zona6` below Mach 1. A body carries the linear-theory cross-flow load of its axis (line doublets, a local two-dimensional solution at high frequency) or, with `body_method slender`, the slender-body load; where a wing is attached, a tube of panels around the body carries the wing-body interference; a body without an attached wing (a store below the wing) is coupled with the wing at its axis. Wing boxes that reach into a body are cut at its surface. Against another code: the wing-body model of validation case 17 (archived ZAERO output, body at rest) at M 1.05, 1.1 and 1.2 on the same boxes gives the sign of the damping of all 15 mode points, frequencies within 1.6 % on average (2.1 % for the first bending mode at M 1.2; at most 6.4 %) and the damping g within 0.037 on average; without the body the averages are 4.4 % and 0.097 (`tests/test_supersonic_body_cases.py` repeats M 1.2). The damping of the first mode comes out larger than in ZAERO on that coarse grid (0.21 against 0.11 at M 1.2). Consistency checks (`tests/test_supersonic_body.py`): exact cone, slender wing-body carry-over, half against full model, Mach 1 against the limit from above. **There is no comparison with a wing-body measurement at M >= 1, and none of any kind for a moving body there or at exactly Mach 1.** No body vortices. Example: `configs/flutter/ex45`.

**Thickness of supersonic bodies** (`body_thickness shock_expansion`, above Mach 1 with `zona7`; `flaap.aero.body_shock_expansion`): the lift of a round body follows the second-order shock-expansion method of Syvertson and Dennis (NACA TN 3527) instead of linear theory. Against the measured lift slopes of cone-cylinders in Table I of the report (noses of 3, 5 and 7 diameters, Mach 3 to 6.28) the difference is at most 0.18 per radian for the noses of 3 and 5 diameters and 0.25 for the nose of 7 diameters (values of 1.8 to 3.6); linear theory is up to 0.8 too low on the long bodies. The correction is steady; in an oscillation it follows the cross flow of the moment, and that part has no reference. The body thickness does not change the wing. Use it from Mach 3 up: for the bodies alone of NACA Report 1307, Table II (Mach 1.5 to 2.4) its lift slope is 29 % above the measurement on average, that of linear theory 5 % (warning CFG-BODY-016). Example: `configs/trim/ex22`.

**Lift of wing and body below Mach 1, compared** (`tests/test_wing_body_subsonic.py`). Measurement: the 10 combinations with a blunt base of NACA Report 1307, Table II (Nos. 4 to 6, Mach 0.5 to 0.9). With `zona6` bodies and `body_wake tube` the lift slope is 1 % above the measured one on average (range -9 to +10 %), and the centre of pressure lies within 0.025 body lengths.

**Lift of wing and body above Mach 1, compared** (`tests/test_wing_body_supersonic.py`). Measurement: 42 combinations of Table II of NACA Report 1307 (Mach 1.2 to 2.4, body radius 0.14 to 0.6 of the semispan, rectangular, swept and triangular wings). The linear lift slope of FLAAP is 8 % above the measured one on average (standard deviation 9 %, range -11 to +23 %), and the centre of pressure lies 0.017 body lengths further aft on average (range -0.024 to +0.055). Two of these tests with the same shape and Mach number differ by 10 % from each other. The approximate method of the report has no mean difference and the same scatter. Independent solution: the wave equation of a wing on a cylinder, marched on a grid, gives the same lift on the wing and on the body as FLAAP within 4 %, so the excess is that of inviscid linear theory for thin wings. Rows 19 and 20 of the table have their chord, wing position and aspect ratio interchanged; they are used the right way round.

**Lift of wing, body and tail, compared** (`tests/test_wing_body_tail_supersonic.py`, `tests/test_wing_body_subsonic.py`). Measurement: Table III of NACA Report 1307, where the tail lies in the wake of the wing. Above Mach 1 (20 combinations, Mach 1.25 to 1.99, 10 x 10 boxes per surface): in 16 of them the lift slope is 3 % above the measured one on average (range -10 to +18 %) and the centre of pressure lies within 0.04 body lengths. The other 4 have a rectangular wing and a rectangular tail of the same span; there FLAAP is 14 to 19 % low, because the flat wake of linear theory leaves out the rolled-up tip vortices, which the report has to include as well. Below Mach 1 (6 tests, two shapes, Mach 0.2 to 0.9) the lift slope is 1 to 10 % above the measured one, and the centre of pressure lies within 0.02 body lengths.

**Wake of a surface in front** (`align_wakes`, default `auto`; `flaap.aero.wake_align`). The strips of a tail must match the wake strips of the wing in front of it: with equal divisions the lift of tests 107 to 111 of that table came out between -51 and +165 % of the measured one, depending on the box counts. `auto` moves the span divisions of the rear surface onto the trailing lines when a line passes too close to the control points (the number of boxes may change), `yes` always does it, `no` keeps the given divisions and warns (CFG-MESH-005). Divisions given with `span_spacingN` and the meshes of Nastran and ZAERO decks are not touched.

A fin in the symmetry plane next to a body is held at zero load in a symmetric half model and carries its half of the load in an antisymmetric one; both agree with the full model (`tests/test_body_shock_expansion.py`).

## Mach 1 (`aero_method sonic`)

The DLM is limited to M < 1 and the supersonic methods to M > 1. `aero_method sonic` (`flaap.aero.sonic_panel`) is the constant-pressure panel method with the limit M -> 1 of the kernel, which both theories share, on the same boxes; interfering and non-coplanar surfaces and moving bodies work. `aero_method auto` takes DLM / ZONA6 below 1, sonic at 1 and zona7 above, also inside `mach_list`. Preflight refuses it at any other Mach number. It is linear theory: no shocks and no thickness, meant for thin wings that are slender or oscillate fast enough; for a thick wing of large aspect ratio use `aero_method tsd` with `tsd_flux_scheme eo` at Mach 0.95 to 0.99. Checks (internal consistency, `tests/test_sonic_panel.py`): steady lift against R. T. Jones' slender wing, the exact two-dimensional solution, and zona7 at M 1.001. Against the measurement at Mach 1.00 of NASA TN D-344 (figure 9(d): 5 % thick rectangular wing of aspect ratio 3 bending at k 0.12) the section lift is 2 % too high at 90 % half span and 82 % too high at the root; the TSD at Mach 0.99 is 9 to 27 % too high there (`tests/test_unsteady_pressure_experiment.py`). Example: `configs/flutter/ex44`.

## Wing geometry: incidence, twist / washout, camber, sweep

Every `surfaceN` is a planar trapezoid. Sweep, taper and dihedral come from its corner points, and several panels can be chained (cranked wings, winglets). The TSD solvers join panels that lie in one plane into one cranked half wing with a grid node on each kink. The jig shape enters thin lifting-surface theory as a box slope in the boundary condition, `jig_slope = radians(incidence + twist(η)) − dz_c/dx`, with the leading edge up. The surface is not warped. A surface drawn towards −y gets the opposite sign, so a left wing has the same jig as the right one.

The keys are:
- `incidenceN wing, 2`: rotates the whole surface about its own span axis.
- `twistN wing, 0, -3`: twist at the root and the tip, linear in η. `twistN wing, 0:0, 0.6:-1, 1:-3` gives η:deg pairs, piecewise linear. Washout is negative.
- `twist_axisN wing, normal, 0.25`: the table gives the twist normal to the swept axis, so the streamwise twist is θ cos Λ_axis.
- `airfoilN wing, naca2412[, naca0012]`: the root and tip mean lines (NACA 4-digit, or an x/c–z/c file next to the config; an airfoil contour file is turned into its mean line).

Which routes use the jig shape:
- `aero steady` (VLM, also on chained panels) reports CL0, Cm0, the zero-lift angle, and their incidence + twist and camber parts per surface. It also writes `curves_aero_spanload_jig.txt`.
- `uvlm steady`, `uvlm impulsive` and `uvlm gust`.
- `tsd steady` and the TSD mean flow.
- `trim`: as Nastran-style W2GJ.
- The supersonic panel method evaluates the slope at its own control points, 0.5 or 0.95 of the box chord; 0.75 for boxes too narrow for the 0.5 point, which made the pressure jump from box to box.

Linear flutter, gust and GAF routes stay linear about the flat planform, and the log says so. `export nastran_aero` writes a `DMI W2GJ`, and `export vtk` writes a `jig_slope_deg` box field. Every run logs the planform and jig shape of each surface: span, area, aspect ratio, taper, LE / c/4 / TE sweep, dihedral, MAC, incidence and twist. They are also written to `summary.geometry.<surface>` (see [docs/OUTPUT_FORMAT.md](docs/OUTPUT_FORMAT.md)).

An unknown surface name, a jig key on a fixed box mesh (demo aircraft, legacy deck) or a mean-line file that cannot be read is a preflight error (CFG-JIG-*), never a silently flat wing. `beam_sweep deg` sweeps the Goland beam and its wing about the root with the streamwise chord kept; the beam spline then carries the bend–twist coupling. Examples: `configs/aero/ex4` (twisted, tapered), `aero/ex5` (swept, washout, camber), `aero/ex6` (cranked), `uvlm/ex7`, `tsd/ex6`, `flutter/ex25` / `ex26` (Goland ±30° sweep).

## Symmetry and structure orientation

- **Symmetry** (`symmetry none | symmetric | antisymmetric`, default `none`): with `symmetric` / `antisymmetric` the model is the half at y >= 0 plus its image about y = 0; `none` takes the model as it is (full span, or an isolated half wing with a free root). The half-span presets (Goland, AGARD 445.6, plate) set `symmetry symmetric` explicitly in the shipped configs, and a run with `none` on a y >= 0 half model logs a warning. DLM, VLM, UVLM and the supersonic box method support all three; TSD always solves the symmetric half model. `tests/` check that half + image equals the full-span GAF.
- **Weak crossings**: a flutter branch whose |g - g_struct| stays below `weak_crossing_g` (default 0.005) over the whole valid sweep is reported as `weak-crossing`, not flutter, and is never the critical point. This is typically an in-plane or aerodynamically unloaded mode drifting through g = 0, which any structural damping removes. Set `weak_crossing_g 0` to count it as flutter.
- **Structure orientation** (`struct_mirror y`, `struct_rotate z, 90`, `struct_translate 0, 1.5, 0`; order mirror -> rotate -> translate): brings an imported structure (Nastran, ANSYS, STL, ...) into the aero frame (x downstream = inflow, y right, z up) without editing the file. Nodes, mode shapes (translations as vectors, rotations as pseudo-vectors) and the preset aero surface follow; frequencies and generalised masses are invariant. A rotation that turns the chord away from +x cannot be followed by a preset surface - give `surfaceN` explicitly. Example: `configs/flutter/ex1/config_goland_pk_mirror.txt` (same flutter speed as the unmirrored case).

## Full aircraft: control surfaces, free-flying body axes, commands

- **Control surfaces** (`controlN name, surface, hinge, eta0, eta1 [, gain] [, antisym]`): TE down is positive. Several lines with the same name form one linked control, like a ZAERO AESLINK. The signed `gain` covers mirrored or flipped hinge frames, and `antisym` flips the left half. `control_hinge_axis hinge` rotates about the actual hinge line instead of the local y axis.
- **Linked controls** (`control_linkN name, control, gain [, control, gain ...]`): one new input made of existing controls, like a Nastran AELINK. The linked column is Σ gain × the part columns, and the parts stay available under their own names. Use it for controls imported from a structural model, for example the four ruddervators of a V-tail as `pitch` for trim / maneuver `control pitch`. `trim` and `maneuver` check the control name before computing the GAF table, so a wrong name fails in seconds. `trim_links follower, variable, ratio, ...` (trim static / survey) makes a control or applied force follow another trim variable, for example a flap that turns with the angle of attack. An AELINK of an `aero_deck` whose independent is ANGLEA, SIDES, ROLL, PITCH, YAW, or that has several independents, is read as such a link. In Studio the links are built in a form under the control picker (trim / maneuver) or under `deflections` (aero steady). Each surface row has trailing edge ↓ down / ↑ up and a gain. The tools are Add all, All down, Left side up and Reverse. Renaming a link also updates `control` and `deflections`.
- **Flaps that hang on a hinge line** (`structure nastran` with a bulk deck): a flap or aileron tied to the wing only by springs, bushes or hinge links is a part of its own; the boxes over it are splined on its own nodes, and a row of box edges is put on the hinge line (notice CFG-SPLINE-004). `spline_parts joined` keeps one spline and equal boxes.
- **Full-span models clamped at the centre** with `symmetry symmetric` / `antisymmetric`: both halves have the same frequencies, and mixed pairs of modes are separated into a symmetric and an antisymmetric one.
- **Spline grid sets from the bulk/deck** (`spline_bulk file`, `spline_scope surface`): for each lifting surface, uses the structural grids of the Nastran SPLINE1/2/4 + SET1 (CAERO1 id in the surface name) or ZAERO SPLINE1/2/3 → PANLST1/2/3 → CAERO7 cards (surface name ending in the CAERO7 id). Only the grid sets are taken; FLAAP's own spline is fitted on them.
- **Nastran strip and Mach-box panels** (`aero_deck`): CAERO4 with `aero_method strip`, CAERO5 / PAERO5 with `piston` (thickness integrals or section, mean incidence, NTHRY), CAERO3 / PAERO3 with `machbox`, `zona7` or `sonic` (examples `configs/flutter/ex43`, `ex49`, `ex50`, and `ex51` with an aileron). Their control surfaces are read too: CAOC of PAERO4 / PAERO5 (turned by SPLINE3 COMP 6) and NCTRL of PAERO3 (moved by the LISTC1 / LISTC2 points; side edges need not run along the flow). SPLINE3 also works on the points of a CAERO3. Surface-spline smoothing DZ and SPLINE4 METH RIS are read.
- **Finite plate spline** (`spline fps`; Nastran SPLINE1 / SPLINE4 METH FPS with NELEM / MELEM, and SPLINE6 with FPS3 / FPS6): a plate with free edges, so the wing curls less beyond the outer structural nodes than with `ips`; FPS6 also follows the grid rotations. SPLINE7 is solved as the SPLINE2 beam. Not modelled for SPLINE6 / SPLINE7: the RBE3 averages between grids and spline and the virtual surface; the run says so.
- **ZAERO bulk data** (`aero_deck` with AEROZ / CAERO7 / BODY7 cards): surfaces, bodies, splines (SPLINE0-3, ATTACH), controls (AESURFZ, AESLINK) and TRIM cards are read directly. Not used: ACOORD DELTA (a static route stops on it) and ZTAIC data. PAFOIL7 thickness is read. TRIM values are mapped with the units and signs of the examples in the ZAERO 9.2 Applications Manual (ch. 4): angles in degrees, PRATE / QRATE / RRATE non-dimensional; TRIMLNK becomes `trim_links`, except a link to a rate. The card formats follow the public pyNastran reader, not the ZAERO manual. Example: `configs/flutter/ex46`.
- **Flight points of a deck** (`aero_deck_flutter <id>` or `auto`; route flutter): Mach number, densities, speeds, reduced frequencies and structural damping come from the FLUTTER card of the aero deck: Nastran FLUTTER / FLFACT / MKAERO1-2 / TABDMP1 (PK, PKNL, K) or ZAERO FLUTTER with FIXMDEN, FIXMACH, FIXMATM or FIXHATM, MKAEROZ and ATMOS. The steps between the deck's points are divided to about 100. A key in the config replaces the deck's value. Example `configs/flutter/ex56`: 1.7 % (flat plate) and 1.2 % (with thickness) below the ZAERO flutter speeds of its Applications Manual.
- **Free-free models as free-flying aircraft** (`rigid_body_axes plunge, pitch[, roll, lateral, yaw]`, `rigid_body_ref x, y, z`): the rigid modes of the FE model are replaced by ideal body-axis motions about `rigid_body_ref`. The mass, CG and inertia come from the FE rigid modes. Elastic modes are kept unchanged. Used by flutter, gust and maneuver. For `trim static` and `maneuver checked` on an imported model (nastran, ansys, calculix, openradioss_eig, legacy), an unset `rigid_body_axes` defaults to `plunge, pitch` (and Nastran's `rigid_modes` to `true`); a clamped model then stops with "no rigid-body modes".
- **Commanded maneuver** (`model maneuver`, `mode command`, `control NAME`, `command_table t0, d0, t1, d1, ...` [deg], `actuator a0, a1, a2` for a0/(s³+a2 s²+a1 s+a0)): this is the ZAERO MLOADS-type time history. Results are n_z, α, q, control and station loads.
- **Stations** (`stationN name, px, py, pz, ax, ay, az [, surface prefix, ...]`): the optional prefixes keep only the named surfaces, for example a wing root cut that excludes the tail. Without FE mass/stiffness matrices (an .f06 modal model only) the loads are the aerodynamic part.
- **Fixed design gust** (`gust_velocity` in `model gust`): sets a fixed U_ds [m/s TAS] for every gradient instead of the CS-25 law, for example ZAERO DGUST WGV·V.
- **Figures**: modal, flutter, gust and maneuver runs write `figures/geometry.png` (3-D and plan view of aero boxes, controls and structural nodes) and `figures/modes.png`.

## Package layout

| module | content | Fortran origin |
|---|---|---|
| `flaap.geometry` | trapezoidal lifting surfaces, control surfaces, box lattice, symmetry | `aero_paneling_VLM.f90` |
| `flaap.aero.vlm` | steady vortex lattice (horseshoes, Prandtl–Glauert) | `aero_paneling_VLM.f90` |
| `flaap.aero.dlm` | doublet-lattice method (Albano–Rodden, quartic kernel, Laschka) | `DLM.obj` (source missing; reimplemented) |
| `flaap.aero.gaf` | aero modes, normalwash, GAF tables `Q(k)`, gust column, pressures | `calculation.f90` |
| `flaap.aero.rfa` | Roger RFA (auto-weighted, constrained), minimum-state RFA | `generalizedforce.obj`, `STATESPACE.f90` |
| `flaap.aero.strip` | Theodorsen / Sears strip theory (`aero_method strip`: flutter, trim, gust, transient, ase, maneuver, freeplay) | – (new) |
| `flaap.aero.uvlm` | steady VLM (Trefftz drag, span load), nonlinear UVLM (time-domain CL / CD / Cm, gusts, free wake), linearised UVLM (GAFs, discrete-time state-space flutter) | – (new) |
| `flaap.aero.supersonic` | piston theory and Mach-box supersonic GAFs | – (new) |
| `flaap.aero.supersonic_panel` | supersonic constant-pressure panel method, interfering non-coplanar surfaces (`aero_method zona7`) | – (new) |
| `flaap.aero.sonic_panel` | panel method at Mach 1 exactly (`aero_method sonic`) | – (new) |
| `flaap.aero.tsd` | 3-D transonic small-disturbance solver (steady nonlinear + time-linearised harmonic); equal chordwise cells or cells refined at the nose (key `tsd_le_refine`), classic equation or with the swept-flow terms (`tsd_coefficients`) | – (new) |
| `flaap.aero.tsd_viscous` | turbulent boundary layer and wake of the TSD strips (lag-entrainment method of NASA TP-3197), solved together with the steady and the time-linearised flow; attached flow, key `tsd_reynolds` | – (new) |
| `flaap.aero.tsd_lifting` | lifting TSD: nonlinear mean flow with incidence and camber (NACA 4-digit or section files; upper / lower fields, wake jump), CL and shock positions vs alpha, GAFs about the lifting mean flow | – (new) |
| `flaap.aero.tsd_background` | steady flow around the wing read from a file (CFD: Mach number, Cp or streamwise velocity at points) as the mean flow of the time-linearised TSD solver; key `tsd_mean_file`; PLOT3D grid and solution files through `flaap.io.plot3d` (`tsd_mean_grid`, `tsd_mean_axes`, `tsd_mean_scale`, `tsd_mean_shift`) | – (new) |
| `flaap.aero.tsd_region` | the plane of a `tsd_increment` region: turns a wing with dihedral, a fin or a left wing into the half wing the TSD solvers compute | – (new) |
| `flaap.aero.tsd_planform` | cranked half wing of the TSD solvers: joins adjoining trapezoids in one plane, grid stations on the kinks | – (new) |
| `flaap.aero.tsd_static` | TSD mean flow on the wing bent and twisted by its own lift: static equilibrium of the clamped modal model with the nonlinear flow at a given dynamic pressure, static divergence pressure; key `tsd_static_q` | – (new) |
| `flaap.aero.sections` | wing sections of the TSD mean flow: section coordinate files (one loop from the trailing edge, or upper and lower blocks) and NACA names, thickness and camber with their slopes, sections at span stations blended linearly (`tsd_sections`; `tsd_thickness` / `tsd_camber` also take a file) | – (new) |
| `flaap.flutter` | K (V-g), PK, p and g (damping perturbation) methods, mode tracking, flutter / divergence / hump identification, matched point, legacy output files | `flutter_k_method`, `flutter_P-K_method`, `VG`, `saveV_g.f90`, `vg_method_old.f90` |
| `flaap.margin` | headless flutter / divergence margin over an altitude / Mach / EAS envelope (dict result, no files) for design loops: spline, DLM AIC (LU per Mach and k) and GAF tables cached across modal models on the same nodes | – (new) |
| `flaap.nodal_loads` | restrained-wing load case (incidence for an n_z lift, static elastic deformation) and its aerodynamic nodal loads on the structural nodes by the spline transpose (force / moment conservation check), CalculiX `*CLOAD` export in the deck's ids / axes / units; `NodalLoadAnalyzer` reuses the spline and steady AIC across modal models (trim / mode loads) | – (new) |
| `flaap.timedomain` | aeroelastic state space (`A, B, C, D`) with gust and control inputs and load outputs | `generate_A_matrices`, `STATESPACE.f90` |
| `flaap.gust` | CS-25 1-cos gusts, gust envelope, von Kármán / Dryden turbulence (`A_bar`, `N0`), frequency-domain check | – (new) |
| `flaap.trim` | static aeroelastic trim, divergence, control effectiveness, reversal | – (new) |
| `flaap.vn_diagram` | maneuver and gust V-n diagram (stall lines, limit load factors, Pratt gust lines) and its corner flight cases for the load survey | – (new) |
| `flaap.stress` | element stresses of nodal loads: static FE solution (restrained or inertia relief), shell / ply / bar / rod / solid stresses, margin of safety | – (new) |
| `flaap.maneuver` | rigid + elastic aircraft model, short period, CS-25.331(c) checked and abrupt pitch maneuvers | – (new) |
| `flaap.loads` | monitor stations, force-summation and mode-displacement loads | – (new) |
| `flaap.structures` | modal model, beam FE, MITC4 orthotropic plate FE, flat shell quad4 / tri3, solid tet4 / tet10 / hex8, generic FE assembly, STL / STEP → gmsh → FE modal, gmsh mesher for `.geo` / `.msh` / CAD (`gmsh_mesher`), IPS / TPS / RBF / beam / legacy splines | `TPS_lib.f90`, `Thin_plate_spline.f90`, `calculation.f90` |
| `flaap.nonlinear` | freeplay / bilinear / preloaded hinge springs, exact-switching time marching, LCO detection, describing function, bifurcation sweeps | – (new) |
| `flaap.gvt` | ground vibration test: sensor points on the model, MAC, mode pairing, COMAC, model updating by regularised least squares on the frequencies (and mode shapes) | – (new) |
| `flaap.harmonic_balance` | limit cycles by harmonic balance: several harmonics and elements, laws that are not symmetric, steady load; continuation over the speed with turning points, stability of each cycle | – (new) |
| `flaap.hinge_friction` | Coulomb friction in a hinge element (stick–slip with a contact stiffness), its describing function and time marching | – (new) |
| `flaap.ase` | actuators, sensors, static / dynamic controllers, closed-loop flutter, Nyquist / Bode margins, gust load alleviation | – (new) |
| `flaap.io.ansys`, `flaap.io.openradioss`, `flaap.io.openradioss_results`, `flaap.io.calculix` | ANSYS modal results (MAPDL listing, PRNSOL, Workbench, `.cdb`, `.rst`), OpenRadioss starter decks → FE / modal model, Radioss `/EIG` mode shapes + frequencies from `anim_to_vtk` files, CalculiX `*FREQUENCY` `.frd` (short / long ASCII) + `.dat` eigenvalue table | – (new) |
| `flaap.io.unv`, `flaap.io.nastran_pch`, `flaap.io.nastran_op2`, `flaap.io.abaqus`, `flaap.io.modal_txt`, `flaap.io.modal_import` | (`flaap.io.op4`, `mass_matrix`, `mode_stress`, `modal_matrices`: the files next to them) modal-data importers, each with a small writer: universal file (datasets 164, 15/781/2411, 2420, 55/2414; real and complex modes), Nastran punch (`$EIGENVECTOR`, SORT1 real) + bulk GRID/CORD, Nastran OP2 (32-bit little-endian GEOM1 / LAMA / OUGV1; pyNastran optional), Abaqus `.dat` node output + `.inp` nodes and `*TRANSFORM`, FLAAP `modes.txt`; shared units / generalized-mass handling | – (new) |
| `flaap.launcher` | AI-CAE4ALL-style config parser, preflight diagnostics, route specs, runners, output contract (`FLAAP_main.py`), parameter studies (`study_spec`, `study_routes`) | – (new) |
| `flaap.aero.gaf_replace` | own generalized aerodynamic matrices (modal, control, gust blocks) in the place of the computed ones | – (new) |
| `flaap.aero.shared` | aerodynamic matrices and GAF tables kept in memory and shared by the runs of a parameter study | – (new) |
| `flaap.io.legacy` | `LEE_input.txt`, `M_K.txt`, `MODESHAPE_input.txt`, `atmosphere_input.txt` and a full legacy run | `input*.obj`, `FLAAP_main.obj` |
| `flaap.io.nastran` | GRID (small, large, free field), `.f06` eigenvalues and eigenvectors → modal model | `read_f06.f90` |
| `flaap.io.nastran_fe` | Nastran bulk / run deck → FLAAP's own FE → normal modes and linear statics without Nastran (`structure nastran` with a `.bdf` / `.dat` / `.nas`). Supported: GRID/GRDSET (CP, CD, PS), CORD1/2 R/C/S; CQUAD4/CQUADR (MITC4 + QM6, T1–T4, ZOFFS), CTRIA3/CTRIAR (DKT + Allman); PSHELL (MAT1/MAT2/MAT8, MID4), PCOMP/PCOMPG (CLT, LAM blank/SYM); CBAR/CBEAM + PBAR/PBEAM (constant)/PBARL/PBEAML (ROD, TUBE, BAR, BOX, I), BAROR, CROD/PROD/CONROD; CELAS1/2, PELAS, CBUSH/PBUSH; CONM1, CONM2, CMASS1/2, PMASS; RBE2, RBE3, RBAR, MPC/MPCADD; SPC/SPC1/SPCADD; FORCE/MOMENT/GRAV/LOAD; case-control SPC/MPC/LOAD/METHOD. Full table and conventions: `examples/nastran_fe/README.md`. `nastran_reduction guyan` takes the modes from the ASET / OMIT analysis set (default: full model). Cards that change stiffness, mass or constraints but are not modelled stop the run with their names and counts (`unsupported_cards ignore` turns this into a warning; preflight CFG-NASTRAN-001) | – (new) |
| `flaap.linalg`, `flaap.atmosphere` | complex LU inverse and determinant, eigen sort, MAC; ISA atmosphere | `c_inverse`, `C_det1`, `c_eigen`, `c_matrix_sort_imag`, `transpose_vector`, `air_properties`, `altitute` |
| `flaap.models` | Goland wing, AGARD 445.6 weakened model 3, demo flexible aircraft | – |
| `flaap.launcher`, `flaap.cli` | key-value `.txt` configs (parser, preflight, routes, output contract) and the `python -m flaap` command line | – |
| `studio/` | FLAAP Studio local web GUI (stdlib HTTP server + vanilla JS) | – (new) |
| `docs/whitepaper/` | white paper generator (reportlab) | – (new) |

Conventions:
- Axes: x downstream, y right, z up. SI units.
- Harmonic time dependence e^{iωt}; reduced frequency k = ωb/U.
- The pressure jump ΔCp is positive for lift.
- Rotation r_y is positive nose-up.

## Input files

Every input is a flat `key value` text file (`configs/<route>/exN/*.txt`, see [docs/CONFIGURATION.md](docs/CONFIGURATION.md)). `python -m flaap run CONFIG.txt` is the same as `python FLAAP_main.py --config CONFIG.txt`. The model files that a config points to (`structure_file`, `.f06`, `.cdb`, `.vtk`, `.stl`, ...) are read in their native formats.

Modes computed by another program can be imported with `structure unv | nastran_pch | nastran_op2 | abaqus | modal_txt` (examples in `configs/modal/ex11`-`ex15` and `examples/<format>/`). The importers keep the node ids and rotate shapes given in local systems (Nastran CD, Abaqus `*TRANSFORM`, UNV dataset 2420 with `unv_cs_matrix`) to the global axes. Units come from the file where it states them (UNV dataset 164, `modes.txt` `units` line); otherwise give `units` (Nastran and Abaqus files carry no unit system). The generalized masses are taken from `modal_mass` numbers, else `modal_mass unit`, else the file (UNV modal mass, OP2 `LAMA`, Abaqus eigenvalue table, `frequency_file` `.f06`), else 1 with a warning. `modal_txt` (the `modes.txt` that every FLAAP run writes, format in [docs/OUTPUT_FORMAT.md](docs/OUTPUT_FORMAT.md)) is the recommended neutral format for modes from any other tool.

More files of the same finite element run make imported modes as useful as a Nastran deck: `mass_matrix_file` (Nastran OUTPUT4 / DMIG with MGG or MGH, or an Abaqus mass matrix) puts the inertia of the structure into the station loads, `mode_stress_file` (Nastran `.f06`, DMI or a text table) gives element stresses in trim, gust, maneuver and transient runs, and `modal_matrices_file` (SMHH / SKHH / SBHH) replaces the generalized matrices, for example after fuel burn (`configs/gust/ex10`, `configs/flutter/ex54`).

## Validation

Every validation case has its own folder `validation/<NN>_<name>/`: input files (`input/`), results (`output/`), explanation
(`README.md`), compared numbers and the reason of every gap (`case.txt`) and a step-by-step Studio tutorial (PowerPoint, Korean).

- [validation/README.md](validation/README.md): list of the cases with their reference level and verdict.
- [validation/REPORT.md](validation/REPORT.md): all compared numbers by capability, why the remaining differences exist, and the
  capabilities that have no external reference yet.
- [docs/FLAAP_Whitepaper.pdf](docs/FLAAP_Whitepaper.pdf), chapter 4: the same content as a document.

References are used in the order experiment, other independent code, analytic solution. A gap above about 5 % carries its cause and
whether that cause was tested (confirmed), is only likely (candidate) or is unknown.
(검증: 사례별 폴더에 입력, 결과, 비교표, 차이의 이유, 따라하기 PPT가 있습니다. 전체 수치는 `validation/REPORT.md`에 있습니다.)

## Proposed next features

1. **Higher-order supersonic aerodynamics:** an external reference for supersonic non-coplanar interference, a wing-body measurement at M >= 1 (one comparison with ZAERO exists), and the effect of the body thickness on the wing (the Mach box, piston theory, the panel method `aero_method zona7`, wing thickness and moving bodies are in).
2. **g method:** an external reference comparison (`mode g`; Mach sweeps and matched points are in).
3. **Extending TSD:** time-marching TSD for shock motion and LCO, separated flow, the steady interference between regions (a fin at sideslip loading the tailplane), and a wind-tunnel comparison for a cranked wing, for a statically deformed one and for a mean flow read from CFD (`tsd_mean_file`). In already: cranked half wings, also as a `tsd_increment` region (`inner+outer`), wings that start at a body side, regions in any attitude (dihedral, V-tail, fin, left wing, full-span models; example `flutter/ex48`), mean incidence and sideslip of the regions (`tsd_alpha`, `tsd_beta`), the statically deformed shape in the mean flow (`tsd_static_q`), section files and sections that change along the span (`tsd_sections`), an attached turbulent boundary layer (`tsd_reynolds`), mean incidence, jig twist and camber.
4. **More nonlinearities:** following period-doubled and two-frequency motions (harmonic balance reports where they start; time marching computes them).
5. **Bodies:** for the ZONA6-type wing-body method (in: `aero_method zona6`, body source panels), body doublets / body wake for lifting fuselages and a wing-body test comparison.
6. **Optimization:** mass-balance and stiffness tailoring on the analytic flutter-speed derivatives (which are in).
7. **More interfaces:** ZAERO / SOL 145-146 GAF exchange, CFD (Euler / RANS) GAFs.
8. **Test correlation:** automatic pairing for closely spaced modes, and wind-tunnel / flight-test damping trends against the prediction (GVT import, MAC, COMAC and model updating are in: `flaap.gvt`).
9. **More references:** see the last chapter of `validation/REPORT.md`.
10. **Radioss binary animation reader** (A### files without `anim_to_vtk`) and a Radioss `/EIG` round trip on a real run.
11. **Parameter studies:** a PDF report of a study, and design-of-experiments sampling for more than two settings (one or two settings with every combination are in: `study_key`).

## Legacy Fortran program

The original files are kept unchanged in `legacy_fortran/`:

- `src/*.f90`: sources;
- `build/*.obj`, `*.mod`, `BuildLog.htm`: build products;
- `FLAAP.exe`, the Conyers input deck, `Vg_save.dat` / `Vf_save.dat` / `pk_results_mode*.dat` and the Nastran sample `20.f06`, in the folder itself;
- `cases/`: the Conyers and modified Goland deck folders;
- `old_strange_Versions/`.

Only their location changed. The source of the main program, the DLM and the PK solver was never included in this snapshot (only `.obj` files exist). Those parts were reimplemented from the program flow, the remaining sources and the literature. `python -m flaap legacy <dir>` reads the same input files and writes `Vg_save.dat`, `Vf_save.dat` and `pk_results_mode*.dat` in the original format.

## License

FLAAP's original code, documentation, examples and validation material are licensed under **NoClaude BY-NC-SA 4.0** (`LicenseRef-NoClaude-BY-NC-SA-4.0`, full text in [`LICENSE`](LICENSE)): attribution, noncommercial use only, share-alike, and no rights for Anthropic's own purposes (independent users may use Claude as a tool). It is a custom license, not a Creative Commons license.

Third-party material in this repository (the LGPL spline routines in `legacy_fortran/src/`, pyNastran / NASTRAN_CoFE / DLR Loads Kernel models, vendor output listings, published reports) keeps its own terms; see [`THIRD_PARTY_NOTICES.md`](THIRD_PARTY_NOTICES.md).

원본 코드와 문서는 NoClaude BY-NC-SA 4.0(저작자 표시, 비상업적 이용, 동일 조건 변경 허락, Anthropic 자체 목적 사용 제외)을 따릅니다. 제3자 자료는 원래 라이선스를 따릅니다.
