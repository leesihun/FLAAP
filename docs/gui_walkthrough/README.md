# FLAAP Studio GUI 검증 재현 가이드

모든 validation 케이스를 **FLAAP Studio GUI** 로 처음부터 다시 만든 과정이다. 각 단계(구조 → 작업 → 공력 형상 → DLM 패널 → 보간 → 조건 → 실행 → 결과)마다 실제 화면을 캡처했다. 스크린샷은 `python tools/gui_cases/run_case.py <slug>` (Playwright) 로 자동 생성되고, 이 문서는 `python tools/gui_doc.py` 로 만든다.

> 검증 판정 자체(기준값 대비 오차)는 `validation/REPORT.md` 가 정본이다. 여기 적은 기준값은 그 요약이다.

## 목차

- **FE 구조 모델 (고유진동)**
  - [ANSYS 모달 결과 불러오기](#fe_structures-ansys_modal)
  - [CalculiX .frd / .dat 불러오기](#fe_structures-calculix_modal)
  - [CalculiX .frd 모드로 PK 플러터](#fe_structures-calculix_pk)
  - [gmsh 판 날개 PK 플러터](#fe_structures-gmsh_pk)
  - [gmsh .geo 판 날개 모드](#fe_structures-gmsh_plate)
  - [gmsh .geo 고체 막대 모드 (tet10)](#fe_structures-gmsh_solid)
  - [Radioss /EIG 모드 파일](#fe_structures-openradioss_eig)
  - [OpenRadioss 덱 불러오기](#fe_structures-openradioss_modal)
  - [후퇴 평판 MITC4 고유진동 (modal)](#fe_structures-plate_modal)
  - [후퇴 평판 PK 플러터 (판 FE + DLM)](#fe_structures-plate_pk)
  - [STL 형상 → tet10 FE 모달](#fe_structures-stl_modal)
  - [STL 날개 PK 플러터](#fe_structures-stl_wing_pk)
- **AGARD 445.6 / 선형 DLM / TSD / Mach box**
  - [선형 DLM 플러터: AGARD 445.6 M 0.499](#agard445-flutter_M0499)
  - [선형 DLM 플러터: AGARD 445.6 M 0.901](#agard445-flutter_M0901)
  - [초음속 Mach box 플러터: AGARD 445.6 M 1.141](#agard445-machbox_M1141)
  - [AGARD 445.6 FE 고유진동 (modal)](#agard445-modal)
  - [TSD 천음속 플러터: AGARD 445.6 M 0.954](#agard445-tsd_flutter_M0954)
  - [TSD 양력 평균류 플러터: AGARD 445.6 M 0.954, α=1°](#agard445-tsd_flutter_M0954_alpha)
  - [TSD 비정상 공력 표 (tsd gaf): AGARD 445.6 M 0.954](#agard445-tsd_gaf)
  - [TSD 정상 평균류: AGARD 445.6](#agard445-tsd_steady)
- **Goland 날개: 플러터, 발산, 거스트, 프리플레이, GLA**
  - [정적 공탄성 발산 압력: Goland 날개](#goland-divergence)
  - [PK / K / p 해법 비교: Goland 날개](#goland-flutter_all)
  - [선형 DLM 플러터: Goland 날개 PK](#goland-flutter_pk)
  - [프리플레이 LCO: Goland 날개 + 플랩](#goland-freeplay_flap)
  - [DLM GAF 표: Goland 날개](#goland-gaf)
  - [거스트 하중 경감 (GLA): Goland 날개 + 플랩](#goland-gla)
  - [연속 난류 응답: Goland 날개](#goland-gust_continuous)
  - [1-cos 이산 거스트 하중: Goland 날개](#goland-gust_discrete)
  - [보 FE 고유진동: Goland 날개](#goland-modal_beam)
  - [구조 y-대칭 입력 (struct_mirror): Goland PK 플러터](#goland-pk_mirror)
  - [선형화 UVLM 플러터: Goland 날개](#goland-uvlm_flutter)
- **원본 Fortran 호환**
  - [원본 Fortran 덱 직접 읽기](#legacy_fortran-legacy_pk)
  - [Nastran .f06 + 원본 Fortran 평판 PK](#legacy_fortran-nastran_pk)
- **양력 TSD 평균류**
  - [양력 TSD 평균류: NACA 0012 날개 M 0.8](#naca0012_tsd-alpha_sweep)
- **초음속 piston theory**
  - [초음속 piston theory 플러터: 후퇴 평판 M 2](#supersonic-plate_piston_M2)
- **VLM / UVLM**
  - [VLM 정상 하중 (aero steady): 보조익 후퇴 날개](#vlm_uvlm-aero_steady)
  - [UVLM 1-cos 거스트: Küssner 함수](#vlm_uvlm-gust_1cos)
  - [UVLM 충격 시동: Wagner 함수](#vlm_uvlm-impulsive)
  - [UVLM 조화 플런지: 추력](#vlm_uvlm-plunge_thrust)
  - [VLM 정상 해석: 직사각형 날개 A=8](#vlm_uvlm-steady)
  - [조종면 효율과 역효 (trim control): 판 날개 보조익](#vlm_uvlm-trim_control)
- **프리플레이 LCO / ASE (전형 단면)**
  - [능동 플러터 억제: 전형 단면 (ASE)](#typical_section-afs)
  - [프리플레이 분기도 (bifurcation): 전형 단면](#typical_section-freeplay_bifurcation)
  - [프리플레이 LCO 서술함수: 전형 단면](#typical_section-freeplay_df)
  - [프리플레이 시간 적분: 전형 단면](#typical_section-freeplay_time)
  - [루프 이득/위상 여유: 전형 단면 (ASE)](#typical_section-margins)
- **개루프 플러터 속도: 피치-플런지 풍동 모델 (ASE 경로, 단면 파라미터 직접 입력)**
  - [개루프 플러터 속도: CSIR/Wits 피치-플런지 모델 (후방 cg)](#icas_pitch_plunge-aft)
  - [개루프 플러터 속도: CSIR/Wits 피치-플런지 모델 (기준 cg)](#icas_pitch_plunge-baseline)
  - [개루프 플러터 속도: CSIR/Wits 피치-플런지 모델 (전방 cg)](#icas_pitch_plunge-forward)
- **전기체 자유비행 PK 플러터 (강체 모드 포함, Nastran 모달 기저 + DLM)**
  - [전기체 자유비행 PK 플러터: UMN mAEWing2 (Nastran 모드 + DLM)](#maewing2-flutter_pk)
- **판 FE + DLM (NASA TP-1685)**
  - [정적 공탄성 발산: NASA TP-1685 A=4, 후퇴각 -15°, 격자 12x24](#nasa_tp1685-A4_sweep-15_trim_12x24)
  - [정적 공탄성 발산: NASA TP-1685 A=4, 후퇴각 -15°, 격자 4x8](#nasa_tp1685-A4_sweep-15_trim_4x8)
  - [고유진동: NASA TP-1685 A=4, 후퇴각 -30°, 격자 8x16](#nasa_tp1685-A4_sweep-30_modal_8x16)
  - [정적 공탄성 발산: NASA TP-1685 A=4, 후퇴각 -30°, 격자 8x16](#nasa_tp1685-A4_sweep-30_trim_8x16)
  - [고유진동: NASA TP-1685 A=4, 후퇴각 0°, 격자 8x16](#nasa_tp1685-A4_sweep0_modal_8x16)
  - [고유진동: NASA TP-1685 A=8, 후퇴각 -15°, 격자 8x16](#nasa_tp1685-A8_sweep-15_modal_8x16)
  - [정적 공탄성 발산: NASA TP-1685 A=8, 후퇴각 -15°, 격자 8x16](#nasa_tp1685-A8_sweep-15_trim_8x16)
  - [고유진동: NASA TP-1685 A=8, 후퇴각 -30°, 격자 8x16](#nasa_tp1685-A8_sweep-30_modal_8x16)
  - [정적 공탄성 발산: NASA TP-1685 A=8, 후퇴각 -30°, 격자 8x16](#nasa_tp1685-A8_sweep-30_trim_8x16)
  - [PK 플러터: NASA TP-1685 A=8, 후퇴각 -7.5°, 격자 8x16](#nasa_tp1685-A8_sweep-7.5_flutter_8x16)
  - [고유진동: NASA TP-1685 A=8, 후퇴각 -7.5°, 격자 8x16](#nasa_tp1685-A8_sweep-7.5_modal_8x16)
  - [PK 플러터: NASA TP-1685 A=8, 후퇴각 0°, 격자 8x16](#nasa_tp1685-A8_sweep0_flutter_8x16)
  - [고유진동: NASA TP-1685 A=8, 후퇴각 0°, 격자 8x16](#nasa_tp1685-A8_sweep0_modal_8x16)
  - [정적 공탄성 발산: NASA TP-1685 전진익 평판](#nasa_tp1685-divergence_sweep15)
  - [플러터: NASA TP-1685 무후퇴 평판](#nasa_tp1685-flutter_sweep0)
  - [NASA TP-1685 전진익 평판 고유진동 (판 FE)](#nasa_tp1685-modal_sweep15)
- **자유 비행 항공기 트림 / 기동**
  - [Abrupt 기동: 시범 항공기](#demo_aircraft-maneuver_abrupt)
  - [Checked 기동: 시범 항공기](#demo_aircraft-maneuver_checked)
  - [명령 기동 + 액추에이터: 시범 항공기](#demo_aircraft-maneuver_command)
  - [1 g 트림: 시범 항공기](#demo_aircraft-trim)
- **날개-동체 비정상 패널법 (ZONA6형) 플러터**
  - [날개-동체 패널법 플러터 (aero_method zona6): Goland + 동체](#wing_body-zona6_flutter)
- **프로펠러·로터 whirl flutter**
  - [프로펠러 whirl flutter (whirl forward)](#propeller_whirl-forward)
  - [로터 whirl (whirl upward): 축이 위를 향한 로터](#propeller_whirl-upward)
- [GUI 에서 발견해 고친 것](#fixes)
- [GUI 로 재현하지 못한 것](#gaps)

## FE 구조 모델 (고유진동)

<a id="fe_structures-ansys_modal"></a>
### ANSYS 모달 결과 불러오기

*케이스 폴더*: `validation/fe_structures` · *slug*: `fe_structures/ansys_modal`

ANSYS 결과(.out)와 형상(.cdb)을 올려 모드 형상을 읽는다.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_ansys_modal.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/fe_structures/input/config_ansys_modal.txt - 모델 `modal` / 모드 `analysis`

![Studio 시작 화면](fe_structures/ansys_modal/01_start.png)

**2. 1. Job: modal / analysis**

Job 단계에서 무엇을 계산할지(task 카드 **modal**)를 고르고, 어떻게 계산할지(method)를 `modal / analysis`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: modal / analysis](fe_structures/ansys_modal/02_job.png)

**3. 2. Structure: Import file → `ansys`**

**Import file** 아래에서 모델 종류 `ansys`를 고른다. 3D 영역에 파일을 놓으라는 안내가 뜬다.

![2. Structure: Import file → `ansys`](fe_structures/ansys_modal/03_structure_type.png)

**4. 2. Structure: 파일을 올린 뒤**

파일을 올리면 서버가 모델을 읽어 노드와 모드를 미리보기로 만든다. 파일 경로는 서버에 올라간 사본의 `structure_file`로 기록된다.

![2. Structure: 파일을 올린 뒤](fe_structures/ansys_modal/04_structure_loaded.png)

**5. 2. Structure: 불러오기 설정**

모드 수, 길이/질량 단위 환산 등 불러오기 키를 입력한다.

![2. Structure: 불러오기 설정](fe_structures/ansys_modal/05_structure_keys.png)

**6. 3. Modal settings: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![3. Modal settings: 해석 조건과 옵션](fe_structures/ansys_modal/06_analysis.png)

**7. 4. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![4. Run: 생성된 config](fe_structures/ansys_modal/07_config.png)

**8. 4. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 19 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
mach not given; default 0.0 is used.
	mach	
notice	CFG-DEFAULT-001	
symmetry not given; default 'none' is used.
	symmetry	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
not
```

![4. Run: 실행 전 점검 (Validate)](fe_structures/ansys_modal/08_diag.png)

**9. 4. Run: 실행 결과**

실행이 끝났다: `fe_structures_ansys_modal: done (1.7s)`. 로그는 Run log 탭에서 볼 수 있다.

![4. Run: 실행 결과](fe_structures/ansys_modal/09_run_done.png)

**10. 5. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, Figures, Files.

![5. Results: 결과 첫 화면](fe_structures/ansys_modal/10_results.png)

**11. 5. Results: Modes 3D**

`Modes 3D` 결과 화면.

![5. Results: Modes 3D](fe_structures/ansys_modal/11_view_modes_3d.png)

**12. 5. Results: Figures**

`Figures` 결과 화면.

![5. Results: Figures](fe_structures/ansys_modal/12_view_figures.png)

**13. 5. Results: Files**

`Files` 결과 화면.

![5. Results: Files](fe_structures/ansys_modal/13_view_files.png)

**요약**

**기준값**: I/O 일관성 검사 (타 코드 결과 읽기).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% ANSYS modal import - cantilever plate
% written 2026-11-28 23:05:55  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         ANSYS modal import - cantilever plate
model         modal
mode          analysis
status        ok
error         none
elapsed_s     0.95
created       2026-11-28 23:05:55
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\fe_structures_ansys_modal\config_fe_structures_ansys_modal.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_fe_structures_ansys_modal

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz  3.3714, 14.3225, 21.3217, 47.313, 61.7587, 93.4401
summary.nmodes          6

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                 file    kind                          title
  config_resolved.txt  config              "Resolved config"
            modes.txt   modes  "Mode shapes and frequencies"
    figures/modes.png  figure                  "Mode shapes"
end
```

<a id="fe_structures-calculix_modal"></a>
### CalculiX .frd / .dat 불러오기

*케이스 폴더*: `validation/fe_structures` · *slug*: `fe_structures/calculix_modal`

CalculiX 결과 .frd와 주파수 .dat을 올려 읽는다.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_calculix_modal.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/fe_structures/input/config_calculix_modal.txt - 모델 `modal` / 모드 `analysis`

![Studio 시작 화면](fe_structures/calculix_modal/01_start.png)

**2. 1. Job: modal / analysis**

Job 단계에서 무엇을 계산할지(task 카드 **modal**)를 고르고, 어떻게 계산할지(method)를 `modal / analysis`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: modal / analysis](fe_structures/calculix_modal/02_job.png)

**3. 2. Structure: Import file → `calculix`**

**Import file** 아래에서 모델 종류 `calculix`를 고른다. 3D 영역에 파일을 놓으라는 안내가 뜬다.

![2. Structure: Import file → `calculix`](fe_structures/calculix_modal/03_structure_type.png)

**4. 2. Structure: 파일을 올린 뒤**

파일을 올리면 서버가 모델을 읽어 노드와 모드를 미리보기로 만든다. 파일 경로는 서버에 올라간 사본의 `structure_file`로 기록된다.

![2. Structure: 파일을 올린 뒤](fe_structures/calculix_modal/04_structure_loaded.png)

**5. 2. Structure: 불러오기 설정**

모드 수, 길이/질량 단위 환산 등 불러오기 키를 입력한다.

![2. Structure: 불러오기 설정](fe_structures/calculix_modal/05_structure_keys.png)

**6. 3. Modal settings: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![3. Modal settings: 해석 조건과 옵션](fe_structures/calculix_modal/06_analysis.png)

**7. 4. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![4. Run: 생성된 config](fe_structures/calculix_modal/07_config.png)

**8. 4. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 1 warning(s), 18 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
warning	CFG-UNITS-001	
calculix: ccx has no unit system and the .frd is read as SI (m, kg, s): give the unit system of the file. The run log prints the structure bounding box - an aircraft of 20000 'm' is a model in mm.
→ units si | mm_tonne_s | mm_kg_s | cm_g_s | in_lbf_s | ft_slug_s
	units	line 7
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 
```

![4. Run: 실행 전 점검 (Validate)](fe_structures/calculix_modal/08_diag.png)

**9. 4. Run: 실행 결과**

실행이 끝났다: `fe_structures_calculix_modal: done (1.7s)`. 로그는 Run log 탭에서 볼 수 있다.

![4. Run: 실행 결과](fe_structures/calculix_modal/09_run_done.png)

**10. 5. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, Figures, Files.

![5. Results: 결과 첫 화면](fe_structures/calculix_modal/10_results.png)

**11. 5. Results: Modes 3D**

`Modes 3D` 결과 화면.

![5. Results: Modes 3D](fe_structures/calculix_modal/11_view_modes_3d.png)

**12. 5. Results: Figures**

`Figures` 결과 화면.

![5. Results: Figures](fe_structures/calculix_modal/12_view_figures.png)

**13. 5. Results: Files**

`Files` 결과 화면.

![5. Results: Files](fe_structures/calculix_modal/13_view_files.png)

**요약**

**기준값**: I/O 일관성 검사.

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% CalculiX modes - cantilever plate (synthetic sample)
% written 2026-11-28 23:07:29  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         CalculiX modes - cantilever plate (synthetic sample)
model         modal
mode          analysis
status        ok
error         none
elapsed_s     0.94
created       2026-11-28 23:07:29
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\fe_structures_calculix_modal\config_fe_structures_calculix_modal.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_fe_structures_calculix_modal

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz  3.37144, 14.3225, 21.3217, 47.313, 61.7587, 93.4401
summary.nmodes          6

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                 file    kind                          title
  config_resolved.txt  config              "Resolved config"
            modes.txt   modes  "Mode shapes and frequencies"
    figures/modes.png  figure                  "Mode shapes"
end
```

<a id="fe_structures-calculix_pk"></a>
### CalculiX .frd 모드로 PK 플러터

*케이스 폴더*: `validation/fe_structures` · *slug*: `fe_structures/calculix_pk`

CalculiX 모드를 불러와 DLM과 결합.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_calculix_pk.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/fe_structures/input/config_calculix_pk.txt - 모델 `flutter` / 모드 `pk`

![Studio 시작 화면](fe_structures/calculix_pk/01_start.png)

**2. 1. Job: flutter / pk**

Job 단계에서 무엇을 계산할지(task 카드 **flutter**)를 고르고, 어떻게 계산할지(method)를 `flutter / pk`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: flutter / pk](fe_structures/calculix_pk/02_job.png)

**3. 2. Structure: Import file → `calculix`**

**Import file** 아래에서 모델 종류 `calculix`를 고른다. 3D 영역에 파일을 놓으라는 안내가 뜬다.

![2. Structure: Import file → `calculix`](fe_structures/calculix_pk/03_structure_type.png)

**4. 2. Structure: 파일을 올린 뒤**

파일을 올리면 서버가 모델을 읽어 노드와 모드를 미리보기로 만든다. 파일 경로는 서버에 올라간 사본의 `structure_file`로 기록된다.

![2. Structure: 파일을 올린 뒤](fe_structures/calculix_pk/04_structure_loaded.png)

**5. 2. Structure: 불러오기 설정**

모드 수, 길이/질량 단위 환산 등 불러오기 키를 입력한다.

![2. Structure: 불러오기 설정](fe_structures/calculix_pk/05_structure_keys.png)

**6. 3. Aero geometry: surface1 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface1 추가](fe_structures/calculix_pk/06_surface1_added.png)

**7. 3. Aero geometry: surface1 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `plate, 0, 0, 0, 0.5, 0, 1.0, 0, 0.5, 6, 12`.

![3. Aero geometry: surface1 좌표와 패널 수 입력](fe_structures/calculix_pk/07_surface1_typed.png)

**8. 4. DLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. DLM panels](fe_structures/calculix_pk/08_dlm.png)

**9. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](fe_structures/calculix_pk/09_spline.png)

**10. 6. Flight conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Flight conditions: 해석 조건과 옵션](fe_structures/calculix_pk/10_analysis.png)

**11. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](fe_structures/calculix_pk/11_config.png)

**12. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 15 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	spline	
notice	CFG-DEFAULT-001	
aero_method not given; default 'auto' is used.
	aero_method	
notice	CFG-DEFAULT-001	
nlag not given; default 4 is used.
	nlag	
notice	CFG-DEFAULT-001	
material not given; default 'al
```

![7. Run: 실행 전 점검 (Validate)](fe_structures/calculix_pk/12_diag.png)

**13. 7. Run: 실행 결과**

실행이 끝났다: `fe_structures_calculix_pk: done (12s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](fe_structures/calculix_pk/13_run_done.png)

**14. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, ΔCp, Flutter, Figures, Files.

![8. Results: 결과 첫 화면](fe_structures/calculix_pk/14_results.png)

**15. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](fe_structures/calculix_pk/15_view_modes_3d.png)

**16. 8. Results: ΔCp**

`ΔCp` 결과 화면.

![8. Results: ΔCp](fe_structures/calculix_pk/16_view_cp.png)

**17. 8. Results: Flutter**

`Flutter` 결과 화면.

![8. Results: Flutter](fe_structures/calculix_pk/17_view_flutter.png)

**요약**

**기준값**: gmsh 판과 같은 판의 CalculiX 결과와 V_f 일치 (자기일관성) (REPORT 1).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% CalculiX plate (mm-t-s) - PK flutter
% written 2026-11-28 23:58:10  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         CalculiX plate (mm-t-s) - PK flutter
model         flutter
mode          pk
status        ok
error         none
elapsed_s     11.31
created       2026-11-28 23:58:10
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\fe_structures_calculix_pk\config_fe_structures_calculix_pk.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_fe_structures_calculix_pk

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz                3.37144, 14.3225, 21.3217, 47.313
summary.n_boxes                       72
summary.density                       1.225
summary.flutter_pk_converged          true
summary.flutter_pk.kind               flutter
summary.flutter_pk.velocity           70.58472
summary.flutter_pk.freq_hz            9.32286
summary.flutter_pk.mode               2
summary.V_divergence                  92.685
summary.divergence_mode."ccx mode 4"  1.0
summary.divergence_mode."ccx mode 5"  -0.05047954
summary.divergence_mode."ccx mode 6"  -0.01834061
summary.divergence_mode."ccx mode 7"  -0.001165081

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                              file       kind                                                                title
               config_resolved.txt     config                                                    "Resolved config"
```

<a id="fe_structures-gmsh_pk"></a>
### gmsh 판 날개 PK 플러터

*케이스 폴더*: `validation/fe_structures` · *slug*: `fe_structures/gmsh_pk`

gmsh 판 모델 + DLM 플러터.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_gmsh_pk.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/fe_structures/input/config_gmsh_pk.txt - 모델 `flutter` / 모드 `pk`

![Studio 시작 화면](fe_structures/gmsh_pk/01_start.png)

**2. 1. Job: flutter / pk**

Job 단계에서 무엇을 계산할지(task 카드 **flutter**)를 고르고, 어떻게 계산할지(method)를 `flutter / pk`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: flutter / pk](fe_structures/gmsh_pk/02_job.png)

**3. 2. Structure: Import file → `gmsh`**

**Import file** 아래에서 모델 종류 `gmsh`를 고른다. 3D 영역에 파일을 놓으라는 안내가 뜬다.

![2. Structure: Import file → `gmsh`](fe_structures/gmsh_pk/03_structure_type.png)

**4. 2. Structure: 파일을 올린 뒤**

파일을 올리면 서버가 모델을 읽어 노드와 모드를 미리보기로 만든다. 파일 경로는 서버에 올라간 사본의 `structure_file`로 기록된다.

![2. Structure: 파일을 올린 뒤](fe_structures/gmsh_pk/04_structure_loaded.png)

**5. 2. Structure: 불러오기 설정**

모드 수, 길이/질량 단위 환산 등 불러오기 키를 입력한다.

![2. Structure: 불러오기 설정](fe_structures/gmsh_pk/05_structure_keys.png)

**6. 3. Aero geometry: surface1 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface1 추가](fe_structures/gmsh_pk/06_surface1_added.png)

**7. 3. Aero geometry: surface1 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `plate, 0, 0, 0, 0.5, 0, 1.0, 0, 0.5, 6, 12`.

![3. Aero geometry: surface1 좌표와 패널 수 입력](fe_structures/gmsh_pk/07_surface1_typed.png)

**8. 4. DLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. DLM panels](fe_structures/gmsh_pk/08_dlm.png)

**9. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](fe_structures/gmsh_pk/09_spline.png)

**10. 6. Flight conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Flight conditions: 해석 조건과 옵션](fe_structures/gmsh_pk/10_analysis.png)

**11. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](fe_structures/gmsh_pk/11_config.png)

**12. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 15 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	spline	
notice	CFG-DEFAULT-001	
aero_method not given; default 'auto' is used.
	aero_method	
notice	CFG-DEFAULT-001	
nlag not given; default 4 is used.
	nlag	
notice	CFG-DEFAULT-001	
length_scale not given; default
```

![7. Run: 실행 전 점검 (Validate)](fe_structures/gmsh_pk/12_diag.png)

**13. 7. Run: 실행 결과**

실행이 끝났다: `fe_structures_gmsh_pk: done (11.9s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](fe_structures/gmsh_pk/13_run_done.png)

**14. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, ΔCp, Flutter, Figures, Files.

![8. Results: 결과 첫 화면](fe_structures/gmsh_pk/14_results.png)

**15. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](fe_structures/gmsh_pk/15_view_modes_3d.png)

**16. 8. Results: ΔCp**

`ΔCp` 결과 화면.

![8. Results: ΔCp](fe_structures/gmsh_pk/16_view_cp.png)

**17. 8. Results: Flutter**

`Flutter` 결과 화면.

![8. Results: Flutter](fe_structures/gmsh_pk/17_view_flutter.png)

**요약**

**기준값**: CalculiX 판과 V_f 70.585 m/s 일치 (자기일관성) (REPORT 1).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% gmsh plate wing - PK flutter
% written 2026-11-29 00:01:03  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         gmsh plate wing - PK flutter
model         flutter
mode          pk
status        ok
error         none
elapsed_s     11.1
created       2026-11-29 00:01:03
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\fe_structures_gmsh_pk\config_fe_structures_gmsh_pk.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_fe_structures_gmsh_pk

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz            3.37144, 14.3225, 21.3217, 47.313
summary.n_boxes                   72
summary.density                   1.225
summary.flutter_pk_converged      true
summary.flutter_pk.kind           flutter
summary.flutter_pk.velocity       70.58452
summary.flutter_pk.freq_hz        9.322837
summary.flutter_pk.mode           2
summary.V_divergence              92.68441
summary.divergence_mode."mode 1"  1.0
summary.divergence_mode."mode 2"  -0.05048051
summary.divergence_mode."mode 3"  -0.01834077
summary.divergence_mode."mode 4"  0.001165045

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                              file       kind                                                                title
               config_resolved.txt     config                                                    "Resolved config"
```

<a id="fe_structures-gmsh_plate"></a>
### gmsh .geo 판 날개 모드

*케이스 폴더*: `validation/fe_structures` · *slug*: `fe_structures/gmsh_plate`

gmsh 메셔로 quad4 쉘을 만들어 모드 해석.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_gmsh_plate.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/fe_structures/input/config_gmsh_plate.txt - 모델 `modal` / 모드 `analysis`

![Studio 시작 화면](fe_structures/gmsh_plate/01_start.png)

**2. 1. Job: modal / analysis**

Job 단계에서 무엇을 계산할지(task 카드 **modal**)를 고르고, 어떻게 계산할지(method)를 `modal / analysis`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: modal / analysis](fe_structures/gmsh_plate/02_job.png)

**3. 2. Structure: Import file → `gmsh`**

**Import file** 아래에서 모델 종류 `gmsh`를 고른다. 3D 영역에 파일을 놓으라는 안내가 뜬다.

![2. Structure: Import file → `gmsh`](fe_structures/gmsh_plate/03_structure_type.png)

**4. 2. Structure: 파일을 올린 뒤**

파일을 올리면 서버가 모델을 읽어 노드와 모드를 미리보기로 만든다. 파일 경로는 서버에 올라간 사본의 `structure_file`로 기록된다.

![2. Structure: 파일을 올린 뒤](fe_structures/gmsh_plate/04_structure_loaded.png)

**5. 2. Structure: 불러오기 설정**

모드 수, 길이/질량 단위 환산 등 불러오기 키를 입력한다.

![2. Structure: 불러오기 설정](fe_structures/gmsh_plate/05_structure_keys.png)

**6. 3. Modal settings: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![3. Modal settings: 해석 조건과 옵션](fe_structures/gmsh_plate/06_analysis.png)

**7. 4. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![4. Run: 생성된 config](fe_structures/gmsh_plate/07_config.png)

**8. 4. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 16 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
mach not given; default 0.0 is used.
	mach	
notice	CFG-DEFAULT-001	
symmetry not given; default 'none' is used.
	symmetry	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
not
```

![4. Run: 실행 전 점검 (Validate)](fe_structures/gmsh_plate/08_diag.png)

**9. 4. Run: 실행 결과**

실행이 끝났다: `fe_structures_gmsh_plate: done (1.8s)`. 로그는 Run log 탭에서 볼 수 있다.

![4. Run: 실행 결과](fe_structures/gmsh_plate/09_run_done.png)

**10. 5. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, Figures, Files.

![5. Results: 결과 첫 화면](fe_structures/gmsh_plate/10_results.png)

**11. 5. Results: Modes 3D**

`Modes 3D` 결과 화면.

![5. Results: Modes 3D](fe_structures/gmsh_plate/11_view_modes_3d.png)

**12. 5. Results: Figures**

`Figures` 결과 화면.

![5. Results: Figures](fe_structures/gmsh_plate/12_view_figures.png)

**13. 5. Results: Files**

`Files` 결과 화면.

![5. Results: Files](fe_structures/gmsh_plate/13_view_files.png)

**요약**

**기준값**: 자기일관성 (REPORT 1).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% gmsh plate wing - quad4 shell modes
% written 2026-11-28 23:58:58  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         gmsh plate wing - quad4 shell modes
model         modal
mode          analysis
status        ok
error         none
elapsed_s     0.96
created       2026-11-28 23:58:58
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\fe_structures_gmsh_plate\config_fe_structures_gmsh_plate.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_fe_structures_gmsh_plate

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz  3.37144, 14.3225, 21.3217, 47.313, 61.7587, 93.4401
summary.nmodes          6

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                 file    kind                          title
  config_resolved.txt  config              "Resolved config"
            modes.txt   modes  "Mode shapes and frequencies"
    figures/modes.png  figure                  "Mode shapes"
end
```

<a id="fe_structures-gmsh_solid"></a>
### gmsh .geo 고체 막대 모드 (tet10)

*케이스 폴더*: `validation/fe_structures` · *slug*: `fe_structures/gmsh_solid`

사면체 2차 요소 모드 해석.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_gmsh_solid.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/fe_structures/input/config_gmsh_solid.txt - 모델 `modal` / 모드 `analysis`

![Studio 시작 화면](fe_structures/gmsh_solid/01_start.png)

**2. 1. Job: modal / analysis**

Job 단계에서 무엇을 계산할지(task 카드 **modal**)를 고르고, 어떻게 계산할지(method)를 `modal / analysis`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: modal / analysis](fe_structures/gmsh_solid/02_job.png)

**3. 2. Structure: Import file → `gmsh`**

**Import file** 아래에서 모델 종류 `gmsh`를 고른다. 3D 영역에 파일을 놓으라는 안내가 뜬다.

![2. Structure: Import file → `gmsh`](fe_structures/gmsh_solid/03_structure_type.png)

**4. 2. Structure: 파일을 올린 뒤**

파일을 올리면 서버가 모델을 읽어 노드와 모드를 미리보기로 만든다. 파일 경로는 서버에 올라간 사본의 `structure_file`로 기록된다.

![2. Structure: 파일을 올린 뒤](fe_structures/gmsh_solid/04_structure_loaded.png)

**5. 2. Structure: 불러오기 설정**

모드 수, 길이/질량 단위 환산 등 불러오기 키를 입력한다.

![2. Structure: 불러오기 설정](fe_structures/gmsh_solid/05_structure_keys.png)

**6. 3. Modal settings: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![3. Modal settings: 해석 조건과 옵션](fe_structures/gmsh_solid/06_analysis.png)

**7. 4. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![4. Run: 생성된 config](fe_structures/gmsh_solid/07_config.png)

**8. 4. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 17 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
mach not given; default 0.0 is used.
	mach	
notice	CFG-DEFAULT-001	
symmetry not given; default 'none' is used.
	symmetry	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
not
```

![4. Run: 실행 전 점검 (Validate)](fe_structures/gmsh_solid/08_diag.png)

**9. 4. Run: 실행 결과**

실행이 끝났다: `fe_structures_gmsh_solid: done (3.3s)`. 로그는 Run log 탭에서 볼 수 있다.

![4. Run: 실행 결과](fe_structures/gmsh_solid/09_run_done.png)

**10. 5. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, Figures, Files.

![5. Results: 결과 첫 화면](fe_structures/gmsh_solid/10_results.png)

**11. 5. Results: Modes 3D**

`Modes 3D` 결과 화면.

![5. Results: Modes 3D](fe_structures/gmsh_solid/11_view_modes_3d.png)

**12. 5. Results: Figures**

`Figures` 결과 화면.

![5. Results: Figures](fe_structures/gmsh_solid/12_view_figures.png)

**13. 5. Results: Files**

`Files` 결과 화면.

![5. Results: Files](fe_structures/gmsh_solid/13_view_files.png)

**요약**

**기준값**: Timoshenko 보 이론 (tet10 0.9 %) (REPORT 1.3).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% gmsh solid bar - tet10 modes
% written 2026-11-28 23:59:49  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         gmsh solid bar - tet10 modes
model         modal
mode          analysis
status        ok
error         none
elapsed_s     2.46
created       2026-11-28 23:59:49
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\fe_structures_gmsh_solid\config_fe_structures_gmsh_solid.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_fe_structures_gmsh_solid

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz  16.4541, 81.2152, 102.943, 287.747
summary.nmodes          4

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                 file    kind                          title
  config_resolved.txt  config              "Resolved config"
            modes.txt   modes  "Mode shapes and frequencies"
    figures/modes.png  figure                  "Mode shapes"
end
```

<a id="fe_structures-openradioss_eig"></a>
### Radioss /EIG 모드 파일

*케이스 폴더*: `validation/fe_structures` · *slug*: `fe_structures/openradioss_eig`

Radioss 고유치 출력과 .rad 입력을 함께 불러온다.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_openradioss_eig.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/fe_structures/input/config_openradioss_eig.txt - 모델 `modal` / 모드 `analysis`

![Studio 시작 화면](fe_structures/openradioss_eig/01_start.png)

**2. 1. Job: modal / analysis**

Job 단계에서 무엇을 계산할지(task 카드 **modal**)를 고르고, 어떻게 계산할지(method)를 `modal / analysis`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: modal / analysis](fe_structures/openradioss_eig/02_job.png)

**3. 2. Structure: Import file → `openradioss_eig`**

**Import file** 아래에서 모델 종류 `openradioss_eig`를 고른다. 3D 영역에 파일을 놓으라는 안내가 뜬다.

![2. Structure: Import file → `openradioss_eig`](fe_structures/openradioss_eig/03_structure_type.png)

**4. 2. Structure: 파일을 올린 뒤**

파일을 올리면 서버가 모델을 읽어 노드와 모드를 미리보기로 만든다. 파일 경로는 서버에 올라간 사본의 `structure_file`로 기록된다.

![2. Structure: 파일을 올린 뒤](fe_structures/openradioss_eig/04_structure_loaded.png)

**5. 2. Structure: 불러오기 설정**

모드 수, 길이/질량 단위 환산 등 불러오기 키를 입력한다.

![2. Structure: 불러오기 설정](fe_structures/openradioss_eig/05_structure_keys.png)

**6. 3. Modal settings: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![3. Modal settings: 해석 조건과 옵션](fe_structures/openradioss_eig/06_analysis.png)

**7. 4. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![4. Run: 생성된 config](fe_structures/openradioss_eig/07_config.png)

**8. 4. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 18 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
mach not given; default 0.0 is used.
	mach	
notice	CFG-DEFAULT-001	
symmetry not given; default 'none' is used.
	symmetry	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
not
```

![4. Run: 실행 전 점검 (Validate)](fe_structures/openradioss_eig/08_diag.png)

**9. 4. Run: 실행 결과**

실행이 끝났다: `fe_structures_openradioss_eig: done (1.8s)`. 로그는 Run log 탭에서 볼 수 있다.

![4. Run: 실행 결과](fe_structures/openradioss_eig/09_run_done.png)

**10. 5. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, Figures, Files.

![5. Results: 결과 첫 화면](fe_structures/openradioss_eig/10_results.png)

**11. 5. Results: Modes 3D**

`Modes 3D` 결과 화면.

![5. Results: Modes 3D](fe_structures/openradioss_eig/11_view_modes_3d.png)

**12. 5. Results: Figures**

`Figures` 결과 화면.

![5. Results: Figures](fe_structures/openradioss_eig/12_view_figures.png)

**13. 5. Results: Files**

`Files` 결과 화면.

![5. Results: Files](fe_structures/openradioss_eig/13_view_files.png)

**요약**

**기준값**: 합성 표본 (자기일관성).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Radioss /EIG modes - cantilever plate (synthetic sample)
% written 2026-11-29 00:01:50  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Radioss /EIG modes - cantilever plate (synthetic sample)
model         modal
mode          analysis
status        ok
error         none
elapsed_s     1.06
created       2026-11-29 00:01:50
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\fe_structures_openradioss_eig\config_fe_structures_openradioss_eig.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_fe_structures_openradioss_eig

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz  8.51718, 20.8757, 52.64, 67.0695, 76.4364, 133.954
summary.nmodes          6

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                 file    kind                          title
  config_resolved.txt  config              "Resolved config"
            modes.txt   modes  "Mode shapes and frequencies"
    figures/modes.png  figure                  "Mode shapes"
end
```

<a id="fe_structures-openradioss_modal"></a>
### OpenRadioss 덱 불러오기

*케이스 폴더*: `validation/fe_structures` · *slug*: `fe_structures/openradioss_modal`

OpenRadioss 덱(.rad)을 올려 FE 모달 해석을 한다.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_openradioss_modal.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/fe_structures/input/config_openradioss_modal.txt - 모델 `modal` / 모드 `analysis`

![Studio 시작 화면](fe_structures/openradioss_modal/01_start.png)

**2. 1. Job: modal / analysis**

Job 단계에서 무엇을 계산할지(task 카드 **modal**)를 고르고, 어떻게 계산할지(method)를 `modal / analysis`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: modal / analysis](fe_structures/openradioss_modal/02_job.png)

**3. 2. Structure: Import file → `openradioss`**

**Import file** 아래에서 모델 종류 `openradioss`를 고른다. 3D 영역에 파일을 놓으라는 안내가 뜬다.

![2. Structure: Import file → `openradioss`](fe_structures/openradioss_modal/03_structure_type.png)

**4. 2. Structure: 파일을 올린 뒤**

파일을 올리면 서버가 모델을 읽어 노드와 모드를 미리보기로 만든다. 파일 경로는 서버에 올라간 사본의 `structure_file`로 기록된다.

![2. Structure: 파일을 올린 뒤](fe_structures/openradioss_modal/04_structure_loaded.png)

**5. 2. Structure: 불러오기 설정**

모드 수, 길이/질량 단위 환산 등 불러오기 키를 입력한다.

![2. Structure: 불러오기 설정](fe_structures/openradioss_modal/05_structure_keys.png)

**6. 3. Modal settings: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![3. Modal settings: 해석 조건과 옵션](fe_structures/openradioss_modal/06_analysis.png)

**7. 4. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![4. Run: 생성된 config](fe_structures/openradioss_modal/07_config.png)

**8. 4. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 18 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
mach not given; default 0.0 is used.
	mach	
notice	CFG-DEFAULT-001	
symmetry not given; default 'none' is used.
	symmetry	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
not
```

![4. Run: 실행 전 점검 (Validate)](fe_structures/openradioss_modal/08_diag.png)

**9. 4. Run: 실행 결과**

실행이 끝났다: `fe_structures_openradioss_modal: done (1.9s)`. 로그는 Run log 탭에서 볼 수 있다.

![4. Run: 실행 결과](fe_structures/openradioss_modal/09_run_done.png)

**10. 5. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, Figures, Files.

![5. Results: 결과 첫 화면](fe_structures/openradioss_modal/10_results.png)

**11. 5. Results: Modes 3D**

`Modes 3D` 결과 화면.

![5. Results: Modes 3D](fe_structures/openradioss_modal/11_view_modes_3d.png)

**12. 5. Results: Figures**

`Figures` 결과 화면.

![5. Results: Figures](fe_structures/openradioss_modal/12_view_figures.png)

**13. 5. Results: Files**

`Files` 결과 화면.

![5. Results: Files](fe_structures/openradioss_modal/13_view_files.png)

**요약**

**기준값**: I/O 일관성 검사.

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% OpenRadioss deck - cantilever plate modes
% written 2026-11-28 23:06:42  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         OpenRadioss deck - cantilever plate modes
model         modal
mode          analysis
status        ok
error         none
elapsed_s     1.1
created       2026-11-28 23:06:42
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\fe_structures_openradioss_modal\config_fe_structures_openradioss_modal.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_fe_structures_openradioss_modal

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz  8.51718, 20.8757, 52.64, 67.0695, 76.4364, 133.954
summary.nmodes          6

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                 file    kind                          title
  config_resolved.txt  config              "Resolved config"
            modes.txt   modes  "Mode shapes and frequencies"
    figures/modes.png  figure                  "Mode shapes"
end
```

<a id="fe_structures-plate_modal"></a>
### 후퇴 평판 MITC4 고유진동 (modal)

*케이스 폴더*: `validation/fe_structures` · *slug*: `fe_structures/plate_modal`

평판을 GUI에서 직접 그려 MITC4 쉘 모드를 구한다.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_plate_modal.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/fe_structures/input/config_plate_modal.txt - 모델 `modal` / 모드 `analysis`

![Studio 시작 화면](fe_structures/plate_modal/01_start.png)

**2. 1. Job: modal / analysis**

Job 단계에서 무엇을 계산할지(task 카드 **modal**)를 고르고, 어떻게 계산할지(method)를 `modal / analysis`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: modal / analysis](fe_structures/plate_modal/02_job.png)

**3. 2. Structure: Draw plate 선택**

**Draw plate**를 누르면 매개변수 평판(parametric plate)이 기본값으로 나타난다. 판은 MITC4 쉘 FE로 모달 해석된다.

![2. Structure: Draw plate 선택](fe_structures/plate_modal/03_plate0.png)

**4. 2. Structure: 평판 윤곽을 캔버스에 그린다**

Draw plate 도구로 루트 앞전에서 팁 뒷전 방향으로 끌어 대략적인 형상을 그린다. 정확한 값은 바로 다음에 숫자로 입력한다.

![2. Structure: 평판 윤곽을 캔버스에 그린다](fe_structures/plate_modal/04_plate_draw.png)

**5. 2. Structure: 정확한 치수 입력**

오른쪽 Inspector에 루트 앞전 0.0, 0.0, 0.0, 루트 코드 0.50 m, 팁 앞전 0.35, 1.00, 0.0, 팁 코드 0.30 m를 입력한다.

![2. Structure: 정확한 치수 입력](fe_structures/plate_modal/05_plate_fields.png)

**6. 2. Structure: 두께, 재료, 모드 수**

판 두께, 재료, 계산할 모드 수를 입력한다. 이 값들이 `thickness`, `material`, `nmodes` 키가 된다.

![2. Structure: 두께, 재료, 모드 수](fe_structures/plate_modal/06_plate_props.png)

**7. 3. Modal settings: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![3. Modal settings: 해석 조건과 옵션](fe_structures/plate_modal/07_analysis.png)

**8. 4. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![4. Run: 생성된 config](fe_structures/plate_modal/08_config.png)

**9. 4. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 13 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
mach not given; default 0.0 is used.
	mach	
notice	CFG-DEFAULT-001	
symmetry not given; default 'none' is used.
	symmetry	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
not
```

![4. Run: 실행 전 점검 (Validate)](fe_structures/plate_modal/09_diag.png)

**10. 4. Run: 실행 결과**

실행이 끝났다: `fe_structures_plate_modal: done (2.1s)`. 로그는 Run log 탭에서 볼 수 있다.

![4. Run: 실행 결과](fe_structures/plate_modal/10_run_done.png)

**11. 5. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, Figures, Files.

![5. Results: 결과 첫 화면](fe_structures/plate_modal/11_results.png)

**12. 5. Results: Modes 3D**

`Modes 3D` 결과 화면.

![5. Results: Modes 3D](fe_structures/plate_modal/12_view_modes_3d.png)

**13. 5. Results: Figures**

`Figures` 결과 화면.

![5. Results: Figures](fe_structures/plate_modal/13_view_figures.png)

**14. 5. Results: Files**

`Files` 결과 화면.

![5. Results: Files](fe_structures/plate_modal/14_view_files.png)

**요약**

**기준값**: Leissa 평판 해석해 (REPORT 1.2) 대비 16x16 쉘 최대 0.61 %.

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Swept aluminium plate - MITC4 modes
% written 2026-11-28 23:05:08  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Swept aluminium plate - MITC4 modes
model         modal
mode          analysis
status        ok
error         none
elapsed_s     1.34
created       2026-11-28 23:05:08
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\fe_structures_plate_modal\config_fe_structures_plate_modal.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_fe_structures_plate_modal

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz  2.84209, 15.2018, 17.5493, 41.6878, 49.5144, 79.1862
summary.n_boxes         96
summary.nmodes          6

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                  file       kind                                                       title
   config_resolved.txt     config                                           "Resolved config"
             modes.txt      modes                               "Mode shapes and frequencies"
         aero_mesh.txt  aero_mesh                                         "Aerodynamic boxes"
  figures/geometry.png     figure  "Geometry: aero boxes, control surfaces, structural nodes"
     figures/modes.png     figure                                               "Mode shapes"
end
```

<a id="fe_structures-plate_pk"></a>
### 후퇴 평판 PK 플러터 (판 FE + DLM)

*케이스 폴더*: `validation/fe_structures` · *slug*: `fe_structures/plate_pk`

그린 평판의 FE 모드를 DLM과 PK로 연성한다.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_plate_pk.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/fe_structures/input/config_plate_pk.txt - 모델 `flutter` / 모드 `pk`

![Studio 시작 화면](fe_structures/plate_pk/01_start.png)

**2. 1. Job: flutter / pk**

Job 단계에서 무엇을 계산할지(task 카드 **flutter**)를 고르고, 어떻게 계산할지(method)를 `flutter / pk`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: flutter / pk](fe_structures/plate_pk/02_job.png)

**3. 2. Structure: Draw plate 선택**

**Draw plate**를 누르면 매개변수 평판(parametric plate)이 기본값으로 나타난다. 판은 MITC4 쉘 FE로 모달 해석된다.

![2. Structure: Draw plate 선택](fe_structures/plate_pk/03_plate0.png)

**4. 2. Structure: 평판 윤곽을 캔버스에 그린다**

Draw plate 도구로 루트 앞전에서 팁 뒷전 방향으로 끌어 대략적인 형상을 그린다. 정확한 값은 바로 다음에 숫자로 입력한다.

![2. Structure: 평판 윤곽을 캔버스에 그린다](fe_structures/plate_pk/04_plate_draw.png)

**5. 2. Structure: 정확한 치수 입력**

오른쪽 Inspector에 루트 앞전 0.0, 0.0, 0.0, 루트 코드 0.50 m, 팁 앞전 0.35, 1.00, 0.0, 팁 코드 0.30 m를 입력한다.

![2. Structure: 정확한 치수 입력](fe_structures/plate_pk/05_plate_fields.png)

**6. 2. Structure: 두께, 재료, 모드 수**

판 두께, 재료, 계산할 모드 수를 입력한다. 이 값들이 `thickness`, `material`, `nmodes` 키가 된다.

![2. Structure: 두께, 재료, 모드 수](fe_structures/plate_pk/06_plate_props.png)

**7. 3. Aero geometry: 평판이 곧 공력면**

surface를 따로 쓰지 않으면 평판 평면형이 그대로 공력 패널면이 된다. 스팬/코드 패널 수는 DLM 단계의 `nchord`/`nspan`이다.

![3. Aero geometry: 평판이 곧 공력면](fe_structures/plate_pk/07_plate_surface.png)

**8. 4. DLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. DLM panels](fe_structures/plate_pk/08_dlm.png)

**9. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](fe_structures/plate_pk/09_spline.png)

**10. 6. Flight conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Flight conditions: 해석 조건과 옵션](fe_structures/plate_pk/10_analysis.png)

**11. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](fe_structures/plate_pk/11_config.png)

**12. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 13 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	spline	
notice	CFG-DEFAULT-001	
aero_method not given; default 'auto' is used.
	aero_method	
notice	CFG-DEFAULT-001	
nlag not given; default 4 is used.
	nlag	
notice	CFG-DEFAULT-001	
length_scale not given; default
```

![7. Run: 실행 전 점검 (Validate)](fe_structures/plate_pk/12_diag.png)

**13. 7. Run: 실행 결과**

실행이 끝났다: `fe_structures_plate_pk: done (14s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](fe_structures/plate_pk/13_run_done.png)

**14. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, ΔCp, Flutter, Figures, Files.

![8. Results: 결과 첫 화면](fe_structures/plate_pk/14_results.png)

**15. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](fe_structures/plate_pk/15_view_modes_3d.png)

**16. 8. Results: ΔCp**

`ΔCp` 결과 화면.

![8. Results: ΔCp](fe_structures/plate_pk/16_view_cp.png)

**17. 8. Results: Flutter**

`Flutter` 결과 화면.

![8. Results: Flutter](fe_structures/plate_pk/17_view_flutter.png)

**요약**

**기준값**: 자기일관성 (판 FE ↔ DLM 연성).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Swept aluminium plate - PK flutter
% written 2026-11-28 23:09:34  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Swept aluminium plate - PK flutter
model         flutter
mode          pk
status        ok
error         none
elapsed_s     13.1
created       2026-11-28 23:09:34
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\fe_structures_plate_pk\config_fe_structures_plate_pk.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_fe_structures_plate_pk

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz        2.84209, 15.2018, 17.5493, 41.6878, 49.5144, 79.1862
summary.n_boxes               96
summary.density               1.225
summary.flutter_pk_converged  true
summary.flutter_pk.kind       flutter
summary.flutter_pk.velocity   52.14867
summary.flutter_pk.freq_hz    9.816221
summary.flutter_pk.mode       2
summary.V_divergence          none

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                              file       kind                                                                title
               config_resolved.txt     config                                                    "Resolved config"
                         modes.txt      modes                                        "Mode shapes and frequencies"
                     aero_mesh.txt  aero_mesh                                                  "Aerodynamic boxes"
                     gaf_table.npz        gaf                                                  "GAF table (numpy)"
                            cp.txt         cp                                              "Unsteady pressure dCp"
```

<a id="fe_structures-stl_modal"></a>
### STL 형상 → tet10 FE 모달

*케이스 폴더*: `validation/fe_structures` · *slug*: `fe_structures/stl_modal`

STL 날개 형상을 올려 gmsh로 격자를 만들고 고체 tet10 모달 해석을 한다.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_stl_modal.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/fe_structures/input/config_stl_modal.txt - 모델 `modal` / 모드 `analysis`

![Studio 시작 화면](fe_structures/stl_modal/01_start.png)

**2. 1. Job: modal / analysis**

Job 단계에서 무엇을 계산할지(task 카드 **modal**)를 고르고, 어떻게 계산할지(method)를 `modal / analysis`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: modal / analysis](fe_structures/stl_modal/02_job.png)

**3. 2. Structure: Import file → `stl`**

**Import file** 아래에서 모델 종류 `stl`를 고른다. 3D 영역에 파일을 놓으라는 안내가 뜬다.

![2. Structure: Import file → `stl`](fe_structures/stl_modal/03_structure_type.png)

**4. 2. Structure: 파일을 올린 뒤**

파일을 올리면 서버가 모델을 읽어 노드와 모드를 미리보기로 만든다. 파일 경로는 서버에 올라간 사본의 `structure_file`로 기록된다.

![2. Structure: 파일을 올린 뒤](fe_structures/stl_modal/04_structure_loaded.png)

**5. 2. Structure: 불러오기 설정**

모드 수, 길이/질량 단위 환산 등 불러오기 키를 입력한다.

![2. Structure: 불러오기 설정](fe_structures/stl_modal/05_structure_keys.png)

**6. 3. Modal settings: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![3. Modal settings: 해석 조건과 옵션](fe_structures/stl_modal/06_analysis.png)

**7. 4. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![4. Run: 생성된 config](fe_structures/stl_modal/07_config.png)

**8. 4. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 15 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
mach not given; default 0.0 is used.
	mach	
notice	CFG-DEFAULT-001	
symmetry not given; default 'none' is used.
	symmetry	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
not
```

![4. Run: 실행 전 점검 (Validate)](fe_structures/stl_modal/08_diag.png)

**9. 4. Run: 실행 결과**

실행이 끝났다: `fe_structures_stl_modal: done (8.4s)`. 로그는 Run log 탭에서 볼 수 있다.

![4. Run: 실행 결과](fe_structures/stl_modal/09_run_done.png)

**10. 5. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, Figures, Files.

![5. Results: 결과 첫 화면](fe_structures/stl_modal/10_results.png)

**11. 5. Results: Modes 3D**

`Modes 3D` 결과 화면.

![5. Results: Modes 3D](fe_structures/stl_modal/11_view_modes_3d.png)

**12. 5. Results: Figures**

`Figures` 결과 화면.

![5. Results: Figures](fe_structures/stl_modal/12_view_figures.png)

**13. 5. Results: Files**

`Files` 결과 화면.

![5. Results: Files](fe_structures/stl_modal/13_view_files.png)

**요약**

**기준값**: Timoshenko 보 이론 대비 tet10 16x2x2 최대 0.9 % (REPORT 1.3).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% STL wing - solid tet10 modal analysis
% written 2026-11-28 23:08:25  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         STL wing - solid tet10 modal analysis
model         modal
mode          analysis
status        ok
error         none
elapsed_s     7.28
created       2026-11-28 23:08:25
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\fe_structures_stl_modal\config_fe_structures_stl_modal.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_fe_structures_stl_modal

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz  9.77258, 45.9254, 75.2219, 83.7333, 116.583, 191.537
summary.nmodes          6

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                 file    kind                          title
  config_resolved.txt  config              "Resolved config"
            modes.txt   modes  "Mode shapes and frequencies"
    figures/modes.png  figure                  "Mode shapes"
end
```

<a id="fe_structures-stl_wing_pk"></a>
### STL 날개 PK 플러터

*케이스 폴더*: `validation/fe_structures` · *slug*: `fe_structures/stl_wing_pk`

STL 형상을 tet10 FE로 메시해 플러터를 구한다.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_stl_wing_pk.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/fe_structures/input/config_stl_wing_pk.txt - 모델 `flutter` / 모드 `pk`

![Studio 시작 화면](fe_structures/stl_wing_pk/01_start.png)

**2. 1. Job: flutter / pk**

Job 단계에서 무엇을 계산할지(task 카드 **flutter**)를 고르고, 어떻게 계산할지(method)를 `flutter / pk`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: flutter / pk](fe_structures/stl_wing_pk/02_job.png)

**3. 2. Structure: Import file → `stl`**

**Import file** 아래에서 모델 종류 `stl`를 고른다. 3D 영역에 파일을 놓으라는 안내가 뜬다.

![2. Structure: Import file → `stl`](fe_structures/stl_wing_pk/03_structure_type.png)

**4. 2. Structure: 파일을 올린 뒤**

파일을 올리면 서버가 모델을 읽어 노드와 모드를 미리보기로 만든다. 파일 경로는 서버에 올라간 사본의 `structure_file`로 기록된다.

![2. Structure: 파일을 올린 뒤](fe_structures/stl_wing_pk/04_structure_loaded.png)

**5. 2. Structure: 불러오기 설정**

모드 수, 길이/질량 단위 환산 등 불러오기 키를 입력한다.

![2. Structure: 불러오기 설정](fe_structures/stl_wing_pk/05_structure_keys.png)

**6. 3. Aero geometry: surface1 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface1 추가](fe_structures/stl_wing_pk/06_surface1_added.png)

**7. 3. Aero geometry: surface1 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `wing, 0, 0, 0, 0.40, 0.2116, 1.2, 0, 0.25, 8, 12`.

![3. Aero geometry: surface1 좌표와 패널 수 입력](fe_structures/stl_wing_pk/07_surface1_typed.png)

**8. 4. DLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. DLM panels](fe_structures/stl_wing_pk/08_dlm.png)

**9. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](fe_structures/stl_wing_pk/09_spline.png)

**10. 6. Flight conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Flight conditions: 해석 조건과 옵션](fe_structures/stl_wing_pk/10_analysis.png)

**11. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](fe_structures/stl_wing_pk/11_config.png)

**12. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 16 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	spline	
notice	CFG-DEFAULT-001	
aero_method not given; default 'auto' is used.
	aer
```

![7. Run: 실행 전 점검 (Validate)](fe_structures/stl_wing_pk/12_diag.png)

**13. 7. Run: 실행 결과**

실행이 끝났다: `fe_structures_stl_wing_pk: done (17.7s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](fe_structures/stl_wing_pk/13_run_done.png)

**14. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, ΔCp, Flutter, Figures, Files.

![8. Results: 결과 첫 화면](fe_structures/stl_wing_pk/14_results.png)

**15. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](fe_structures/stl_wing_pk/15_view_modes_3d.png)

**16. 8. Results: ΔCp**

`ΔCp` 결과 화면.

![8. Results: ΔCp](fe_structures/stl_wing_pk/16_view_cp.png)

**17. 8. Results: Flutter**

`Flutter` 결과 화면.

![8. Results: Flutter](fe_structures/stl_wing_pk/17_view_flutter.png)

**요약**

**기준값**: 자기일관성.

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% STL wing - PK flutter
% written 2026-11-29 00:03:15  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         STL wing - PK flutter
model         flutter
mode          pk
status        ok
error         none
elapsed_s     16.79
created       2026-11-29 00:03:15
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\fe_structures_stl_wing_pk\config_fe_structures_stl_wing_pk.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_fe_structures_stl_wing_pk

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz            9.77258, 45.9254, 75.2219, 83.7333, 116.583, 191.537
summary.n_boxes                   96
summary.density                   1.225
summary.flutter_pk_converged      true
summary.flutter_pk.kind           flutter
summary.flutter_pk.velocity       161.2392
summary.flutter_pk.freq_hz        41.02557
summary.flutter_pk.mode           2
summary.V_divergence              228197.3
summary.divergence_mode."mode 1"  0.0497925
summary.divergence_mode."mode 2"  -0.01083102
summary.divergence_mode."mode 3"  1.0
summary.divergence_mode."mode 4"  0.002070861
summary.divergence_mode."mode 5"  0.0008473926
summary.divergence_mode."mode 6"  0.0001821404

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
```

## AGARD 445.6 / 선형 DLM / TSD / Mach box

<a id="agard445-flutter_M0499"></a>
### 선형 DLM 플러터: AGARD 445.6 M 0.499

*케이스 폴더*: `validation/agard445` · *slug*: `agard445/flutter_M0499`

AGARD 445.6 아음속 점. 내장 구조 `agard445`, 측정 진동수 사용.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_agard_M0499_pk.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/agard445/input/config_agard_M0499_pk.txt - 모델 `flutter` / 모드 `pk`

![Studio 시작 화면](agard445/flutter_M0499/01_start.png)

**2. 1. Job: flutter / pk**

Job 단계에서 무엇을 계산할지(task 카드 **flutter**)를 고르고, 어떻게 계산할지(method)를 `flutter / pk`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: flutter / pk](agard445/flutter_M0499/02_job.png)

**3. 2. Structure: 내장 구조 `agard445`**

**Use preset**에서 `agard445`를 고른다. 구조 모델과 공력 평면형이 미리 정의되어 있으며 모드 수 `nmodes`와 감쇠만 입력한다.

![2. Structure: 내장 구조 `agard445`](agard445/flutter_M0499/03_structure.png)

**4. 3. Aero geometry: 내장 구조의 평면형**

내장 구조는 자신의 평면형과 조종면을 가지고 있다 (희미한 윤곽선). 직접 고치려면 **Make it editable**로 surface로 바꾼다.

![3. Aero geometry: 내장 구조의 평면형](agard445/flutter_M0499/04_aero_preset.png)

**5. 4. DLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. DLM panels](agard445/flutter_M0499/05_dlm.png)

**6. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](agard445/flutter_M0499/06_spline.png)

**7. 6. Flight conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Flight conditions: 해석 조건과 옵션](agard445/flutter_M0499/07_analysis.png)

**8. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](agard445/flutter_M0499/08_config.png)

**9. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 17 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	spline	
notice	CFG-DEFAULT-001	
aero_method not given; default 'auto' is used.
	aero_method	
notice	CFG-DEFAULT-001	
nlag not given; default 4 is used.
	nlag	
notice	CFG-DEFAULT-001	
length_scale not given; default
```

![7. Run: 실행 전 점검 (Validate)](agard445/flutter_M0499/09_diag.png)

**10. 7. Run: 실행 결과**

실행이 끝났다: `agard445_flutter_m0499: done (12.8s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](agard445/flutter_M0499/10_run_done.png)

**11. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, ΔCp, Flutter, Figures, Files.

![8. Results: 결과 첫 화면](agard445/flutter_M0499/11_results.png)

**12. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](agard445/flutter_M0499/12_view_modes_3d.png)

**13. 8. Results: ΔCp**

`ΔCp` 결과 화면.

![8. Results: ΔCp](agard445/flutter_M0499/13_view_cp.png)

**14. 8. Results: Flutter**

`Flutter` 결과 화면.

![8. Results: Flutter](agard445/flutter_M0499/14_view_flutter.png)

**요약**

**기준값**: 실험 (Yates 1987) 플러터 속도지수 FSI 0.4459 (REPORT 2.1).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% AGARD 445.6 - M 0.499 - DLM PK
% written 2026-11-28 23:10:34  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         AGARD 445.6 - M 0.499 - DLM PK
model         flutter
mode          pk
status        ok
error         none
elapsed_s     11.88
created       2026-11-28 23:10:34
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\agard445_flutter_m0499\config_agard445_flutter_m0499.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_agard445_flutter_m0499

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz        9.6, 38.1, 50.7, 98.5
summary.n_boxes               80
summary.density               0.3915
summary.flutter_pk_converged  true
summary.flutter_pk.kind       flutter
summary.flutter_pk.velocity   174.4146
summary.flutter_pk.freq_hz    22.95507
summary.flutter_pk.mode       2
summary.V_divergence          none

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                              file       kind                                                                title
               config_resolved.txt     config                                                    "Resolved config"
                         modes.txt      modes                                        "Mode shapes and frequencies"
                     aero_mesh.txt  aero_mesh                                                  "Aerodynamic boxes"
                     gaf_table.npz        gaf                                                  "GAF table (numpy)"
                            cp.txt         cp                                              "Unsteady pressure dCp"
```

<a id="agard445-flutter_M0901"></a>
### 선형 DLM 플러터: AGARD 445.6 M 0.901

*케이스 폴더*: `validation/agard445` · *slug*: `agard445/flutter_M0901`

AGARD 445.6 아음속 후반 점.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_agard_M0901_pk.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/agard445/input/config_agard_M0901_pk.txt - 모델 `flutter` / 모드 `pk`

![Studio 시작 화면](agard445/flutter_M0901/01_start.png)

**2. 1. Job: flutter / pk**

Job 단계에서 무엇을 계산할지(task 카드 **flutter**)를 고르고, 어떻게 계산할지(method)를 `flutter / pk`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: flutter / pk](agard445/flutter_M0901/02_job.png)

**3. 2. Structure: 내장 구조 `agard445`**

**Use preset**에서 `agard445`를 고른다. 구조 모델과 공력 평면형이 미리 정의되어 있으며 모드 수 `nmodes`와 감쇠만 입력한다.

![2. Structure: 내장 구조 `agard445`](agard445/flutter_M0901/03_structure.png)

**4. 3. Aero geometry: 내장 구조의 평면형**

내장 구조는 자신의 평면형과 조종면을 가지고 있다 (희미한 윤곽선). 직접 고치려면 **Make it editable**로 surface로 바꾼다.

![3. Aero geometry: 내장 구조의 평면형](agard445/flutter_M0901/04_aero_preset.png)

**5. 4. DLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. DLM panels](agard445/flutter_M0901/05_dlm.png)

**6. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](agard445/flutter_M0901/06_spline.png)

**7. 6. Flight conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Flight conditions: 해석 조건과 옵션](agard445/flutter_M0901/07_analysis.png)

**8. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](agard445/flutter_M0901/08_config.png)

**9. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 20 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	spline	
notice	CFG-DEFAULT-001	
aero_method not given; default 'auto' is used.
	aer
```

![7. Run: 실행 전 점검 (Validate)](agard445/flutter_M0901/09_diag.png)

**10. 7. Run: 실행 결과**

실행이 끝났다: `agard445_flutter_m0901: done (11.9s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](agard445/flutter_M0901/10_run_done.png)

**11. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, ΔCp, Flutter, Figures, Files.

![8. Results: 결과 첫 화면](agard445/flutter_M0901/11_results.png)

**12. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](agard445/flutter_M0901/12_view_modes_3d.png)

**13. 8. Results: ΔCp**

`ΔCp` 결과 화면.

![8. Results: ΔCp](agard445/flutter_M0901/13_view_cp.png)

**14. 8. Results: Flutter**

`Flutter` 결과 화면.

![8. Results: Flutter](agard445/flutter_M0901/14_view_flutter.png)

**요약**

**기준값**: 실험 (Yates 1987), REPORT 2.1.

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% AGARD 445.6 - M 0.901 - DLM PK
% written 2026-11-28 23:11:33  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         AGARD 445.6 - M 0.901 - DLM PK
model         flutter
mode          pk
status        ok
error         none
elapsed_s     11.13
created       2026-11-28 23:11:33
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\agard445_flutter_m0901\config_agard445_flutter_m0901.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_agard445_flutter_m0901

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz        9.6, 38.1, 50.7, 98.5
summary.n_boxes               80
summary.density               0.09104
summary.flutter_pk_converged  true
summary.flutter_pk.kind       flutter
summary.flutter_pk.velocity   300.6168
summary.flutter_pk.freq_hz    16.71067
summary.flutter_pk.mode       1

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                              file       kind                                                                title
               config_resolved.txt     config                                                    "Resolved config"
                         modes.txt      modes                                        "Mode shapes and frequencies"
                     aero_mesh.txt  aero_mesh                                                  "Aerodynamic boxes"
                     gaf_table.npz        gaf                                                  "GAF table (numpy)"
                            cp.txt         cp                                              "Unsteady pressure dCp"
                    flutter_pk.txt    flutter                                               "pk-method: V-g / V-f"
```

<a id="agard445-machbox_M1141"></a>
### 초음속 Mach box 플러터: AGARD 445.6 M 1.141

*케이스 폴더*: `validation/agard445` · *slug*: `agard445/machbox_M1141`

Mach box 공력.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_agard_M1141_machbox.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/agard445/input/config_agard_M1141_machbox.txt - 모델 `flutter` / 모드 `pk`

![Studio 시작 화면](agard445/machbox_M1141/01_start.png)

**2. 1. Job: flutter / pk**

Job 단계에서 무엇을 계산할지(task 카드 **flutter**)를 고르고, 어떻게 계산할지(method)를 `flutter / pk`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: flutter / pk](agard445/machbox_M1141/02_job.png)

**3. 2. Structure: 내장 구조 `agard445`**

**Use preset**에서 `agard445`를 고른다. 구조 모델과 공력 평면형이 미리 정의되어 있으며 모드 수 `nmodes`와 감쇠만 입력한다.

![2. Structure: 내장 구조 `agard445`](agard445/machbox_M1141/03_structure.png)

**4. 3. Aero geometry: 내장 구조의 평면형**

내장 구조는 자신의 평면형과 조종면을 가지고 있다 (희미한 윤곽선). 직접 고치려면 **Make it editable**로 surface로 바꾼다.

![3. Aero geometry: 내장 구조의 평면형](agard445/machbox_M1141/04_aero_preset.png)

**5. 4. Mach-box grid**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. Mach-box grid](agard445/machbox_M1141/05_dlm.png)

**6. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](agard445/machbox_M1141/06_spline.png)

**7. 6. Flight conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Flight conditions: 해석 조건과 옵션](agard445/machbox_M1141/07_analysis.png)

**8. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](agard445/machbox_M1141/08_config.png)

**9. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 18 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	spline	
notice	CFG-DEFAULT-001	
nlag not given; default 4 is used.
	nlag	
notice	CF
```

![7. Run: 실행 전 점검 (Validate)](agard445/machbox_M1141/09_diag.png)

**10. 7. Run: 실행 결과**

실행이 끝났다: `agard445_machbox_m1141: done (12.4s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](agard445/machbox_M1141/10_run_done.png)

**11. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, ΔCp, Flutter, Figures, Files.

![8. Results: 결과 첫 화면](agard445/machbox_M1141/11_results.png)

**12. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](agard445/machbox_M1141/12_view_modes_3d.png)

**13. 8. Results: ΔCp**

`ΔCp` 결과 화면.

![8. Results: ΔCp](agard445/machbox_M1141/13_view_cp.png)

**14. 8. Results: Flutter**

`Flutter` 결과 화면.

![8. Results: Flutter](agard445/machbox_M1141/14_view_flutter.png)

**요약**

**기준값**: 실험 (Yates 1987) M 1.141 (REPORT 5.1).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% AGARD 445.6 - M 1.141 - Mach box PK
% written 2026-11-28 23:21:16  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         AGARD 445.6 - M 1.141 - Mach box PK
model         flutter
mode          pk
status        ok
error         none
elapsed_s     11.61
created       2026-11-28 23:21:16
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\agard445_machbox_m1141\config_agard445_machbox_m1141.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_agard445_machbox_m1141

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz        9.6, 38.1, 50.7, 98.5
summary.n_boxes               192
summary.density               0.0717
summary.flutter_pk_converged  true
summary.flutter_pk.kind       flutter
summary.flutter_pk.velocity   415.0548
summary.flutter_pk.freq_hz    18.96767
summary.flutter_pk.mode       1

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                              file       kind                                                                title
               config_resolved.txt     config                                                    "Resolved config"
                         modes.txt      modes                                        "Mode shapes and frequencies"
                     aero_mesh.txt  aero_mesh                                                  "Aerodynamic boxes"
                     gaf_table.npz        gaf                                                  "GAF table (numpy)"
                            cp.txt         cp                                              "Unsteady pressure dCp"
                    flutter_pk.txt    flutter                                               "pk-method: V-g / V-f"
```

<a id="agard445-modal"></a>
### AGARD 445.6 FE 고유진동 (modal)

*케이스 폴더*: `validation/agard445` · *slug*: `agard445/modal`

AGARD 445.6 weakened model 3 의 FE 고유진동수. 내장 구조 `agard445`.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_agard_modal.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/agard445/input/config_agard_modal.txt - 모델 `modal` / 모드 `analysis`

![Studio 시작 화면](agard445/modal/01_start.png)

**2. 1. Job: modal / analysis**

Job 단계에서 무엇을 계산할지(task 카드 **modal**)를 고르고, 어떻게 계산할지(method)를 `modal / analysis`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: modal / analysis](agard445/modal/02_job.png)

**3. 2. Structure: 내장 구조 `agard445`**

**Use preset**에서 `agard445`를 고른다. 구조 모델과 공력 평면형이 미리 정의되어 있으며 모드 수 `nmodes`와 감쇠만 입력한다.

![2. Structure: 내장 구조 `agard445`](agard445/modal/03_structure.png)

**4. 3. Modal settings: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![3. Modal settings: 해석 조건과 옵션](agard445/modal/04_analysis.png)

**5. 4. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![4. Run: 생성된 config](agard445/modal/05_config.png)

**6. 4. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 18 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
mach not given; default 0.0 is used.
	mach	
notice	CFG-DEFAULT-001	
symmetry not given; default 'none' is used.
	symmetry	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
not
```

![4. Run: 실행 전 점검 (Validate)](agard445/modal/06_diag.png)

**7. 4. Run: 실행 결과**

실행이 끝났다: `agard445_modal: done (2.1s)`. 로그는 Run log 탭에서 볼 수 있다.

![4. Run: 실행 결과](agard445/modal/07_run_done.png)

**8. 5. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, Figures, Files.

![5. Results: 결과 첫 화면](agard445/modal/08_results.png)

**9. 5. Results: Modes 3D**

`Modes 3D` 결과 화면.

![5. Results: Modes 3D](agard445/modal/09_view_modes_3d.png)

**10. 5. Results: Figures**

`Figures` 결과 화면.

![5. Results: Figures](agard445/modal/10_view_figures.png)

**11. 5. Results: Files**

`Files` 결과 화면.

![5. Results: Files](agard445/modal/11_view_files.png)

**요약**

**기준값**: 실험 측정 고유진동수 (Yates 1987): 9.60 / 38.17 / 48.35 / 91.54 Hz.

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% AGARD 445.6 weakened 3 - FE modes
% written 2026-11-28 23:04:22  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         AGARD 445.6 weakened 3 - FE modes
model         modal
mode          analysis
status        ok
error         none
elapsed_s     1.25
created       2026-11-28 23:04:22
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\agard445_modal\config_agard445_modal.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_agard445_modal

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz  9.6, 40.0066, 51.1022, 96.9597
summary.n_boxes         80
summary.nmodes          4

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                  file       kind                                                       title
   config_resolved.txt     config                                           "Resolved config"
             modes.txt      modes                               "Mode shapes and frequencies"
         aero_mesh.txt  aero_mesh                                         "Aerodynamic boxes"
  figures/geometry.png     figure  "Geometry: aero boxes, control surfaces, structural nodes"
     figures/modes.png     figure                                               "Mode shapes"
end
```

<a id="agard445-tsd_flutter_M0954"></a>
### TSD 천음속 플러터: AGARD 445.6 M 0.954

*케이스 폴더*: `validation/agard445` · *slug*: `agard445/tsd_flutter_M0954`

TSD 비선형 평균류로 GAF를 만들고 PK 플러터를 푼다 (천음속 딥).

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_agard_M0954_flutter.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/agard445/input/config_agard_M0954_flutter.txt - 모델 `tsd` / 모드 `flutter`

![Studio 시작 화면](agard445/tsd_flutter_M0954/01_start.png)

**2. 1. Job: tsd / flutter**

Job 단계에서 무엇을 계산할지(task 카드 **flutter**)를 고르고, 어떻게 계산할지(method)를 `tsd / flutter`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: tsd / flutter](agard445/tsd_flutter_M0954/02_job.png)

**3. 2. Structure: 내장 구조 `agard445`**

**Use preset**에서 `agard445`를 고른다. 구조 모델과 공력 평면형이 미리 정의되어 있으며 모드 수 `nmodes`와 감쇠만 입력한다.

![2. Structure: 내장 구조 `agard445`](agard445/tsd_flutter_M0954/03_structure.png)

**4. 3. Aero geometry: 내장 구조의 평면형**

내장 구조는 자신의 평면형과 조종면을 가지고 있다 (희미한 윤곽선). 직접 고치려면 **Make it editable**로 surface로 바꾼다.

![3. Aero geometry: 내장 구조의 평면형](agard445/tsd_flutter_M0954/04_aero_preset.png)

**5. 4. TSD surface**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. TSD surface](agard445/tsd_flutter_M0954/05_dlm.png)

**6. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](agard445/tsd_flutter_M0954/06_spline.png)

**7. 6. Flight conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Flight conditions: 해석 조건과 옵션](agard445/tsd_flutter_M0954/07_analysis.png)

**8. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](agard445/tsd_flutter_M0954/08_config.png)

**9. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 17 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	spline	
notice	CFG-DEFAULT-001	
aero_method not given; default 'tsd' is used.
	aero
```

![7. Run: 실행 전 점검 (Validate)](agard445/tsd_flutter_M0954/09_diag.png)

**10. 7. Run: 실행 결과**

실행이 끝났다: `agard445_tsd_flutter_m0954: done (31.4s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](agard445/tsd_flutter_M0954/10_run_done.png)

**11. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, Flutter, Figures, Files.

![8. Results: 결과 첫 화면](agard445/tsd_flutter_M0954/11_results.png)

**12. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](agard445/tsd_flutter_M0954/12_view_modes_3d.png)

**13. 8. Results: Flutter**

`Flutter` 결과 화면.

![8. Results: Flutter](agard445/tsd_flutter_M0954/13_view_flutter.png)

**14. 8. Results: Figures**

`Figures` 결과 화면.

![8. Results: Figures](agard445/tsd_flutter_M0954/14_view_figures.png)

**요약**

**기준값**: 실험 FSI 0.3059, Vf 307.4 m/s (Yates 1987 TM-100492) (REPORT 3).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% AGARD 445.6 - M 0.954 - TSD PK
% written 2026-11-30 07:03:21  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         AGARD 445.6 - M 0.954 - TSD PK
model         tsd
mode          flutter
status        ok
error         none
elapsed_s     30.47
created       2026-11-30 07:03:21
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\agard445_tsd_flutter_m0954\config_agard445_tsd_flutter_m0954.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_agard445_tsd_flutter_m0954

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz        9.6, 38.1, 50.7, 98.5
summary.n_boxes               80
summary.density               0.05802
summary.flutter_pk_converged  true
summary.flutter_pk.kind       flutter
summary.flutter_pk.velocity   307.7884
summary.flutter_pk.freq_hz    13.91391
summary.flutter_pk.mode       1

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                              file       kind                                                                title
               config_resolved.txt     config                                                    "Resolved config"
                         modes.txt      modes                                        "Mode shapes and frequencies"
                     aero_mesh.txt  aero_mesh                                                  "Aerodynamic boxes"
                     gaf_table.npz        gaf                                                  "GAF table (numpy)"
                    flutter_pk.txt    flutter                                               "pk-method: V-g / V-f"
            figures/flutter_pk.png     figure                                               "pk-method: V-g / V-f"
```

<a id="agard445-tsd_flutter_M0954_alpha"></a>
### TSD 양력 평균류 플러터: AGARD 445.6 M 0.954, α=1°

*케이스 폴더*: `validation/agard445` · *slug*: `agard445/tsd_flutter_M0954_alpha`

받음각 1°에서 상·하면 충격파가 움직이는 평균류 위의 플러터.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_agard_M0954_alpha_flutter.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/agard445/input/config_agard_M0954_alpha_flutter.txt - 모델 `tsd` / 모드 `flutter`

![Studio 시작 화면](agard445/tsd_flutter_M0954_alpha/01_start.png)

**2. 1. Job: tsd / flutter**

Job 단계에서 무엇을 계산할지(task 카드 **flutter**)를 고르고, 어떻게 계산할지(method)를 `tsd / flutter`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: tsd / flutter](agard445/tsd_flutter_M0954_alpha/02_job.png)

**3. 2. Structure: 내장 구조 `agard445`**

**Use preset**에서 `agard445`를 고른다. 구조 모델과 공력 평면형이 미리 정의되어 있으며 모드 수 `nmodes`와 감쇠만 입력한다.

![2. Structure: 내장 구조 `agard445`](agard445/tsd_flutter_M0954_alpha/03_structure.png)

**4. 3. Aero geometry: 내장 구조의 평면형**

내장 구조는 자신의 평면형과 조종면을 가지고 있다 (희미한 윤곽선). 직접 고치려면 **Make it editable**로 surface로 바꾼다.

![3. Aero geometry: 내장 구조의 평면형](agard445/tsd_flutter_M0954_alpha/04_aero_preset.png)

**5. 4. TSD surface**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. TSD surface](agard445/tsd_flutter_M0954_alpha/05_dlm.png)

**6. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](agard445/tsd_flutter_M0954_alpha/06_spline.png)

**7. 6. Flight conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Flight conditions: 해석 조건과 옵션](agard445/tsd_flutter_M0954_alpha/07_analysis.png)

**8. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](agard445/tsd_flutter_M0954_alpha/08_config.png)

**9. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 17 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	spline	
notice	CFG-DEFAULT-001	
aero_method not given; default 'tsd' is used.
	aero
```

![7. Run: 실행 전 점검 (Validate)](agard445/tsd_flutter_M0954_alpha/09_diag.png)

**10. 7. Run: 실행 결과**

실행이 끝났다: `agard445_tsd_flutter_m0954_alpha: done (99.1s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](agard445/tsd_flutter_M0954_alpha/10_run_done.png)

**11. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, Flutter, Figures, Files.

![8. Results: 결과 첫 화면](agard445/tsd_flutter_M0954_alpha/11_results.png)

**12. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](agard445/tsd_flutter_M0954_alpha/12_view_modes_3d.png)

**13. 8. Results: Flutter**

`Flutter` 결과 화면.

![8. Results: Flutter](agard445/tsd_flutter_M0954_alpha/13_view_flutter.png)

**14. 8. Results: Figures**

`Figures` 결과 화면.

![8. Results: Figures](agard445/tsd_flutter_M0954_alpha/14_view_figures.png)

**요약**

**기준값**: 같은 실험점(α=0)과의 차이만 비교 가능; α≠0 실험값 없음 (REPORT 3).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% AGARD 445.6 - M 0.954 - alpha 1 deg - TSD PK
% written 2026-11-30 07:05:47  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         AGARD 445.6 - M 0.954 - alpha 1 deg - TSD PK
model         tsd
mode          flutter
status        ok
error         none
elapsed_s     98.11
created       2026-11-30 07:05:47
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\agard445_tsd_flutter_m0954_alpha\config_agard445_tsd_flutter_m0954_alpha.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_agard445_tsd_flutter_m0954_alpha

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz        9.6, 38.1, 50.7, 98.5
summary.n_boxes               80
summary.tsd_alpha_deg         1.0
summary.tsd_CL                0.07147457
summary.tsd_mean_converged    true
summary.density               0.05802
summary.flutter_pk_converged  true
summary.flutter_pk.kind       flutter
summary.flutter_pk.velocity   304.7393
summary.flutter_pk.freq_hz    13.8097
summary.flutter_pk.mode       1

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                              file       kind                                                                title
               config_resolved.txt     config                                                    "Resolved config"
                         modes.txt      modes                                        "Mode shapes and frequencies"
                     aero_mesh.txt  aero_mesh                                                  "Aerodynamic boxes"
```

<a id="agard445-tsd_gaf"></a>
### TSD 비정상 공력 표 (tsd gaf): AGARD 445.6 M 0.954

*케이스 폴더*: `validation/agard445` · *slug*: `agard445/tsd_gaf`

tsd 경로의 gaf mode. 시간 선형화 TSD 로 GAF 표 Q(k) 만 만든다 (플러터 해는 구하지 않음).

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_agard_M0954_gaf.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/agard445/input/config_agard_M0954_gaf.txt - 모델 `tsd` / 모드 `gaf`

![Studio 시작 화면](agard445/tsd_gaf/01_start.png)

**2. 1. Job: tsd / gaf**

Job 단계에서 무엇을 계산할지(task 카드 **unsteady**)를 고르고, 어떻게 계산할지(method)를 `tsd / gaf`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: tsd / gaf](agard445/tsd_gaf/02_job.png)

**3. 2. Structure: 내장 구조 `agard445`**

**Use preset**에서 `agard445`를 고른다. 구조 모델과 공력 평면형이 미리 정의되어 있으며 모드 수 `nmodes`와 감쇠만 입력한다.

![2. Structure: 내장 구조 `agard445`](agard445/tsd_gaf/03_structure.png)

**4. 3. Aero geometry: 내장 구조의 평면형**

내장 구조는 자신의 평면형과 조종면을 가지고 있다 (희미한 윤곽선). 직접 고치려면 **Make it editable**로 surface로 바꾼다.

![3. Aero geometry: 내장 구조의 평면형](agard445/tsd_gaf/04_aero_preset.png)

**5. 4. TSD surface**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. TSD surface](agard445/tsd_gaf/05_dlm.png)

**6. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](agard445/tsd_gaf/06_spline.png)

**7. 6. Motion and conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Motion and conditions: 해석 조건과 옵션](agard445/tsd_gaf/07_analysis.png)

**8. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](agard445/tsd_gaf/08_config.png)

**9. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 18 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	spline	
notice	CFG-DEFAULT-001	
aero_method not given; default 'tsd' is used.
	aero
```

![7. Run: 실행 전 점검 (Validate)](agard445/tsd_gaf/09_diag.png)

**10. 7. Run: 실행 결과**

실행이 끝났다: `agard445_tsd_gaf: done (27.8s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](agard445/tsd_gaf/10_run_done.png)

**11. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, Figures, Files.

![8. Results: 결과 첫 화면](agard445/tsd_gaf/11_results.png)

**12. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](agard445/tsd_gaf/12_view_modes_3d.png)

**13. 8. Results: Figures**

`Figures` 결과 화면.

![8. Results: Figures](agard445/tsd_gaf/13_view_figures.png)

**14. 8. Results: Files**

`Files` 결과 화면.

![8. Results: Files](agard445/tsd_gaf/14_view_files.png)

**요약**

**기준값**: TSD 플러터 (REPORT 3.1, 실험 Yates 1987) 에 쓰이는 같은 GAF.

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% AGARD 445.6 - M 0.954 - TSD GAF table
% written 2026-11-30 07:30:49  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         AGARD 445.6 - M 0.954 - TSD GAF table
model         tsd
mode          gaf
status        ok
error         none
elapsed_s     26.68
created       2026-11-30 07:30:49
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\agard445_tsd_gaf\config_agard445_tsd_gaf.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_agard445_tsd_gaf

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz  9.6, 38.1, 50.7, 98.5
summary.n_boxes         80
summary.aero_method     tsd
summary.nk              10
summary.kmax            0.9
summary.mach            0.954
summary.bref            0.2793385
summary.Q0_diag         -0.93516, 5.5536, -1.893, 3.3942

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                  file       kind                                                       title
   config_resolved.txt     config                                           "Resolved config"
             modes.txt      modes                               "Mode shapes and frequencies"
         aero_mesh.txt  aero_mesh                                         "Aerodynamic boxes"
         gaf_table.npz        gaf                                         "GAF table (numpy)"
         gaf_table.txt       text                                          "GAF table (text)"
       figures/gaf.png     figure                                                  "GAF Q(k)"
```

<a id="agard445-tsd_steady"></a>
### TSD 정상 평균류: AGARD 445.6

*케이스 폴더*: `validation/agard445` · *slug*: `agard445/tsd_steady`

비선형 TSD 정상 평균류.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_agard_steady.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/agard445/input/config_agard_steady.txt - 모델 `tsd` / 모드 `steady`

![Studio 시작 화면](agard445/tsd_steady/01_start.png)

**2. 1. Job: tsd / steady**

Job 단계에서 무엇을 계산할지(task 카드 **aero**)를 고르고, 어떻게 계산할지(method)를 `tsd / steady`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: tsd / steady](agard445/tsd_steady/02_job.png)

**3. 2. Structure: 내장 구조 `agard445`**

**Use preset**에서 `agard445`를 고른다. 구조 모델과 공력 평면형이 미리 정의되어 있으며 모드 수 `nmodes`와 감쇠만 입력한다.

![2. Structure: 내장 구조 `agard445`](agard445/tsd_steady/03_structure.png)

**4. 3. Aero geometry: 내장 구조의 평면형**

내장 구조는 자신의 평면형과 조종면을 가지고 있다 (희미한 윤곽선). 직접 고치려면 **Make it editable**로 surface로 바꾼다.

![3. Aero geometry: 내장 구조의 평면형](agard445/tsd_steady/04_aero_preset.png)

**5. 4. TSD surface**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. TSD surface](agard445/tsd_steady/05_dlm.png)

**6. 5. Load case: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![5. Load case: 해석 조건과 옵션](agard445/tsd_steady/06_analysis.png)

**7. 6. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![6. Run: 생성된 config](agard445/tsd_steady/07_config.png)

**8. 6. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 18 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	spline	
notice	CFG-DEFAULT-001	
aero_method not given; default 'tsd' is used.
	aero
```

![6. Run: 실행 전 점검 (Validate)](agard445/tsd_steady/08_diag.png)

**9. 6. Run: 실행 결과**

실행이 끝났다: `agard445_tsd_steady: done (4.7s)`. 로그는 Run log 탭에서 볼 수 있다.

![6. Run: 실행 결과](agard445/tsd_steady/09_run_done.png)

**10. 7. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Curves, TSD, Figures, Files.

![7. Results: 결과 첫 화면](agard445/tsd_steady/10_results.png)

**11. 7. Results: Curves**

`Curves` 결과 화면.

![7. Results: Curves](agard445/tsd_steady/11_view_curves.png)

**12. 7. Results: TSD**

`TSD` 결과 화면.

![7. Results: TSD](agard445/tsd_steady/12_view_tsd.png)

**13. 7. Results: Figures**

`Figures` 결과 화면.

![7. Results: Figures](agard445/tsd_steady/13_view_figures.png)

**요약**

**기준값**: 자기일관성 (평균류).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% AGARD 445.6 - TSD steady M 0.954
% written 2026-11-30 06:54:39  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         AGARD 445.6 - TSD steady M 0.954
model         tsd
mode          steady
status        ok
error         none
elapsed_s     3.63
created       2026-11-30 06:54:39
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\agard445_tsd_steady\config_agard445_tsd_steady.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_agard445_tsd_steady

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.n_boxes       80
summary.converged     true
summary.iterations    4
summary.n_supersonic  458
summary.cp_min        -0.1502426
summary.cp_star       -0.08230086

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                             file        kind                title
              config_resolved.txt      config    "Resolved config"
                    aero_mesh.txt   aero_mesh  "Aerodynamic boxes"
                   tsd_steady.txt  tsd_steady      "TSD steady Cp"
           figures/tsd_steady.png      figure      "TSD steady Cp"
          curves_tsd_residual.txt      curves    "Newton residual"
  figures/curves_tsd_residual.png      figure    "Newton residual"
end
```

## Goland 날개: 플러터, 발산, 거스트, 프리플레이, GLA

<a id="goland-divergence"></a>
### 정적 공탄성 발산 압력: Goland 날개

*케이스 폴더*: `validation/goland` · *slug*: `goland/divergence`

Goland 날개 발산 동압.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_goland_divergence.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/goland/input/config_goland_divergence.txt - 모델 `trim` / 모드 `divergence`

![Studio 시작 화면](goland/divergence/01_start.png)

**2. 1. Job: trim / divergence**

Job 단계에서 무엇을 계산할지(task 카드 **trim**)를 고르고, 어떻게 계산할지(method)를 `trim / divergence`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: trim / divergence](goland/divergence/02_job.png)

**3. 2. Structure: 내장 구조 `goland`**

**Use preset**에서 `goland`를 고른다. 구조 모델과 공력 평면형이 미리 정의되어 있으며 모드 수 `nmodes`와 감쇠만 입력한다.

![2. Structure: 내장 구조 `goland`](goland/divergence/03_structure.png)

**4. 3. Aero geometry: 내장 구조의 평면형**

내장 구조는 자신의 평면형과 조종면을 가지고 있다 (희미한 윤곽선). 직접 고치려면 **Make it editable**로 surface로 바꾼다.

![3. Aero geometry: 내장 구조의 평면형](goland/divergence/04_aero_preset.png)

**5. 4. VLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. VLM panels](goland/divergence/05_dlm.png)

**6. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](goland/divergence/06_spline.png)

**7. 6. Trim conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Trim conditions: 해석 조건과 옵션](goland/divergence/07_analysis.png)

**8. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](goland/divergence/08_config.png)

**9. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 21 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
mach not given; default 0.0 is used.
	mach	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	spline	
notice	
```

![7. Run: 실행 전 점검 (Validate)](goland/divergence/09_diag.png)

**10. 7. Run: 실행 결과**

실행이 끝났다: `goland_divergence: done (2.7s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](goland/divergence/10_run_done.png)

**11. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, ΔCp, Figures, Files.

![8. Results: 결과 첫 화면](goland/divergence/11_results.png)

**12. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](goland/divergence/12_view_modes_3d.png)

**13. 8. Results: ΔCp**

`ΔCp` 결과 화면.

![8. Results: ΔCp](goland/divergence/13_view_cp.png)

**14. 8. Results: Figures**

`Figures` 결과 화면.

![8. Results: Figures](goland/divergence/14_view_figures.png)

**요약**

**기준값**: Goland 1945 발산 속도 (REPORT 2.4).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Goland wing - divergence
% written 2026-11-29 11:44:35  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Goland wing - divergence
model         trim
mode          divergence
status        ok
error         none
elapsed_s     1.94
created       2026-11-29 11:44:35
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\goland_divergence\config_goland_divergence.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_goland_divergence

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz            7.66382, 15.2352, 38.8576, 55.3869
summary.n_boxes                   72
summary.q_divergence              54411.91
summary.V_divergence              298.0533
summary.divergence_mode."mode 1"  1.0
summary.divergence_mode."mode 2"  0.2745736
summary.divergence_mode."mode 3"  0.01605198
summary.divergence_mode."mode 4"  -0.01256208

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                         file       kind                                                       title
          config_resolved.txt     config                                           "Resolved config"
                    modes.txt      modes                               "Mode shapes and frequencies"
                aero_mesh.txt  aero_mesh                                         "Aerodynamic boxes"
                       cp.txt         cp                                       "Steady dCp per mode"
         figures/geometry.png     figure  "Geometry: aero boxes, control surfaces, structural nodes"
            figures/modes.png     figure                                               "Mode shapes"
```

<a id="goland-flutter_all"></a>
### PK / K / p 해법 비교: Goland 날개

*케이스 폴더*: `validation/goland` · *slug*: `goland/flutter_all`

한 번의 실행으로 세 플러터 해법을 모두 구한다.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_goland_all.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/goland/input/config_goland_all.txt - 모델 `flutter` / 모드 `all`

![Studio 시작 화면](goland/flutter_all/01_start.png)

**2. 1. Job: flutter / all**

Job 단계에서 무엇을 계산할지(task 카드 **flutter**)를 고르고, 어떻게 계산할지(method)를 `flutter / all`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: flutter / all](goland/flutter_all/02_job.png)

**3. 2. Structure: 내장 구조 `goland`**

**Use preset**에서 `goland`를 고른다. 구조 모델과 공력 평면형이 미리 정의되어 있으며 모드 수 `nmodes`와 감쇠만 입력한다.

![2. Structure: 내장 구조 `goland`](goland/flutter_all/03_structure.png)

**4. 3. Aero geometry: 내장 구조의 평면형**

내장 구조는 자신의 평면형과 조종면을 가지고 있다 (희미한 윤곽선). 직접 고치려면 **Make it editable**로 surface로 바꾼다.

![3. Aero geometry: 내장 구조의 평면형](goland/flutter_all/04_aero_preset.png)

**5. 4. DLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. DLM panels](goland/flutter_all/05_dlm.png)

**6. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](goland/flutter_all/06_spline.png)

**7. 6. Flight conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Flight conditions: 해석 조건과 옵션](goland/flutter_all/07_analysis.png)

**8. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](goland/flutter_all/08_config.png)

**9. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 15 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	spline	
notice	CFG-DEFAULT-001	
aero_method not given; default 'auto' is used.
	aero_method	
notice	CFG-DEFAULT-001	
length_scale not given; default 1.0 is used.
	length_scale	
notice	CFG-DEFAULT-001	
mass_scale no
```

![7. Run: 실행 전 점검 (Validate)](goland/flutter_all/09_diag.png)

**10. 7. Run: 실행 결과**

실행이 끝났다: `goland_flutter_all: done (27.3s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](goland/flutter_all/10_run_done.png)

**11. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, ΔCp, Flutter, Figures, Files.

![8. Results: 결과 첫 화면](goland/flutter_all/11_results.png)

**12. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](goland/flutter_all/12_view_modes_3d.png)

**13. 8. Results: ΔCp**

`ΔCp` 결과 화면.

![8. Results: ΔCp](goland/flutter_all/13_view_cp.png)

**14. 8. Results: Flutter**

`Flutter` 결과 화면.

![8. Results: Flutter](goland/flutter_all/14_view_flutter.png)

**요약**

**기준값**: 해법 간 비교 (자기일관성) (REPORT 2.4).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Goland wing - PK / K / p comparison
% written 2026-11-28 23:52:48  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Goland wing - PK / K / p comparison
model         flutter
mode          all
status        ok
error         none
elapsed_s     26.5
created       2026-11-28 23:52:48
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\goland_flutter_all\config_goland_flutter_all.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_goland_flutter_all

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz            7.66382, 15.2352, 38.8576, 55.3869
summary.n_boxes                   72
summary.density                   1.225000018124288
summary.flutter_pk_converged      true
summary.flutter_pk.kind           flutter
summary.flutter_pk.velocity       153.2855
summary.flutter_pk.freq_hz        11.24785
summary.flutter_pk.mode           2
summary.flutter_k.kind            flutter
summary.flutter_k.velocity        153.2697
summary.flutter_k.freq_hz         11.24865
summary.flutter_k.mode            2
summary.rfa_fit_error             0.02153509
summary.flutter_p.kind            flutter
summary.flutter_p.velocity        153.0769
summary.flutter_p.freq_hz         11.24706
summary.flutter_p.mode            2
summary.V_divergence              298.0533
summary.divergence_mode."mode 1"  1.0
summary.divergence_mode."mode 2"  0.2745736
summary.divergence_mode."mode 3"  0.01605198
```

<a id="goland-flutter_pk"></a>
### 선형 DLM 플러터: Goland 날개 PK

*케이스 폴더*: `validation/goland` · *slug*: `goland/flutter_pk`

Goland 날개(보 모델) 플러터. 내장 구조 `goland`. 이 config 는 rho = 1.225 kg/m^3 (REPORT 2.4 해법 간 비교용).

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_goland_pk.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/goland/input/config_goland_pk.txt - 모델 `flutter` / 모드 `pk`

![Studio 시작 화면](goland/flutter_pk/01_start.png)

**2. 1. Job: flutter / pk**

Job 단계에서 무엇을 계산할지(task 카드 **flutter**)를 고르고, 어떻게 계산할지(method)를 `flutter / pk`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: flutter / pk](goland/flutter_pk/02_job.png)

**3. 2. Structure: 내장 구조 `goland`**

**Use preset**에서 `goland`를 고른다. 구조 모델과 공력 평면형이 미리 정의되어 있으며 모드 수 `nmodes`와 감쇠만 입력한다.

![2. Structure: 내장 구조 `goland`](goland/flutter_pk/03_structure.png)

**4. 3. Aero geometry: 내장 구조의 평면형**

내장 구조는 자신의 평면형과 조종면을 가지고 있다 (희미한 윤곽선). 직접 고치려면 **Make it editable**로 surface로 바꾼다.

![3. Aero geometry: 내장 구조의 평면형](goland/flutter_pk/04_aero_preset.png)

**5. 4. DLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. DLM panels](goland/flutter_pk/05_dlm.png)

**6. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](goland/flutter_pk/06_spline.png)

**7. 6. Flight conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Flight conditions: 해석 조건과 옵션](goland/flutter_pk/07_analysis.png)

**8. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](goland/flutter_pk/08_config.png)

**9. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 16 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	spline	
notice	CFG-DEFAULT-001	
aero_method not given; default 'auto' is used.
	aero_method	
notice	CFG-DEFAULT-001	
nlag not given; default 4 is used.
	nlag	
notice	CFG-DEFAULT-001	
length_scale not given; default 1.0 is used.
	length_scale	
notice	CFG-DEFAULT-001	
mass_scale not given;
```

![7. Run: 실행 전 점검 (Validate)](goland/flutter_pk/09_diag.png)

**10. 7. Run: 실행 결과**

실행이 끝났다: `goland_flutter_pk: done (12.9s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](goland/flutter_pk/10_run_done.png)

**11. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, ΔCp, Flutter, Figures, Files.

![8. Results: 결과 첫 화면](goland/flutter_pk/11_results.png)

**12. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](goland/flutter_pk/12_view_modes_3d.png)

**13. 8. Results: ΔCp**

`ΔCp` 결과 화면.

![8. Results: ΔCp](goland/flutter_pk/13_view_cp.png)

**14. 8. Results: Flutter**

`Flutter` 결과 화면.

![8. Results: Flutter](goland/flutter_pk/14_view_flutter.png)

**요약**

**기준값**: 문헌 비교(Murua 2012 165.0, Wang 2006 163.8-174.3, Savino 2021 168.2 m/s)는 rho = 1.02 kg/m^3 조건이고 FLAAP 6x12 가 164.6 m/s (REPORT 2.2). 이 walk 는 rho = 1.225 라서 플러터 속도가 더 낮은 것이 정상이며, 문헌과 직접 비교할 수 없다.

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Goland wing - PK flutter
% written 2026-11-28 23:12:33  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Goland wing - PK flutter
model         flutter
mode          pk
status        ok
error         none
elapsed_s     12.13
created       2026-11-28 23:12:33
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\goland_flutter_pk\config_goland_flutter_pk.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_goland_flutter_pk

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz            7.66382, 15.2352, 38.8576, 55.3869
summary.n_boxes                   72
summary.density                   1.225
summary.flutter_pk_converged      true
summary.flutter_pk.kind           flutter
summary.flutter_pk.velocity       153.2855
summary.flutter_pk.freq_hz        11.24785
summary.flutter_pk.mode           2
summary.V_divergence              298.0533
summary.divergence_mode."mode 1"  1.0
summary.divergence_mode."mode 2"  0.2745736
summary.divergence_mode."mode 3"  0.01605198
summary.divergence_mode."mode 4"  -0.01256208

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                              file       kind                                                                title
               config_resolved.txt     config                                                    "Resolved config"
```

<a id="goland-freeplay_flap"></a>
### 프리플레이 LCO: Goland 날개 + 플랩

*케이스 폴더*: `validation/goland` · *slug*: `goland/freeplay_flap`

Goland 날개에 50-83 % 스팬 플랩 힌지 프리플레이를 둔 LCO. 내장 plant `goland_flap`.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_goland_flap_df.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/goland/input/config_goland_flap_df.txt - 모델 `freeplay` / 모드 `describing_function`

![Studio 시작 화면](goland/freeplay_flap/01_start.png)

**2. 1. Job: freeplay / describing_function**

Job 단계에서 무엇을 계산할지(task 카드 **flutter**)를 고르고, 어떻게 계산할지(method)를 `freeplay / describing_function`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: freeplay / describing_function](goland/freeplay_flap/02_job.png)

**3. 2. Plant: 내장 plant `goland_flap`**

freeplay / ASE job은 모달 모델 대신 내장 plant를 쓴다. Plant 선택기에서 고르면 공력 형상 / DLM / 보간 단계는 자동으로 건너뛴다.

![2. Plant: 내장 plant `goland_flap`](goland/freeplay_flap/03_structure.png)

**4. 3. Flight conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![3. Flight conditions: 해석 조건과 옵션](goland/freeplay_flap/04_analysis.png)

**5. 4. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![4. Run: 생성된 config](goland/freeplay_flap/05_config.png)

**6. 4. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 5 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
nonlinearity not given; default 'freeplay' is used.
	nonlinearity	
notice	CFG-DEFAULT-001	
animation not given; default True is used.
	animation	
notice	CFG-DEFAULT-001	
output_dir not given; using output\config_studio_check.
	output_dir
```

![4. Run: 실행 전 점검 (Validate)](goland/freeplay_flap/06_diag.png)

**7. 4. Run: 실행 결과**

실행이 끝났다: `goland_freeplay_flap: done (16s)`. 로그는 Run log 탭에서 볼 수 있다.

![4. Run: 실행 결과](goland/freeplay_flap/07_run_done.png)

**8. 5. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, Time, Curves, Figures, Files.

![5. Results: 결과 첫 화면](goland/freeplay_flap/08_results.png)

**9. 5. Results: Modes 3D**

`Modes 3D` 결과 화면.

![5. Results: Modes 3D](goland/freeplay_flap/09_view_modes_3d.png)

**10. 5. Results: Time**

`Time` 결과 화면.

![5. Results: Time](goland/freeplay_flap/10_view_time.png)

**11. 5. Results: Curves**

`Curves` 결과 화면.

![5. Results: Curves](goland/freeplay_flap/11_view_curves.png)

**요약**

**기준값**: 자기일관성 (타 코드 기준 없음).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Goland flap - freeplay LCO
% written 2026-11-28 23:38:54  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Goland flap - freeplay LCO
model         freeplay
mode          describing_function
status        ok
error         none
elapsed_s     15.28
created       2026-11-28 23:38:54
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\goland_freeplay_flap\config_goland_freeplay_flap.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_goland_freeplay_flap

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.plant           Goland wing + 50-83 % span flap
summary.rho             1.225
summary.nonlinearity    "Freeplay(K=9340.27, delta0=0.00872665, offset=0)"
summary.delta0_deg      0.5
summary.K_h             9340.271782666954
summary.frequencies_hz  7.66382, 15.2352, 38.8576, 55.3869
summary.n_boxes         96
summary.V_f_linear      155.954
summary.V_f0            142.4966
summary.V_fold          142.5

table summary.time_marching records
    V   A_tm_deg  A1_tm_deg  kind   f_tm_hz   A_df_deg   f_df_hz   t_s
  145  0.5330698  0.5246207   lco  12.17276  0.5310539  12.17395  0.45
end

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
```

<a id="goland-gaf"></a>
### DLM GAF 표: Goland 날개

*케이스 폴더*: `validation/goland` · *slug*: `goland/gaf`

모드 공력 행렬 Q(k)만 계산해 저장한다.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_goland_gaf.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/goland/input/config_goland_gaf.txt - 모델 `flutter` / 모드 `gaf`

![Studio 시작 화면](goland/gaf/01_start.png)

**2. 1. Job: flutter / gaf**

Job 단계에서 무엇을 계산할지(task 카드 **unsteady**)를 고르고, 어떻게 계산할지(method)를 `flutter / gaf`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: flutter / gaf](goland/gaf/02_job.png)

**3. 2. Structure: 내장 구조 `goland`**

**Use preset**에서 `goland`를 고른다. 구조 모델과 공력 평면형이 미리 정의되어 있으며 모드 수 `nmodes`와 감쇠만 입력한다.

![2. Structure: 내장 구조 `goland`](goland/gaf/03_structure.png)

**4. 3. Aero geometry: 내장 구조의 평면형**

내장 구조는 자신의 평면형과 조종면을 가지고 있다 (희미한 윤곽선). 직접 고치려면 **Make it editable**로 surface로 바꾼다.

![3. Aero geometry: 내장 구조의 평면형](goland/gaf/04_aero_preset.png)

**5. 4. DLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. DLM panels](goland/gaf/05_dlm.png)

**6. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](goland/gaf/06_spline.png)

**7. 6. Motion and conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Motion and conditions: 해석 조건과 옵션](goland/gaf/07_analysis.png)

**8. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](goland/gaf/08_config.png)

**9. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 18 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	spline	
notice	CFG-DEFAULT-001	
aero_method not given; default 'auto' is used.
	aero_method	
notice	CFG-DEFAULT-001	
nlag not given; default 4 is used.
	nlag	
notice	CFG-DEFAULT-001	
length_scale not given; default
```

![7. Run: 실행 전 점검 (Validate)](goland/gaf/09_diag.png)

**10. 7. Run: 실행 결과**

실행이 끝났다: `goland_gaf: done (5.8s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](goland/gaf/10_run_done.png)

**11. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, ΔCp, Figures, Files.

![8. Results: 결과 첫 화면](goland/gaf/11_results.png)

**12. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](goland/gaf/12_view_modes_3d.png)

**13. 8. Results: ΔCp**

`ΔCp` 결과 화면.

![8. Results: ΔCp](goland/gaf/13_view_cp.png)

**14. 8. Results: Figures**

`Figures` 결과 화면.

![8. Results: Figures](goland/gaf/14_view_figures.png)

**요약**

**기준값**: 자기일관성 (GAF 표 형식).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Goland wing - DLM GAF table
% written 2026-11-30 07:06:39  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Goland wing - DLM GAF table
model         flutter
mode          gaf
status        ok
error         none
elapsed_s     4.97
created       2026-11-30 07:06:39
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\goland_gaf\config_goland_gaf.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_goland_gaf

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz  7.66382, 15.2352, 38.8576, 55.3869
summary.n_boxes         72
summary.aero_method     dlm
summary.nk              16
summary.kmax            2.0
summary.mach            0.0
summary.bref            0.9144
summary.Q0_diag         -0.042815, 0.33493, 0.00044063, 0.22238

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                  file       kind                                                       title
   config_resolved.txt     config                                           "Resolved config"
             modes.txt      modes                               "Mode shapes and frequencies"
         aero_mesh.txt  aero_mesh                                         "Aerodynamic boxes"
         gaf_table.npz        gaf                                         "GAF table (numpy)"
                cp.txt         cp                                     "Unsteady pressure dCp"
         gaf_table.txt       text                                          "GAF table (text)"
```

<a id="goland-gla"></a>
### 거스트 하중 경감 (GLA): Goland 날개 + 플랩

*케이스 폴더*: `validation/goland` · *slug*: `goland/gla`

플랩 되먹임으로 1-cos 거스트에서 루트 굽힘을 줄인다.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_goland_gla.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/goland/input/config_goland_gla.txt - 모델 `ase` / 모드 `gla`

![Studio 시작 화면](goland/gla/01_start.png)

**2. 1. Job: ase / gla**

Job 단계에서 무엇을 계산할지(task 카드 **ase**)를 고르고, 어떻게 계산할지(method)를 `ase / gla`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: ase / gla](goland/gla/02_job.png)

**3. 2. Plant: 내장 plant `goland_flap`**

freeplay / ASE job은 모달 모델 대신 내장 plant를 쓴다. Plant 선택기에서 고르면 공력 형상 / DLM / 보간 단계는 자동으로 건너뛴다.

![2. Plant: 내장 plant `goland_flap`](goland/gla/03_structure.png)

**4. 3. Control loop: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![3. Control loop: 해석 조건과 옵션](goland/gla/04_analysis.png)

**5. 4. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![4. Run: 생성된 config](goland/gla/05_config.png)

**6. 4. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 6 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
nmodes not given; default 4 is used.
	nmodes	
notice	CFG-DEFAULT-001	
actuator_damping not given; default 0.7 is used.
	actuator_damping	
notice	CFG-DEFAULT-001	
animation not given; default True is used.
	animation	
notice	CFG-DEFAULT-001	
output_dir not given; using output\config_studio_check.
	output_dir
```

![4. Run: 실행 전 점검 (Validate)](goland/gla/06_diag.png)

**7. 4. Run: 실행 결과**

실행이 끝났다: `goland_gla: done (17.1s)`. 로그는 Run log 탭에서 볼 수 있다.

![4. Run: 실행 결과](goland/gla/07_run_done.png)

**8. 5. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, Time, Figures, Files.

![5. Results: 결과 첫 화면](goland/gla/08_results.png)

**9. 5. Results: Modes 3D**

`Modes 3D` 결과 화면.

![5. Results: Modes 3D](goland/gla/09_view_modes_3d.png)

**10. 5. Results: Time**

`Time` 결과 화면.

![5. Results: Time](goland/gla/10_view_time.png)

**11. 5. Results: Figures**

`Figures` 결과 화면.

![5. Results: Figures](goland/gla/11_view_figures.png)

**요약**

**기준값**: 자기일관성.

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Goland flap - gust load alleviation
% written 2026-11-28 23:39:50  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Goland flap - gust load alleviation
model         ase
mode          gla
status        ok
error         none
elapsed_s     16.39
created       2026-11-28 23:39:50
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\goland_gla\config_goland_gla.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_goland_gla

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.plant           Goland wing + 50-83 % span flap
summary.rho             1.225
summary.sensors         [root_bending]
summary.feedback_gains  [-2e-06]
summary.actuator_hz     20.0
summary.frequencies_hz  7.66382, 15.2352, 38.8576, 55.3869
summary.n_boxes         96
summary.gla.V           100.0
summary.gla.Uds         5.0

table summary.gla.rows records
     H   Mx_open  Mx_closed  Mx_reduction   Fz_open  Fz_closed  flap_peak_deg
     5  48207.75   42151.93     0.1256191   14182.7   13008.84       4.541556
  17.5  46540.62   35403.77     0.2392932  16293.73   13395.35       3.748378
    30  46699.97    35847.1     0.2323956  16551.25   13670.84       3.788904
end
summary.gla.root_Mx_envelope_reduction  0.1254964
summary.root_loads.Fz_max               13670.84
summary.root_loads.Fz_min               -4290.526
summary.root_loads.Mx_max               42278.66
summary.root_loads.Mx_min               -22402.65
```

<a id="goland-gust_continuous"></a>
### 연속 난류 응답: Goland 날개

*케이스 폴더*: `validation/goland` · *slug*: `goland/gust_continuous`

von Karman 난류의 PSD 응답과 RMS.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_goland_continuous.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/goland/input/config_goland_continuous.txt - 모델 `gust` / 모드 `continuous`

![Studio 시작 화면](goland/gust_continuous/01_start.png)

**2. 1. Job: gust / continuous**

Job 단계에서 무엇을 계산할지(task 카드 **gust**)를 고르고, 어떻게 계산할지(method)를 `gust / continuous`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: gust / continuous](goland/gust_continuous/02_job.png)

**3. 2. Structure: 내장 구조 `goland`**

**Use preset**에서 `goland`를 고른다. 구조 모델과 공력 평면형이 미리 정의되어 있으며 모드 수 `nmodes`와 감쇠만 입력한다.

![2. Structure: 내장 구조 `goland`](goland/gust_continuous/03_structure.png)

**4. 3. Aero geometry: 내장 구조의 평면형**

내장 구조는 자신의 평면형과 조종면을 가지고 있다 (희미한 윤곽선). 직접 고치려면 **Make it editable**로 surface로 바꾼다.

![3. Aero geometry: 내장 구조의 평면형](goland/gust_continuous/04_aero_preset.png)

**5. 3. Aero geometry: station1 모니터 스테이션**

**+ Station**으로 하중 모니터 스테이션을 추가하고 이름, 위치, 절단면 법선을 입력한다: `root, 0.0, 0.05, 0.0, 0.0, 1.0, 0.0`.

![3. Aero geometry: station1 모니터 스테이션](goland/gust_continuous/05_station1_typed.png)

**6. 4. DLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. DLM panels](goland/gust_continuous/06_dlm.png)

**7. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](goland/gust_continuous/07_spline.png)

**8. 6. Gust conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Gust conditions: 해석 조건과 옵션](goland/gust_continuous/08_analysis.png)

**9. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](goland/gust_continuous/09_config.png)

**10. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 20 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
mach not given; default 0.0 is used.
	mach	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	spline	
notice	CFG-DEFAULT-001	
aero_method not given; default 'auto' is used.
	aero_method	
notice	CFG-DEFAULT-001	
nlag not given; default 4 is used.
	nlag	
notice	CFG-DEFAULT-001	
length_scale not given; default 1.0 i
```

![7. Run: 실행 전 점검 (Validate)](goland/gust_continuous/10_diag.png)

**11. 7. Run: 실행 결과**

실행이 끝났다: `goland_gust_continuous: done (17.1s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](goland/gust_continuous/11_run_done.png)

**12. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, Time, Curves, Figures, Files.

![8. Results: 결과 첫 화면](goland/gust_continuous/12_results.png)

**13. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](goland/gust_continuous/13_view_modes_3d.png)

**14. 8. Results: Time**

`Time` 결과 화면.

![8. Results: Time](goland/gust_continuous/14_view_time.png)

**15. 8. Results: Curves**

`Curves` 결과 화면.

![8. Results: Curves](goland/gust_continuous/15_view_curves.png)

**요약**

**기준값**: 자기일관성 (REPORT 9).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Goland wing - continuous turbulence
% written 2026-11-28 23:55:28  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Goland wing - continuous turbulence
model         gust
mode          continuous
status        ok
error         none
elapsed_s     16.32
created       2026-11-28 23:55:28
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\goland_gust_continuous\config_goland_gust_continuous.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_goland_gust_continuous

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz                   7.66382, 15.2352, 38.8576, 55.3869
summary.n_boxes                          72
summary.rfa_fit_error                    0.02153509
summary.velocity                         100.0
summary.density                          1.225000018124288
summary.A_bar."eta:mode 1"               0.05881125
summary.A_bar."eta:mode 2"               0.01620943
summary.A_bar."eta:mode 3"               0.0009368802
summary.A_bar."eta:mode 4"               0.001076335
summary.A_bar."etadd:mode 1"             28.55476
summary.A_bar."etadd:mode 2"             21.19637
summary.A_bar."etadd:mode 3"             3.793903
summary.A_bar."etadd:mode 4"             6.658799
summary.A_bar."root.Fz"                  3271.25
summary.A_bar."root.Mx"                  9088.266
summary.A_bar."root.My"                  1463.822
summary.N0."eta:mode 1"                  1.510909
summary.N0."eta:mode 2"                  2.481745
summary.N0."eta:mode 3"                  2.992918
summary.N0."eta:mode 4"                  3.121816
summary.N0."etadd:mode 1"                10.42962
```

<a id="goland-gust_discrete"></a>
### 1-cos 이산 거스트 하중: Goland 날개

*케이스 폴더*: `validation/goland` · *slug*: `goland/gust_discrete`

Roger RFA 상태공간으로 CS-25 이산 거스트 포락선을 계산한다.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_goland_discrete.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/goland/input/config_goland_discrete.txt - 모델 `gust` / 모드 `discrete`

![Studio 시작 화면](goland/gust_discrete/01_start.png)

**2. 1. Job: gust / discrete**

Job 단계에서 무엇을 계산할지(task 카드 **gust**)를 고르고, 어떻게 계산할지(method)를 `gust / discrete`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: gust / discrete](goland/gust_discrete/02_job.png)

**3. 2. Structure: 내장 구조 `goland`**

**Use preset**에서 `goland`를 고른다. 구조 모델과 공력 평면형이 미리 정의되어 있으며 모드 수 `nmodes`와 감쇠만 입력한다.

![2. Structure: 내장 구조 `goland`](goland/gust_discrete/03_structure.png)

**4. 3. Aero geometry: 내장 구조의 평면형**

내장 구조는 자신의 평면형과 조종면을 가지고 있다 (희미한 윤곽선). 직접 고치려면 **Make it editable**로 surface로 바꾼다.

![3. Aero geometry: 내장 구조의 평면형](goland/gust_discrete/04_aero_preset.png)

**5. 3. Aero geometry: station1 모니터 스테이션**

**+ Station**으로 하중 모니터 스테이션을 추가하고 이름, 위치, 절단면 법선을 입력한다: `root, 0.0, 0.05, 0.0, 0.0, 1.0, 0.0`.

![3. Aero geometry: station1 모니터 스테이션](goland/gust_discrete/05_station1_typed.png)

**6. 4. DLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. DLM panels](goland/gust_discrete/06_dlm.png)

**7. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](goland/gust_discrete/07_spline.png)

**8. 6. Gust conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Gust conditions: 해석 조건과 옵션](goland/gust_discrete/08_analysis.png)

**9. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](goland/gust_discrete/09_config.png)

**10. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 18 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	spline	
notice	CFG-DEFAULT-001	
aero_method not given; default 'auto' is used.
	aero_method	
notice	CFG-DEFAULT-001	
length_scale not given; default 1.0 is used.
	length_scale	
notice	CFG-DEFAULT-001	
mass_scale not given; default 1.0 is used.
	mass_scale	
notice	CFG-DEFAULT-001	
materia
```

![7. Run: 실행 전 점검 (Validate)](goland/gust_discrete/10_diag.png)

**11. 7. Run: 실행 결과**

실행이 끝났다: `goland_gust_discrete: done (16.5s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](goland/gust_discrete/11_run_done.png)

**12. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, Time, Curves, Figures, Files.

![8. Results: 결과 첫 화면](goland/gust_discrete/12_results.png)

**13. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](goland/gust_discrete/13_view_modes_3d.png)

**14. 8. Results: Time**

`Time` 결과 화면.

![8. Results: Time](goland/gust_discrete/14_view_time.png)

**15. 8. Results: Curves**

`Curves` 결과 화면.

![8. Results: Curves](goland/gust_discrete/15_view_curves.png)

**요약**

**기준값**: 자기일관성.

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Goland wing - 1-cos gust envelope
% written 2026-11-28 23:14:29  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Goland wing - 1-cos gust envelope
model         gust
mode          discrete
status        ok
error         none
elapsed_s     15.66
created       2026-11-28 23:14:29
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\goland_gust_discrete\config_goland_gust_discrete.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_goland_gust_discrete

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz             7.66382, 15.2352, 38.8576, 55.3869
summary.n_boxes                    72
summary.rfa_fit_error              0.02153509
summary.velocity                   100.0
summary.density                    1.225000018124288
summary.critical_H."eta:mode 1"    107.0
summary.critical_H."eta:mode 2"    107.0
summary.critical_H."eta:mode 3"    107.0
summary.critical_H."eta:mode 4"    107.0
summary.critical_H."etadd:mode 1"  9.0
summary.critical_H."etadd:mode 2"  9.0
summary.critical_H."etadd:mode 3"  9.0
summary.critical_H."etadd:mode 4"  9.0
summary.critical_H."root.Fz"       107.0
summary.critical_H."root.Mx"       107.0
summary.critical_H."root.My"       107.0
summary.critical_output            root.Fz
summary.peak."eta:mode 1"          1.01945
summary.peak."eta:mode 2"          0.2810865
summary.peak."eta:mode 3"          0.01644306
summary.peak."eta:mode 4"          0.01894063
```

<a id="goland-modal_beam"></a>
### 보 FE 고유진동: Goland 날개

*케이스 폴더*: `validation/goland` · *slug*: `goland/modal_beam`

Goland 보 모델의 모드 해석.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_goland_modal.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/goland/input/config_goland_modal.txt - 모델 `modal` / 모드 `analysis`

![Studio 시작 화면](goland/modal_beam/01_start.png)

**2. 1. Job: modal / analysis**

Job 단계에서 무엇을 계산할지(task 카드 **modal**)를 고르고, 어떻게 계산할지(method)를 `modal / analysis`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: modal / analysis](goland/modal_beam/02_job.png)

**3. 2. Structure: 내장 구조 `goland`**

**Use preset**에서 `goland`를 고른다. 구조 모델과 공력 평면형이 미리 정의되어 있으며 모드 수 `nmodes`와 감쇠만 입력한다.

![2. Structure: 내장 구조 `goland`](goland/modal_beam/03_structure.png)

**4. 3. Modal settings: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![3. Modal settings: 해석 조건과 옵션](goland/modal_beam/04_analysis.png)

**5. 4. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![4. Run: 생성된 config](goland/modal_beam/05_config.png)

**6. 4. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 18 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
mach not given; default 0.0 is used.
	mach	
notice	CFG-DEFAULT-001	
symmetry not given; default 'none' is used.
	symmetry	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
not
```

![4. Run: 실행 전 점검 (Validate)](goland/modal_beam/06_diag.png)

**7. 4. Run: 실행 결과**

실행이 끝났다: `goland_modal_beam: done (1.7s)`. 로그는 Run log 탭에서 볼 수 있다.

![4. Run: 실행 결과](goland/modal_beam/07_run_done.png)

**8. 5. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, Figures, Files.

![5. Results: 결과 첫 화면](goland/modal_beam/08_results.png)

**9. 5. Results: Modes 3D**

`Modes 3D` 결과 화면.

![5. Results: Modes 3D](goland/modal_beam/09_view_modes_3d.png)

**10. 5. Results: Figures**

`Figures` 결과 화면.

![5. Results: Figures](goland/modal_beam/10_view_figures.png)

**11. 5. Results: Files**

`Files` 결과 화면.

![5. Results: Files](goland/modal_beam/11_view_files.png)

**요약**

**기준값**: Goland (1945) 정확해 대비 최대 0.15 % (REPORT 1.3).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Goland wing - beam FE modes
% written 2026-11-28 23:54:20  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Goland wing - beam FE modes
model         modal
mode          analysis
status        ok
error         none
elapsed_s     1.01
created       2026-11-28 23:54:20
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\goland_modal_beam\config_goland_modal_beam.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_goland_modal_beam

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz  7.66382, 15.2352, 38.8576, 55.3869
summary.n_boxes         72
summary.nmodes          4

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                  file       kind                                                       title
   config_resolved.txt     config                                           "Resolved config"
             modes.txt      modes                               "Mode shapes and frequencies"
         aero_mesh.txt  aero_mesh                                         "Aerodynamic boxes"
  figures/geometry.png     figure  "Geometry: aero boxes, control surfaces, structural nodes"
     figures/modes.png     figure                                               "Mode shapes"
end
```

<a id="goland-pk_mirror"></a>
### 구조 y-대칭 입력 (struct_mirror): Goland PK 플러터

*케이스 폴더*: `validation/goland` · *slug*: `goland/pk_mirror`

구조 모델을 반쪽만 주고 y 방향으로 거울 복제해 전체 날개 모드를 만든다.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_goland_pk_mirror.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/goland/input/config_goland_pk_mirror.txt - 모델 `flutter` / 모드 `pk`

![Studio 시작 화면](goland/pk_mirror/01_start.png)

**2. 1. Job: flutter / pk**

Job 단계에서 무엇을 계산할지(task 카드 **flutter**)를 고르고, 어떻게 계산할지(method)를 `flutter / pk`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: flutter / pk](goland/pk_mirror/02_job.png)

**3. 2. Structure: 내장 구조 `goland`**

**Use preset**에서 `goland`를 고른다. 구조 모델과 공력 평면형이 미리 정의되어 있으며 모드 수 `nmodes`와 감쇠만 입력한다.

![2. Structure: 내장 구조 `goland`](goland/pk_mirror/03_structure.png)

**4. 2. Structure: 구조 방향 — 거울 복제**

**Orientation in the aero frame** 카드의 Mirror 버튼으로 구조를 `y` 면에 대해 거울 복제한다 (`struct_mirror y`). 반쪽 모델을 쓸 때 사용한다.

![2. Structure: 구조 방향 — 거울 복제](goland/pk_mirror/04_orient_mirror.png)

**5. 3. Aero geometry: 내장 구조의 평면형**

내장 구조는 자신의 평면형과 조종면을 가지고 있다 (희미한 윤곽선). 직접 고치려면 **Make it editable**로 surface로 바꾼다.

![3. Aero geometry: 내장 구조의 평면형](goland/pk_mirror/05_aero_preset.png)

**6. 4. DLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. DLM panels](goland/pk_mirror/06_dlm.png)

**7. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](goland/pk_mirror/07_spline.png)

**8. 6. Flight conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Flight conditions: 해석 조건과 옵션](goland/pk_mirror/08_analysis.png)

**9. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](goland/pk_mirror/09_config.png)

**10. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 16 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	spline	
notice	CFG-DEFAULT-001	
aero_method not given; default 'auto' is used.
	aero_method	
notice	CFG-DEFAULT-001	
nlag not given; default 4 is used.
	nlag	
notice	CFG-DEFAULT-001	
length_scale not given; default 1.0 is used.
	length_scale	
notice	CFG-DEFAULT-001	
mass_scale not given;
```

![7. Run: 실행 전 점검 (Validate)](goland/pk_mirror/10_diag.png)

**11. 7. Run: 실행 결과**

실행이 끝났다: `goland_pk_mirror: done (12.4s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](goland/pk_mirror/11_run_done.png)

**12. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, ΔCp, Flutter, Figures, Files.

![8. Results: 결과 첫 화면](goland/pk_mirror/12_results.png)

**13. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](goland/pk_mirror/13_view_modes_3d.png)

**14. 8. Results: ΔCp**

`ΔCp` 결과 화면.

![8. Results: ΔCp](goland/pk_mirror/14_view_cp.png)

**15. 8. Results: Flutter**

`Flutter` 결과 화면.

![8. Results: Flutter](goland/pk_mirror/15_view_flutter.png)

**요약**

**기준값**: 반쪽 모델과 전체 모델의 플러터가 같아야 한다 (자기일관성) (REPORT 2).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% ['Goland wing - PK flutter', 'structure mirrored (y)']
% written 2026-11-28 23:51:34  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Goland wing - PK flutter, structure mirrored (y)
model         flutter
mode          pk
status        ok
error         none
elapsed_s     11.69
created       2026-11-28 23:51:34
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\goland_pk_mirror\config_goland_pk_mirror.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_goland_pk_mirror

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz            7.66382, 15.2352, 38.8576, 55.3869
summary.n_boxes                   72
summary.density                   1.225
summary.flutter_pk_converged      true
summary.flutter_pk.kind           flutter
summary.flutter_pk.velocity       153.2855
summary.flutter_pk.freq_hz        11.24785
summary.flutter_pk.mode           2
summary.V_divergence              298.0533
summary.divergence_mode."mode 1"  1.0
summary.divergence_mode."mode 2"  0.2745736
summary.divergence_mode."mode 3"  0.01605198
summary.divergence_mode."mode 4"  -0.01256208

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                              file       kind                                                                title
               config_resolved.txt     config                                                    "Resolved config"
```

<a id="goland-uvlm_flutter"></a>
### 선형화 UVLM 플러터: Goland 날개

*케이스 폴더*: `validation/goland` · *slug*: `goland/uvlm_flutter`

UVLM을 선형화한 상태공간 + PK로 플러터를 구한다.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_goland_uvlm_flutter.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/goland/input/config_goland_uvlm_flutter.txt - 모델 `uvlm` / 모드 `flutter`

![Studio 시작 화면](goland/uvlm_flutter/01_start.png)

**2. 1. Job: uvlm / flutter**

Job 단계에서 무엇을 계산할지(task 카드 **flutter**)를 고르고, 어떻게 계산할지(method)를 `uvlm / flutter`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: uvlm / flutter](goland/uvlm_flutter/02_job.png)

**3. 2. Structure: 내장 구조 `goland`**

**Use preset**에서 `goland`를 고른다. 구조 모델과 공력 평면형이 미리 정의되어 있으며 모드 수 `nmodes`와 감쇠만 입력한다.

![2. Structure: 내장 구조 `goland`](goland/uvlm_flutter/03_structure.png)

**4. 3. Aero geometry: 내장 구조의 평면형**

내장 구조는 자신의 평면형과 조종면을 가지고 있다 (희미한 윤곽선). 직접 고치려면 **Make it editable**로 surface로 바꾼다.

![3. Aero geometry: 내장 구조의 평면형](goland/uvlm_flutter/04_aero_preset.png)

**5. 4. UVLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. UVLM panels](goland/uvlm_flutter/05_dlm.png)

**6. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](goland/uvlm_flutter/06_spline.png)

**7. 6. Flight conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Flight conditions: 해석 조건과 옵션](goland/uvlm_flutter/07_analysis.png)

**8. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](goland/uvlm_flutter/08_config.png)

**9. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 25 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
mach not given; default 0.0 is used.
	mach	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	spline	
notice	CFG-DEFAULT-001	
aero_method not given; default 'uvlm' is used.
	aero_method	
notice	CFG-DEFAULT-001	
nlag not given; default 4 is 
```

![7. Run: 실행 전 점검 (Validate)](goland/uvlm_flutter/09_diag.png)

**10. 7. Run: 실행 결과**

실행이 끝났다: `goland_uvlm_flutter: done (42.5s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](goland/uvlm_flutter/10_run_done.png)

**11. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, Flutter, Curves, Figures, Files.

![8. Results: 결과 첫 화면](goland/uvlm_flutter/11_results.png)

**12. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](goland/uvlm_flutter/12_view_modes_3d.png)

**13. 8. Results: Flutter**

`Flutter` 결과 화면.

![8. Results: Flutter](goland/uvlm_flutter/13_view_flutter.png)

**14. 8. Results: Curves**

`Curves` 결과 화면.

![8. Results: Curves](goland/uvlm_flutter/14_view_curves.png)

**요약**

**기준값**: Murua 2012 UVLM 165.0 m/s (REPORT 6.1). 동봉된 거친 설정(nchord 8, nspan 12)은 172.9 m/s이고, REPORT의 167.0 m/s는 더 촘촘한 격자 결과다.

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Goland wing - linearised UVLM flutter
% written 2026-11-30 07:08:09  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Goland wing - linearised UVLM flutter
model         uvlm
mode          flutter
status        ok
error         none
elapsed_s     41.78
created       2026-11-30 07:08:09
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\goland_uvlm_flutter\config_goland_uvlm_flutter.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_goland_uvlm_flutter

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz                     7.66382, 15.2352, 38.8576, 55.3869
summary.n_boxes                            96
summary.density                            1.02
summary.flutter_pk_converged               true
summary.flutter_pk.kind                    flutter
summary.flutter_pk.velocity                172.8794
summary.flutter_pk.freq_hz                 10.63806
summary.flutter_pk.mode                    2
summary.flutter_uvlm_state_space.velocity  173.2387
summary.flutter_uvlm_state_space.freq_hz   10.67329
summary.flutter_uvlm_state_space.mode      1

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                                  file       kind                                                                                       title
                   config_resolved.txt     config                                                                           "Resolved config"
                             modes.txt      modes                                                               "Mode shapes and frequencies"
                         aero_mesh.txt  aero_mesh                                                                         "Aerodynamic boxes"
```

## 원본 Fortran 호환

<a id="legacy_fortran-legacy_pk"></a>
### 원본 Fortran 덱 직접 읽기

*케이스 폴더*: `validation/legacy_fortran` · *slug*: `legacy_fortran/legacy_pk`

원본 Fortran 입력 덱을 올려 같은 해를 구한다.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_legacy_pk.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/legacy_fortran/input/config_legacy_pk.txt - 모델 `flutter` / 모드 `pk`

![Studio 시작 화면](legacy_fortran/legacy_pk/01_start.png)

**2. 1. Job: flutter / pk**

Job 단계에서 무엇을 계산할지(task 카드 **flutter**)를 고르고, 어떻게 계산할지(method)를 `flutter / pk`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: flutter / pk](legacy_fortran/legacy_pk/02_job.png)

**3. 2. Structure: Import file → `legacy`**

**Import file** 아래에서 모델 종류 `legacy`를 고른다. 3D 영역에 파일을 놓으라는 안내가 뜬다.

![2. Structure: Import file → `legacy`](legacy_fortran/legacy_pk/03_structure_type.png)

**4. 2. Structure: 파일을 올린 뒤**

파일을 올리면 서버가 모델을 읽어 노드와 모드를 미리보기로 만든다. 파일 경로는 서버에 올라간 사본의 `structure_file`로 기록된다.

![2. Structure: 파일을 올린 뒤](legacy_fortran/legacy_pk/04_structure_loaded.png)

**5. 2. Structure: 불러오기 설정**

모드 수, 길이/질량 단위 환산 등 불러오기 키를 입력한다.

![2. Structure: 불러오기 설정](legacy_fortran/legacy_pk/05_structure_keys.png)

**6. 3. Aero geometry: 내장 구조의 평면형**

내장 구조는 자신의 평면형과 조종면을 가지고 있다 (희미한 윤곽선). 직접 고치려면 **Make it editable**로 surface로 바꾼다.

![3. Aero geometry: 내장 구조의 평면형](legacy_fortran/legacy_pk/06_aero_preset.png)

**7. 4. DLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. DLM panels](legacy_fortran/legacy_pk/07_dlm.png)

**8. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](legacy_fortran/legacy_pk/08_spline.png)

**9. 6. Flight conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Flight conditions: 해석 조건과 옵션](legacy_fortran/legacy_pk/09_analysis.png)

**10. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](legacy_fortran/legacy_pk/10_config.png)

**11. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 21 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
mach not given; default 0.0 is used.
	mach	
notice	CFG-DEFAULT-001	
symmetry not given; default 'none' is used.
	symmetry	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
not
```

![7. Run: 실행 전 점검 (Validate)](legacy_fortran/legacy_pk/11_diag.png)

**12. 7. Run: 실행 결과**

실행이 끝났다: `legacy_fortran_legacy_pk: done (21.8s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](legacy_fortran/legacy_pk/12_run_done.png)

**13. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, ΔCp, Flutter, Figures, Files.

![8. Results: 결과 첫 화면](legacy_fortran/legacy_pk/13_results.png)

**14. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](legacy_fortran/legacy_pk/14_view_modes_3d.png)

**15. 8. Results: ΔCp**

`ΔCp` 결과 화면.

![8. Results: ΔCp](legacy_fortran/legacy_pk/15_view_cp.png)

**16. 8. Results: Flutter**

`Flutter` 결과 화면.

![8. Results: Flutter](legacy_fortran/legacy_pk/16_view_flutter.png)

**요약**

**기준값**: 원본 Fortran FLAAP.exe 결과.

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Legacy Fortran deck - PK
% written 2026-11-28 23:16:59  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Legacy Fortran deck - PK
model         flutter
mode          pk
status        ok
error         none
elapsed_s     21.07
created       2026-11-28 23:16:59
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\legacy_fortran_legacy_pk\config_legacy_fortran_legacy_pk.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_legacy_fortran_legacy_pk

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz          3.98931, 16.7927, 24.7305, 54.5697, 69.1255, 104.345, 106.822, 135.252, 144.249, 171.47
summary.n_boxes                 256
summary.density                 1.111659673699691
summary.flutter_pk_converged    true
summary.flutter_pk.kind         flutter
summary.flutter_pk.velocity     21.25792
summary.flutter_pk.freq_hz      10.47958
summary.flutter_pk.mode         2
summary.V_divergence            27.11889
summary.divergence_mode.mode1   1.0
summary.divergence_mode.mode2   0.04859318
summary.divergence_mode.mode3   -0.01933096
summary.divergence_mode.mode4   -0.001000382
summary.divergence_mode.mode5   -0.0005599765
summary.divergence_mode.mode6   -3.330275e-05
summary.divergence_mode.mode7   -0.0007180619
summary.divergence_mode.mode8   0.0001032342
summary.divergence_mode.mode9   -6.073845e-05
summary.divergence_mode.mode10  5.741398e-05

% --------------------------------------------------------------------------
```

<a id="legacy_fortran-nastran_pk"></a>
### Nastran .f06 + 원본 Fortran 평판 PK

*케이스 폴더*: `validation/legacy_fortran` · *slug*: `legacy_fortran/nastran_pk`

원본 Fortran 프로그램의 Conyers 판 날개를 Nastran 20.f06 모드로 읽어 PK 플러터를 구한다.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_nastran_pk.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/legacy_fortran/input/config_nastran_pk.txt - 모델 `flutter` / 모드 `pk`

![Studio 시작 화면](legacy_fortran/nastran_pk/01_start.png)

**2. 1. Job: flutter / pk**

Job 단계에서 무엇을 계산할지(task 카드 **flutter**)를 고르고, 어떻게 계산할지(method)를 `flutter / pk`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: flutter / pk](legacy_fortran/nastran_pk/02_job.png)

**3. 2. Structure: Import file → `nastran`**

**Import file** 아래에서 모델 종류 `nastran`를 고른다. 3D 영역에 파일을 놓으라는 안내가 뜬다.

![2. Structure: Import file → `nastran`](legacy_fortran/nastran_pk/03_structure_type.png)

**4. 2. Structure: 파일을 올린 뒤**

파일을 올리면 서버가 모델을 읽어 노드와 모드를 미리보기로 만든다. 파일 경로는 서버에 올라간 사본의 `structure_file`로 기록된다.

![2. Structure: 파일을 올린 뒤](legacy_fortran/nastran_pk/04_structure_loaded.png)

**5. 2. Structure: 불러오기 설정**

모드 수, 길이/질량 단위 환산 등 불러오기 키를 입력한다.

![2. Structure: 불러오기 설정](legacy_fortran/nastran_pk/05_structure_keys.png)

**6. 3. Aero geometry: surface1 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface1 추가](legacy_fortran/nastran_pk/06_surface1_added.png)

**7. 3. Aero geometry: surface1 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `plate, -6.0, 0.0, 0.0, 6.0, -6.0, 12.0, 0.0, 6.0, 6, 12`.

![3. Aero geometry: surface1 좌표와 패널 수 입력](legacy_fortran/nastran_pk/07_surface1_typed.png)

**8. 4. DLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. DLM panels](legacy_fortran/nastran_pk/08_dlm.png)

**9. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](legacy_fortran/nastran_pk/09_spline.png)

**10. 6. Flight conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Flight conditions: 해석 조건과 옵션](legacy_fortran/nastran_pk/10_analysis.png)

**11. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](legacy_fortran/nastran_pk/11_config.png)

**12. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 1 warning(s), 17 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
warning	CFG-UNITS-001	
Nastran: the .f06 carries no unit system and is read as SI (m, kg, s): give the unit system of the file. The run log prints the structure bounding box - an aircraft of 20000 'm' is a model in mm.
→ units si | mm_tonne_s | mm_kg_s | cm_g_s | in_lbf_s | ft_slug_s
	units	line 9
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 i
```

![7. Run: 실행 전 점검 (Validate)](legacy_fortran/nastran_pk/12_diag.png)

**13. 7. Run: 실행 결과**

실행이 끝났다: `legacy_fortran_nastran_pk: done (11.2s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](legacy_fortran/nastran_pk/13_run_done.png)

**14. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, ΔCp, Flutter, Figures, Files.

![8. Results: 결과 첫 화면](legacy_fortran/nastran_pk/14_results.png)

**15. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](legacy_fortran/nastran_pk/15_view_modes_3d.png)

**16. 8. Results: ΔCp**

`ΔCp` 결과 화면.

![8. Results: ΔCp](legacy_fortran/nastran_pk/16_view_cp.png)

**17. 8. Results: Flutter**

`Flutter` 결과 화면.

![8. Results: Flutter](legacy_fortran/nastran_pk/17_view_flutter.png)

**요약**

**기준값**: 원본 Fortran FLAAP.exe 결과 (같은 입력 덱).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Nastran 20.f06 plate - PK flutter
% written 2026-11-29 14:22:19  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Nastran 20.f06 plate - PK flutter
model         flutter
mode          pk
status        ok
error         none
elapsed_s     10.43
created       2026-11-29 14:22:19
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\legacy_fortran_nastran_pk\config_legacy_fortran_nastran_pk.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_legacy_fortran_nastran_pk

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz          0.0348835, 0.041823, 0.0900775, 0.0935992
summary.n_boxes                 72
summary.density                 1.225
summary.flutter_pk_converged    false
summary.flutter_pk.kind         divergence
summary.flutter_pk.velocity     1.375
summary.flutter_pk.freq_hz      0.0
summary.flutter_pk.mode         1
summary.V_divergence            0.5763436
summary.divergence_mode.mode7   -7.098087e-09
summary.divergence_mode.mode8   1.0
summary.divergence_mode.mode9   -2.472491e-08
summary.divergence_mode.mode10  -0.07874963

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                              file       kind                                                               title
               config_resolved.txt     config                                                   "Resolved config"
```

## 양력 TSD 평균류

<a id="naca0012_tsd-alpha_sweep"></a>
### 양력 TSD 평균류: NACA 0012 날개 M 0.8

*케이스 폴더*: `validation/naca0012_tsd` · *slug*: `naca0012_tsd/alpha_sweep`

NACA 0012 날개(A=8)의 받음각 스윕 TSD 정상류.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_naca0012_alpha_sweep.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/naca0012_tsd/input/config_naca0012_alpha_sweep.txt - 모델 `tsd` / 모드 `steady`

![Studio 시작 화면](naca0012_tsd/alpha_sweep/01_start.png)

**2. 1. Job: tsd / steady**

Job 단계에서 무엇을 계산할지(task 카드 **aero**)를 고르고, 어떻게 계산할지(method)를 `tsd / steady`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: tsd / steady](naca0012_tsd/alpha_sweep/02_job.png)

**3. 2. Structure: 이 해석은 구조 모델이 필요 없음**

이 job은 공력만 계산하므로 구조를 정하지 않는다 (설정 파일에도 `structure` 키가 없다).

![2. Structure: 이 해석은 구조 모델이 필요 없음](naca0012_tsd/alpha_sweep/03_structure.png)

**4. 3. Aero geometry: surface1 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface1 추가](naca0012_tsd/alpha_sweep/04_surface1_added.png)

**5. 3. Aero geometry: surface1 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `wing, 0.0, 0.0, 0.0, 1.0, 0.0, 4.0, 0.0, 1.0, 8, 10`.

![3. Aero geometry: surface1 좌표와 패널 수 입력](naca0012_tsd/alpha_sweep/05_surface1_typed.png)

**6. 4. TSD surface**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. TSD surface](naca0012_tsd/alpha_sweep/06_dlm.png)

**7. 5. Load case: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![5. Load case: 해석 조건과 옵션](naca0012_tsd/alpha_sweep/07_analysis.png)

**8. 6. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![6. Run: 생성된 config](naca0012_tsd/alpha_sweep/08_config.png)

**9. 6. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 19 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
structure not given; default 'goland' is used.
	structure	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	
```

![6. Run: 실행 전 점검 (Validate)](naca0012_tsd/alpha_sweep/09_diag.png)

**10. 6. Run: 실행 결과**

실행이 끝났다: `naca0012_tsd_alpha_sweep: done (104.7s)`. 로그는 Run log 탭에서 볼 수 있다.

![6. Run: 실행 결과](naca0012_tsd/alpha_sweep/10_run_done.png)

**11. 7. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Curves, TSD, Figures, Files.

![7. Results: 결과 첫 화면](naca0012_tsd/alpha_sweep/11_results.png)

**12. 7. Results: Curves**

`Curves` 결과 화면.

![7. Results: Curves](naca0012_tsd/alpha_sweep/12_view_curves.png)

**13. 7. Results: TSD**

`TSD` 결과 화면.

![7. Results: TSD](naca0012_tsd/alpha_sweep/13_view_tsd.png)

**14. 7. Results: Figures**

`Figures` 결과 화면.

![7. Results: Figures](naca0012_tsd/alpha_sweep/14_view_figures.png)

**요약**

**기준값**: 타 해석 AGARD-AR-211 Euler (REPORT 4.2). 실험 비교는 없음.

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% NACA 0012 wing A = 8 - TSD incidence sweep M 0.8
% written 2026-11-30 06:57:10  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         NACA 0012 wing A = 8 - TSD incidence sweep M 0.8
model         tsd
mode          steady
status        ok
error         none
elapsed_s     103.71
created       2026-11-30 06:57:10
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\naca0012_tsd_alpha_sweep\config_naca0012_tsd_alpha_sweep.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_naca0012_tsd_alpha_sweep

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.n_boxes             80
summary.converged           true
summary.alpha_deg           0.0, 1.0, 2.0, 3.0
summary.CL                  -2.381136e-16, 0.1363817, 0.2849385, 0.4598265
summary.n_supersonic        1003
summary.n_supersonic_lower  0
summary.cp_min              -1.09911
summary.cp_star             -0.46875
summary.shock_upper_root    0.3582996, 0.4392713, 0.5607287, 0.6417004
summary.shock_lower_root    0.3582996, none, none, none
summary.camber              flat
summary.thickness           naca0012

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                             file        kind                                           title
              config_resolved.txt      config                               "Resolved config"
                    aero_mesh.txt   aero_mesh                             "Aerodynamic boxes"
```

## 초음속 piston theory

<a id="supersonic-plate_piston_M2"></a>
### 초음속 piston theory 플러터: 후퇴 평판 M 2

*케이스 폴더*: `validation/supersonic` · *slug*: `supersonic/plate_piston_M2`

piston theory (2차).

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_plate_piston_M2.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/supersonic/input/config_plate_piston_M2.txt - 모델 `flutter` / 모드 `pk`

![Studio 시작 화면](supersonic/plate_piston_M2/01_start.png)

**2. 1. Job: flutter / pk**

Job 단계에서 무엇을 계산할지(task 카드 **flutter**)를 고르고, 어떻게 계산할지(method)를 `flutter / pk`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: flutter / pk](supersonic/plate_piston_M2/02_job.png)

**3. 2. Structure: Draw plate 선택**

**Draw plate**를 누르면 매개변수 평판(parametric plate)이 기본값으로 나타난다. 판은 MITC4 쉘 FE로 모달 해석된다.

![2. Structure: Draw plate 선택](supersonic/plate_piston_M2/03_plate0.png)

**4. 2. Structure: 평판 윤곽을 캔버스에 그린다**

Draw plate 도구로 루트 앞전에서 팁 뒷전 방향으로 끌어 대략적인 형상을 그린다. 정확한 값은 바로 다음에 숫자로 입력한다.

![2. Structure: 평판 윤곽을 캔버스에 그린다](supersonic/plate_piston_M2/04_plate_draw.png)

**5. 2. Structure: 정확한 치수 입력**

오른쪽 Inspector에 루트 앞전 0.0, 0.0, 0.0, 루트 코드 0.50 m, 팁 앞전 0.35, 1.00, 0.0, 팁 코드 0.30 m를 입력한다.

![2. Structure: 정확한 치수 입력](supersonic/plate_piston_M2/05_plate_fields.png)

**6. 2. Structure: 두께, 재료, 모드 수**

판 두께, 재료, 계산할 모드 수를 입력한다. 이 값들이 `thickness`, `material`, `nmodes` 키가 된다.

![2. Structure: 두께, 재료, 모드 수](supersonic/plate_piston_M2/06_plate_props.png)

**7. 3. Aero geometry: 평판이 곧 공력면**

surface를 따로 쓰지 않으면 평판 평면형이 그대로 공력 패널면이 된다. 스팬/코드 패널 수는 DLM 단계의 `nchord`/`nspan`이다.

![3. Aero geometry: 평판이 곧 공력면](supersonic/plate_piston_M2/07_plate_surface.png)

**8. 4. Piston-theory boxes**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. Piston-theory boxes](supersonic/plate_piston_M2/08_dlm.png)

**9. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](supersonic/plate_piston_M2/09_spline.png)

**10. 6. Flight conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Flight conditions: 해석 조건과 옵션](supersonic/plate_piston_M2/10_analysis.png)

**11. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](supersonic/plate_piston_M2/11_config.png)

**12. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 12 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	spline	
notice	CFG-DEFAULT-001	
nlag not given; default 4 is used.
	nlag	
notice	CFG-DEFAULT-001	
length_scale not given; default 1.0 is used.
	length_scale	
notice	CFG-DEFAULT-001	
mass_scale not given; default 1.
```

![7. Run: 실행 전 점검 (Validate)](supersonic/plate_piston_M2/12_diag.png)

**13. 7. Run: 실행 결과**

실행이 끝났다: `supersonic_plate_piston_m2: done (11s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](supersonic/plate_piston_M2/13_run_done.png)

**14. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, ΔCp, Flutter, Figures, Files.

![8. Results: 결과 첫 화면](supersonic/plate_piston_M2/14_results.png)

**15. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](supersonic/plate_piston_M2/15_view_modes_3d.png)

**16. 8. Results: ΔCp**

`ΔCp` 결과 화면.

![8. Results: ΔCp](supersonic/plate_piston_M2/16_view_cp.png)

**17. 8. Results: Flutter**

`Flutter` 결과 화면.

![8. Results: Flutter](supersonic/plate_piston_M2/17_view_flutter.png)

**요약**

**기준값**: 패널 플러터 타 해석 (REPORT 5.2).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Swept plate M 2 - piston theory PK
% written 2026-11-28 23:22:21  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Swept plate M 2 - piston theory PK
model         flutter
mode          pk
status        ok
error         none
elapsed_s     10.22
created       2026-11-28 23:22:21
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\supersonic_plate_piston_m2\config_supersonic_plate_piston_m2.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_supersonic_plate_piston_m2

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz        2.84209, 15.2018, 17.5493, 41.6878, 49.5144, 79.1862
summary.n_boxes               96
summary.density               0.06
summary.flutter_pk_converged  true
summary.flutter_pk.kind       flutter
summary.flutter_pk.velocity   588.3024
summary.flutter_pk.freq_hz    10.52213
summary.flutter_pk.mode       2
summary.V_divergence          none

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                              file       kind                                                                title
               config_resolved.txt     config                                                    "Resolved config"
                         modes.txt      modes                                        "Mode shapes and frequencies"
                     aero_mesh.txt  aero_mesh                                                  "Aerodynamic boxes"
                     gaf_table.npz        gaf                                                  "GAF table (numpy)"
                            cp.txt         cp                                              "Unsteady pressure dCp"
```

## VLM / UVLM

<a id="vlm_uvlm-aero_steady"></a>
### VLM 정상 하중 (aero steady): 보조익 후퇴 날개

*케이스 폴더*: `validation/vlm_uvlm` · *slug*: `vlm_uvlm/aero_steady`

aero 경로의 steady mode. 보조익 5° 와 받음각 3° 하중 경우, 받음각 sweep 으로 CL-α, 항력극선, Cm-α.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_plate_aileron_steady.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/vlm_uvlm/input/config_plate_aileron_steady.txt - 모델 `aero` / 모드 `steady`

![Studio 시작 화면](vlm_uvlm/aero_steady/01_start.png)

**2. 1. Job: aero / steady**

Job 단계에서 무엇을 계산할지(task 카드 **aero**)를 고르고, 어떻게 계산할지(method)를 `aero / steady`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: aero / steady](vlm_uvlm/aero_steady/02_job.png)

**3. 2. Structure: 이 해석은 구조 모델이 필요 없음**

이 job은 공력만 계산하므로 구조를 정하지 않는다 (설정 파일에도 `structure` 키가 없다).

![2. Structure: 이 해석은 구조 모델이 필요 없음](vlm_uvlm/aero_steady/03_structure.png)

**4. 3. Aero geometry: surface1 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface1 추가](vlm_uvlm/aero_steady/04_surface1_added.png)

**5. 3. Aero geometry: surface1 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `wing, 0.0, 0.0, 0.0, 0.50, 0.35, 1.00, 0.0, 0.30, 10, 14`.

![3. Aero geometry: surface1 좌표와 패널 수 입력](vlm_uvlm/aero_steady/05_surface1_typed.png)

**6. 4. VLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. VLM panels](vlm_uvlm/aero_steady/06_dlm.png)

**7. 5. Load case: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![5. Load case: 해석 조건과 옵션](vlm_uvlm/aero_steady/07_analysis.png)

**8. 6. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다. (폼 컨트롤이 없는 키는 직접 추가: control1)

![6. Run: 생성된 config](vlm_uvlm/aero_steady/08_config.png)

**9. 6. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 10 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
length_scale not given; default 1.0 is used.
	length_scale	
notice	CFG-DEFAULT-001	
material not given; default 'aluminum' is used.
	material	
notice	CFG-DEFAULT-001	
thickness not given; default 0.002 is used.
	thickness	
notice	CFG-DEFAULT-001	
plate_nchord not given; default 8 is used.
	plate_nchord	
notice	CFG-DEFAULT-001	
pl
```

![6. Run: 실행 전 점검 (Validate)](vlm_uvlm/aero_steady/09_diag.png)

**10. 6. Run: 실행 결과**

실행이 끝났다: `vlm_uvlm_aero_steady: done (2.3s)`. 로그는 Run log 탭에서 볼 수 있다.

![6. Run: 실행 결과](vlm_uvlm/aero_steady/10_run_done.png)

**11. 7. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, ΔCp, Curves, Figures, Files.

![7. Results: 결과 첫 화면](vlm_uvlm/aero_steady/11_results.png)

**12. 7. Results: ΔCp**

`ΔCp` 결과 화면.

![7. Results: ΔCp](vlm_uvlm/aero_steady/12_view_cp.png)

**13. 7. Results: Curves**

`Curves` 결과 화면.

![7. Results: Curves](vlm_uvlm/aero_steady/13_view_curves.png)

**14. 7. Results: Figures**

`Figures` 결과 화면.

![7. Results: Figures](vlm_uvlm/aero_steady/14_view_figures.png)

**요약**

**기준값**: 자기일관성 (VLM 자체 검증은 REPORT 6.1 타원 날개).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Swept wing with aileron - steady VLM load case
% written 2026-11-30 07:27:19  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Swept wing with aileron - steady VLM load case
model         aero
mode          steady
status        ok
error         none
elapsed_s     1.46
created       2026-11-30 07:27:19
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\vlm_uvlm_aero_steady\config_vlm_uvlm_aero_steady.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_vlm_uvlm_aero_steady

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.n_boxes                            140
summary.aero_method                        vlm
summary.mach                               0.3
summary.s_ref                              0.4
summary.c_ref                              0.4
summary.x_ref                              0.25
summary.span                               2.0
summary.aspect_ratio                       5.0
summary.symmetry                           symmetric
summary.airfoil                            naca2412
summary.controls                           [aileron]
summary.derivatives.CL_alpha_per_deg       0.07316819
summary.derivatives.CL_alpha_per_rad       4.192228
summary.derivatives.Cm_alpha_per_deg       -0.0009542308
summary.derivatives.x_ac                   0.2552166
summary.derivatives.CL0_camber             0.1600485
summary.derivatives.Cm0_camber             -0.05601615
summary.derivatives.alpha_zero_lift_deg    -2.187406
summary.derivatives.CL_aileron_per_deg     0.01151443
summary.derivatives.Cm_aileron_per_deg     -0.004977429
summary.load_case.alpha_deg                3.0
```

<a id="vlm_uvlm-gust_1cos"></a>
### UVLM 1-cos 거스트: Küssner 함수

*케이스 폴더*: `validation/vlm_uvlm` · *slug*: `vlm_uvlm/gust_1cos`

1-cos 거스트에 대한 UVLM 응답.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_gust_1cos.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/vlm_uvlm/input/config_gust_1cos.txt - 모델 `uvlm` / 모드 `gust`

![Studio 시작 화면](vlm_uvlm/gust_1cos/01_start.png)

**2. 1. Job: uvlm / gust**

Job 단계에서 무엇을 계산할지(task 카드 **gust**)를 고르고, 어떻게 계산할지(method)를 `uvlm / gust`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: uvlm / gust](vlm_uvlm/gust_1cos/02_job.png)

**3. 2. Structure: 이 해석은 구조 모델이 필요 없음**

이 job은 공력만 계산하므로 구조를 정하지 않는다 (설정 파일에도 `structure` 키가 없다).

![2. Structure: 이 해석은 구조 모델이 필요 없음](vlm_uvlm/gust_1cos/03_structure.png)

**4. 3. Aero geometry: surface1 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface1 추가](vlm_uvlm/gust_1cos/04_surface1_added.png)

**5. 3. Aero geometry: surface1 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `wing, 0.0, 0.0, 0.0, 1.0, 0.0, 4.0, 0.0, 1.0, 6, 16`.

![3. Aero geometry: surface1 좌표와 패널 수 입력](vlm_uvlm/gust_1cos/05_surface1_typed.png)

**6. 4. UVLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. UVLM panels](vlm_uvlm/gust_1cos/06_dlm.png)

**7. 5. Gust conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![5. Gust conditions: 해석 조건과 옵션](vlm_uvlm/gust_1cos/07_analysis.png)

**8. 6. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![6. Run: 생성된 config](vlm_uvlm/gust_1cos/08_config.png)

**9. 6. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 28 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
structure not given; default 'goland' is used.
	structure	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
mach not given; default 0.0 is used.
	mach	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
```

![6. Run: 실행 전 점검 (Validate)](vlm_uvlm/gust_1cos/09_diag.png)

**10. 6. Run: 실행 결과**

실행이 끝났다: `vlm_uvlm_gust_1cos: done (65.5s)`. 로그는 Run log 탭에서 볼 수 있다.

![6. Run: 실행 결과](vlm_uvlm/gust_1cos/10_run_done.png)

**11. 7. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Time, Curves, Figures, Files.

![7. Results: 결과 첫 화면](vlm_uvlm/gust_1cos/11_results.png)

**12. 7. Results: Time**

`Time` 결과 화면.

![7. Results: Time](vlm_uvlm/gust_1cos/12_view_time.png)

**13. 7. Results: Curves**

`Curves` 결과 화면.

![7. Results: Curves](vlm_uvlm/gust_1cos/13_view_curves.png)

**14. 7. Results: Figures**

`Figures` 결과 화면.

![7. Results: Figures](vlm_uvlm/gust_1cos/14_view_figures.png)

**요약**

**기준값**: Küssner 함수 (REPORT 6.6).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Rectangular wing A = 8 - 1-cos gust H = 5 c
% written 2026-11-30 07:02:02  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Rectangular wing A = 8 - 1-cos gust H = 5 c
model         uvlm
mode          gust
status        ok
error         none
elapsed_s     64.73
created       2026-11-30 07:02:02
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\vlm_uvlm_gust_1cos\config_vlm_uvlm_gust_1cos.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_vlm_uvlm_gust_1cos

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.n_boxes        96
summary.s_ref          4.0
summary.c_ref          1.0
summary.x_ref          0.25
summary.n_panels       96
summary.velocity       20.0
summary.density        1.225
summary.dt             0.008333333
summary.nsteps         120
summary.CL_final       0.1636372
summary.CD_final       0.001041282
summary.Cm_final       0.001231601
summary.dCL_gust_peak  0.2057161
summary.t_peak         0.2833333
summary.dL_gust_peak   201.6017
summary.dMy_gust_peak  -0.9531843
summary.CL_at_peak     0.3636742

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------
```

<a id="vlm_uvlm-impulsive"></a>
### UVLM 충격 시동: Wagner 함수

*케이스 폴더*: `validation/vlm_uvlm` · *slug*: `vlm_uvlm/impulsive`

충격 시동 후 양력 CL(t)의 Wagner형 상승.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_rect_wing_impulsive.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/vlm_uvlm/input/config_rect_wing_impulsive.txt - 모델 `uvlm` / 모드 `impulsive`

![Studio 시작 화면](vlm_uvlm/impulsive/01_start.png)

**2. 1. Job: uvlm / impulsive**

Job 단계에서 무엇을 계산할지(task 카드 **unsteady**)를 고르고, 어떻게 계산할지(method)를 `uvlm / impulsive`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: uvlm / impulsive](vlm_uvlm/impulsive/02_job.png)

**3. 2. Structure: 이 해석은 구조 모델이 필요 없음**

이 job은 공력만 계산하므로 구조를 정하지 않는다 (설정 파일에도 `structure` 키가 없다).

![2. Structure: 이 해석은 구조 모델이 필요 없음](vlm_uvlm/impulsive/03_structure.png)

**4. 3. Aero geometry: surface1 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface1 추가](vlm_uvlm/impulsive/04_surface1_added.png)

**5. 3. Aero geometry: surface1 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `wing, 0.0, 0.0, 0.0, 1.0, 0.0, 4.0, 0.0, 1.0, 6, 16`.

![3. Aero geometry: surface1 좌표와 패널 수 입력](vlm_uvlm/impulsive/05_surface1_typed.png)

**6. 4. UVLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. UVLM panels](vlm_uvlm/impulsive/06_dlm.png)

**7. 5. Motion and conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![5. Motion and conditions: 해석 조건과 옵션](vlm_uvlm/impulsive/07_analysis.png)

**8. 6. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![6. Run: 생성된 config](vlm_uvlm/impulsive/08_config.png)

**9. 6. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 29 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
structure not given; default 'goland' is used.
	structure	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
mach not given; default 0.0 is used.
	mach	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
```

![6. Run: 실행 전 점검 (Validate)](vlm_uvlm/impulsive/09_diag.png)

**10. 6. Run: 실행 결과**

실행이 끝났다: `vlm_uvlm_impulsive: done (33.7s)`. 로그는 Run log 탭에서 볼 수 있다.

![6. Run: 실행 결과](vlm_uvlm/impulsive/10_run_done.png)

**11. 7. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Time, Curves, Figures, Files.

![7. Results: 결과 첫 화면](vlm_uvlm/impulsive/11_results.png)

**12. 7. Results: Time**

`Time` 결과 화면.

![7. Results: Time](vlm_uvlm/impulsive/12_view_time.png)

**13. 7. Results: Curves**

`Curves` 결과 화면.

![7. Results: Curves](vlm_uvlm/impulsive/13_view_curves.png)

**14. 7. Results: Figures**

`Figures` 결과 화면.

![7. Results: Figures](vlm_uvlm/impulsive/14_view_figures.png)

**요약**

**기준값**: Wagner 함수 해석해 (REPORT 6.3).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Rectangular wing A = 8 - impulsive start at alpha 5 deg
% written 2026-11-30 06:59:18  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Rectangular wing A = 8 - impulsive start at alpha 5 deg
model         uvlm
mode          impulsive
status        ok
error         none
elapsed_s     32.95
created       2026-11-30 06:59:18
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\vlm_uvlm_impulsive\config_vlm_uvlm_impulsive.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_vlm_uvlm_impulsive

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.n_boxes               96
summary.s_ref                 4.0
summary.c_ref                 1.0
summary.x_ref                 0.25
summary.n_panels              96
summary.velocity              10.0
summary.density               1.225
summary.dt                    0.01666667
summary.nsteps                120
summary.CL_final              0.406274
summary.CD_final              0.006642348
summary.Cm_final              0.00292336
summary.CL_steady_vlm         0.4077126
summary.CDi_steady_vlm        0.006842363
summary.CL_final_over_steady  0.9964714

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
```

<a id="vlm_uvlm-plunge_thrust"></a>
### UVLM 조화 플런지: 추력

*케이스 폴더*: `validation/vlm_uvlm` · *slug*: `vlm_uvlm/plunge_thrust`

조화 플런지에서 CL, CD(추력) 이력과 1차 조화.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_plunge_thrust.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/vlm_uvlm/input/config_plunge_thrust.txt - 모델 `uvlm` / 모드 `harmonic`

![Studio 시작 화면](vlm_uvlm/plunge_thrust/01_start.png)

**2. 1. Job: uvlm / harmonic**

Job 단계에서 무엇을 계산할지(task 카드 **unsteady**)를 고르고, 어떻게 계산할지(method)를 `uvlm / harmonic`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: uvlm / harmonic](vlm_uvlm/plunge_thrust/02_job.png)

**3. 2. Structure: 이 해석은 구조 모델이 필요 없음**

이 job은 공력만 계산하므로 구조를 정하지 않는다 (설정 파일에도 `structure` 키가 없다).

![2. Structure: 이 해석은 구조 모델이 필요 없음](vlm_uvlm/plunge_thrust/03_structure.png)

**4. 3. Aero geometry: surface1 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface1 추가](vlm_uvlm/plunge_thrust/04_surface1_added.png)

**5. 3. Aero geometry: surface1 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `wing, 0.0, 0.0, 0.0, 1.0, 0.0, 500.0, 0.0, 1.0, 12, 1`.

![3. Aero geometry: surface1 좌표와 패널 수 입력](vlm_uvlm/plunge_thrust/05_surface1_typed.png)

**6. 4. UVLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. UVLM panels](vlm_uvlm/plunge_thrust/06_dlm.png)

**7. 5. Motion and conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![5. Motion and conditions: 해석 조건과 옵션](vlm_uvlm/plunge_thrust/07_analysis.png)

**8. 6. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![6. Run: 생성된 config](vlm_uvlm/plunge_thrust/08_config.png)

**9. 6. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 28 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
structure not given; default 'goland' is used.
	structure	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
mach not given; default 0.0 is used.
	mach	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
```

![6. Run: 실행 전 점검 (Validate)](vlm_uvlm/plunge_thrust/09_diag.png)

**10. 6. Run: 실행 결과**

실행이 끝났다: `vlm_uvlm_plunge_thrust: done (3.7s)`. 로그는 Run log 탭에서 볼 수 있다.

![6. Run: 실행 결과](vlm_uvlm/plunge_thrust/10_run_done.png)

**11. 7. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Time, Curves, Figures, Files.

![7. Results: 결과 첫 화면](vlm_uvlm/plunge_thrust/11_results.png)

**12. 7. Results: Time**

`Time` 결과 화면.

![7. Results: Time](vlm_uvlm/plunge_thrust/12_view_time.png)

**13. 7. Results: Curves**

`Curves` 결과 화면.

![7. Results: Curves](vlm_uvlm/plunge_thrust/13_view_curves.png)

**14. 7. Results: Figures**

`Figures` 결과 화면.

![7. Results: Figures](vlm_uvlm/plunge_thrust/14_view_figures.png)

**요약**

**기준값**: Garrick 추력 (REPORT 6.5).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Plunging wing k = 0.5 - lift and thrust
% written 2026-11-30 07:00:10  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Plunging wing k = 0.5 - lift and thrust
model         uvlm
mode          harmonic
status        ok
error         none
elapsed_s     3.05
created       2026-11-30 07:00:10
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\vlm_uvlm_plunge_thrust\config_vlm_uvlm_plunge_thrust.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_vlm_uvlm_plunge_thrust

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.n_boxes                    12
summary.s_ref                      500.0
summary.c_ref                      1.0
summary.x_ref                      0.25
summary.n_panels                   12
summary.velocity                   1.0
summary.density                    1.0
summary.dt                         0.08333333
summary.nsteps                     302
summary.CL_final                   -0.09768772
summary.CD_final                   -0.001422628
summary.Cm_final                   0.001853091
summary.CL_mean                    2.930778e-05
summary.CL_1st_harmonic_amplitude  0.09985963
summary.CL_1st_harmonic_phase_deg  -170.0155
summary.CD_mean_last_cycle         -0.0007449958
summary.CT_mean_last_cycle         0.0007449958
summary.Cm_1st_harmonic_amplitude  0.01176208

% --------------------------------------------------------------------------
% artifacts: files written by the run
```

<a id="vlm_uvlm-steady"></a>
### VLM 정상 해석: 직사각형 날개 A=8

*케이스 폴더*: `validation/vlm_uvlm` · *slug*: `vlm_uvlm/steady`

직사각형 날개(스팬 8, 코드 1)의 정상 VLM 양력 기울기. 구조는 필요 없다.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_rect_wing_steady.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/vlm_uvlm/input/config_rect_wing_steady.txt - 모델 `uvlm` / 모드 `steady`

![Studio 시작 화면](vlm_uvlm/steady/01_start.png)

**2. 1. Job: uvlm / steady**

Job 단계에서 무엇을 계산할지(task 카드 **aero**)를 고르고, 어떻게 계산할지(method)를 `uvlm / steady`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: uvlm / steady](vlm_uvlm/steady/02_job.png)

**3. 2. Structure: 이 해석은 구조 모델이 필요 없음**

이 job은 공력만 계산하므로 구조를 정하지 않는다 (설정 파일에도 `structure` 키가 없다).

![2. Structure: 이 해석은 구조 모델이 필요 없음](vlm_uvlm/steady/03_structure.png)

**4. 3. Aero geometry: surface1 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface1 추가](vlm_uvlm/steady/04_surface1_added.png)

**5. 3. Aero geometry: surface1 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `wing, 0.0, 0.0, 0.0, 1.0, 0.0, 4.0, 0.0, 1.0, 8, 24`.

![3. Aero geometry: surface1 좌표와 패널 수 입력](vlm_uvlm/steady/05_surface1_typed.png)

**6. 4. UVLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. UVLM panels](vlm_uvlm/steady/06_dlm.png)

**7. 5. Load case: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![5. Load case: 해석 조건과 옵션](vlm_uvlm/steady/07_analysis.png)

**8. 6. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![6. Run: 생성된 config](vlm_uvlm/steady/08_config.png)

**9. 6. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 28 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
structure not given; default 'goland' is used.
	structure	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	
```

![6. Run: 실행 전 점검 (Validate)](vlm_uvlm/steady/09_diag.png)

**10. 6. Run: 실행 결과**

실행이 끝났다: `vlm_uvlm_steady: done (1.8s)`. 로그는 Run log 탭에서 볼 수 있다.

![6. Run: 실행 결과](vlm_uvlm/steady/10_run_done.png)

**11. 7. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Curves, Figures, Files.

![7. Results: 결과 첫 화면](vlm_uvlm/steady/11_results.png)

**12. 7. Results: Curves**

`Curves` 결과 화면.

![7. Results: Curves](vlm_uvlm/steady/12_view_curves.png)

**13. 7. Results: Figures**

`Figures` 결과 화면.

![7. Results: Figures](vlm_uvlm/steady/13_view_figures.png)

**14. 7. Results: Files**

`Files` 결과 화면.

![7. Results: Files](vlm_uvlm/steady/14_view_files.png)

**요약**

**기준값**: Helmbold 양력 기울기 해석식 (REPORT 6.2).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Rectangular wing A = 8 - steady VLM
% written 2026-11-30 06:57:58  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Rectangular wing A = 8 - steady VLM
model         uvlm
mode          steady
status        ok
error         none
elapsed_s     0.94
created       2026-11-30 06:57:58
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\vlm_uvlm_steady\config_vlm_uvlm_steady.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_vlm_uvlm_steady

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.n_boxes           192
summary.s_ref             4.0
summary.c_ref             1.0
summary.x_ref             0.25
summary.n_panels          192
summary.CL_alpha_per_rad  4.644302
summary.CL_alpha_per_deg  0.08105836
summary.span_efficiency   0.9646946
summary.aspect_ratio      8.0
summary.x_ac              0.2423078
summary.CL_max_alpha      0.8105836
summary.CDi_max_alpha     0.02709979

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                             file        kind                              title
              config_resolved.txt      config                  "Resolved config"
                    aero_mesh.txt   aero_mesh                "Aerodynamic boxes"
```

<a id="vlm_uvlm-trim_control"></a>
### 조종면 효율과 역효 (trim control): 판 날개 보조익

*케이스 폴더*: `validation/vlm_uvlm` · *slug*: `vlm_uvlm/trim_control`

trim 경로의 control mode. 판 FE 날개의 보조익 양력 효율을 속도에 따라 구하고 역효 속도를 찾는다.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_plate_aileron_control.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/vlm_uvlm/input/config_plate_aileron_control.txt - 모델 `trim` / 모드 `control`

![Studio 시작 화면](vlm_uvlm/trim_control/01_start.png)

**2. 1. Job: trim / control**

Job 단계에서 무엇을 계산할지(task 카드 **trim**)를 고르고, 어떻게 계산할지(method)를 `trim / control`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: trim / control](vlm_uvlm/trim_control/02_job.png)

**3. 2. Structure: Draw plate 선택**

**Draw plate**를 누르면 매개변수 평판(parametric plate)이 기본값으로 나타난다. 판은 MITC4 쉘 FE로 모달 해석된다.

![2. Structure: Draw plate 선택](vlm_uvlm/trim_control/03_plate0.png)

**4. 2. Structure: 평판 윤곽을 캔버스에 그린다**

Draw plate 도구로 루트 앞전에서 팁 뒷전 방향으로 끌어 대략적인 형상을 그린다. 정확한 값은 바로 다음에 숫자로 입력한다.

![2. Structure: 평판 윤곽을 캔버스에 그린다](vlm_uvlm/trim_control/04_plate_draw.png)

**5. 2. Structure: 정확한 치수 입력**

오른쪽 Inspector에 루트 앞전 0.0, 0.0, 0.0, 루트 코드 0.50 m, 팁 앞전 0.35, 1.00, 0.0, 팁 코드 0.30 m를 입력한다.

![2. Structure: 정확한 치수 입력](vlm_uvlm/trim_control/05_plate_fields.png)

**6. 2. Structure: 두께, 재료, 모드 수**

판 두께, 재료, 계산할 모드 수를 입력한다. 이 값들이 `thickness`, `material`, `nmodes` 키가 된다.

![2. Structure: 두께, 재료, 모드 수](vlm_uvlm/trim_control/06_plate_props.png)

**7. 3. Aero geometry: surface1 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface1 추가](vlm_uvlm/trim_control/07_surface1_added.png)

**8. 3. Aero geometry: surface1 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `wing, 0.0, 0.0, 0.0, 0.50, 0.35, 1.00, 0.0, 0.30, 10, 14`.

![3. Aero geometry: surface1 좌표와 패널 수 입력](vlm_uvlm/trim_control/08_surface1_typed.png)

**9. 4. VLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. VLM panels](vlm_uvlm/trim_control/09_dlm.png)

**10. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](vlm_uvlm/trim_control/10_spline.png)

**11. 6. Trim conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Trim conditions: 해석 조건과 옵션](vlm_uvlm/trim_control/11_analysis.png)

**12. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다. (폼 컨트롤이 없는 키는 직접 추가: control1, control)

![7. Run: 생성된 config](vlm_uvlm/trim_control/12_config.png)

**13. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 17 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	spline	
notice	CFG-DEFAULT-001	
aero_method not given; default 'auto' is used.
	aer
```

![7. Run: 실행 전 점검 (Validate)](vlm_uvlm/trim_control/13_diag.png)

**14. 7. Run: 실행 결과**

실행이 끝났다: `vlm_uvlm_trim_control: done (2.6s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](vlm_uvlm/trim_control/14_run_done.png)

**15. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, ΔCp, Curves, Figures, Files.

![8. Results: 결과 첫 화면](vlm_uvlm/trim_control/15_results.png)

**16. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](vlm_uvlm/trim_control/16_view_modes_3d.png)

**17. 8. Results: ΔCp**

`ΔCp` 결과 화면.

![8. Results: ΔCp](vlm_uvlm/trim_control/17_view_cp.png)

**18. 8. Results: Curves**

`Curves` 결과 화면.

![8. Results: Curves](vlm_uvlm/trim_control/18_view_curves.png)

**요약**

**기준값**: 자기일관성 (실험·타 해석 기준 없음).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Plate wing - aileron effectiveness and reversal
% written 2026-11-30 07:28:51  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Plate wing - aileron effectiveness and reversal
model         trim
mode          control
status        ok
error         none
elapsed_s     1.78
created       2026-11-30 07:28:51
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\vlm_uvlm_trim_control\config_vlm_uvlm_trim_control.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_vlm_uvlm_trim_control

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz           2.84282, 15.247, 17.5961, 42.0528, 49.9701, 80.348
summary.n_boxes                  140
summary.control                  aileron
summary.effectiveness_output     lift
summary.density                  1.225
summary.q_reversal               1640.359
summary.V_reversal               51.75072
summary.q_divergence             none
summary.V_divergence             none
summary.response.velocity        30.0
summary.response.q               551.25
summary.response.deflection_deg  5.0
summary.response.effectiveness   0.6506809
summary.response.lift_N          8.032479
summary.response.lift_rigid_N    12.34473
summary.response.lift_flexible   8.032479
summary.response.lift_rigid      12.34473
summary.response_state."mode 1"  0.01899647
summary.response_state."mode 2"  -0.0002323118
summary.response_state."mode 3"  0.000279772
summary.response_state."mode 4"  1.128861e-05
```

## 프리플레이 LCO / ASE (전형 단면)

<a id="typical_section-afs"></a>
### 능동 플러터 억제: 전형 단면 (ASE)

*케이스 폴더*: `validation/typical_section` · *slug*: `typical_section/afs`

액추에이터와 센서, 정적 출력 되먹임 이득으로 플러터를 억제한다.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_section_afs.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/typical_section/input/config_section_afs.txt - 모델 `ase` / 모드 `flutter_suppression`

![Studio 시작 화면](typical_section/afs/01_start.png)

**2. 1. Job: ase / flutter_suppression**

Job 단계에서 무엇을 계산할지(task 카드 **ase**)를 고르고, 어떻게 계산할지(method)를 `ase / flutter_suppression`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: ase / flutter_suppression](typical_section/afs/02_job.png)

**3. 2. Plant: 내장 plant `section`**

freeplay / ASE job은 모달 모델 대신 내장 plant를 쓴다. Plant 선택기에서 고르면 공력 형상 / DLM / 보간 단계는 자동으로 건너뛴다.

![2. Plant: 내장 plant `section`](typical_section/afs/03_structure.png)

**4. 3. Control loop: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![3. Control loop: 해석 조건과 옵션](typical_section/afs/04_analysis.png)

**5. 4. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![4. Run: 생성된 config](typical_section/afs/05_config.png)

**6. 4. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 6 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
nmodes not given; default 4 is used.
	nmodes	
notice	CFG-DEFAULT-001	
damping not given; default 0.02 is used.
	damping	
notice	CFG-DEFAULT-001	
animation not given; default True is used.
	animation	
notice	CFG-DEFAULT-001	
output_dir not given; using output\config_studio_check.
	output_dir
```

![4. Run: 실행 전 점검 (Validate)](typical_section/afs/06_diag.png)

**7. 4. Run: 실행 결과**

실행이 끝났다: `typical_section_afs: done (15.6s)`. 로그는 Run log 탭에서 볼 수 있다.

![4. Run: 실행 결과](typical_section/afs/07_run_done.png)

**8. 5. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Flutter, Figures, Files.

![5. Results: 결과 첫 화면](typical_section/afs/08_results.png)

**9. 5. Results: Flutter**

`Flutter` 결과 화면.

![5. Results: Flutter](typical_section/afs/09_view_flutter.png)

**10. 5. Results: Figures**

`Figures` 결과 화면.

![5. Results: Figures](typical_section/afs/10_view_figures.png)

**11. 5. Results: Files**

`Files` 결과 화면.

![5. Results: Files](typical_section/afs/11_view_files.png)

**요약**

**기준값**: 자기일관성 (개루프 대 폐루프).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Typical section - active flutter suppression
% written 2026-11-28 23:29:52  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Typical section - active flutter suppression
model         ase
mode          flutter_suppression
status        ok
error         none
elapsed_s     14.82
created       2026-11-28 23:29:52
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\typical_section_afs\config_typical_section_afs.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_typical_section_afs

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.defaults.velocity                    12.0
summary.plant                                Vasconcellos/Conner typical section
summary.rho                                  1.0844
summary.sensors                              pitch, pitch_rate, plunge, plunge_rate
summary.feedback_gains                       1.6, 0.16, -18.0, -2.3
summary.actuator_hz                          15.0
summary.flutter_open.kind                    flutter
summary.flutter_open.velocity                9.245004
summary.flutter_open.freq_hz                 3.362863
summary.flutter_open.mode                    2
summary.flutter_closed                       none
summary.V_f_open                             9.243964
summary.V_f_closed                           17.40188
summary.increase                             0.8825127
summary.flutter_mode_open.V                  9.243964
summary.flutter_mode_open.freq_hz            3.362368
summary.flutter_mode_open.kind               flutter
summary.flutter_mode_open.h/b.amp            0.3515754
summary.flutter_mode_open.h/b.phase_deg      -35.2
summary.flutter_mode_open.alpha.amp          1.0
summary.flutter_mode_open.alpha.phase_deg    -0.0
```

<a id="typical_section-freeplay_bifurcation"></a>
### 프리플레이 분기도 (bifurcation): 전형 단면

*케이스 폴더*: `validation/typical_section` · *slug*: `typical_section/freeplay_bifurcation`

freeplay 경로의 bifurcation mode. 속도를 올리며 / 내리며 시간 적분을 이어 가 LCO 진폭과 이력(hysteresis)을 본다.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_section_bifurcation.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/typical_section/input/config_section_bifurcation.txt - 모델 `freeplay` / 모드 `bifurcation`

![Studio 시작 화면](typical_section/freeplay_bifurcation/01_start.png)

**2. 1. Job: freeplay / bifurcation**

Job 단계에서 무엇을 계산할지(task 카드 **flutter**)를 고르고, 어떻게 계산할지(method)를 `freeplay / bifurcation`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: freeplay / bifurcation](typical_section/freeplay_bifurcation/02_job.png)

**3. 2. Plant: 내장 plant `section`**

freeplay / ASE job은 모달 모델 대신 내장 plant를 쓴다. Plant 선택기에서 고르면 공력 형상 / DLM / 보간 단계는 자동으로 건너뛴다.

![2. Plant: 내장 plant `section`](typical_section/freeplay_bifurcation/03_structure.png)

**4. 3. Flight conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![3. Flight conditions: 해석 조건과 옵션](typical_section/freeplay_bifurcation/04_analysis.png)

**5. 4. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![4. Run: 생성된 config](typical_section/freeplay_bifurcation/05_config.png)

**6. 4. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 7 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
nmodes not given; default 4 is used.
	nmodes	
notice	CFG-DEFAULT-001	
nonlinearity not given; default 'freeplay' is used.
	nonlinearity	
notice	CFG-DEFAULT-001	
damping not given; default 0.01 is used.
	damping	
notice	CFG-DEFAULT-001	
animation not given; default True is used.
	animation	
notice	CFG-DEFAULT-001	
output_dir not gi
```

![4. Run: 실행 전 점검 (Validate)](typical_section/freeplay_bifurcation/06_diag.png)

**7. 4. Run: 실행 결과**

실행이 끝났다: `typical_section_freeplay_bifurcation: done (8.2s)`. 로그는 Run log 탭에서 볼 수 있다.

![4. Run: 실행 결과](typical_section/freeplay_bifurcation/07_run_done.png)

**8. 5. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Curves, Figures, Files.

![5. Results: 결과 첫 화면](typical_section/freeplay_bifurcation/08_results.png)

**9. 5. Results: Curves**

`Curves` 결과 화면.

![5. Results: Curves](typical_section/freeplay_bifurcation/09_view_curves.png)

**10. 5. Results: Figures**

`Figures` 결과 화면.

![5. Results: Figures](typical_section/freeplay_bifurcation/10_view_figures.png)

**11. 5. Results: Files**

`Files` 결과 화면.

![5. Results: Files](typical_section/freeplay_bifurcation/11_view_files.png)

**요약**

**기준값**: Vasconcellos 2016 실험 (REPORT 7, 서술함수와 시간 적분으로 비교).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Typical section - freeplay bifurcation sweep
% written 2026-11-30 07:29:36  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Typical section - freeplay bifurcation sweep
model         freeplay
mode          bifurcation
status        ok
error         none
elapsed_s     7.42
created       2026-11-30 07:29:36
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\typical_section_freeplay_bifurcation\config_typical_section_freeplay_bifurcation.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_typical_section_freeplay_bifurcation

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.defaults.dt               0.005
summary.plant                     Vasconcellos/Conner typical section
summary.rho                       1.0844
summary.nonlinearity              "Freeplay(K=0.508195, delta0=0.0174533, offset=0)"
summary.delta0_deg                1.0
summary.K_h                       0.50819545940625
summary.bifurcation.first_lco_up  4.0
summary.bifurcation.kinds_up      lco, lco, lco, lco, lco, lco, lco, lco, lco, lco, lco, growing, growing
summary.bifurcation.kinds_down    lco, lco, lco, lco, lco, lco, lco, lco, lco, lco, lco, growing, growing

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                            file    kind                                                     title
             config_resolved.txt  config                                         "Resolved config"
          curves_bifurcation.txt  curves  "Bifurcation diagram (time marching, continuation in V)"
  figures/curves_bifurcation.png  figure  "Bifurcation diagram (time marching, continuation in V)"
end
```

<a id="typical_section-freeplay_df"></a>
### 프리플레이 LCO 서술함수: 전형 단면

*케이스 폴더*: `validation/typical_section` · *slug*: `typical_section/freeplay_df`

Vasconcellos 2016 풍동 단면의 조종면 프리플레이 LCO. 내장 plant `section`.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_section_df.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/typical_section/input/config_section_df.txt - 모델 `freeplay` / 모드 `describing_function`

![Studio 시작 화면](typical_section/freeplay_df/01_start.png)

**2. 1. Job: freeplay / describing_function**

Job 단계에서 무엇을 계산할지(task 카드 **flutter**)를 고르고, 어떻게 계산할지(method)를 `freeplay / describing_function`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: freeplay / describing_function](typical_section/freeplay_df/02_job.png)

**3. 2. Plant: 내장 plant `section`**

freeplay / ASE job은 모달 모델 대신 내장 plant를 쓴다. Plant 선택기에서 고르면 공력 형상 / DLM / 보간 단계는 자동으로 건너뛴다.

![2. Plant: 내장 plant `section`](typical_section/freeplay_df/03_structure.png)

**4. 3. Flight conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![3. Flight conditions: 해석 조건과 옵션](typical_section/freeplay_df/04_analysis.png)

**5. 4. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![4. Run: 생성된 config](typical_section/freeplay_df/05_config.png)

**6. 4. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 6 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
nmodes not given; default 4 is used.
	nmodes	
notice	CFG-DEFAULT-001	
damping not given; default 0.01 is used.
	damping	
notice	CFG-DEFAULT-001	
animation not given; default True is used.
	animation	
notice	CFG-DEFAULT-001	
output_dir not given; using output\config_studio_check.
	output_dir
```

![4. Run: 실행 전 점검 (Validate)](typical_section/freeplay_df/06_diag.png)

**7. 4. Run: 실행 결과**

실행이 끝났다: `typical_section_freeplay_df: done (10.8s)`. 로그는 Run log 탭에서 볼 수 있다.

![4. Run: 실행 결과](typical_section/freeplay_df/07_run_done.png)

**8. 5. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Time, Curves, Figures, Files.

![5. Results: 결과 첫 화면](typical_section/freeplay_df/08_results.png)

**9. 5. Results: Time**

`Time` 결과 화면.

![5. Results: Time](typical_section/freeplay_df/09_view_time.png)

**10. 5. Results: Curves**

`Curves` 결과 화면.

![5. Results: Curves](typical_section/freeplay_df/10_view_curves.png)

**11. 5. Results: Figures**

`Figures` 결과 화면.

![5. Results: Figures](typical_section/freeplay_df/11_view_figures.png)

**12. 5. Results: Files**

`Files` 결과 화면.

![5. Results: Files](typical_section/freeplay_df/12_view_files.png)

**요약**

**기준값**: Vasconcellos 2016 V_f 9.2 m/s, LCO 소멸 U/U_f 0.88 (실험 0.90) (REPORT 7).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Typical section - freeplay LCO (DF + time marching)
% written 2026-11-28 23:28:11  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Typical section - freeplay LCO (DF + time marching)
model         freeplay
mode          describing_function
status        ok
error         none
elapsed_s     10.01
created       2026-11-28 23:28:11
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\typical_section_freeplay_df\config_typical_section_freeplay_df.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_typical_section_freeplay_df

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.plant         Vasconcellos/Conner typical section
summary.rho           1.0844
summary.nonlinearity  "Freeplay(K=0.508195, delta0=0.0174533, offset=0)"
summary.delta0_deg    1.0
summary.K_h           0.50819545940625
summary.V_f_linear    9.232202
summary.V_f0          3.051868
summary.V_fold        1.875

table summary.time_marching records
  V  A_tm_deg  A1_tm_deg  kind   f_tm_hz  A_df_deg   f_df_hz   t_s
  4  1.198875   1.055076   lco  2.449188  1.155665  2.460903  0.51
  6  1.209125    1.06473   lco  2.537858  1.165721  2.549771  0.53
  8  1.287799   1.106861   lco  2.692144  1.241889  2.717142  0.64
end

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
```

<a id="typical_section-freeplay_time"></a>
### 프리플레이 시간 적분: 전형 단면

*케이스 폴더*: `validation/typical_section` · *slug*: `typical_section/freeplay_time`

고정 속도에서 시간이력과 위상 평면.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_section_time.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/typical_section/input/config_section_time.txt - 모델 `freeplay` / 모드 `time`

![Studio 시작 화면](typical_section/freeplay_time/01_start.png)

**2. 1. Job: freeplay / time**

Job 단계에서 무엇을 계산할지(task 카드 **flutter**)를 고르고, 어떻게 계산할지(method)를 `freeplay / time`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: freeplay / time](typical_section/freeplay_time/02_job.png)

**3. 2. Plant: 내장 plant `section`**

freeplay / ASE job은 모달 모델 대신 내장 plant를 쓴다. Plant 선택기에서 고르면 공력 형상 / DLM / 보간 단계는 자동으로 건너뛴다.

![2. Plant: 내장 plant `section`](typical_section/freeplay_time/03_structure.png)

**4. 3. Flight conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![3. Flight conditions: 해석 조건과 옵션](typical_section/freeplay_time/04_analysis.png)

**5. 4. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![4. Run: 생성된 config](typical_section/freeplay_time/05_config.png)

**6. 4. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 7 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
nmodes not given; default 4 is used.
	nmodes	
notice	CFG-DEFAULT-001	
nonlinearity not given; default 'freeplay' is used.
	nonlinearity	
notice	CFG-DEFAULT-001	
damping not given; default 0.01 is used.
	damping	
notice	CFG-DEFAULT-001	
animation not given; default True is used.
	animation	
notice	CFG-DEFAULT-001	
output_dir not gi
```

![4. Run: 실행 전 점검 (Validate)](typical_section/freeplay_time/06_diag.png)

**7. 4. Run: 실행 결과**

실행이 끝났다: `typical_section_freeplay_time: done (8.3s)`. 로그는 Run log 탭에서 볼 수 있다.

![4. Run: 실행 결과](typical_section/freeplay_time/07_run_done.png)

**8. 5. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Time, Figures, Files.

![5. Results: 결과 첫 화면](typical_section/freeplay_time/08_results.png)

**9. 5. Results: Time**

`Time` 결과 화면.

![5. Results: Time](typical_section/freeplay_time/09_view_time.png)

**10. 5. Results: Figures**

`Figures` 결과 화면.

![5. Results: Figures](typical_section/freeplay_time/10_view_figures.png)

**11. 5. Results: Files**

`Files` 결과 화면.

![5. Results: Files](typical_section/freeplay_time/11_view_files.png)

**요약**

**기준값**: Vasconcellos 2016 (REPORT 7).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Typical section - freeplay LCO at 6 m/s
% written 2026-11-28 23:29:00  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Typical section - freeplay LCO at 6 m/s
model         freeplay
mode          time
status        ok
error         none
elapsed_s     7.59
created       2026-11-28 23:29:00
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\typical_section_freeplay_time\config_typical_section_freeplay_time.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_typical_section_freeplay_time

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.defaults.velocities   0.5, 11.0, 85
summary.plant                 Vasconcellos/Conner typical section
summary.rho                   1.0844
summary.nonlinearity          "Freeplay(K=0.508195, delta0=0.0174533, offset=0)"
summary.delta0_deg            1.0
summary.K_h                   0.50819545940625
summary.lco.V                 6.0
summary.lco.kind              lco
summary.lco.amplitude_deg     1.209121
summary.lco.amplitude_h1_deg  1.064731
summary.lco.mean_deg          4.924236e-06
summary.lco.freq_hz           2.537859
summary.lco.growth            1.000043
summary.lco.switches          391

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                      file      kind                                                      title
```

<a id="typical_section-margins"></a>
### 루프 이득/위상 여유: 전형 단면 (ASE)

*케이스 폴더*: `validation/typical_section` · *slug*: `typical_section/margins`

루프 Bode/Nyquist와 이득/위상 여유.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_section_margins.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/typical_section/input/config_section_margins.txt - 모델 `ase` / 모드 `margins`

![Studio 시작 화면](typical_section/margins/01_start.png)

**2. 1. Job: ase / margins**

Job 단계에서 무엇을 계산할지(task 카드 **ase**)를 고르고, 어떻게 계산할지(method)를 `ase / margins`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: ase / margins](typical_section/margins/02_job.png)

**3. 2. Plant: 내장 plant `section`**

freeplay / ASE job은 모달 모델 대신 내장 plant를 쓴다. Plant 선택기에서 고르면 공력 형상 / DLM / 보간 단계는 자동으로 건너뛴다.

![2. Plant: 내장 plant `section`](typical_section/margins/03_structure.png)

**4. 3. Control loop: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![3. Control loop: 해석 조건과 옵션](typical_section/margins/04_analysis.png)

**5. 4. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![4. Run: 생성된 config](typical_section/margins/05_config.png)

**6. 4. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 7 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
nmodes not given; default 4 is used.
	nmodes	
notice	CFG-DEFAULT-001	
actuator_damping not given; default 0.7 is used.
	actuator_damping	
notice	CFG-DEFAULT-001	
damping not given; default 0.02 is used.
	damping	
notice	CFG-DEFAULT-001	
animation not given; default True is used.
	animation	
notice	CFG-DEFAULT-001	
output_dir not g
```

![4. Run: 실행 전 점검 (Validate)](typical_section/margins/06_diag.png)

**7. 4. Run: 실행 결과**

실행이 끝났다: `typical_section_margins: done (2.7s)`. 로그는 Run log 탭에서 볼 수 있다.

![4. Run: 실행 결과](typical_section/margins/07_run_done.png)

**8. 5. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Curves, Figures, Files.

![5. Results: 결과 첫 화면](typical_section/margins/08_results.png)

**9. 5. Results: Curves**

`Curves` 결과 화면.

![5. Results: Curves](typical_section/margins/09_view_curves.png)

**10. 5. Results: Figures**

`Figures` 결과 화면.

![5. Results: Figures](typical_section/margins/10_view_figures.png)

**11. 5. Results: Files**

`Files` 결과 화면.

![5. Results: Files](typical_section/margins/11_view_files.png)

**요약**

**기준값**: 자기일관성.

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Typical section - loop margins at 12 m/s
% written 2026-11-28 23:30:31  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Typical section - loop margins at 12 m/s
model         ase
mode          margins
status        ok
error         none
elapsed_s     1.93
created       2026-11-28 23:30:31
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\typical_section_margins\config_typical_section_margins.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_typical_section_margins

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.defaults.actuator_frequency  15.0
summary.plant                        Vasconcellos/Conner typical section
summary.rho                          1.0844
summary.sensors                      pitch, pitch_rate, plunge, plunge_rate
summary.feedback_gains               1.6, 0.16, -18.0, -2.3
summary.actuator_hz                  15.0
summary.margins.V                    12.0
summary.margins.P                    2
summary.margins.N_ccw                2
summary.margins.nyquist_stable       true
summary.margins.closed_loop_stable   true
summary.margins.gm_upper_db          none
summary.margins.gm_lower_db          -3.616315
summary.margins.pm_deg               62.40373
summary.margins.w_pm                 44.81118

table summary.margins_vs_V records
   V  gm_upper_db  gm_lower_db    pm_deg  nyquist_stable
   4          nan          nan  87.15728            true
   6          nan          nan  69.60538            true
   8          nan          nan   18.3115            true
```

## 개루프 플러터 속도: 피치-플런지 풍동 모델 (ASE 경로, 단면 파라미터 직접 입력)

<a id="icas_pitch_plunge-aft"></a>
### 개루프 플러터 속도: CSIR/Wits 피치-플런지 모델 (후방 cg)

*케이스 폴더*: `validation/icas_pitch_plunge` · *slug*: `icas_pitch_plunge/aft`

무게중심을 뒤로 옮긴 구성 (x_alpha 0.215).

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_icas_aft.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/icas_pitch_plunge/input/config_icas_aft.txt - 모델 `ase` / 모드 `flutter_suppression`

![Studio 시작 화면](icas_pitch_plunge/aft/01_start.png)

**2. 1. Job: ase / flutter_suppression**

Job 단계에서 무엇을 계산할지(task 카드 **ase**)를 고르고, 어떻게 계산할지(method)를 `ase / flutter_suppression`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: ase / flutter_suppression](icas_pitch_plunge/aft/02_job.png)

**3. 2. Plant: 내장 plant `section`**

freeplay / ASE job은 모달 모델 대신 내장 plant를 쓴다. Plant 선택기에서 고르면 공력 형상 / DLM / 보간 단계는 자동으로 건너뛴다.

![2. Plant: 내장 plant `section`](icas_pitch_plunge/aft/03_structure.png)

**4. 2. Plant: 단면 파라미터 입력**

Plant `section`은 기본값(Vasconcellos 2016 풍동 단면)으로 시작한다. 다른 모델을 풀려면 Structure 단계의 **Section parameters**에 반코드 b, 탄성축 a, 힌지 c, 질량, 무게중심 x_alpha, 관성비, 고유진동수, 감쇠비를 직접 입력한다 (`section_*` 키).

![2. Plant: 단면 파라미터 입력](icas_pitch_plunge/aft/04_section.png)

**5. 3. Control loop: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![3. Control loop: 해석 조건과 옵션](icas_pitch_plunge/aft/05_analysis.png)

**6. 4. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![4. Run: 생성된 config](icas_pitch_plunge/aft/06_config.png)

**7. 4. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 7 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
nmodes not given; default 4 is used.
	nmodes	
notice	CFG-DEFAULT-001	
actuator_damping not given; default 0.7 is used.
	actuator_damping	
notice	CFG-DEFAULT-001	
damping not given; default 0.02 is used.
	damping	
notice	CFG-DEFAULT-001	
animation not given; default True is used.
	animation	
notice	CFG-DEFAULT-001	
output_dir not g
```

![4. Run: 실행 전 점검 (Validate)](icas_pitch_plunge/aft/07_diag.png)

**8. 4. Run: 실행 결과**

실행이 끝났다: `icas_pitch_plunge_aft: done (15.4s)`. 로그는 Run log 탭에서 볼 수 있다.

![4. Run: 실행 결과](icas_pitch_plunge/aft/08_run_done.png)

**9. 5. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Flutter, Figures, Files.

![5. Results: 결과 첫 화면](icas_pitch_plunge/aft/09_results.png)

**10. 5. Results: Flutter**

`Flutter` 결과 화면.

![5. Results: Flutter](icas_pitch_plunge/aft/10_view_flutter.png)

**11. 5. Results: Figures**

`Figures` 결과 화면.

![5. Results: Figures](icas_pitch_plunge/aft/11_view_figures.png)

**12. 5. Results: Files**

`Files` 결과 화면.

![5. Results: Files](icas_pitch_plunge/aft/12_view_files.png)

**요약**

**기준값**: 시험 30.00 m/s (실제 발생 속도는 이보다 약간 낮음), 6.02 Hz; 논문 P-method 29.75 m/s (REPORT 8.1).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% ICAS pitch-plunge flutter model (aft cg)
% written 2026-11-28 23:33:24  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         ICAS pitch-plunge flutter model (aft cg)
model         ase
mode          flutter_suppression
status        ok
error         none
elapsed_s     14.62
created       2026-11-28 23:33:24
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\icas_pitch_plunge_aft\config_icas_pitch_plunge_aft.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_icas_pitch_plunge_aft

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.defaults.velocity                    12.0
summary.defaults.actuator_frequency          15.0
summary.plant                                Vasconcellos/Conner typical section
summary.rho                                  1.2
summary.sensors                              [pitch]
summary.feedback_gains                       [0.0]
summary.actuator_hz                          15.0
summary.flutter_open.kind                    flutter
summary.flutter_open.velocity                27.36555
summary.flutter_open.freq_hz                 6.128402
summary.flutter_open.mode                    2
summary.flutter_closed.kind                  flutter
summary.flutter_closed.velocity              27.36555
summary.flutter_closed.freq_hz               6.128402
summary.flutter_closed.mode                  2
summary.V_f_open                             27.36461
summary.V_f_closed                           27.36461
summary.increase                             0.0
summary.flutter_mode_open.V                  27.36461
summary.flutter_mode_open.freq_hz            6.128398
summary.flutter_mode_open.kind               flutter
```

<a id="icas_pitch_plunge-baseline"></a>
### 개루프 플러터 속도: CSIR/Wits 피치-플런지 모델 (기준 cg)

*케이스 폴더*: `validation/icas_pitch_plunge` · *slug*: `icas_pitch_plunge/baseline`

CSIR 풍동 3자유도 이항 플러터 모델(스팬 0.335 m, 반코드 0.06 m). 단면 파라미터(질량, 무게중심, 관성, 진동수, 감쇠)를 `section_*` 키로 직접 입력한다 (이 키는 이 케이스를 GUI에서 재현하려고 추가했다). 플랩은 고정, 피드백 이득은 0.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_icas_baseline.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/icas_pitch_plunge/input/config_icas_baseline.txt - 모델 `ase` / 모드 `flutter_suppression`

![Studio 시작 화면](icas_pitch_plunge/baseline/01_start.png)

**2. 1. Job: ase / flutter_suppression**

Job 단계에서 무엇을 계산할지(task 카드 **ase**)를 고르고, 어떻게 계산할지(method)를 `ase / flutter_suppression`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: ase / flutter_suppression](icas_pitch_plunge/baseline/02_job.png)

**3. 2. Plant: 내장 plant `section`**

freeplay / ASE job은 모달 모델 대신 내장 plant를 쓴다. Plant 선택기에서 고르면 공력 형상 / DLM / 보간 단계는 자동으로 건너뛴다.

![2. Plant: 내장 plant `section`](icas_pitch_plunge/baseline/03_structure.png)

**4. 2. Plant: 단면 파라미터 입력**

Plant `section`은 기본값(Vasconcellos 2016 풍동 단면)으로 시작한다. 다른 모델을 풀려면 Structure 단계의 **Section parameters**에 반코드 b, 탄성축 a, 힌지 c, 질량, 무게중심 x_alpha, 관성비, 고유진동수, 감쇠비를 직접 입력한다 (`section_*` 키).

![2. Plant: 단면 파라미터 입력](icas_pitch_plunge/baseline/04_section.png)

**5. 3. Control loop: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![3. Control loop: 해석 조건과 옵션](icas_pitch_plunge/baseline/05_analysis.png)

**6. 4. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![4. Run: 생성된 config](icas_pitch_plunge/baseline/06_config.png)

**7. 4. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 7 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
nmodes not given; default 4 is used.
	nmodes	
notice	CFG-DEFAULT-001	
actuator_damping not given; default 0.7 is used.
	actuator_damping	
notice	CFG-DEFAULT-001	
damping not given; default 0.02 is used.
	damping	
notice	CFG-DEFAULT-001	
animation not given; default True is used.
	animation	
notice	CFG-DEFAULT-001	
output_dir not g
```

![4. Run: 실행 전 점검 (Validate)](icas_pitch_plunge/baseline/07_diag.png)

**8. 4. Run: 실행 결과**

실행이 끝났다: `icas_pitch_plunge_baseline: done (16s)`. 로그는 Run log 탭에서 볼 수 있다.

![4. Run: 실행 결과](icas_pitch_plunge/baseline/08_run_done.png)

**9. 5. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Flutter, Figures, Files.

![5. Results: 결과 첫 화면](icas_pitch_plunge/baseline/09_results.png)

**10. 5. Results: Flutter**

`Flutter` 결과 화면.

![5. Results: Flutter](icas_pitch_plunge/baseline/10_view_flutter.png)

**11. 5. Results: Figures**

`Figures` 결과 화면.

![5. Results: Figures](icas_pitch_plunge/baseline/11_view_figures.png)

**12. 5. Results: Files**

`Files` 결과 화면.

![5. Results: Files](icas_pitch_plunge/baseline/12_view_files.png)

**요약**

**기준값**: 시험(CSIR 풍동) 개루프 플러터 23.01 m/s, 5.83 Hz; 논문 자체 P-method 23.51 m/s. FLAAP 21.50 m/s (-6.6 %) (REPORT 8.1).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% ICAS pitch-plunge flutter model (baseline cg)
% written 2026-11-28 23:31:30  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         ICAS pitch-plunge flutter model (baseline cg)
model         ase
mode          flutter_suppression
status        ok
error         none
elapsed_s     15.26
created       2026-11-28 23:31:30
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\icas_pitch_plunge_baseline\config_icas_pitch_plunge_baseline.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_icas_pitch_plunge_baseline

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.defaults.velocity                    12.0
summary.defaults.actuator_frequency          15.0
summary.plant                                Vasconcellos/Conner typical section
summary.rho                                  1.2
summary.sensors                              [pitch]
summary.feedback_gains                       [0.0]
summary.actuator_hz                          15.0
summary.flutter_open.kind                    flutter
summary.flutter_open.velocity                21.49947
summary.flutter_open.freq_hz                 5.990942
summary.flutter_open.mode                    2
summary.flutter_closed.kind                  flutter
summary.flutter_closed.velocity              21.49947
summary.flutter_closed.freq_hz               5.990942
summary.flutter_closed.mode                  2
summary.V_f_open                             21.49946
summary.V_f_closed                           21.49946
summary.increase                             0.0
summary.flutter_mode_open.V                  21.49946
summary.flutter_mode_open.freq_hz            5.990941
summary.flutter_mode_open.kind               flutter
```

<a id="icas_pitch_plunge-forward"></a>
### 개루프 플러터 속도: CSIR/Wits 피치-플런지 모델 (전방 cg)

*케이스 폴더*: `validation/icas_pitch_plunge` · *slug*: `icas_pitch_plunge/forward`

무게중심을 앞으로 옮긴 구성 (x_alpha 0.185).

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_icas_forward.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/icas_pitch_plunge/input/config_icas_forward.txt - 모델 `ase` / 모드 `flutter_suppression`

![Studio 시작 화면](icas_pitch_plunge/forward/01_start.png)

**2. 1. Job: ase / flutter_suppression**

Job 단계에서 무엇을 계산할지(task 카드 **ase**)를 고르고, 어떻게 계산할지(method)를 `ase / flutter_suppression`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: ase / flutter_suppression](icas_pitch_plunge/forward/02_job.png)

**3. 2. Plant: 내장 plant `section`**

freeplay / ASE job은 모달 모델 대신 내장 plant를 쓴다. Plant 선택기에서 고르면 공력 형상 / DLM / 보간 단계는 자동으로 건너뛴다.

![2. Plant: 내장 plant `section`](icas_pitch_plunge/forward/03_structure.png)

**4. 2. Plant: 단면 파라미터 입력**

Plant `section`은 기본값(Vasconcellos 2016 풍동 단면)으로 시작한다. 다른 모델을 풀려면 Structure 단계의 **Section parameters**에 반코드 b, 탄성축 a, 힌지 c, 질량, 무게중심 x_alpha, 관성비, 고유진동수, 감쇠비를 직접 입력한다 (`section_*` 키).

![2. Plant: 단면 파라미터 입력](icas_pitch_plunge/forward/04_section.png)

**5. 3. Control loop: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![3. Control loop: 해석 조건과 옵션](icas_pitch_plunge/forward/05_analysis.png)

**6. 4. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![4. Run: 생성된 config](icas_pitch_plunge/forward/06_config.png)

**7. 4. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 7 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
nmodes not given; default 4 is used.
	nmodes	
notice	CFG-DEFAULT-001	
actuator_damping not given; default 0.7 is used.
	actuator_damping	
notice	CFG-DEFAULT-001	
damping not given; default 0.02 is used.
	damping	
notice	CFG-DEFAULT-001	
animation not given; default True is used.
	animation	
notice	CFG-DEFAULT-001	
output_dir not g
```

![4. Run: 실행 전 점검 (Validate)](icas_pitch_plunge/forward/07_diag.png)

**8. 4. Run: 실행 결과**

실행이 끝났다: `icas_pitch_plunge_forward: done (15.8s)`. 로그는 Run log 탭에서 볼 수 있다.

![4. Run: 실행 결과](icas_pitch_plunge/forward/08_run_done.png)

**9. 5. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Flutter, Figures, Files.

![5. Results: 결과 첫 화면](icas_pitch_plunge/forward/09_results.png)

**10. 5. Results: Flutter**

`Flutter` 결과 화면.

![5. Results: Flutter](icas_pitch_plunge/forward/10_view_flutter.png)

**11. 5. Results: Figures**

`Figures` 결과 화면.

![5. Results: Figures](icas_pitch_plunge/forward/11_view_figures.png)

**12. 5. Results: Files**

`Files` 결과 화면.

![5. Results: Files](icas_pitch_plunge/forward/12_view_files.png)

**요약**

**기준값**: 시험 21.40 m/s, 6.13 Hz; 논문 P-method 20.18 m/s (REPORT 8.1).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% ICAS pitch-plunge flutter model (forward cg)
% written 2026-11-28 23:32:28  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         ICAS pitch-plunge flutter model (forward cg)
model         ase
mode          flutter_suppression
status        ok
error         none
elapsed_s     15.07
created       2026-11-28 23:32:28
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\icas_pitch_plunge_forward\config_icas_pitch_plunge_forward.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_icas_pitch_plunge_forward

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.defaults.velocity                    12.0
summary.defaults.actuator_frequency          15.0
summary.plant                                Vasconcellos/Conner typical section
summary.rho                                  1.2
summary.sensors                              [pitch]
summary.feedback_gains                       [0.0]
summary.actuator_hz                          15.0
summary.flutter_open.kind                    flutter
summary.flutter_open.velocity                18.59293
summary.flutter_open.freq_hz                 6.071998
summary.flutter_open.mode                    1
summary.flutter_closed.kind                  flutter
summary.flutter_closed.velocity              18.59293
summary.flutter_closed.freq_hz               6.071998
summary.flutter_closed.mode                  1
summary.V_f_open                             18.59284
summary.V_f_closed                           18.59284
summary.increase                             0.0
summary.flutter_mode_open.V                  18.59284
summary.flutter_mode_open.freq_hz            6.072011
summary.flutter_mode_open.kind               flutter
```

## 전기체 자유비행 PK 플러터 (강체 모드 포함, Nastran 모달 기저 + DLM)

<a id="maewing2-flutter_pk"></a>
### 전기체 자유비행 PK 플러터: UMN mAEWing2 (Nastran 모드 + DLM)

*케이스 폴더*: `validation/maewing2` · *slug*: `maewing2/flutter_pk`

공개 mAEWing2 모델(UMN, MIT 라이선스)의 자유-자유 모달 기저(.f06)와 격자 데크(.bdf)를 올리고, 강체 모드를 포함한 채 14개 양력면(날개, 중앙동체, 꼬리 등)을 표면별 스플라인으로 연결해 PK 플러터를 푼다. 사설 MUAV 데이터는 사용하지 않았다.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_maewing2_coarse.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/maewing2/input/config_maewing2_coarse.txt - 모델 `flutter` / 모드 `pk`

![Studio 시작 화면](maewing2/flutter_pk/01_start.png)

**2. 1. Job: flutter / pk**

Job 단계에서 무엇을 계산할지(task 카드 **flutter**)를 고르고, 어떻게 계산할지(method)를 `flutter / pk`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: flutter / pk](maewing2/flutter_pk/02_job.png)

**3. 2. Structure: Import file → `nastran`**

**Import file** 아래에서 모델 종류 `nastran`를 고른다. 3D 영역에 파일을 놓으라는 안내가 뜬다.

![2. Structure: Import file → `nastran`](maewing2/flutter_pk/03_structure_type.png)

**4. 2. Structure: 파일을 올린 뒤**

파일을 올리면 서버가 모델을 읽어 노드와 모드를 미리보기로 만든다. 파일 경로는 서버에 올라간 사본의 `structure_file`로 기록된다.

![2. Structure: 파일을 올린 뒤](maewing2/flutter_pk/04_structure_loaded.png)

**5. 2. Structure: 불러오기 설정**

모드 수, 길이/질량 단위 환산 등 불러오기 키를 입력한다.

![2. Structure: 불러오기 설정](maewing2/flutter_pk/05_structure_keys.png)

**6. 3. Aero geometry: surface1 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface1 추가](maewing2/flutter_pk/06_surface1_added.png)

**7. 3. Aero geometry: surface1 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `caero1001, 2.48590, -2.13284, 1.31994, 0.30480, 1.88112, -0.63500, 1.31994, 0.30455, 6, 16`.

![3. Aero geometry: surface1 좌표와 패널 수 입력](maewing2/flutter_pk/07_surface1_typed.png)

**8. 3. Aero geometry: surface2 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface2 추가](maewing2/flutter_pk/08_surface2_added.png)

**9. 3. Aero geometry: surface2 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `caero11001, 1.88112, 0.63500, 1.31994, 0.30455, 2.48590, 2.13284, 1.31994, 0.30480, 6, 16`.

![3. Aero geometry: surface2 좌표와 패널 수 입력](maewing2/flutter_pk/09_surface2_typed.png)

**10. 3. Aero geometry: surface3 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface3 추가](maewing2/flutter_pk/10_surface3_added.png)

**11. 3. Aero geometry: surface3 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `caero2001, 1.88112, -0.63500, 1.31994, 0.23244, 1.68097, -0.24130, 1.30277, 0.59166, 5, 5`.

![3. Aero geometry: surface3 좌표와 패널 수 입력](maewing2/flutter_pk/11_surface3_typed.png)

**12. 3. Aero geometry: surface4 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface4 추가](maewing2/flutter_pk/12_surface4_added.png)

**13. 3. Aero geometry: surface4 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `caero12001, 1.68097, 0.24130, 1.30277, 0.59166, 1.88112, 0.63500, 1.31994, 0.23244, 5, 5`.

![3. Aero geometry: surface4 좌표와 패널 수 입력](maewing2/flutter_pk/13_surface4_typed.png)

**14. 3. Aero geometry: surface5 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface5 추가](maewing2/flutter_pk/14_surface5_added.png)

**15. 3. Aero geometry: surface5 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `caero3001, 2.11357, -0.63500, 1.31994, 0.07210, 2.27263, -0.24130, 1.30277, 0.07204, 2, 5`.

![3. Aero geometry: surface5 좌표와 패널 수 입력](maewing2/flutter_pk/15_surface5_typed.png)

**16. 3. Aero geometry: surface6 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface6 추가](maewing2/flutter_pk/16_surface6_added.png)

**17. 3. Aero geometry: surface6 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `caero13001, 2.27263, 0.24130, 1.30277, 0.07204, 2.11357, 0.63500, 1.31994, 0.07210, 2, 5`.

![3. Aero geometry: surface6 좌표와 패널 수 입력](maewing2/flutter_pk/17_surface6_typed.png)

**18. 3. Aero geometry: surface7 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface7 추가](maewing2/flutter_pk/18_surface7_added.png)

**19. 3. Aero geometry: surface7 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `caero4001, 1.68097, -0.24130, 1.30277, 0.66370, 1.29235, 0.00000, 1.28275, 1.14986, 5, 3`.

![3. Aero geometry: surface7 좌표와 패널 수 입력](maewing2/flutter_pk/19_surface7_typed.png)

**20. 3. Aero geometry: surface8 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface8 추가](maewing2/flutter_pk/20_surface8_added.png)

**21. 3. Aero geometry: surface8 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `caero14001, 1.29235, 0.00000, 1.28275, 1.14986, 1.68097, 0.24130, 1.30277, 0.66370, 5, 3`.

![3. Aero geometry: surface8 좌표와 패널 수 입력](maewing2/flutter_pk/21_surface8_typed.png)

**22. 3. Aero geometry: surface9 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface9 추가](maewing2/flutter_pk/22_surface9_added.png)

**23. 3. Aero geometry: surface9 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `caero32000, 2.64846, -2.13698, 1.27767, 0.07468, 2.48590, -2.13698, 1.31994, 0.37313, 2, 2`.

![3. Aero geometry: surface9 좌표와 패널 수 입력](maewing2/flutter_pk/23_surface9_typed.png)

**24. 3. Aero geometry: surface10 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface10 추가](maewing2/flutter_pk/24_surface10_added.png)

**25. 3. Aero geometry: surface10 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `caero33000, 2.48590, -2.13698, 1.31994, 0.37313, 2.68326, -2.13698, 1.42992, 0.24536, 2, 2`.

![3. Aero geometry: surface10 좌표와 패널 수 입력](maewing2/flutter_pk/25_surface10_typed.png)

**26. 3. Aero geometry: surface11 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface11 추가](maewing2/flutter_pk/26_surface11_added.png)

**27. 3. Aero geometry: surface11 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `caero34000, 2.68326, -2.13698, 1.42992, 0.24536, 2.89077, -2.13698, 1.63998, 0.17043, 2, 3`.

![3. Aero geometry: surface11 좌표와 패널 수 입력](maewing2/flutter_pk/27_surface11_typed.png)

**28. 3. Aero geometry: surface12 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface12 추가](maewing2/flutter_pk/28_surface12_added.png)

**29. 3. Aero geometry: surface12 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `caero42000, 2.64846, 2.13698, 1.27767, 0.07468, 2.48590, 2.13698, 1.31994, 0.37313, 2, 2`.

![3. Aero geometry: surface12 좌표와 패널 수 입력](maewing2/flutter_pk/29_surface12_typed.png)

**30. 3. Aero geometry: surface13 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface13 추가](maewing2/flutter_pk/30_surface13_added.png)

**31. 3. Aero geometry: surface13 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `caero43000, 2.48590, 2.13698, 1.31994, 0.37313, 2.68326, 2.13698, 1.42992, 0.24536, 2, 2`.

![3. Aero geometry: surface13 좌표와 패널 수 입력](maewing2/flutter_pk/31_surface13_typed.png)

**32. 3. Aero geometry: surface14 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface14 추가](maewing2/flutter_pk/32_surface14_added.png)

**33. 3. Aero geometry: surface14 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `caero44000, 2.68326, 2.13698, 1.42992, 0.24536, 2.89077, 2.13698, 1.63998, 0.17043, 2, 3`.

![3. Aero geometry: surface14 좌표와 패널 수 입력](maewing2/flutter_pk/33_surface14_typed.png)

**34. 4. DLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. DLM panels](maewing2/flutter_pk/34_dlm.png)

**35. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](maewing2/flutter_pk/35_spline.png)

**36. 6. Flight conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Flight conditions: 해석 조건과 옵션](maewing2/flutter_pk/36_analysis.png)

**37. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](maewing2/flutter_pk/37_config.png)

**38. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 15 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	spline	
notice	CFG-DEFAULT-001	
aero_method not given; default 'auto' is used.
	aero_method	
notice	CFG-DEFAULT-001	
nlag not given; default 4 is used.
	nlag	
notice	CFG-DEFAULT-001	
material not given; default 'al
```

![7. Run: 실행 전 점검 (Validate)](maewing2/flutter_pk/38_diag.png)

**39. 7. Run: 실행 결과**

실행이 끝났다: `maewing2_flutter_pk: done (55.7s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](maewing2/flutter_pk/39_run_done.png)

**40. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, ΔCp, Flutter, Figures, Files.

![8. Results: 결과 첫 화면](maewing2/flutter_pk/40_results.png)

**41. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](maewing2/flutter_pk/41_view_modes_3d.png)

**42. 8. Results: ΔCp**

`ΔCp` 결과 화면.

![8. Results: ΔCp](maewing2/flutter_pk/42_view_cp.png)

**43. 8. Results: Flutter**

`Flutter` 결과 화면.

![8. Results: Flutter](maewing2/flutter_pk/43_view_flutter.png)

**요약**

**기준값**: 다른 해석 코드: MSC Nastran SOL 145 PK. FLAAP 플러터 속도는 Nastran 대비 -6.2 % (320 박스), 진동수 0.4 % 이내 (REPORT 11). 시험 기준값은 없음 (공개 자료에 비행시험 플러터 속도 없음).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% mAEWing2 full-aircraft PK flutter (coarse DLM mesh)
% written 2026-11-28 23:37:59  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         mAEWing2 full-aircraft PK flutter (coarse DLM mesh)
model         flutter
mode          pk
status        ok
error         none
elapsed_s     54.95
created       2026-11-28 23:37:59
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\maewing2_flutter_pk\config_maewing2_flutter_pk.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_maewing2_flutter_pk

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz        0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 5.53847, 8.10579, 14.1702, 17.5214, 19.4646, 21.0863, 25.0799, 26.9615, 32.6353, 32.8778, 42.4981, 54.7365, 57.294, 61.2299, 62.4248, 70.607, 73.442, 82.1472, 83.526, 83.5506, 85.1309, 86.1287, 89.8957, 95.7093, 97.2559, 97.264, 98.7536, 100.642, 105.412, 109.602, 111.13, 111.59, 113.101, 124.066, 124.707, 125.106, 125.444
summary.n_boxes               320
summary.density               1.225
summary.flutter_pk_converged  false
summary.flutter_pk.kind       flutter
summary.flutter_pk.velocity   37.85994
summary.flutter_pk.freq_hz    3.638251
summary.flutter_pk.mode       7

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                              file       kind                                                                title
               config_resolved.txt     config                                                    "Resolved config"
                         modes.txt      modes                                        "Mode shapes and frequencies"
                     aero_mesh.txt  aero_mesh                                                  "Aerodynamic boxes"
                     gaf_table.npz        gaf                                                  "GAF table (numpy)"
                            cp.txt         cp                                              "Unsteady pressure dCp"
                    flutter_pk.txt    flutter                                               "pk-method: V-g / V-f"
```

## 판 FE + DLM (NASA TP-1685)

<a id="nasa_tp1685-A4_sweep-15_trim_12x24"></a>
### 정적 공탄성 발산: NASA TP-1685 A=4, 후퇴각 -15°, 격자 12x24

*케이스 폴더*: `validation/nasa_tp1685` · *slug*: `nasa_tp1685/A4_sweep-15_trim_12x24`

종횡비 4 평판, 후퇴각 -15°, 패널 12x24.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_A4_sweep-15_trim_12x24.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/nasa_tp1685/input/config_A4_sweep-15_trim_12x24.txt - 모델 `trim` / 모드 `divergence`

![Studio 시작 화면](nasa_tp1685/A4_sweep-15_trim_12x24/01_start.png)

**2. 1. Job: trim / divergence**

Job 단계에서 무엇을 계산할지(task 카드 **trim**)를 고르고, 어떻게 계산할지(method)를 `trim / divergence`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: trim / divergence](nasa_tp1685/A4_sweep-15_trim_12x24/02_job.png)

**3. 2. Structure: Draw plate 선택**

**Draw plate**를 누르면 매개변수 평판(parametric plate)이 기본값으로 나타난다. 판은 MITC4 쉘 FE로 모달 해석된다.

![2. Structure: Draw plate 선택](nasa_tp1685/A4_sweep-15_trim_12x24/03_plate0.png)

**4. 2. Structure: 평판 윤곽을 캔버스에 그린다**

Draw plate 도구로 루트 앞전에서 팁 뒷전 방향으로 끌어 대략적인 형상을 그린다. 정확한 값은 바로 다음에 숫자로 입력한다.

![2. Structure: 평판 윤곽을 캔버스에 그린다](nasa_tp1685/A4_sweep-15_trim_12x24/04_plate_draw.png)

**5. 2. Structure: 정확한 치수 입력**

오른쪽 Inspector에 루트 앞전 0,0,0, 루트 코드 0.254 m, 팁 앞전 -0.13611818975501033,0.508,0, 팁 코드 0.254 m를 입력한다.

![2. Structure: 정확한 치수 입력](nasa_tp1685/A4_sweep-15_trim_12x24/05_plate_fields.png)

**6. 2. Structure: 두께, 재료, 모드 수**

판 두께, 재료, 계산할 모드 수를 입력한다. 이 값들이 `thickness`, `material`, `nmodes` 키가 된다.

![2. Structure: 두께, 재료, 모드 수](nasa_tp1685/A4_sweep-15_trim_12x24/06_plate_props.png)

**7. 3. Aero geometry: surface1 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface1 추가](nasa_tp1685/A4_sweep-15_trim_12x24/07_surface1_added.png)

**8. 3. Aero geometry: surface1 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `plate, 0,0,0,0.254, -0.13611818975501033,0.508,0,0.254, 12, 24`.

![3. Aero geometry: surface1 좌표와 패널 수 입력](nasa_tp1685/A4_sweep-15_trim_12x24/08_surface1_typed.png)

**9. 4. DLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. DLM panels](nasa_tp1685/A4_sweep-15_trim_12x24/09_dlm.png)

**10. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](nasa_tp1685/A4_sweep-15_trim_12x24/10_spline.png)

**11. 6. Trim conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Trim conditions: 해석 조건과 옵션](nasa_tp1685/A4_sweep-15_trim_12x24/11_analysis.png)

**12. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](nasa_tp1685/A4_sweep-15_trim_12x24/12_config.png)

**13. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 15 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	spline	
notice	CFG-DEFAULT-001	
aero_method not given; default 'auto' is used.
	aer
```

![7. Run: 실행 전 점검 (Validate)](nasa_tp1685/A4_sweep-15_trim_12x24/13_diag.png)

**14. 7. Run: 실행 결과**

실행이 끝났다: `nasa_tp1685_a4_sweep_15_trim_12x24: done (3.4s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](nasa_tp1685/A4_sweep-15_trim_12x24/14_run_done.png)

**15. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, ΔCp, Figures, Files.

![8. Results: 결과 첫 화면](nasa_tp1685/A4_sweep-15_trim_12x24/15_results.png)

**16. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](nasa_tp1685/A4_sweep-15_trim_12x24/16_view_modes_3d.png)

**17. 8. Results: ΔCp**

`ΔCp` 결과 화면.

![8. Results: ΔCp](nasa_tp1685/A4_sweep-15_trim_12x24/17_view_cp.png)

**18. 8. Results: Figures**

`Figures` 결과 화면.

![8. Results: Figures](nasa_tp1685/A4_sweep-15_trim_12x24/18_view_figures.png)

**요약**

**기준값**: TDT 풍동 실험 (NASA TP-1685) (REPORT 10).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% New wing
% written 2026-11-29 00:04:19  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         New wing
model         trim
mode          divergence
status        ok
error         none
elapsed_s     2.67
created       2026-11-29 00:04:19
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\nasa_tp1685_a4_sweep_15_trim_12x24\config_nasa_tp1685_a4_sweep_15_trim_12x24.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_nasa_tp1685_a4_sweep_15_trim_12x24

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz            7.20849, 31.3905, 46.0061, 99.1016, 132.426, 187.902
summary.n_boxes                   288
summary.q_divergence              3400.15
summary.V_divergence              74.50681
summary.divergence_mode."mode 1"  1.0
summary.divergence_mode."mode 2"  -0.04196331
summary.divergence_mode."mode 3"  -0.02294397
summary.divergence_mode."mode 4"  -0.001032433
summary.divergence_mode."mode 5"  -0.0005587101
summary.divergence_mode."mode 6"  5.645687e-05

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                         file       kind                                                       title
          config_resolved.txt     config                                           "Resolved config"
                    modes.txt      modes                               "Mode shapes and frequencies"
                aero_mesh.txt  aero_mesh                                         "Aerodynamic boxes"
                       cp.txt         cp                                       "Steady dCp per mode"
```

<a id="nasa_tp1685-A4_sweep-15_trim_4x8"></a>
### 정적 공탄성 발산: NASA TP-1685 A=4, 후퇴각 -15°, 격자 4x8

*케이스 폴더*: `validation/nasa_tp1685` · *slug*: `nasa_tp1685/A4_sweep-15_trim_4x8`

종횡비 4 평판, 후퇴각 -15°, 패널 4x8.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_A4_sweep-15_trim_4x8.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/nasa_tp1685/input/config_A4_sweep-15_trim_4x8.txt - 모델 `trim` / 모드 `divergence`

![Studio 시작 화면](nasa_tp1685/A4_sweep-15_trim_4x8/01_start.png)

**2. 1. Job: trim / divergence**

Job 단계에서 무엇을 계산할지(task 카드 **trim**)를 고르고, 어떻게 계산할지(method)를 `trim / divergence`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: trim / divergence](nasa_tp1685/A4_sweep-15_trim_4x8/02_job.png)

**3. 2. Structure: Draw plate 선택**

**Draw plate**를 누르면 매개변수 평판(parametric plate)이 기본값으로 나타난다. 판은 MITC4 쉘 FE로 모달 해석된다.

![2. Structure: Draw plate 선택](nasa_tp1685/A4_sweep-15_trim_4x8/03_plate0.png)

**4. 2. Structure: 평판 윤곽을 캔버스에 그린다**

Draw plate 도구로 루트 앞전에서 팁 뒷전 방향으로 끌어 대략적인 형상을 그린다. 정확한 값은 바로 다음에 숫자로 입력한다.

![2. Structure: 평판 윤곽을 캔버스에 그린다](nasa_tp1685/A4_sweep-15_trim_4x8/04_plate_draw.png)

**5. 2. Structure: 정확한 치수 입력**

오른쪽 Inspector에 루트 앞전 0,0,0, 루트 코드 0.254 m, 팁 앞전 -0.13611818975501033,0.508,0, 팁 코드 0.254 m를 입력한다.

![2. Structure: 정확한 치수 입력](nasa_tp1685/A4_sweep-15_trim_4x8/05_plate_fields.png)

**6. 2. Structure: 두께, 재료, 모드 수**

판 두께, 재료, 계산할 모드 수를 입력한다. 이 값들이 `thickness`, `material`, `nmodes` 키가 된다.

![2. Structure: 두께, 재료, 모드 수](nasa_tp1685/A4_sweep-15_trim_4x8/06_plate_props.png)

**7. 3. Aero geometry: surface1 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface1 추가](nasa_tp1685/A4_sweep-15_trim_4x8/07_surface1_added.png)

**8. 3. Aero geometry: surface1 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `plate, 0,0,0,0.254, -0.13611818975501033,0.508,0,0.254, 4, 8`.

![3. Aero geometry: surface1 좌표와 패널 수 입력](nasa_tp1685/A4_sweep-15_trim_4x8/08_surface1_typed.png)

**9. 4. DLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. DLM panels](nasa_tp1685/A4_sweep-15_trim_4x8/09_dlm.png)

**10. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](nasa_tp1685/A4_sweep-15_trim_4x8/10_spline.png)

**11. 6. Trim conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Trim conditions: 해석 조건과 옵션](nasa_tp1685/A4_sweep-15_trim_4x8/11_analysis.png)

**12. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](nasa_tp1685/A4_sweep-15_trim_4x8/12_config.png)

**13. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 15 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	spline	
notice	CFG-DEFAULT-001	
aero_method not given; default 'auto' is used.
	aer
```

![7. Run: 실행 전 점검 (Validate)](nasa_tp1685/A4_sweep-15_trim_4x8/13_diag.png)

**14. 7. Run: 실행 결과**

실행이 끝났다: `nasa_tp1685_a4_sweep_15_trim_4x8: done (2.6s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](nasa_tp1685/A4_sweep-15_trim_4x8/14_run_done.png)

**15. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, ΔCp, Figures, Files.

![8. Results: 결과 첫 화면](nasa_tp1685/A4_sweep-15_trim_4x8/15_results.png)

**16. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](nasa_tp1685/A4_sweep-15_trim_4x8/16_view_modes_3d.png)

**17. 8. Results: ΔCp**

`ΔCp` 결과 화면.

![8. Results: ΔCp](nasa_tp1685/A4_sweep-15_trim_4x8/17_view_cp.png)

**18. 8. Results: Figures**

`Figures` 결과 화면.

![8. Results: Figures](nasa_tp1685/A4_sweep-15_trim_4x8/18_view_figures.png)

**요약**

**기준값**: TDT 풍동 실험 (NASA TP-1685) (REPORT 10).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% New wing
% written 2026-11-29 00:05:20  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         New wing
model         trim
mode          divergence
status        ok
error         none
elapsed_s     1.91
created       2026-11-29 00:05:20
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\nasa_tp1685_a4_sweep_15_trim_4x8\config_nasa_tp1685_a4_sweep_15_trim_4x8.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_nasa_tp1685_a4_sweep_15_trim_4x8

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz            7.2333, 31.6497, 47.6939, 102.916, 146.0, 204.473
summary.n_boxes                   32
summary.q_divergence              3263.687
summary.V_divergence              72.99636
summary.divergence_mode."mode 1"  1.0
summary.divergence_mode."mode 2"  -0.04214967
summary.divergence_mode."mode 3"  -0.01989938
summary.divergence_mode."mode 4"  -0.001036167
summary.divergence_mode."mode 5"  -0.000365559
summary.divergence_mode."mode 6"  -5.868653e-05

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                         file       kind                                                       title
          config_resolved.txt     config                                           "Resolved config"
                    modes.txt      modes                               "Mode shapes and frequencies"
                aero_mesh.txt  aero_mesh                                         "Aerodynamic boxes"
                       cp.txt         cp                                       "Steady dCp per mode"
```

<a id="nasa_tp1685-A4_sweep-30_modal_8x16"></a>
### 고유진동: NASA TP-1685 A=4, 후퇴각 -30°, 격자 8x16

*케이스 폴더*: `validation/nasa_tp1685` · *slug*: `nasa_tp1685/A4_sweep-30_modal_8x16`

종횡비 4 평판, 후퇴각 -30°, 패널 8x16.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_A4_sweep-30_modal_8x16.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/nasa_tp1685/input/config_A4_sweep-30_modal_8x16.txt - 모델 `modal` / 모드 `analysis`

![Studio 시작 화면](nasa_tp1685/A4_sweep-30_modal_8x16/01_start.png)

**2. 1. Job: modal / analysis**

Job 단계에서 무엇을 계산할지(task 카드 **modal**)를 고르고, 어떻게 계산할지(method)를 `modal / analysis`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: modal / analysis](nasa_tp1685/A4_sweep-30_modal_8x16/02_job.png)

**3. 2. Structure: Draw plate 선택**

**Draw plate**를 누르면 매개변수 평판(parametric plate)이 기본값으로 나타난다. 판은 MITC4 쉘 FE로 모달 해석된다.

![2. Structure: Draw plate 선택](nasa_tp1685/A4_sweep-30_modal_8x16/03_plate0.png)

**4. 2. Structure: 평판 윤곽을 캔버스에 그린다**

Draw plate 도구로 루트 앞전에서 팁 뒷전 방향으로 끌어 대략적인 형상을 그린다. 정확한 값은 바로 다음에 숫자로 입력한다.

![2. Structure: 평판 윤곽을 캔버스에 그린다](nasa_tp1685/A4_sweep-30_modal_8x16/04_plate_draw.png)

**5. 2. Structure: 정확한 치수 입력**

오른쪽 Inspector에 루트 앞전 0,0,0, 루트 코드 0.254 m, 팁 앞전 -0.2932939367483299,0.508,0, 팁 코드 0.254 m를 입력한다.

![2. Structure: 정확한 치수 입력](nasa_tp1685/A4_sweep-30_modal_8x16/05_plate_fields.png)

**6. 2. Structure: 두께, 재료, 모드 수**

판 두께, 재료, 계산할 모드 수를 입력한다. 이 값들이 `thickness`, `material`, `nmodes` 키가 된다.

![2. Structure: 두께, 재료, 모드 수](nasa_tp1685/A4_sweep-30_modal_8x16/06_plate_props.png)

**7. 3. Modal settings: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![3. Modal settings: 해석 조건과 옵션](nasa_tp1685/A4_sweep-30_modal_8x16/07_analysis.png)

**8. 4. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다. (폼 컨트롤이 없는 키는 직접 추가: symmetry, mach, density)

![4. Run: 생성된 config](nasa_tp1685/A4_sweep-30_modal_8x16/08_config.png)

**9. 4. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 1 warning(s), 11 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
warning	CFG-KEY-001	
Unknown key 'density' for model modal; it is ignored.
→ Did you mean 'material_density'?
	density	line 22
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
notice	CFG-DEFAULT-001	
```

![4. Run: 실행 전 점검 (Validate)](nasa_tp1685/A4_sweep-30_modal_8x16/09_diag.png)

**10. 4. Run: 실행 결과**

실행이 끝났다: `nasa_tp1685_a4_sweep_30_modal_8x16: done (1.8s)`. 로그는 Run log 탭에서 볼 수 있다.

![4. Run: 실행 결과](nasa_tp1685/A4_sweep-30_modal_8x16/10_run_done.png)

**11. 5. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, Figures, Files.

![5. Results: 결과 첫 화면](nasa_tp1685/A4_sweep-30_modal_8x16/11_results.png)

**12. 5. Results: Modes 3D**

`Modes 3D` 결과 화면.

![5. Results: Modes 3D](nasa_tp1685/A4_sweep-30_modal_8x16/12_view_modes_3d.png)

**13. 5. Results: Figures**

`Figures` 결과 화면.

![5. Results: Figures](nasa_tp1685/A4_sweep-30_modal_8x16/13_view_figures.png)

**14. 5. Results: Files**

`Files` 결과 화면.

![5. Results: Files](nasa_tp1685/A4_sweep-30_modal_8x16/14_view_files.png)

**요약**

**기준값**: TDT 풍동 실험 (NASA TP-1685) (REPORT 10).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% New wing
% written 2026-11-29 00:06:07  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         New wing
model         modal
mode          analysis
status        ok
error         none
elapsed_s     1.13
created       2026-11-29 00:06:07
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\nasa_tp1685_a4_sweep_30_modal_8x16\config_nasa_tp1685_a4_sweep_30_modal_8x16.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_nasa_tp1685_a4_sweep_30_modal_8x16

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz  6.08358, 28.9939, 42.0353, 85.401, 126.873, 159.261
summary.n_boxes         96
summary.nmodes          6

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                  file       kind                                                       title
   config_resolved.txt     config                                           "Resolved config"
             modes.txt      modes                               "Mode shapes and frequencies"
         aero_mesh.txt  aero_mesh                                         "Aerodynamic boxes"
  figures/geometry.png     figure  "Geometry: aero boxes, control surfaces, structural nodes"
     figures/modes.png     figure                                               "Mode shapes"
end
```

<a id="nasa_tp1685-A4_sweep-30_trim_8x16"></a>
### 정적 공탄성 발산: NASA TP-1685 A=4, 후퇴각 -30°, 격자 8x16

*케이스 폴더*: `validation/nasa_tp1685` · *slug*: `nasa_tp1685/A4_sweep-30_trim_8x16`

종횡비 4 평판, 후퇴각 -30°, 패널 8x16.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_A4_sweep-30_trim_8x16.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/nasa_tp1685/input/config_A4_sweep-30_trim_8x16.txt - 모델 `trim` / 모드 `divergence`

![Studio 시작 화면](nasa_tp1685/A4_sweep-30_trim_8x16/01_start.png)

**2. 1. Job: trim / divergence**

Job 단계에서 무엇을 계산할지(task 카드 **trim**)를 고르고, 어떻게 계산할지(method)를 `trim / divergence`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: trim / divergence](nasa_tp1685/A4_sweep-30_trim_8x16/02_job.png)

**3. 2. Structure: Draw plate 선택**

**Draw plate**를 누르면 매개변수 평판(parametric plate)이 기본값으로 나타난다. 판은 MITC4 쉘 FE로 모달 해석된다.

![2. Structure: Draw plate 선택](nasa_tp1685/A4_sweep-30_trim_8x16/03_plate0.png)

**4. 2. Structure: 평판 윤곽을 캔버스에 그린다**

Draw plate 도구로 루트 앞전에서 팁 뒷전 방향으로 끌어 대략적인 형상을 그린다. 정확한 값은 바로 다음에 숫자로 입력한다.

![2. Structure: 평판 윤곽을 캔버스에 그린다](nasa_tp1685/A4_sweep-30_trim_8x16/04_plate_draw.png)

**5. 2. Structure: 정확한 치수 입력**

오른쪽 Inspector에 루트 앞전 0,0,0, 루트 코드 0.254 m, 팁 앞전 -0.2932939367483299,0.508,0, 팁 코드 0.254 m를 입력한다.

![2. Structure: 정확한 치수 입력](nasa_tp1685/A4_sweep-30_trim_8x16/05_plate_fields.png)

**6. 2. Structure: 두께, 재료, 모드 수**

판 두께, 재료, 계산할 모드 수를 입력한다. 이 값들이 `thickness`, `material`, `nmodes` 키가 된다.

![2. Structure: 두께, 재료, 모드 수](nasa_tp1685/A4_sweep-30_trim_8x16/06_plate_props.png)

**7. 3. Aero geometry: surface1 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface1 추가](nasa_tp1685/A4_sweep-30_trim_8x16/07_surface1_added.png)

**8. 3. Aero geometry: surface1 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `plate, 0,0,0,0.254, -0.2932939367483299,0.508,0,0.254, 8, 16`.

![3. Aero geometry: surface1 좌표와 패널 수 입력](nasa_tp1685/A4_sweep-30_trim_8x16/08_surface1_typed.png)

**9. 4. DLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. DLM panels](nasa_tp1685/A4_sweep-30_trim_8x16/09_dlm.png)

**10. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](nasa_tp1685/A4_sweep-30_trim_8x16/10_spline.png)

**11. 6. Trim conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Trim conditions: 해석 조건과 옵션](nasa_tp1685/A4_sweep-30_trim_8x16/11_analysis.png)

**12. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](nasa_tp1685/A4_sweep-30_trim_8x16/12_config.png)

**13. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 15 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	spline	
notice	CFG-DEFAULT-001	
aero_method not given; default 'auto' is used.
	aer
```

![7. Run: 실행 전 점검 (Validate)](nasa_tp1685/A4_sweep-30_trim_8x16/13_diag.png)

**14. 7. Run: 실행 결과**

실행이 끝났다: `nasa_tp1685_a4_sweep_30_trim_8x16: done (3s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](nasa_tp1685/A4_sweep-30_trim_8x16/14_run_done.png)

**15. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, ΔCp, Figures, Files.

![8. Results: 결과 첫 화면](nasa_tp1685/A4_sweep-30_trim_8x16/15_results.png)

**16. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](nasa_tp1685/A4_sweep-30_trim_8x16/16_view_modes_3d.png)

**17. 8. Results: ΔCp**

`ΔCp` 결과 화면.

![8. Results: ΔCp](nasa_tp1685/A4_sweep-30_trim_8x16/17_view_cp.png)

**18. 8. Results: Figures**

`Figures` 결과 화면.

![8. Results: Figures](nasa_tp1685/A4_sweep-30_trim_8x16/18_view_figures.png)

**요약**

**기준값**: TDT 풍동 실험 (NASA TP-1685) (REPORT 10).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% New wing
% written 2026-11-29 00:07:09  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         New wing
model         trim
mode          divergence
status        ok
error         none
elapsed_s     2.25
created       2026-11-29 00:07:09
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\nasa_tp1685_a4_sweep_30_trim_8x16\config_nasa_tp1685_a4_sweep_30_trim_8x16.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_nasa_tp1685_a4_sweep_30_trim_8x16

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz            6.08358, 28.9939, 42.0353, 85.401, 126.873, 159.261
summary.n_boxes                   128
summary.q_divergence              1832.323
summary.V_divergence              54.69504
summary.divergence_mode."mode 1"  1.0
summary.divergence_mode."mode 2"  -0.02247308
summary.divergence_mode."mode 3"  0.02245378
summary.divergence_mode."mode 4"  0.0004814449
summary.divergence_mode."mode 5"  -0.0004816005
summary.divergence_mode."mode 6"  -8.275173e-05

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                         file       kind                                                       title
          config_resolved.txt     config                                           "Resolved config"
                    modes.txt      modes                               "Mode shapes and frequencies"
                aero_mesh.txt  aero_mesh                                         "Aerodynamic boxes"
                       cp.txt         cp                                       "Steady dCp per mode"
```

<a id="nasa_tp1685-A4_sweep0_modal_8x16"></a>
### 고유진동: NASA TP-1685 A=4, 후퇴각 0°, 격자 8x16

*케이스 폴더*: `validation/nasa_tp1685` · *slug*: `nasa_tp1685/A4_sweep0_modal_8x16`

종횡비 4 평판, 후퇴각 0°, 패널 8x16.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_A4_sweep0_modal_8x16.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/nasa_tp1685/input/config_A4_sweep0_modal_8x16.txt - 모델 `modal` / 모드 `analysis`

![Studio 시작 화면](nasa_tp1685/A4_sweep0_modal_8x16/01_start.png)

**2. 1. Job: modal / analysis**

Job 단계에서 무엇을 계산할지(task 카드 **modal**)를 고르고, 어떻게 계산할지(method)를 `modal / analysis`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: modal / analysis](nasa_tp1685/A4_sweep0_modal_8x16/02_job.png)

**3. 2. Structure: Draw plate 선택**

**Draw plate**를 누르면 매개변수 평판(parametric plate)이 기본값으로 나타난다. 판은 MITC4 쉘 FE로 모달 해석된다.

![2. Structure: Draw plate 선택](nasa_tp1685/A4_sweep0_modal_8x16/03_plate0.png)

**4. 2. Structure: 평판 윤곽을 캔버스에 그린다**

Draw plate 도구로 루트 앞전에서 팁 뒷전 방향으로 끌어 대략적인 형상을 그린다. 정확한 값은 바로 다음에 숫자로 입력한다.

![2. Structure: 평판 윤곽을 캔버스에 그린다](nasa_tp1685/A4_sweep0_modal_8x16/04_plate_draw.png)

**5. 2. Structure: 정확한 치수 입력**

오른쪽 Inspector에 루트 앞전 0,0,0, 루트 코드 0.254 m, 팁 앞전 0.0,0.508,0, 팁 코드 0.254 m를 입력한다.

![2. Structure: 정확한 치수 입력](nasa_tp1685/A4_sweep0_modal_8x16/05_plate_fields.png)

**6. 2. Structure: 두께, 재료, 모드 수**

판 두께, 재료, 계산할 모드 수를 입력한다. 이 값들이 `thickness`, `material`, `nmodes` 키가 된다.

![2. Structure: 두께, 재료, 모드 수](nasa_tp1685/A4_sweep0_modal_8x16/06_plate_props.png)

**7. 3. Modal settings: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![3. Modal settings: 해석 조건과 옵션](nasa_tp1685/A4_sweep0_modal_8x16/07_analysis.png)

**8. 4. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다. (폼 컨트롤이 없는 키는 직접 추가: symmetry, mach, density)

![4. Run: 생성된 config](nasa_tp1685/A4_sweep0_modal_8x16/08_config.png)

**9. 4. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 1 warning(s), 11 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
warning	CFG-KEY-001	
Unknown key 'density' for model modal; it is ignored.
→ Did you mean 'material_density'?
	density	line 22
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
notice	CFG-DEFAULT-001	
```

![4. Run: 실행 전 점검 (Validate)](nasa_tp1685/A4_sweep0_modal_8x16/09_diag.png)

**10. 4. Run: 실행 결과**

실행이 끝났다: `nasa_tp1685_a4_sweep0_modal_8x16: done (1.8s)`. 로그는 Run log 탭에서 볼 수 있다.

![4. Run: 실행 결과](nasa_tp1685/A4_sweep0_modal_8x16/10_run_done.png)

**11. 5. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, Figures, Files.

![5. Results: 결과 첫 화면](nasa_tp1685/A4_sweep0_modal_8x16/11_results.png)

**12. 5. Results: Modes 3D**

`Modes 3D` 결과 화면.

![5. Results: Modes 3D](nasa_tp1685/A4_sweep0_modal_8x16/12_view_modes_3d.png)

**13. 5. Results: Figures**

`Figures` 결과 화면.

![5. Results: Figures](nasa_tp1685/A4_sweep0_modal_8x16/13_view_figures.png)

**14. 5. Results: Files**

`Files` 결과 화면.

![5. Results: Files](nasa_tp1685/A4_sweep0_modal_8x16/14_view_files.png)

**요약**

**기준값**: TDT 풍동 실험 (NASA TP-1685) (REPORT 10).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% New wing
% written 2026-11-29 00:07:56  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         New wing
model         modal
mode          analysis
status        ok
error         none
elapsed_s     1.16
created       2026-11-29 00:07:56
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\nasa_tp1685_a4_sweep0_modal_8x16\config_nasa_tp1685_a4_sweep0_modal_8x16.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_nasa_tp1685_a4_sweep0_modal_8x16

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz  7.5868, 32.2152, 47.6441, 105.85, 136.101, 206.788
summary.n_boxes         96
summary.nmodes          6

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                  file       kind                                                       title
   config_resolved.txt     config                                           "Resolved config"
             modes.txt      modes                               "Mode shapes and frequencies"
         aero_mesh.txt  aero_mesh                                         "Aerodynamic boxes"
  figures/geometry.png     figure  "Geometry: aero boxes, control surfaces, structural nodes"
     figures/modes.png     figure                                               "Mode shapes"
end
```

<a id="nasa_tp1685-A8_sweep-15_modal_8x16"></a>
### 고유진동: NASA TP-1685 A=8, 후퇴각 -15°, 격자 8x16

*케이스 폴더*: `validation/nasa_tp1685` · *slug*: `nasa_tp1685/A8_sweep-15_modal_8x16`

종횡비 8 평판, 후퇴각 -15°, 패널 8x16.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_A8_sweep-15_modal_8x16.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/nasa_tp1685/input/config_A8_sweep-15_modal_8x16.txt - 모델 `modal` / 모드 `analysis`

![Studio 시작 화면](nasa_tp1685/A8_sweep-15_modal_8x16/01_start.png)

**2. 1. Job: modal / analysis**

Job 단계에서 무엇을 계산할지(task 카드 **modal**)를 고르고, 어떻게 계산할지(method)를 `modal / analysis`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: modal / analysis](nasa_tp1685/A8_sweep-15_modal_8x16/02_job.png)

**3. 2. Structure: Draw plate 선택**

**Draw plate**를 누르면 매개변수 평판(parametric plate)이 기본값으로 나타난다. 판은 MITC4 쉘 FE로 모달 해석된다.

![2. Structure: Draw plate 선택](nasa_tp1685/A8_sweep-15_modal_8x16/03_plate0.png)

**4. 2. Structure: 평판 윤곽을 캔버스에 그린다**

Draw plate 도구로 루트 앞전에서 팁 뒷전 방향으로 끌어 대략적인 형상을 그린다. 정확한 값은 바로 다음에 숫자로 입력한다.

![2. Structure: 평판 윤곽을 캔버스에 그린다](nasa_tp1685/A8_sweep-15_modal_8x16/04_plate_draw.png)

**5. 2. Structure: 정확한 치수 입력**

오른쪽 Inspector에 루트 앞전 0,0,0, 루트 코드 0.127 m, 팁 앞전 -0.13611818975501033,0.508,0, 팁 코드 0.127 m를 입력한다.

![2. Structure: 정확한 치수 입력](nasa_tp1685/A8_sweep-15_modal_8x16/05_plate_fields.png)

**6. 2. Structure: 두께, 재료, 모드 수**

판 두께, 재료, 계산할 모드 수를 입력한다. 이 값들이 `thickness`, `material`, `nmodes` 키가 된다.

![2. Structure: 두께, 재료, 모드 수](nasa_tp1685/A8_sweep-15_modal_8x16/06_plate_props.png)

**7. 3. Modal settings: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![3. Modal settings: 해석 조건과 옵션](nasa_tp1685/A8_sweep-15_modal_8x16/07_analysis.png)

**8. 4. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다. (폼 컨트롤이 없는 키는 직접 추가: symmetry, mach, density)

![4. Run: 생성된 config](nasa_tp1685/A8_sweep-15_modal_8x16/08_config.png)

**9. 4. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 1 warning(s), 11 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
warning	CFG-KEY-001	
Unknown key 'density' for model modal; it is ignored.
→ Did you mean 'material_density'?
	density	line 22
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
notice	CFG-DEFAULT-001	
```

![4. Run: 실행 전 점검 (Validate)](nasa_tp1685/A8_sweep-15_modal_8x16/09_diag.png)

**10. 4. Run: 실행 결과**

실행이 끝났다: `nasa_tp1685_a8_sweep_15_modal_8x16: done (2s)`. 로그는 Run log 탭에서 볼 수 있다.

![4. Run: 실행 결과](nasa_tp1685/A8_sweep-15_modal_8x16/10_run_done.png)

**11. 5. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, Figures, Files.

![5. Results: 결과 첫 화면](nasa_tp1685/A8_sweep-15_modal_8x16/11_results.png)

**12. 5. Results: Modes 3D**

`Modes 3D` 결과 화면.

![5. Results: Modes 3D](nasa_tp1685/A8_sweep-15_modal_8x16/12_view_modes_3d.png)

**13. 5. Results: Figures**

`Figures` 결과 화면.

![5. Results: Figures](nasa_tp1685/A8_sweep-15_modal_8x16/13_view_figures.png)

**14. 5. Results: Files**

`Files` 결과 화면.

![5. Results: Files](nasa_tp1685/A8_sweep-15_modal_8x16/14_view_files.png)

**요약**

**기준값**: TDT 풍동 실험 (NASA TP-1685) (REPORT 10).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% New wing
% written 2026-11-29 00:08:43  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         New wing
model         modal
mode          analysis
status        ok
error         none
elapsed_s     1.21
created       2026-11-29 00:08:43
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\nasa_tp1685_a8_sweep_15_modal_8x16\config_nasa_tp1685_a8_sweep_15_modal_8x16.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_nasa_tp1685_a8_sweep_15_modal_8x16

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz  7.06803, 44.1403, 60.2843, 125.969, 186.755, 252.982
summary.n_boxes         96
summary.nmodes          6

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                  file       kind                                                       title
   config_resolved.txt     config                                           "Resolved config"
             modes.txt      modes                               "Mode shapes and frequencies"
         aero_mesh.txt  aero_mesh                                         "Aerodynamic boxes"
  figures/geometry.png     figure  "Geometry: aero boxes, control surfaces, structural nodes"
     figures/modes.png     figure                                               "Mode shapes"
end
```

<a id="nasa_tp1685-A8_sweep-15_trim_8x16"></a>
### 정적 공탄성 발산: NASA TP-1685 A=8, 후퇴각 -15°, 격자 8x16

*케이스 폴더*: `validation/nasa_tp1685` · *slug*: `nasa_tp1685/A8_sweep-15_trim_8x16`

종횡비 8 평판, 후퇴각 -15°, 패널 8x16.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_A8_sweep-15_trim_8x16.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/nasa_tp1685/input/config_A8_sweep-15_trim_8x16.txt - 모델 `trim` / 모드 `divergence`

![Studio 시작 화면](nasa_tp1685/A8_sweep-15_trim_8x16/01_start.png)

**2. 1. Job: trim / divergence**

Job 단계에서 무엇을 계산할지(task 카드 **trim**)를 고르고, 어떻게 계산할지(method)를 `trim / divergence`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: trim / divergence](nasa_tp1685/A8_sweep-15_trim_8x16/02_job.png)

**3. 2. Structure: Draw plate 선택**

**Draw plate**를 누르면 매개변수 평판(parametric plate)이 기본값으로 나타난다. 판은 MITC4 쉘 FE로 모달 해석된다.

![2. Structure: Draw plate 선택](nasa_tp1685/A8_sweep-15_trim_8x16/03_plate0.png)

**4. 2. Structure: 평판 윤곽을 캔버스에 그린다**

Draw plate 도구로 루트 앞전에서 팁 뒷전 방향으로 끌어 대략적인 형상을 그린다. 정확한 값은 바로 다음에 숫자로 입력한다.

![2. Structure: 평판 윤곽을 캔버스에 그린다](nasa_tp1685/A8_sweep-15_trim_8x16/04_plate_draw.png)

**5. 2. Structure: 정확한 치수 입력**

오른쪽 Inspector에 루트 앞전 0,0,0, 루트 코드 0.127 m, 팁 앞전 -0.13611818975501033,0.508,0, 팁 코드 0.127 m를 입력한다.

![2. Structure: 정확한 치수 입력](nasa_tp1685/A8_sweep-15_trim_8x16/05_plate_fields.png)

**6. 2. Structure: 두께, 재료, 모드 수**

판 두께, 재료, 계산할 모드 수를 입력한다. 이 값들이 `thickness`, `material`, `nmodes` 키가 된다.

![2. Structure: 두께, 재료, 모드 수](nasa_tp1685/A8_sweep-15_trim_8x16/06_plate_props.png)

**7. 3. Aero geometry: surface1 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface1 추가](nasa_tp1685/A8_sweep-15_trim_8x16/07_surface1_added.png)

**8. 3. Aero geometry: surface1 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `plate, 0,0,0,0.127, -0.13611818975501033,0.508,0,0.127, 8, 16`.

![3. Aero geometry: surface1 좌표와 패널 수 입력](nasa_tp1685/A8_sweep-15_trim_8x16/08_surface1_typed.png)

**9. 4. DLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. DLM panels](nasa_tp1685/A8_sweep-15_trim_8x16/09_dlm.png)

**10. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](nasa_tp1685/A8_sweep-15_trim_8x16/10_spline.png)

**11. 6. Trim conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Trim conditions: 해석 조건과 옵션](nasa_tp1685/A8_sweep-15_trim_8x16/11_analysis.png)

**12. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](nasa_tp1685/A8_sweep-15_trim_8x16/12_config.png)

**13. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 15 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	spline	
notice	CFG-DEFAULT-001	
aero_method not given; default 'auto' is used.
	aer
```

![7. Run: 실행 전 점검 (Validate)](nasa_tp1685/A8_sweep-15_trim_8x16/13_diag.png)

**14. 7. Run: 실행 결과**

실행이 끝났다: `nasa_tp1685_a8_sweep_15_trim_8x16: done (3s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](nasa_tp1685/A8_sweep-15_trim_8x16/14_run_done.png)

**15. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, ΔCp, Figures, Files.

![8. Results: 결과 첫 화면](nasa_tp1685/A8_sweep-15_trim_8x16/15_results.png)

**16. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](nasa_tp1685/A8_sweep-15_trim_8x16/16_view_modes_3d.png)

**17. 8. Results: ΔCp**

`ΔCp` 결과 화면.

![8. Results: ΔCp](nasa_tp1685/A8_sweep-15_trim_8x16/17_view_cp.png)

**18. 8. Results: Figures**

`Figures` 결과 화면.

![8. Results: Figures](nasa_tp1685/A8_sweep-15_trim_8x16/18_view_figures.png)

**요약**

**기준값**: TDT 풍동 실험 (NASA TP-1685) (REPORT 10).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% New wing
% written 2026-11-29 00:09:45  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         New wing
model         trim
mode          divergence
status        ok
error         none
elapsed_s     2.28
created       2026-11-29 00:09:45
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\nasa_tp1685_a8_sweep_15_trim_8x16\config_nasa_tp1685_a8_sweep_15_trim_8x16.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_nasa_tp1685_a8_sweep_15_trim_8x16

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz            7.06803, 44.1403, 60.2843, 125.969, 186.755, 252.982
summary.n_boxes                   128
summary.q_divergence              2738.266
summary.V_divergence              66.86283
summary.divergence_mode."mode 1"  1.0
summary.divergence_mode."mode 2"  -0.0120308
summary.divergence_mode."mode 3"  0.01483224
summary.divergence_mode."mode 4"  -0.0003075482
summary.divergence_mode."mode 5"  -0.0004101194
summary.divergence_mode."mode 6"  0.0001648205

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                         file       kind                                                       title
          config_resolved.txt     config                                           "Resolved config"
                    modes.txt      modes                               "Mode shapes and frequencies"
                aero_mesh.txt  aero_mesh                                         "Aerodynamic boxes"
                       cp.txt         cp                                       "Steady dCp per mode"
```

<a id="nasa_tp1685-A8_sweep-30_modal_8x16"></a>
### 고유진동: NASA TP-1685 A=8, 후퇴각 -30°, 격자 8x16

*케이스 폴더*: `validation/nasa_tp1685` · *slug*: `nasa_tp1685/A8_sweep-30_modal_8x16`

종횡비 8 평판, 후퇴각 -30°, 패널 8x16.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_A8_sweep-30_modal_8x16.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/nasa_tp1685/input/config_A8_sweep-30_modal_8x16.txt - 모델 `modal` / 모드 `analysis`

![Studio 시작 화면](nasa_tp1685/A8_sweep-30_modal_8x16/01_start.png)

**2. 1. Job: modal / analysis**

Job 단계에서 무엇을 계산할지(task 카드 **modal**)를 고르고, 어떻게 계산할지(method)를 `modal / analysis`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: modal / analysis](nasa_tp1685/A8_sweep-30_modal_8x16/02_job.png)

**3. 2. Structure: Draw plate 선택**

**Draw plate**를 누르면 매개변수 평판(parametric plate)이 기본값으로 나타난다. 판은 MITC4 쉘 FE로 모달 해석된다.

![2. Structure: Draw plate 선택](nasa_tp1685/A8_sweep-30_modal_8x16/03_plate0.png)

**4. 2. Structure: 평판 윤곽을 캔버스에 그린다**

Draw plate 도구로 루트 앞전에서 팁 뒷전 방향으로 끌어 대략적인 형상을 그린다. 정확한 값은 바로 다음에 숫자로 입력한다.

![2. Structure: 평판 윤곽을 캔버스에 그린다](nasa_tp1685/A8_sweep-30_modal_8x16/04_plate_draw.png)

**5. 2. Structure: 정확한 치수 입력**

오른쪽 Inspector에 루트 앞전 0,0,0, 루트 코드 0.127 m, 팁 앞전 -0.2932939367483299,0.508,0, 팁 코드 0.127 m를 입력한다.

![2. Structure: 정확한 치수 입력](nasa_tp1685/A8_sweep-30_modal_8x16/05_plate_fields.png)

**6. 2. Structure: 두께, 재료, 모드 수**

판 두께, 재료, 계산할 모드 수를 입력한다. 이 값들이 `thickness`, `material`, `nmodes` 키가 된다.

![2. Structure: 두께, 재료, 모드 수](nasa_tp1685/A8_sweep-30_modal_8x16/06_plate_props.png)

**7. 3. Modal settings: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![3. Modal settings: 해석 조건과 옵션](nasa_tp1685/A8_sweep-30_modal_8x16/07_analysis.png)

**8. 4. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다. (폼 컨트롤이 없는 키는 직접 추가: symmetry, mach, density)

![4. Run: 생성된 config](nasa_tp1685/A8_sweep-30_modal_8x16/08_config.png)

**9. 4. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 1 warning(s), 11 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
warning	CFG-KEY-001	
Unknown key 'density' for model modal; it is ignored.
→ Did you mean 'material_density'?
	density	line 22
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
notice	CFG-DEFAULT-001	
```

![4. Run: 실행 전 점검 (Validate)](nasa_tp1685/A8_sweep-30_modal_8x16/09_diag.png)

**10. 4. Run: 실행 결과**

실행이 끝났다: `nasa_tp1685_a8_sweep_30_modal_8x16: done (1.9s)`. 로그는 Run log 탭에서 볼 수 있다.

![4. Run: 실행 결과](nasa_tp1685/A8_sweep-30_modal_8x16/10_run_done.png)

**11. 5. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, Figures, Files.

![5. Results: 결과 첫 화면](nasa_tp1685/A8_sweep-30_modal_8x16/11_results.png)

**12. 5. Results: Modes 3D**

`Modes 3D` 결과 화면.

![5. Results: Modes 3D](nasa_tp1685/A8_sweep-30_modal_8x16/12_view_modes_3d.png)

**13. 5. Results: Figures**

`Figures` 결과 화면.

![5. Results: Figures](nasa_tp1685/A8_sweep-30_modal_8x16/13_view_figures.png)

**14. 5. Results: Files**

`Files` 결과 화면.

![5. Results: Files](nasa_tp1685/A8_sweep-30_modal_8x16/14_view_files.png)

**요약**

**기준값**: TDT 풍동 실험 (NASA TP-1685) (REPORT 10).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% New wing
% written 2026-11-29 00:10:32  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         New wing
model         modal
mode          analysis
status        ok
error         none
elapsed_s     1.17
created       2026-11-29 00:10:32
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\nasa_tp1685_a8_sweep_30_modal_8x16\config_nasa_tp1685_a8_sweep_30_modal_8x16.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_nasa_tp1685_a8_sweep_30_modal_8x16

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz  5.82917, 36.0826, 60.6803, 102.454, 186.433, 204.976
summary.n_boxes         96
summary.nmodes          6

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                  file       kind                                                       title
   config_resolved.txt     config                                           "Resolved config"
             modes.txt      modes                               "Mode shapes and frequencies"
         aero_mesh.txt  aero_mesh                                         "Aerodynamic boxes"
  figures/geometry.png     figure  "Geometry: aero boxes, control surfaces, structural nodes"
     figures/modes.png     figure                                               "Mode shapes"
end
```

<a id="nasa_tp1685-A8_sweep-30_trim_8x16"></a>
### 정적 공탄성 발산: NASA TP-1685 A=8, 후퇴각 -30°, 격자 8x16

*케이스 폴더*: `validation/nasa_tp1685` · *slug*: `nasa_tp1685/A8_sweep-30_trim_8x16`

종횡비 8 평판, 후퇴각 -30°, 패널 8x16.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_A8_sweep-30_trim_8x16.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/nasa_tp1685/input/config_A8_sweep-30_trim_8x16.txt - 모델 `trim` / 모드 `divergence`

![Studio 시작 화면](nasa_tp1685/A8_sweep-30_trim_8x16/01_start.png)

**2. 1. Job: trim / divergence**

Job 단계에서 무엇을 계산할지(task 카드 **trim**)를 고르고, 어떻게 계산할지(method)를 `trim / divergence`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: trim / divergence](nasa_tp1685/A8_sweep-30_trim_8x16/02_job.png)

**3. 2. Structure: Draw plate 선택**

**Draw plate**를 누르면 매개변수 평판(parametric plate)이 기본값으로 나타난다. 판은 MITC4 쉘 FE로 모달 해석된다.

![2. Structure: Draw plate 선택](nasa_tp1685/A8_sweep-30_trim_8x16/03_plate0.png)

**4. 2. Structure: 평판 윤곽을 캔버스에 그린다**

Draw plate 도구로 루트 앞전에서 팁 뒷전 방향으로 끌어 대략적인 형상을 그린다. 정확한 값은 바로 다음에 숫자로 입력한다.

![2. Structure: 평판 윤곽을 캔버스에 그린다](nasa_tp1685/A8_sweep-30_trim_8x16/04_plate_draw.png)

**5. 2. Structure: 정확한 치수 입력**

오른쪽 Inspector에 루트 앞전 0,0,0, 루트 코드 0.127 m, 팁 앞전 -0.2932939367483299,0.508,0, 팁 코드 0.127 m를 입력한다.

![2. Structure: 정확한 치수 입력](nasa_tp1685/A8_sweep-30_trim_8x16/05_plate_fields.png)

**6. 2. Structure: 두께, 재료, 모드 수**

판 두께, 재료, 계산할 모드 수를 입력한다. 이 값들이 `thickness`, `material`, `nmodes` 키가 된다.

![2. Structure: 두께, 재료, 모드 수](nasa_tp1685/A8_sweep-30_trim_8x16/06_plate_props.png)

**7. 3. Aero geometry: surface1 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface1 추가](nasa_tp1685/A8_sweep-30_trim_8x16/07_surface1_added.png)

**8. 3. Aero geometry: surface1 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `plate, 0,0,0,0.127, -0.2932939367483299,0.508,0,0.127, 8, 16`.

![3. Aero geometry: surface1 좌표와 패널 수 입력](nasa_tp1685/A8_sweep-30_trim_8x16/08_surface1_typed.png)

**9. 4. DLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. DLM panels](nasa_tp1685/A8_sweep-30_trim_8x16/09_dlm.png)

**10. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](nasa_tp1685/A8_sweep-30_trim_8x16/10_spline.png)

**11. 6. Trim conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Trim conditions: 해석 조건과 옵션](nasa_tp1685/A8_sweep-30_trim_8x16/11_analysis.png)

**12. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](nasa_tp1685/A8_sweep-30_trim_8x16/12_config.png)

**13. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 15 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	spline	
notice	CFG-DEFAULT-001	
aero_method not given; default 'auto' is used.
	aer
```

![7. Run: 실행 전 점검 (Validate)](nasa_tp1685/A8_sweep-30_trim_8x16/13_diag.png)

**14. 7. Run: 실행 결과**

실행이 끝났다: `nasa_tp1685_a8_sweep_30_trim_8x16: done (3s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](nasa_tp1685/A8_sweep-30_trim_8x16/14_run_done.png)

**15. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, ΔCp, Figures, Files.

![8. Results: 결과 첫 화면](nasa_tp1685/A8_sweep-30_trim_8x16/15_results.png)

**16. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](nasa_tp1685/A8_sweep-30_trim_8x16/16_view_modes_3d.png)

**17. 8. Results: ΔCp**

`ΔCp` 결과 화면.

![8. Results: ΔCp](nasa_tp1685/A8_sweep-30_trim_8x16/17_view_cp.png)

**18. 8. Results: Figures**

`Figures` 결과 화면.

![8. Results: Figures](nasa_tp1685/A8_sweep-30_trim_8x16/18_view_figures.png)

**요약**

**기준값**: TDT 풍동 실험 (NASA TP-1685) (REPORT 10).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% New wing
% written 2026-11-29 00:11:34  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         New wing
model         trim
mode          divergence
status        ok
error         none
elapsed_s     2.26
created       2026-11-29 00:11:34
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\nasa_tp1685_a8_sweep_30_trim_8x16\config_nasa_tp1685_a8_sweep_30_trim_8x16.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_nasa_tp1685_a8_sweep_30_trim_8x16

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz            5.82917, 36.0826, 60.6803, 102.454, 186.433, 204.976
summary.n_boxes                   128
summary.q_divergence              1355.58
summary.V_divergence              47.04457
summary.divergence_mode."mode 1"  1.0
summary.divergence_mode."mode 2"  0.01165757
summary.divergence_mode."mode 3"  -0.009911328
summary.divergence_mode."mode 4"  0.00026395
summary.divergence_mode."mode 5"  -0.0002912914
summary.divergence_mode."mode 6"  0.0001748056

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                         file       kind                                                       title
          config_resolved.txt     config                                           "Resolved config"
                    modes.txt      modes                               "Mode shapes and frequencies"
                aero_mesh.txt  aero_mesh                                         "Aerodynamic boxes"
                       cp.txt         cp                                       "Steady dCp per mode"
```

<a id="nasa_tp1685-A8_sweep-7.5_flutter_8x16"></a>
### PK 플러터: NASA TP-1685 A=8, 후퇴각 -7.5°, 격자 8x16

*케이스 폴더*: `validation/nasa_tp1685` · *slug*: `nasa_tp1685/A8_sweep-7.5_flutter_8x16`

종횡비 8 평판, 후퇴각 -7.5°, 패널 8x16.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_A8_sweep-7.5_flutter_8x16.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/nasa_tp1685/input/config_A8_sweep-7.5_flutter_8x16.txt - 모델 `flutter` / 모드 `pk`

![Studio 시작 화면](nasa_tp1685/A8_sweep-7.5_flutter_8x16/01_start.png)

**2. 1. Job: flutter / pk**

Job 단계에서 무엇을 계산할지(task 카드 **flutter**)를 고르고, 어떻게 계산할지(method)를 `flutter / pk`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: flutter / pk](nasa_tp1685/A8_sweep-7.5_flutter_8x16/02_job.png)

**3. 2. Structure: Draw plate 선택**

**Draw plate**를 누르면 매개변수 평판(parametric plate)이 기본값으로 나타난다. 판은 MITC4 쉘 FE로 모달 해석된다.

![2. Structure: Draw plate 선택](nasa_tp1685/A8_sweep-7.5_flutter_8x16/03_plate0.png)

**4. 2. Structure: 평판 윤곽을 캔버스에 그린다**

Draw plate 도구로 루트 앞전에서 팁 뒷전 방향으로 끌어 대략적인 형상을 그린다. 정확한 값은 바로 다음에 숫자로 입력한다.

![2. Structure: 평판 윤곽을 캔버스에 그린다](nasa_tp1685/A8_sweep-7.5_flutter_8x16/04_plate_draw.png)

**5. 2. Structure: 정확한 치수 입력**

오른쪽 Inspector에 루트 앞전 0,0,0, 루트 코드 0.127 m, 팁 앞전 -0.06687946877439709,0.508,0, 팁 코드 0.127 m를 입력한다.

![2. Structure: 정확한 치수 입력](nasa_tp1685/A8_sweep-7.5_flutter_8x16/05_plate_fields.png)

**6. 2. Structure: 두께, 재료, 모드 수**

판 두께, 재료, 계산할 모드 수를 입력한다. 이 값들이 `thickness`, `material`, `nmodes` 키가 된다.

![2. Structure: 두께, 재료, 모드 수](nasa_tp1685/A8_sweep-7.5_flutter_8x16/06_plate_props.png)

**7. 3. Aero geometry: surface1 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface1 추가](nasa_tp1685/A8_sweep-7.5_flutter_8x16/07_surface1_added.png)

**8. 3. Aero geometry: surface1 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `plate, 0,0,0,0.127, -0.06687946877439709,0.508,0,0.127, 8, 16`.

![3. Aero geometry: surface1 좌표와 패널 수 입력](nasa_tp1685/A8_sweep-7.5_flutter_8x16/08_surface1_typed.png)

**9. 4. DLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. DLM panels](nasa_tp1685/A8_sweep-7.5_flutter_8x16/09_dlm.png)

**10. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](nasa_tp1685/A8_sweep-7.5_flutter_8x16/10_spline.png)

**11. 6. Flight conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Flight conditions: 해석 조건과 옵션](nasa_tp1685/A8_sweep-7.5_flutter_8x16/11_analysis.png)

**12. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](nasa_tp1685/A8_sweep-7.5_flutter_8x16/12_config.png)

**13. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 12 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	spline	
notice	CFG-DEFAULT-001	
aero_method not given; default 'auto' is used.
	aero_method	
notice	CFG-DEFAULT-001	
nlag not given; default 4 is used.
	nlag	
notice	CFG-DEFAULT-001	
length_scale not given; default
```

![7. Run: 실행 전 점검 (Validate)](nasa_tp1685/A8_sweep-7.5_flutter_8x16/13_diag.png)

**14. 7. Run: 실행 결과**

실행이 끝났다: `nasa_tp1685_a8_sweep_7_5_flutter_8x16: done (15.4s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](nasa_tp1685/A8_sweep-7.5_flutter_8x16/14_run_done.png)

**15. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, ΔCp, Flutter, Figures, Files.

![8. Results: 결과 첫 화면](nasa_tp1685/A8_sweep-7.5_flutter_8x16/15_results.png)

**16. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](nasa_tp1685/A8_sweep-7.5_flutter_8x16/16_view_modes_3d.png)

**17. 8. Results: ΔCp**

`ΔCp` 결과 화면.

![8. Results: ΔCp](nasa_tp1685/A8_sweep-7.5_flutter_8x16/17_view_cp.png)

**18. 8. Results: Flutter**

`Flutter` 결과 화면.

![8. Results: Flutter](nasa_tp1685/A8_sweep-7.5_flutter_8x16/18_view_flutter.png)

**요약**

**기준값**: TDT 풍동 실험 (NASA TP-1685) (REPORT 10).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% New wing
% written 2026-11-29 00:12:49  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         New wing
model         flutter
mode          pk
status        ok
error         none
elapsed_s     14.6
created       2026-11-29 00:12:49
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\nasa_tp1685_a8_sweep_7_5_flutter_8x16\config_nasa_tp1685_a8_sweep_7_5_flutter_8x16.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_nasa_tp1685_a8_sweep_7_5_flutter_8x16

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz            7.39002, 46.4786, 59.9084, 132.877, 186.005, 268.331
summary.n_boxes                   128
summary.density                   1.225
summary.flutter_pk_converged      true
summary.flutter_pk.kind           flutter
summary.flutter_pk.velocity       69.72452
summary.flutter_pk.freq_hz        49.46985
summary.flutter_pk.mode           3
summary.V_divergence              83.79806
summary.divergence_mode."mode 1"  1.0
summary.divergence_mode."mode 2"  -0.01399059
summary.divergence_mode."mode 3"  0.01577312
summary.divergence_mode."mode 4"  -0.0003909618
summary.divergence_mode."mode 5"  -0.0004088872
summary.divergence_mode."mode 6"  0.0001650751

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
```

<a id="nasa_tp1685-A8_sweep-7.5_modal_8x16"></a>
### 고유진동: NASA TP-1685 A=8, 후퇴각 -7.5°, 격자 8x16

*케이스 폴더*: `validation/nasa_tp1685` · *slug*: `nasa_tp1685/A8_sweep-7.5_modal_8x16`

종횡비 8 평판, 후퇴각 -7.5°, 패널 8x16.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_A8_sweep-7.5_modal_8x16.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/nasa_tp1685/input/config_A8_sweep-7.5_modal_8x16.txt - 모델 `modal` / 모드 `analysis`

![Studio 시작 화면](nasa_tp1685/A8_sweep-7.5_modal_8x16/01_start.png)

**2. 1. Job: modal / analysis**

Job 단계에서 무엇을 계산할지(task 카드 **modal**)를 고르고, 어떻게 계산할지(method)를 `modal / analysis`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: modal / analysis](nasa_tp1685/A8_sweep-7.5_modal_8x16/02_job.png)

**3. 2. Structure: Draw plate 선택**

**Draw plate**를 누르면 매개변수 평판(parametric plate)이 기본값으로 나타난다. 판은 MITC4 쉘 FE로 모달 해석된다.

![2. Structure: Draw plate 선택](nasa_tp1685/A8_sweep-7.5_modal_8x16/03_plate0.png)

**4. 2. Structure: 평판 윤곽을 캔버스에 그린다**

Draw plate 도구로 루트 앞전에서 팁 뒷전 방향으로 끌어 대략적인 형상을 그린다. 정확한 값은 바로 다음에 숫자로 입력한다.

![2. Structure: 평판 윤곽을 캔버스에 그린다](nasa_tp1685/A8_sweep-7.5_modal_8x16/04_plate_draw.png)

**5. 2. Structure: 정확한 치수 입력**

오른쪽 Inspector에 루트 앞전 0,0,0, 루트 코드 0.127 m, 팁 앞전 -0.06687946877439709,0.508,0, 팁 코드 0.127 m를 입력한다.

![2. Structure: 정확한 치수 입력](nasa_tp1685/A8_sweep-7.5_modal_8x16/05_plate_fields.png)

**6. 2. Structure: 두께, 재료, 모드 수**

판 두께, 재료, 계산할 모드 수를 입력한다. 이 값들이 `thickness`, `material`, `nmodes` 키가 된다.

![2. Structure: 두께, 재료, 모드 수](nasa_tp1685/A8_sweep-7.5_modal_8x16/06_plate_props.png)

**7. 3. Modal settings: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![3. Modal settings: 해석 조건과 옵션](nasa_tp1685/A8_sweep-7.5_modal_8x16/07_analysis.png)

**8. 4. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다. (폼 컨트롤이 없는 키는 직접 추가: symmetry, mach, density)

![4. Run: 생성된 config](nasa_tp1685/A8_sweep-7.5_modal_8x16/08_config.png)

**9. 4. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 1 warning(s), 11 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
warning	CFG-KEY-001	
Unknown key 'density' for model modal; it is ignored.
→ Did you mean 'material_density'?
	density	line 22
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
notice	CFG-DEFAULT-001	
```

![4. Run: 실행 전 점검 (Validate)](nasa_tp1685/A8_sweep-7.5_modal_8x16/09_diag.png)

**10. 4. Run: 실행 결과**

실행이 끝났다: `nasa_tp1685_a8_sweep_7_5_modal_8x16: done (1.9s)`. 로그는 Run log 탭에서 볼 수 있다.

![4. Run: 실행 결과](nasa_tp1685/A8_sweep-7.5_modal_8x16/10_run_done.png)

**11. 5. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, Figures, Files.

![5. Results: 결과 첫 화면](nasa_tp1685/A8_sweep-7.5_modal_8x16/11_results.png)

**12. 5. Results: Modes 3D**

`Modes 3D` 결과 화면.

![5. Results: Modes 3D](nasa_tp1685/A8_sweep-7.5_modal_8x16/12_view_modes_3d.png)

**13. 5. Results: Figures**

`Figures` 결과 화면.

![5. Results: Figures](nasa_tp1685/A8_sweep-7.5_modal_8x16/13_view_figures.png)

**14. 5. Results: Files**

`Files` 결과 화면.

![5. Results: Files](nasa_tp1685/A8_sweep-7.5_modal_8x16/14_view_files.png)

**요약**

**기준값**: TDT 풍동 실험 (NASA TP-1685) (REPORT 10).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% New wing
% written 2026-11-29 00:13:36  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         New wing
model         modal
mode          analysis
status        ok
error         none
elapsed_s     1.17
created       2026-11-29 00:13:36
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\nasa_tp1685_a8_sweep_7_5_modal_8x16\config_nasa_tp1685_a8_sweep_7_5_modal_8x16.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_nasa_tp1685_a8_sweep_7_5_modal_8x16

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz  7.39002, 46.4786, 59.9084, 132.877, 186.005, 268.331
summary.n_boxes         96
summary.nmodes          6

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                  file       kind                                                       title
   config_resolved.txt     config                                           "Resolved config"
             modes.txt      modes                               "Mode shapes and frequencies"
         aero_mesh.txt  aero_mesh                                         "Aerodynamic boxes"
  figures/geometry.png     figure  "Geometry: aero boxes, control surfaces, structural nodes"
     figures/modes.png     figure                                               "Mode shapes"
end
```

<a id="nasa_tp1685-A8_sweep0_flutter_8x16"></a>
### PK 플러터: NASA TP-1685 A=8, 후퇴각 0°, 격자 8x16

*케이스 폴더*: `validation/nasa_tp1685` · *slug*: `nasa_tp1685/A8_sweep0_flutter_8x16`

종횡비 8 평판, 후퇴각 0°, 패널 8x16.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_A8_sweep0_flutter_8x16.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/nasa_tp1685/input/config_A8_sweep0_flutter_8x16.txt - 모델 `flutter` / 모드 `pk`

![Studio 시작 화면](nasa_tp1685/A8_sweep0_flutter_8x16/01_start.png)

**2. 1. Job: flutter / pk**

Job 단계에서 무엇을 계산할지(task 카드 **flutter**)를 고르고, 어떻게 계산할지(method)를 `flutter / pk`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: flutter / pk](nasa_tp1685/A8_sweep0_flutter_8x16/02_job.png)

**3. 2. Structure: Draw plate 선택**

**Draw plate**를 누르면 매개변수 평판(parametric plate)이 기본값으로 나타난다. 판은 MITC4 쉘 FE로 모달 해석된다.

![2. Structure: Draw plate 선택](nasa_tp1685/A8_sweep0_flutter_8x16/03_plate0.png)

**4. 2. Structure: 평판 윤곽을 캔버스에 그린다**

Draw plate 도구로 루트 앞전에서 팁 뒷전 방향으로 끌어 대략적인 형상을 그린다. 정확한 값은 바로 다음에 숫자로 입력한다.

![2. Structure: 평판 윤곽을 캔버스에 그린다](nasa_tp1685/A8_sweep0_flutter_8x16/04_plate_draw.png)

**5. 2. Structure: 정확한 치수 입력**

오른쪽 Inspector에 루트 앞전 0,0,0, 루트 코드 0.127 m, 팁 앞전 0.0,0.508,0, 팁 코드 0.127 m를 입력한다.

![2. Structure: 정확한 치수 입력](nasa_tp1685/A8_sweep0_flutter_8x16/05_plate_fields.png)

**6. 2. Structure: 두께, 재료, 모드 수**

판 두께, 재료, 계산할 모드 수를 입력한다. 이 값들이 `thickness`, `material`, `nmodes` 키가 된다.

![2. Structure: 두께, 재료, 모드 수](nasa_tp1685/A8_sweep0_flutter_8x16/06_plate_props.png)

**7. 3. Aero geometry: surface1 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface1 추가](nasa_tp1685/A8_sweep0_flutter_8x16/07_surface1_added.png)

**8. 3. Aero geometry: surface1 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `plate, 0,0,0,0.127, 0.0,0.508,0,0.127, 8, 16`.

![3. Aero geometry: surface1 좌표와 패널 수 입력](nasa_tp1685/A8_sweep0_flutter_8x16/08_surface1_typed.png)

**9. 4. DLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. DLM panels](nasa_tp1685/A8_sweep0_flutter_8x16/09_dlm.png)

**10. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](nasa_tp1685/A8_sweep0_flutter_8x16/10_spline.png)

**11. 6. Flight conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Flight conditions: 해석 조건과 옵션](nasa_tp1685/A8_sweep0_flutter_8x16/11_analysis.png)

**12. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](nasa_tp1685/A8_sweep0_flutter_8x16/12_config.png)

**13. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 12 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	spline	
notice	CFG-DEFAULT-001	
aero_method not given; default 'auto' is used.
	aero_method	
notice	CFG-DEFAULT-001	
nlag not given; default 4 is used.
	nlag	
notice	CFG-DEFAULT-001	
length_scale not given; default
```

![7. Run: 실행 전 점검 (Validate)](nasa_tp1685/A8_sweep0_flutter_8x16/13_diag.png)

**14. 7. Run: 실행 결과**

실행이 끝났다: `nasa_tp1685_a8_sweep0_flutter_8x16: done (15s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](nasa_tp1685/A8_sweep0_flutter_8x16/14_run_done.png)

**15. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, ΔCp, Flutter, Figures, Files.

![8. Results: 결과 첫 화면](nasa_tp1685/A8_sweep0_flutter_8x16/15_results.png)

**16. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](nasa_tp1685/A8_sweep0_flutter_8x16/16_view_modes_3d.png)

**17. 8. Results: ΔCp**

`ΔCp` 결과 화면.

![8. Results: ΔCp](nasa_tp1685/A8_sweep0_flutter_8x16/17_view_cp.png)

**18. 8. Results: Flutter**

`Flutter` 결과 화면.

![8. Results: Flutter](nasa_tp1685/A8_sweep0_flutter_8x16/18_view_flutter.png)

**요약**

**기준값**: TDT 풍동 실험 (NASA TP-1685) (REPORT 10).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% New wing
% written 2026-11-29 00:14:50  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         New wing
model         flutter
mode          pk
status        ok
error         none
elapsed_s     14.25
created       2026-11-29 00:14:50
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\nasa_tp1685_a8_sweep0_flutter_8x16\config_nasa_tp1685_a8_sweep0_flutter_8x16.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_nasa_tp1685_a8_sweep0_flutter_8x16

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz            7.49821, 47.3158, 59.7281, 135.339, 185.613, 274.149
summary.n_boxes                   128
summary.density                   1.225
summary.flutter_pk_converged      true
summary.flutter_pk.kind           flutter
summary.flutter_pk.velocity       106.0656
summary.flutter_pk.freq_hz        32.22097
summary.flutter_pk.mode           2
summary.V_divergence              123.3614
summary.divergence_mode."mode 1"  1.0
summary.divergence_mode."mode 2"  -0.01727537
summary.divergence_mode."mode 3"  0.01421889
summary.divergence_mode."mode 4"  -0.0005452959
summary.divergence_mode."mode 5"  -0.0002518041
summary.divergence_mode."mode 6"  0.0001723295

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
```

<a id="nasa_tp1685-A8_sweep0_modal_8x16"></a>
### 고유진동: NASA TP-1685 A=8, 후퇴각 0°, 격자 8x16

*케이스 폴더*: `validation/nasa_tp1685` · *slug*: `nasa_tp1685/A8_sweep0_modal_8x16`

종횡비 8 평판, 후퇴각 0°, 패널 8x16.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_A8_sweep0_modal_8x16.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/nasa_tp1685/input/config_A8_sweep0_modal_8x16.txt - 모델 `modal` / 모드 `analysis`

![Studio 시작 화면](nasa_tp1685/A8_sweep0_modal_8x16/01_start.png)

**2. 1. Job: modal / analysis**

Job 단계에서 무엇을 계산할지(task 카드 **modal**)를 고르고, 어떻게 계산할지(method)를 `modal / analysis`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: modal / analysis](nasa_tp1685/A8_sweep0_modal_8x16/02_job.png)

**3. 2. Structure: Draw plate 선택**

**Draw plate**를 누르면 매개변수 평판(parametric plate)이 기본값으로 나타난다. 판은 MITC4 쉘 FE로 모달 해석된다.

![2. Structure: Draw plate 선택](nasa_tp1685/A8_sweep0_modal_8x16/03_plate0.png)

**4. 2. Structure: 평판 윤곽을 캔버스에 그린다**

Draw plate 도구로 루트 앞전에서 팁 뒷전 방향으로 끌어 대략적인 형상을 그린다. 정확한 값은 바로 다음에 숫자로 입력한다.

![2. Structure: 평판 윤곽을 캔버스에 그린다](nasa_tp1685/A8_sweep0_modal_8x16/04_plate_draw.png)

**5. 2. Structure: 정확한 치수 입력**

오른쪽 Inspector에 루트 앞전 0,0,0, 루트 코드 0.127 m, 팁 앞전 0.0,0.508,0, 팁 코드 0.127 m를 입력한다.

![2. Structure: 정확한 치수 입력](nasa_tp1685/A8_sweep0_modal_8x16/05_plate_fields.png)

**6. 2. Structure: 두께, 재료, 모드 수**

판 두께, 재료, 계산할 모드 수를 입력한다. 이 값들이 `thickness`, `material`, `nmodes` 키가 된다.

![2. Structure: 두께, 재료, 모드 수](nasa_tp1685/A8_sweep0_modal_8x16/06_plate_props.png)

**7. 3. Modal settings: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![3. Modal settings: 해석 조건과 옵션](nasa_tp1685/A8_sweep0_modal_8x16/07_analysis.png)

**8. 4. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다. (폼 컨트롤이 없는 키는 직접 추가: symmetry, mach, density)

![4. Run: 생성된 config](nasa_tp1685/A8_sweep0_modal_8x16/08_config.png)

**9. 4. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 1 warning(s), 11 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
warning	CFG-KEY-001	
Unknown key 'density' for model modal; it is ignored.
→ Did you mean 'material_density'?
	density	line 22
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
notice	CFG-DEFAULT-001	
```

![4. Run: 실행 전 점검 (Validate)](nasa_tp1685/A8_sweep0_modal_8x16/09_diag.png)

**10. 4. Run: 실행 결과**

실행이 끝났다: `nasa_tp1685_a8_sweep0_modal_8x16: done (2.1s)`. 로그는 Run log 탭에서 볼 수 있다.

![4. Run: 실행 결과](nasa_tp1685/A8_sweep0_modal_8x16/10_run_done.png)

**11. 5. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, Figures, Files.

![5. Results: 결과 첫 화면](nasa_tp1685/A8_sweep0_modal_8x16/11_results.png)

**12. 5. Results: Modes 3D**

`Modes 3D` 결과 화면.

![5. Results: Modes 3D](nasa_tp1685/A8_sweep0_modal_8x16/12_view_modes_3d.png)

**13. 5. Results: Figures**

`Figures` 결과 화면.

![5. Results: Figures](nasa_tp1685/A8_sweep0_modal_8x16/13_view_figures.png)

**14. 5. Results: Files**

`Files` 결과 화면.

![5. Results: Files](nasa_tp1685/A8_sweep0_modal_8x16/14_view_files.png)

**요약**

**기준값**: TDT 풍동 실험 (NASA TP-1685) (REPORT 10).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% New wing
% written 2026-11-29 00:15:38  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         New wing
model         modal
mode          analysis
status        ok
error         none
elapsed_s     1.3
created       2026-11-29 00:15:38
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\nasa_tp1685_a8_sweep0_modal_8x16\config_nasa_tp1685_a8_sweep0_modal_8x16.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_nasa_tp1685_a8_sweep0_modal_8x16

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz  7.49821, 47.3158, 59.7281, 135.339, 185.613, 274.149
summary.n_boxes         96
summary.nmodes          6

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                  file       kind                                                       title
   config_resolved.txt     config                                           "Resolved config"
             modes.txt      modes                               "Mode shapes and frequencies"
         aero_mesh.txt  aero_mesh                                         "Aerodynamic boxes"
  figures/geometry.png     figure  "Geometry: aero boxes, control surfaces, structural nodes"
     figures/modes.png     figure                                               "Mode shapes"
end
```

<a id="nasa_tp1685-divergence_sweep15"></a>
### 정적 공탄성 발산: NASA TP-1685 전진익 평판

*케이스 폴더*: `validation/nasa_tp1685` · *slug*: `nasa_tp1685/divergence_sweep15`

판 FE + DLM의 발산 동압.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_A4_sweep-15_trim_8x16.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/nasa_tp1685/input/config_A4_sweep-15_trim_8x16.txt - 모델 `trim` / 모드 `divergence`

![Studio 시작 화면](nasa_tp1685/divergence_sweep15/01_start.png)

**2. 1. Job: trim / divergence**

Job 단계에서 무엇을 계산할지(task 카드 **trim**)를 고르고, 어떻게 계산할지(method)를 `trim / divergence`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: trim / divergence](nasa_tp1685/divergence_sweep15/02_job.png)

**3. 2. Structure: Draw plate 선택**

**Draw plate**를 누르면 매개변수 평판(parametric plate)이 기본값으로 나타난다. 판은 MITC4 쉘 FE로 모달 해석된다.

![2. Structure: Draw plate 선택](nasa_tp1685/divergence_sweep15/03_plate0.png)

**4. 2. Structure: 평판 윤곽을 캔버스에 그린다**

Draw plate 도구로 루트 앞전에서 팁 뒷전 방향으로 끌어 대략적인 형상을 그린다. 정확한 값은 바로 다음에 숫자로 입력한다.

![2. Structure: 평판 윤곽을 캔버스에 그린다](nasa_tp1685/divergence_sweep15/04_plate_draw.png)

**5. 2. Structure: 정확한 치수 입력**

오른쪽 Inspector에 루트 앞전 0,0,0, 루트 코드 0.254 m, 팁 앞전 -0.13611818975501033,0.508,0, 팁 코드 0.254 m를 입력한다.

![2. Structure: 정확한 치수 입력](nasa_tp1685/divergence_sweep15/05_plate_fields.png)

**6. 2. Structure: 두께, 재료, 모드 수**

판 두께, 재료, 계산할 모드 수를 입력한다. 이 값들이 `thickness`, `material`, `nmodes` 키가 된다.

![2. Structure: 두께, 재료, 모드 수](nasa_tp1685/divergence_sweep15/06_plate_props.png)

**7. 3. Aero geometry: surface1 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface1 추가](nasa_tp1685/divergence_sweep15/07_surface1_added.png)

**8. 3. Aero geometry: surface1 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `plate, 0,0,0,0.254, -0.13611818975501033,0.508,0,0.254, 8, 16`.

![3. Aero geometry: surface1 좌표와 패널 수 입력](nasa_tp1685/divergence_sweep15/08_surface1_typed.png)

**9. 4. VLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. VLM panels](nasa_tp1685/divergence_sweep15/09_dlm.png)

**10. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](nasa_tp1685/divergence_sweep15/10_spline.png)

**11. 6. Trim conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Trim conditions: 해석 조건과 옵션](nasa_tp1685/divergence_sweep15/11_analysis.png)

**12. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](nasa_tp1685/divergence_sweep15/12_config.png)

**13. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 15 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	spline	
notice	CFG-DEFAULT-001	
aero_method not given; default 'auto' is used.
	aer
```

![7. Run: 실행 전 점검 (Validate)](nasa_tp1685/divergence_sweep15/13_diag.png)

**14. 7. Run: 실행 결과**

실행이 끝났다: `nasa_tp1685_divergence_sweep15: done (2.9s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](nasa_tp1685/divergence_sweep15/14_run_done.png)

**15. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, ΔCp, Figures, Files.

![8. Results: 결과 첫 화면](nasa_tp1685/divergence_sweep15/15_results.png)

**16. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](nasa_tp1685/divergence_sweep15/16_view_modes_3d.png)

**17. 8. Results: ΔCp**

`ΔCp` 결과 화면.

![8. Results: ΔCp](nasa_tp1685/divergence_sweep15/17_view_cp.png)

**18. 8. Results: Figures**

`Figures` 결과 화면.

![8. Results: Figures](nasa_tp1685/divergence_sweep15/18_view_figures.png)

**요약**

**기준값**: TDT 풍동 실험 (NASA TP-1685) (REPORT 10).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% New wing
% written 2026-11-29 11:45:38  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         New wing
model         trim
mode          divergence
status        ok
error         none
elapsed_s     2.22
created       2026-11-29 11:45:38
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\nasa_tp1685_divergence_sweep15\config_nasa_tp1685_divergence_sweep15.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_nasa_tp1685_divergence_sweep15

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz            7.21326, 31.4371, 46.2696, 99.7225, 134.447, 190.481
summary.n_boxes                   128
summary.q_divergence              3357.057
summary.V_divergence              74.03317
summary.divergence_mode."mode 1"  1.0
summary.divergence_mode."mode 2"  -0.04206984
summary.divergence_mode."mode 3"  0.02223236
summary.divergence_mode."mode 4"  0.001008196
summary.divergence_mode."mode 5"  -0.0005220647
summary.divergence_mode."mode 6"  6.576548e-05

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                         file       kind                                                       title
          config_resolved.txt     config                                           "Resolved config"
                    modes.txt      modes                               "Mode shapes and frequencies"
                aero_mesh.txt  aero_mesh                                         "Aerodynamic boxes"
                       cp.txt         cp                                       "Steady dCp per mode"
```

<a id="nasa_tp1685-flutter_sweep0"></a>
### 플러터: NASA TP-1685 무후퇴 평판

*케이스 폴더*: `validation/nasa_tp1685` · *slug*: `nasa_tp1685/flutter_sweep0`

판 FE + DLM PK 플러터.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_A4_sweep0_flutter_8x16.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/nasa_tp1685/input/config_A4_sweep0_flutter_8x16.txt - 모델 `flutter` / 모드 `pk`

![Studio 시작 화면](nasa_tp1685/flutter_sweep0/01_start.png)

**2. 1. Job: flutter / pk**

Job 단계에서 무엇을 계산할지(task 카드 **flutter**)를 고르고, 어떻게 계산할지(method)를 `flutter / pk`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: flutter / pk](nasa_tp1685/flutter_sweep0/02_job.png)

**3. 2. Structure: Draw plate 선택**

**Draw plate**를 누르면 매개변수 평판(parametric plate)이 기본값으로 나타난다. 판은 MITC4 쉘 FE로 모달 해석된다.

![2. Structure: Draw plate 선택](nasa_tp1685/flutter_sweep0/03_plate0.png)

**4. 2. Structure: 평판 윤곽을 캔버스에 그린다**

Draw plate 도구로 루트 앞전에서 팁 뒷전 방향으로 끌어 대략적인 형상을 그린다. 정확한 값은 바로 다음에 숫자로 입력한다.

![2. Structure: 평판 윤곽을 캔버스에 그린다](nasa_tp1685/flutter_sweep0/04_plate_draw.png)

**5. 2. Structure: 정확한 치수 입력**

오른쪽 Inspector에 루트 앞전 0,0,0, 루트 코드 0.254 m, 팁 앞전 0.0,0.508,0, 팁 코드 0.254 m를 입력한다.

![2. Structure: 정확한 치수 입력](nasa_tp1685/flutter_sweep0/05_plate_fields.png)

**6. 2. Structure: 두께, 재료, 모드 수**

판 두께, 재료, 계산할 모드 수를 입력한다. 이 값들이 `thickness`, `material`, `nmodes` 키가 된다.

![2. Structure: 두께, 재료, 모드 수](nasa_tp1685/flutter_sweep0/06_plate_props.png)

**7. 3. Aero geometry: surface1 추가**

**+ Surface**로 양력면을 추가한다. 기본 사다리꼴이 생기고 오른쪽 Inspector에 모서리 좌표가 나온다.

![3. Aero geometry: surface1 추가](nasa_tp1685/flutter_sweep0/07_surface1_added.png)

**8. 3. Aero geometry: surface1 좌표와 패널 수 입력**

루트/팁 앞전 좌표와 코드, 패널 수(코드방향×스팬방향)를 입력한다: `plate, 0,0,0,0.254, 0.0,0.508,0,0.254, 8, 16`.

![3. Aero geometry: surface1 좌표와 패널 수 입력](nasa_tp1685/flutter_sweep0/08_surface1_typed.png)

**9. 4. DLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. DLM panels](nasa_tp1685/flutter_sweep0/09_dlm.png)

**10. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](nasa_tp1685/flutter_sweep0/10_spline.png)

**11. 6. Flight conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Flight conditions: 해석 조건과 옵션](nasa_tp1685/flutter_sweep0/11_analysis.png)

**12. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](nasa_tp1685/flutter_sweep0/12_config.png)

**13. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 12 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	spline	
notice	CFG-DEFAULT-001	
aero_method not given; default 'auto' is used.
	aero_method	
notice	CFG-DEFAULT-001	
nlag not given; default 4 is used.
	nlag	
notice	CFG-DEFAULT-001	
length_scale not given; default
```

![7. Run: 실행 전 점검 (Validate)](nasa_tp1685/flutter_sweep0/13_diag.png)

**14. 7. Run: 실행 결과**

실행이 끝났다: `nasa_tp1685_flutter_sweep0: done (15.5s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](nasa_tp1685/flutter_sweep0/14_run_done.png)

**15. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, ΔCp, Flutter, Figures, Files.

![8. Results: 결과 첫 화면](nasa_tp1685/flutter_sweep0/15_results.png)

**16. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](nasa_tp1685/flutter_sweep0/16_view_modes_3d.png)

**17. 8. Results: ΔCp**

`ΔCp` 결과 화면.

![8. Results: ΔCp](nasa_tp1685/flutter_sweep0/17_view_cp.png)

**18. 8. Results: Flutter**

`Flutter` 결과 화면.

![8. Results: Flutter](nasa_tp1685/flutter_sweep0/18_view_flutter.png)

**요약**

**기준값**: TDT 풍동 실험 (NASA TP-1685) (REPORT 10).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% New wing
% written 2026-11-28 23:42:54  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         New wing
model         flutter
mode          pk
status        ok
error         none
elapsed_s     14.74
created       2026-11-28 23:42:54
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\nasa_tp1685_flutter_sweep0\config_nasa_tp1685_flutter_sweep0.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_nasa_tp1685_flutter_sweep0

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz            7.5868, 32.2152, 47.6441, 105.85, 136.101, 206.788
summary.n_boxes                   128
summary.density                   1.225
summary.flutter_pk_converged      true
summary.flutter_pk.kind           flutter
summary.flutter_pk.velocity       85.01019
summary.flutter_pk.freq_hz        20.68731
summary.flutter_pk.mode           2
summary.V_divergence              111.1382
summary.divergence_mode."mode 1"  1.0
summary.divergence_mode."mode 2"  -0.05005446
summary.divergence_mode."mode 3"  0.01904108
summary.divergence_mode."mode 4"  0.001204123
summary.divergence_mode."mode 5"  0.0004324111
summary.divergence_mode."mode 6"  -3.789113e-05

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
```

<a id="nasa_tp1685-modal_sweep15"></a>
### NASA TP-1685 전진익 평판 고유진동 (판 FE)

*케이스 폴더*: `validation/nasa_tp1685` · *slug*: `nasa_tp1685/modal_sweep15`

전진익 -15° 평판(A=4)을 직접 그려 FE 모드를 구한다 (재료는 직접 입력).

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_A4_sweep-15_modal_8x16.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/nasa_tp1685/input/config_A4_sweep-15_modal_8x16.txt - 모델 `modal` / 모드 `analysis`

![Studio 시작 화면](nasa_tp1685/modal_sweep15/01_start.png)

**2. 1. Job: modal / analysis**

Job 단계에서 무엇을 계산할지(task 카드 **modal**)를 고르고, 어떻게 계산할지(method)를 `modal / analysis`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: modal / analysis](nasa_tp1685/modal_sweep15/02_job.png)

**3. 2. Structure: Draw plate 선택**

**Draw plate**를 누르면 매개변수 평판(parametric plate)이 기본값으로 나타난다. 판은 MITC4 쉘 FE로 모달 해석된다.

![2. Structure: Draw plate 선택](nasa_tp1685/modal_sweep15/03_plate0.png)

**4. 2. Structure: 평판 윤곽을 캔버스에 그린다**

Draw plate 도구로 루트 앞전에서 팁 뒷전 방향으로 끌어 대략적인 형상을 그린다. 정확한 값은 바로 다음에 숫자로 입력한다.

![2. Structure: 평판 윤곽을 캔버스에 그린다](nasa_tp1685/modal_sweep15/04_plate_draw.png)

**5. 2. Structure: 정확한 치수 입력**

오른쪽 Inspector에 루트 앞전 0,0,0, 루트 코드 0.254 m, 팁 앞전 -0.13611818975501033,0.508,0, 팁 코드 0.254 m를 입력한다.

![2. Structure: 정확한 치수 입력](nasa_tp1685/modal_sweep15/05_plate_fields.png)

**6. 2. Structure: 두께, 재료, 모드 수**

판 두께, 재료, 계산할 모드 수를 입력한다. 이 값들이 `thickness`, `material`, `nmodes` 키가 된다.

![2. Structure: 두께, 재료, 모드 수](nasa_tp1685/modal_sweep15/06_plate_props.png)

**7. 3. Modal settings: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![3. Modal settings: 해석 조건과 옵션](nasa_tp1685/modal_sweep15/07_analysis.png)

**8. 4. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다. (폼 컨트롤이 없는 키는 직접 추가: symmetry, mach, density)

![4. Run: 생성된 config](nasa_tp1685/modal_sweep15/08_config.png)

**9. 4. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 1 warning(s), 11 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
warning	CFG-KEY-001	
Unknown key 'density' for model modal; it is ignored.
→ Did you mean 'material_density'?
	density	line 22
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
notice	CFG-DEFAULT-001	
```

![4. Run: 실행 전 점검 (Validate)](nasa_tp1685/modal_sweep15/09_diag.png)

**10. 4. Run: 실행 결과**

실행이 끝났다: `nasa_tp1685_modal_sweep15: done (2.2s)`. 로그는 Run log 탭에서 볼 수 있다.

![4. Run: 실행 결과](nasa_tp1685/modal_sweep15/10_run_done.png)

**11. 5. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, Figures, Files.

![5. Results: 결과 첫 화면](nasa_tp1685/modal_sweep15/11_results.png)

**12. 5. Results: Modes 3D**

`Modes 3D` 결과 화면.

![5. Results: Modes 3D](nasa_tp1685/modal_sweep15/12_view_modes_3d.png)

**13. 5. Results: Figures**

`Figures` 결과 화면.

![5. Results: Figures](nasa_tp1685/modal_sweep15/13_view_figures.png)

**14. 5. Results: Files**

`Files` 결과 화면.

![5. Results: Files](nasa_tp1685/modal_sweep15/14_view_files.png)

**요약**

**기준값**: TP-1685 SPAR 진동수 (REPORT 10).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% New wing
% written 2026-11-28 23:40:37  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         New wing
model         modal
mode          analysis
status        ok
error         none
elapsed_s     1.4
created       2026-11-28 23:40:37
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\nasa_tp1685_modal_sweep15\config_nasa_tp1685_modal_sweep15.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_nasa_tp1685_modal_sweep15

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz  7.21326, 31.4371, 46.2696, 99.7225, 134.447, 190.481
summary.n_boxes         96
summary.nmodes          6

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
                  file       kind                                                       title
   config_resolved.txt     config                                           "Resolved config"
             modes.txt      modes                               "Mode shapes and frequencies"
         aero_mesh.txt  aero_mesh                                         "Aerodynamic boxes"
  figures/geometry.png     figure  "Geometry: aero boxes, control surfaces, structural nodes"
     figures/modes.png     figure                                               "Mode shapes"
end
```

## 자유 비행 항공기 트림 / 기동

<a id="demo_aircraft-maneuver_abrupt"></a>
### Abrupt 기동: 시범 항공기

*케이스 폴더*: `validation/demo_aircraft` · *slug*: `demo_aircraft/maneuver_abrupt`

승강타 1° 급작 입력에 대한 하중 응답.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_demo_abrupt.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/demo_aircraft/input/config_demo_abrupt.txt - 모델 `maneuver` / 모드 `abrupt`

![Studio 시작 화면](demo_aircraft/maneuver_abrupt/01_start.png)

**2. 1. Job: maneuver / abrupt**

Job 단계에서 무엇을 계산할지(task 카드 **maneuver**)를 고르고, 어떻게 계산할지(method)를 `maneuver / abrupt`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: maneuver / abrupt](demo_aircraft/maneuver_abrupt/02_job.png)

**3. 2. Structure: 내장 구조 `demo_aircraft`**

**Use preset**에서 `demo_aircraft`를 고른다. 구조 모델과 공력 평면형이 미리 정의되어 있으며 모드 수 `nmodes`와 감쇠만 입력한다.

![2. Structure: 내장 구조 `demo_aircraft`](demo_aircraft/maneuver_abrupt/03_structure.png)

**4. 3. Aero geometry: 내장 구조의 평면형**

내장 구조는 자신의 평면형과 조종면을 가지고 있다 (희미한 윤곽선). 직접 고치려면 **Make it editable**로 surface로 바꾼다.

![3. Aero geometry: 내장 구조의 평면형](demo_aircraft/maneuver_abrupt/04_aero_preset.png)

**5. 4. DLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. DLM panels](demo_aircraft/maneuver_abrupt/05_dlm.png)

**6. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](demo_aircraft/maneuver_abrupt/06_spline.png)

**7. 6. Maneuver conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Maneuver conditions: 해석 조건과 옵션](demo_aircraft/maneuver_abrupt/07_analysis.png)

**8. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](demo_aircraft/maneuver_abrupt/08_config.png)

**9. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 22 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
mach not given; default 0.0 is used.
	mach	
notice	CFG-DEFAULT-001	
symmetry not given; default 'none' is used.
	symmetry	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
not
```

![7. Run: 실행 전 점검 (Validate)](demo_aircraft/maneuver_abrupt/09_diag.png)

**10. 7. Run: 실행 결과**

실행이 끝났다: `demo_aircraft_maneuver_abrupt: done (16.8s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](demo_aircraft/maneuver_abrupt/10_run_done.png)

**11. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, ΔCp, Time, Figures, Files.

![8. Results: 결과 첫 화면](demo_aircraft/maneuver_abrupt/11_results.png)

**12. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](demo_aircraft/maneuver_abrupt/12_view_modes_3d.png)

**13. 8. Results: ΔCp**

`ΔCp` 결과 화면.

![8. Results: ΔCp](demo_aircraft/maneuver_abrupt/13_view_cp.png)

**14. 8. Results: Time**

`Time` 결과 화면.

![8. Results: Time](demo_aircraft/maneuver_abrupt/14_view_time.png)

**요약**

**기준값**: 자기일관성.

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Demo aircraft - abrupt elevator
% written 2026-11-29 11:38:25  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Demo aircraft - abrupt elevator
model         maneuver
mode          abrupt
status        ok
error         none
elapsed_s     16.03
created       2026-11-29 11:38:25
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\demo_aircraft_maneuver_abrupt\config_demo_aircraft_maneuver_abrupt.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_demo_aircraft_maneuver_abrupt

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz            0.0, 0.0, 8.6641, 15.3456, 39.8511, 56.192
summary.n_boxes                   88
summary.rfa_fit_error             0.2408431
summary.velocity                  100.0
summary.density                   1.225
summary.restrained                false
summary.short_period_wn           8.029357
summary.short_period_zeta         0.9306047
summary.root_loads.Fz_max         3571.521
summary.root_loads.Fz_min         0.5722583
summary.root_loads.Mx_max         9493.014
summary.root_loads.Mx_min         0.2996185
summary.root_loads.My_max         667.5088
summary.root_loads.My_min         -69.46331
summary.root_loads.y              0.0
summary.peak_control_deg          1.0
summary.peak_nz                   1.955462
summary.peak_alpha_deg            0.8529504
summary.peak_q_deg_s              5.369666
summary.final.n_z                 1.955462
summary.final.alpha_deg           0.8529504
```

<a id="demo_aircraft-maneuver_checked"></a>
### Checked 기동: 시범 항공기

*케이스 폴더*: `validation/demo_aircraft` · *slug*: `demo_aircraft/maneuver_checked`

CS-25.331(c) checked 피치 기동.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_demo_checked.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/demo_aircraft/input/config_demo_checked.txt - 모델 `maneuver` / 모드 `checked`

![Studio 시작 화면](demo_aircraft/maneuver_checked/01_start.png)

**2. 1. Job: maneuver / checked**

Job 단계에서 무엇을 계산할지(task 카드 **maneuver**)를 고르고, 어떻게 계산할지(method)를 `maneuver / checked`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: maneuver / checked](demo_aircraft/maneuver_checked/02_job.png)

**3. 2. Structure: 내장 구조 `demo_aircraft`**

**Use preset**에서 `demo_aircraft`를 고른다. 구조 모델과 공력 평면형이 미리 정의되어 있으며 모드 수 `nmodes`와 감쇠만 입력한다.

![2. Structure: 내장 구조 `demo_aircraft`](demo_aircraft/maneuver_checked/03_structure.png)

**4. 3. Aero geometry: 내장 구조의 평면형**

내장 구조는 자신의 평면형과 조종면을 가지고 있다 (희미한 윤곽선). 직접 고치려면 **Make it editable**로 surface로 바꾼다.

![3. Aero geometry: 내장 구조의 평면형](demo_aircraft/maneuver_checked/04_aero_preset.png)

**5. 4. DLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. DLM panels](demo_aircraft/maneuver_checked/05_dlm.png)

**6. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](demo_aircraft/maneuver_checked/06_spline.png)

**7. 6. Maneuver conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Maneuver conditions: 해석 조건과 옵션](demo_aircraft/maneuver_checked/07_analysis.png)

**8. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](demo_aircraft/maneuver_checked/08_config.png)

**9. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 21 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
mach not given; default 0.0 is used.
	mach	
notice	CFG-DEFAULT-001	
symmetry not given; default 'none' is used.
	symmetry	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
not
```

![7. Run: 실행 전 점검 (Validate)](demo_aircraft/maneuver_checked/09_diag.png)

**10. 7. Run: 실행 결과**

실행이 끝났다: `demo_aircraft_maneuver_checked: done (16.5s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](demo_aircraft/maneuver_checked/10_run_done.png)

**11. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, ΔCp, Time, Figures, Files.

![8. Results: 결과 첫 화면](demo_aircraft/maneuver_checked/11_results.png)

**12. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](demo_aircraft/maneuver_checked/12_view_modes_3d.png)

**13. 8. Results: ΔCp**

`ΔCp` 결과 화면.

![8. Results: ΔCp](demo_aircraft/maneuver_checked/13_view_cp.png)

**14. 8. Results: Time**

`Time` 결과 화면.

![8. Results: Time](demo_aircraft/maneuver_checked/14_view_time.png)

**요약**

**기준값**: 자기일관성.

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Demo aircraft - checked pitch maneuver
% written 2026-11-29 17:02:49  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Demo aircraft - checked pitch maneuver
model         maneuver
mode          checked
status        ok
error         none
elapsed_s     15.71
created       2026-11-29 17:02:49
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\demo_aircraft_maneuver_checked\config_demo_aircraft_maneuver_checked.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_demo_aircraft_maneuver_checked

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz            0.0, 0.0, 8.6641, 15.3456, 39.8511, 56.192
summary.n_boxes                   88
summary.rfa_fit_error             0.2408431
summary.velocity                  100.0
summary.density                   1.225
summary.restrained                false
summary.short_period_wn           8.029357
summary.short_period_zeta         0.9306047
summary.root_loads.Fz_max         5148.156
summary.root_loads.Fz_min         -3797.819
summary.root_loads.Mx_max         13740.77
summary.root_loads.Mx_min         -10145.59
summary.root_loads.My_max         1174.983
summary.root_loads.My_min         -869.6305
summary.root_loads.y              0.0
summary.peak_control_deg          2.430013
summary.peak_nz                   2.5
summary.peak_alpha_deg            1.30147
summary.peak_q_deg_s              11.21082
summary.final.n_z                 1.000397
summary.final.alpha_deg           7.382937e-05
```

<a id="demo_aircraft-maneuver_command"></a>
### 명령 기동 + 액추에이터: 시범 항공기

*케이스 폴더*: `validation/demo_aircraft` · *slug*: `demo_aircraft/maneuver_command`

승강타 명령표와 액추에이터로 구동하는 기동.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_demo_command.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/demo_aircraft/input/config_demo_command.txt - 모델 `maneuver` / 모드 `command`

![Studio 시작 화면](demo_aircraft/maneuver_command/01_start.png)

**2. 1. Job: maneuver / command**

Job 단계에서 무엇을 계산할지(task 카드 **maneuver**)를 고르고, 어떻게 계산할지(method)를 `maneuver / command`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: maneuver / command](demo_aircraft/maneuver_command/02_job.png)

**3. 2. Structure: 내장 구조 `demo_aircraft`**

**Use preset**에서 `demo_aircraft`를 고른다. 구조 모델과 공력 평면형이 미리 정의되어 있으며 모드 수 `nmodes`와 감쇠만 입력한다.

![2. Structure: 내장 구조 `demo_aircraft`](demo_aircraft/maneuver_command/03_structure.png)

**4. 3. Aero geometry: 내장 구조의 평면형**

내장 구조는 자신의 평면형과 조종면을 가지고 있다 (희미한 윤곽선). 직접 고치려면 **Make it editable**로 surface로 바꾼다.

![3. Aero geometry: 내장 구조의 평면형](demo_aircraft/maneuver_command/04_aero_preset.png)

**5. 4. DLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. DLM panels](demo_aircraft/maneuver_command/05_dlm.png)

**6. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](demo_aircraft/maneuver_command/06_spline.png)

**7. 6. Maneuver conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Maneuver conditions: 해석 조건과 옵션](demo_aircraft/maneuver_command/07_analysis.png)

**8. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](demo_aircraft/maneuver_command/08_config.png)

**9. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 22 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
mach not given; default 0.0 is used.
	mach	
notice	CFG-DEFAULT-001	
symmetry not given; default 'none' is used.
	symmetry	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
not
```

![7. Run: 실행 전 점검 (Validate)](demo_aircraft/maneuver_command/09_diag.png)

**10. 7. Run: 실행 결과**

실행이 끝났다: `demo_aircraft_maneuver_command: done (16.9s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](demo_aircraft/maneuver_command/10_run_done.png)

**11. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, ΔCp, Time, Figures, Files.

![8. Results: 결과 첫 화면](demo_aircraft/maneuver_command/11_results.png)

**12. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](demo_aircraft/maneuver_command/12_view_modes_3d.png)

**13. 8. Results: ΔCp**

`ΔCp` 결과 화면.

![8. Results: ΔCp](demo_aircraft/maneuver_command/13_view_cp.png)

**14. 8. Results: Time**

`Time` 결과 화면.

![8. Results: Time](demo_aircraft/maneuver_command/14_view_time.png)

**요약**

**기준값**: 자기일관성.

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Demo aircraft - commanded pull-up with actuator
% written 2026-11-29 11:37:23  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Demo aircraft - commanded pull-up with actuator
model         maneuver
mode          command
status        ok
error         none
elapsed_s     16.1
created       2026-11-29 11:37:23
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\demo_aircraft_maneuver_command\config_demo_aircraft_maneuver_command.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_demo_aircraft_maneuver_command

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz            0.0, 0.0, 8.6641, 15.3456, 39.8511, 56.192
summary.n_boxes                   88
summary.rfa_fit_error             0.2408431
summary.velocity                  100.0
summary.density                   1.225
summary.restrained                false
summary.short_period_wn           8.029357
summary.short_period_zeta         0.9306047
summary.root_loads.Fz_max         7112.564
summary.root_loads.Fz_min         0.0
summary.root_loads.Mx_max         18911.17
summary.root_loads.Mx_min         0.0
summary.root_loads.My_max         1347.021
summary.root_loads.My_min         -20.49171
summary.root_loads.y              0.0
summary.peak_control_deg          2.090761
summary.peak_nz                   2.905539
summary.peak_alpha_deg            1.727885
summary.peak_q_deg_s              11.06371
summary.final.n_z                 1.036252
summary.final.alpha_deg           0.006746075
```

<a id="demo_aircraft-trim"></a>
### 1 g 트림: 시범 항공기

*케이스 폴더*: `validation/demo_aircraft` · *slug*: `demo_aircraft/trim`

자유 비행 탄성 항공기의 1 g 트림 (받음각, 승강타).

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_demo_trim.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/demo_aircraft/input/config_demo_trim.txt - 모델 `trim` / 모드 `static`

![Studio 시작 화면](demo_aircraft/trim/01_start.png)

**2. 1. Job: trim / static**

Job 단계에서 무엇을 계산할지(task 카드 **trim**)를 고르고, 어떻게 계산할지(method)를 `trim / static`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: trim / static](demo_aircraft/trim/02_job.png)

**3. 2. Structure: 내장 구조 `demo_aircraft`**

**Use preset**에서 `demo_aircraft`를 고른다. 구조 모델과 공력 평면형이 미리 정의되어 있으며 모드 수 `nmodes`와 감쇠만 입력한다.

![2. Structure: 내장 구조 `demo_aircraft`](demo_aircraft/trim/03_structure.png)

**4. 3. Aero geometry: 내장 구조의 평면형**

내장 구조는 자신의 평면형과 조종면을 가지고 있다 (희미한 윤곽선). 직접 고치려면 **Make it editable**로 surface로 바꾼다.

![3. Aero geometry: 내장 구조의 평면형](demo_aircraft/trim/04_aero_preset.png)

**5. 4. VLM panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. VLM panels](demo_aircraft/trim/05_dlm.png)

**6. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](demo_aircraft/trim/06_spline.png)

**7. 6. Trim conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Trim conditions: 해석 조건과 옵션](demo_aircraft/trim/07_analysis.png)

**8. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](demo_aircraft/trim/08_config.png)

**9. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 21 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
damping not given; default 0.0 is used.
	damping	
notice	CFG-DEFAULT-001	
mach not given; default 0.0 is used.
	mach	
notice	CFG-DEFAULT-001	
symmetry not given; default 'none' is used.
	symmetry	
notice	CFG-DEFAULT-001	
kmax not given; default 2.0 is used.
	kmax	
notice	CFG-DEFAULT-001	
nk not given; default 20 is used.
	nk	
not
```

![7. Run: 실행 전 점검 (Validate)](demo_aircraft/trim/09_diag.png)

**10. 7. Run: 실행 결과**

실행이 끝났다: `demo_aircraft_trim: done (5s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](demo_aircraft/trim/10_run_done.png)

**11. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, ΔCp, Figures, Files.

![8. Results: 결과 첫 화면](demo_aircraft/trim/11_results.png)

**12. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](demo_aircraft/trim/12_view_modes_3d.png)

**13. 8. Results: ΔCp**

`ΔCp` 결과 화면.

![8. Results: ΔCp](demo_aircraft/trim/13_view_cp.png)

**14. 8. Results: Figures**

`Figures` 결과 화면.

![8. Results: Figures](demo_aircraft/trim/14_view_figures.png)

**요약**

**기준값**: 자기일관성만 확인 (검증 근거 아님).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Demo aircraft - 1 g trim
% written 2026-11-29 17:03:40  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Demo aircraft - 1 g trim
model         trim
mode          static
status        ok
error         none
elapsed_s     4.18
created       2026-11-29 17:03:40
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\demo_aircraft_trim\config_demo_aircraft_trim.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_demo_aircraft_trim

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz         0.0, 0.0, 8.6641, 15.3456, 39.8511, 56.192
summary.n_boxes                88
summary.velocity               100.0
summary.density                1.225
summary.nz                     1.0
summary.alpha_deg              0.9413828
summary.elevator_deg           -0.5012296
summary.trim_control           elevator
summary.controls_deg.elevator  -0.5012296
summary.loads."root.Fz"        3976.03
summary.loads."root.Mx"        9966.866
summary.loads."root.My"        -2395.565
summary.trim_state.plunge      0.0
summary.trim_state.pitch       0.01643023
summary.trim_state.mode1       -0.05514717
summary.trim_state.mode2       -0.02804042
summary.trim_state.mode3       -0.0008830492
summary.trim_state.mode4       0.001624667
summary.trim_state.elevator    -0.008748106
summary.root_loads.Fz          3736.037
summary.root_loads.Mx          9956.862
```

## 날개-동체 비정상 패널법 (ZONA6형) 플러터

<a id="wing_body-zona6_flutter"></a>
### 날개-동체 패널법 플러터 (aero_method zona6): Goland + 동체

*케이스 폴더*: `validation/wing_body` · *slug*: `wing_body/zona6_flutter`

flutter 경로, aero_method zona6. DLM 날개와 3-D 소스 패널 동체를 연성한 GAF 로 PK 플러터를 구한다.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_goland_zona6.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/wing_body/input/config_goland_zona6.txt - 모델 `flutter` / 모드 `pk`

![Studio 시작 화면](wing_body/zona6_flutter/01_start.png)

**2. 1. Job: flutter / pk**

Job 단계에서 무엇을 계산할지(task 카드 **flutter**)를 고르고, 어떻게 계산할지(method)를 `flutter / pk`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: flutter / pk](wing_body/zona6_flutter/02_job.png)

**3. 2. Structure: 내장 구조 `goland`**

**Use preset**에서 `goland`를 고른다. 구조 모델과 공력 평면형이 미리 정의되어 있으며 모드 수 `nmodes`와 감쇠만 입력한다.

![2. Structure: 내장 구조 `goland`](wing_body/zona6_flutter/03_structure.png)

**4. 3. Aero geometry: 내장 구조의 평면형**

내장 구조는 자신의 평면형과 조종면을 가지고 있다 (희미한 윤곽선). 직접 고치려면 **Make it editable**로 surface로 바꾼다.

![3. Aero geometry: 내장 구조의 평면형](wing_body/zona6_flutter/04_aero_preset.png)

**5. 4. ZONA6 panels: body1 동체 (ZONA6)**

**+ Body**로 3-D 동체를 추가하고 이름, 기수 위치 (x, y, z), 길이, 최대 반경, 기수/꼬리 형상을 입력한다: `fuselage, -3.0, 0.0, 0.0, 9.0, 0.6, ogive`. aero_method zona6 (또는 auto)에서만 보이는 편집기이다.

![4. ZONA6 panels: body1 동체 (ZONA6)](wing_body/zona6_flutter/05_body1_typed.png)

**6. 4. ZONA6 panels**

패널 수, 마하수, 공력 방법과 환산 진동수 격자를 입력한다. 아래의 검사 항목(패널 종횡비, 코드/파장 등)이 그 자리에서 경고를 준다.

![4. ZONA6 panels](wing_body/zona6_flutter/06_dlm.png)

**7. 5. Interpolation**

구조 노드를 공력 패널로 옮기는 보간(spline) 단계. 모드 진폭 검사가 구조와 패널의 변위가 일치하는지 보여 준다.

![5. Interpolation](wing_body/zona6_flutter/07_spline.png)

**8. 6. Flight conditions: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![6. Flight conditions: 해석 조건과 옵션](wing_body/zona6_flutter/08_analysis.png)

**9. 7. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![7. Run: 생성된 config](wing_body/zona6_flutter/09_config.png)

**10. 7. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 15 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
spline not given; default 'auto' is used.
	spline	
notice	CFG-DEFAULT-001	
nlag not given; default 4 is used.
	nlag	
notice	CFG-DEFAULT-001	
length_scale not given; default 1.0 is used.
	length_scale	
notice	CFG-DEFAULT-001	
mass_scale not given; default 1.0 is used.
	mass_scale	
notice	CFG-DEFAULT-001	
material not given; defaul
```

![7. Run: 실행 전 점검 (Validate)](wing_body/zona6_flutter/10_diag.png)

**11. 7. Run: 실행 결과**

실행이 끝났다: `wing_body_zona6_flutter: done (17.6s)`. 로그는 Run log 탭에서 볼 수 있다.

![7. Run: 실행 결과](wing_body/zona6_flutter/11_run_done.png)

**12. 8. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Modes 3D, ΔCp, Flutter, Figures, Files.

![8. Results: 결과 첫 화면](wing_body/zona6_flutter/12_results.png)

**13. 8. Results: Modes 3D**

`Modes 3D` 결과 화면.

![8. Results: Modes 3D](wing_body/zona6_flutter/13_view_modes_3d.png)

**14. 8. Results: ΔCp**

`ΔCp` 결과 화면.

![8. Results: ΔCp](wing_body/zona6_flutter/14_view_cp.png)

**15. 8. Results: Flutter**

`Flutter` 결과 화면.

![8. Results: Flutter](wing_body/zona6_flutter/15_view_flutter.png)

**요약**

**기준값**: 해석해만 (구, 회전 타원체 부가질량; REPORT 13). 실험·타 해석 기준 없음.

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Goland wing + fuselage - ZONA6-type PK flutter
% written 2026-11-30 07:37:41  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Goland wing + fuselage - ZONA6-type PK flutter
model         flutter
mode          pk
status        ok
error         none
elapsed_s     16.29
created       2026-11-30 07:37:41
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\wing_body_zona6_flutter\config_wing_body_zona6_flutter.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_wing_body_zona6_flutter

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.frequencies_hz            7.66382, 15.2352, 38.8576, 55.3869
summary.n_boxes                   72
summary.zona6_body_panels         102
summary.zona6_interior_boxes      6
summary.density                   1.225
summary.flutter_pk_converged      true
summary.flutter_pk.kind           flutter
summary.flutter_pk.velocity       153.129
summary.flutter_pk.freq_hz        11.24447
summary.flutter_pk.mode           2
summary.V_divergence              297.0587
summary.divergence_mode."mode 1"  1.0
summary.divergence_mode."mode 2"  0.2745347
summary.divergence_mode."mode 3"  0.01606759
summary.divergence_mode."mode 4"  -0.01271983

% --------------------------------------------------------------------------
% artifacts: files written by the run
% --------------------------------------------------------------------------

table artifacts records
```

## 프로펠러·로터 whirl flutter

<a id="propeller_whirl-forward"></a>
### 프로펠러 whirl flutter (whirl forward)

*케이스 폴더*: `validation/propeller_whirl` · *slug*: `propeller_whirl/forward`

whirl 경로의 forward mode. 강체 로터 + 피치/요 스프링 파일런, 준정상 날개요소 허브 하중, 속도 sweep.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_whirl_forward.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/propeller_whirl/input/config_whirl_forward.txt - 모델 `whirl` / 모드 `forward`

![Studio 시작 화면](propeller_whirl/forward/01_start.png)

**2. 1. Job: whirl / forward**

Job 단계에서 무엇을 계산할지(task 카드 **whirl**)를 고르고, 어떻게 계산할지(method)를 `whirl / forward`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: whirl / forward](propeller_whirl/forward/02_job.png)

**3. 2. Rotor, nacelle and flight: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![2. Rotor, nacelle and flight: 해석 조건과 옵션](propeller_whirl/forward/03_analysis.png)

**4. 3. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![3. Run: 생성된 config](propeller_whirl/forward/04_config.png)

**5. 3. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 12 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
animation not given; default False is used.
	animation	
notice	CFG-DEFAULT-001	
rotor_lift_slope not given; default 6.2832 is used.
	rotor_lift_slope	
notice	CFG-DEFAULT-001	
rotor_cd0 not given; default 0.01 is used.
	rotor_cd0	
notice	CFG-DEFAULT-001	
rotor_cl_max not given; default 1.6 is used.
	rotor_cl_max	
notice	CFG-DEFAUL
```

![3. Run: 실행 전 점검 (Validate)](propeller_whirl/forward/05_diag.png)

**6. 3. Run: 실행 결과**

실행이 끝났다: `propeller_whirl_forward: done (8.4s)`. 로그는 Run log 탭에서 볼 수 있다.

![3. Run: 실행 결과](propeller_whirl/forward/06_run_done.png)

**7. 4. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Flutter, Curves, Figures, Files.

![4. Results: 결과 첫 화면](propeller_whirl/forward/07_results.png)

**8. 4. Results: Flutter**

`Flutter` 결과 화면.

![4. Results: Flutter](propeller_whirl/forward/08_view_flutter.png)

**9. 4. Results: Curves**

`Curves` 결과 화면.

![4. Results: Curves](propeller_whirl/forward/09_view_curves.png)

**10. 4. Results: Figures**

`Figures` 결과 화면.

![4. Results: Figures](propeller_whirl/forward/10_view_figures.png)

**요약**

**기준값**: NASA TN D-1807 풍동 실험 (REPORT 14, 케이스 스크립트로 비교). 이 예제 자체는 예시 케이스.

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Whirl flutter - propeller shaft forward
% written 2026-11-30 07:38:26  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Whirl flutter - propeller shaft forward
model         whirl
mode          forward
status        ok
error         none
elapsed_s     7.57
created       2026-11-30 07:38:26
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\propeller_whirl_forward\config_propeller_whirl_forward.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_propeller_whirl_forward

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.flutter_whirl.kind           flutter
summary.flutter_whirl.velocity       83.42146
summary.flutter_whirl.freq_hz        1.818401
summary.flutter_whirl.mode           1
summary.whirl_direction              backward
summary.rotor.velocity               83.42146
summary.rotor.tip_speed              225.425
summary.rotor.solidity               0.08922702
summary.rotor.advance_ratio          0.3700631
summary.rotor.thrust                 4.375771e-08
summary.rotor.collective_deg         28.13482
summary.rotor.induced_velocity       4.694562e-12
summary.rotor.shaft_power_kw         103.2624
summary.rotor.static_tilt_deg.pitch  -1.0122e-16
summary.rotor.static_tilt_deg.yaw    8.2092e-17
summary.rotor.uncoupled_hz.pitch     3.002929
summary.rotor.uncoupled_hz.yaw       3.48691
summary.whirl_derivatives.velocity   83.42146
summary.whirl_derivatives.names      pitch, yaw

table summary.whirl_derivatives.K_aero matrix
```

<a id="propeller_whirl-upward"></a>
### 로터 whirl (whirl upward): 축이 위를 향한 로터

*케이스 폴더*: `validation/propeller_whirl` · *slug*: `propeller_whirl/upward`

whirl 경로의 upward mode. 로터 축이 수직이고 전진 비행 속도가 축에 수직인 경우.

**1. Studio 시작 화면**

FLAAP Studio를 열고 **+ New case**로 빈 케이스를 만든다. 이 문서는 검증 케이스 `config_whirl_upward.txt`를 파일 편집이 아니라 GUI만으로 다시 만드는 과정이다. Config: validation/propeller_whirl/input/config_whirl_upward.txt - 모델 `whirl` / 모드 `upward`

![Studio 시작 화면](propeller_whirl/upward/01_start.png)

**2. 1. Job: whirl / upward**

Job 단계에서 무엇을 계산할지(task 카드 **whirl**)를 고르고, 어떻게 계산할지(method)를 `whirl / upward`로 맞춘다. 선택한 job에 필요 없는 단계(예: 구조만 보는 modal은 공력 단계, plant 기반 freeplay/ASE는 공력 형상 단계들)는 탭에서 사라지고 나머지 단계 번호가 다시 매겨진다. 제목도 여기서 쓴다.

![1. Job: whirl / upward](propeller_whirl/upward/02_job.png)

**3. 2. Rotor, nacelle and flight: 해석 조건과 옵션**

고른 method에 필요한 조건을 입력한다. 꼭 필요한 키는 **Main settings**에 펼쳐져 있고, 이 mode가 읽지 않는 키는 화면에 나오지 않는다. 속도 범위는 `velocities` = 시작, 끝, 개수.

![2. Rotor, nacelle and flight: 해석 조건과 옵션](propeller_whirl/upward/03_analysis.png)

**4. 3. Run: 생성된 config**

GUI 입력은 아래의 plain-text config로 변환된다. 이 텍스트는 `python FLAAP_main.py --config`에도 그대로 쓸 수 있는 같은 형식이다.

![3. Run: 생성된 config](propeller_whirl/upward/04_config.png)

**5. 3. Run: 실행 전 점검 (Validate)**

실행 전에 Validate 결과가 진단 창에 나온다. 오류가 없으면 실행할 수 있다.

```
Config is valid — 0 warning(s), 12 notice(s). Ready to run.
SEVERITY	CODE	MESSAGE / HINT	KEY	WHERE
notice	CFG-DEFAULT-001	
plots not given; default True is used.
	plots	
notice	CFG-DEFAULT-001	
verbose not given; default True is used.
	verbose	
notice	CFG-DEFAULT-001	
animation not given; default False is used.
	animation	
notice	CFG-DEFAULT-001	
rotor_lift_slope not given; default 6.2832 is used.
	rotor_lift_slope	
notice	CFG-DEFAULT-001	
rotor_cd0 not given; default 0.01 is used.
	rotor_cd0	
notice	CFG-DEFAULT-001	
rotor_cl_max not given; default 1.6 is used.
	rotor_cl_max	
notice	CFG-DEFAUL
```

![3. Run: 실행 전 점검 (Validate)](propeller_whirl/upward/05_diag.png)

**6. 3. Run: 실행 결과**

실행이 끝났다: `propeller_whirl_upward: done (5.8s)`. 로그는 Run log 탭에서 볼 수 있다.

![3. Run: 실행 결과](propeller_whirl/upward/06_run_done.png)

**7. 4. Results: 결과 첫 화면**

결과 화면. 상단 탭에서 볼 그래프를 고른다: Summary, Flutter, Curves, Figures, Files.

![4. Results: 결과 첫 화면](propeller_whirl/upward/07_results.png)

**8. 4. Results: Flutter**

`Flutter` 결과 화면.

![4. Results: Flutter](propeller_whirl/upward/08_view_flutter.png)

**9. 4. Results: Curves**

`Curves` 결과 화면.

![4. Results: Curves](propeller_whirl/upward/09_view_curves.png)

**10. 4. Results: Figures**

`Figures` 결과 화면.

![4. Results: Figures](propeller_whirl/upward/10_view_figures.png)

**요약**

**기준값**: 실험·타 해석 기준 없음 (자기일관성).

**results.txt (앞부분)**
```
% ==========================================================================
% FLAAP result file  results.txt
% Whirl flutter - rotor shaft upward (edgewise flight)
% written 2026-11-30 07:39:08  (format flaap-txt 1: key value lines + 'table ... end' blocks)
% ==========================================================================
kind          results
title         Whirl flutter - rotor shaft upward (edgewise flight)
model         whirl
mode          upward
status        ok
error         none
elapsed_s     4.97
created       2026-11-30 07:39:08
config        C:\Users\Lee\Desktop\Huni\FLAAP\studio_runs\propeller_whirl_upward\config_propeller_whirl_upward.txt
output_dir    C:\Users\Lee\Desktop\Huni\FLAAP\output\studio_propeller_whirl_upward

% --------------------------------------------------------------------------
% summary: key results of the run (nested keys as summary.<name>.<field>)
% --------------------------------------------------------------------------
summary.flutter_whirl.kind           flutter
summary.flutter_whirl.velocity       99.62212
summary.flutter_whirl.freq_hz        1.197519
summary.flutter_whirl.mode           1
summary.whirl_direction              backward
summary.rotor.velocity               99.62212
summary.rotor.tip_speed              225.425
summary.rotor.solidity               0.08922702
summary.rotor.advance_ratio          0.4419303
summary.rotor.thrust                 29000.0
summary.rotor.collective_deg         5.231502
summary.rotor.induced_velocity       2.604521
summary.rotor.shaft_power_kw         137.4043
summary.rotor.static_tilt_deg.pitch  0.087743
summary.rotor.static_tilt_deg.roll   3.0001
summary.rotor.uncoupled_hz.pitch     2.250791
summary.rotor.uncoupled_hz.roll      2.663172
summary.whirl_derivatives.velocity   99.62212
summary.whirl_derivatives.names      pitch, roll

table summary.whirl_derivatives.K_aero matrix
```

<a id="fixes"></a>
## GUI 에서 발견해 고친 것

- **내장 plant 선택 (freeplay / ase)** — 프리플레이·ASE 경로는 구조 파일이 아니라 내장 plant(`section`, `goland_flap`)를 쓴다. Studio 에서는 구조 단계가 Nastran 파일 입력만 요구해 막혔다. `RouteSpec.structures` 를 specs.py 에 추가하고 `/api/models` 로 노출, model_tab.js 가 이 경로에서는 plant 선택기를 보여 주고 공력 형상/DLM/보간 단계를 건너뛰게 했다.
- **구조 없는 공력 전용 작업 (uvlm, tsd, aero)** — 정상 VLM 처럼 구조가 필요 없는 작업에서 `structure nastran needs structure_file` 오류와 DLM 단계의 'preview failed' 가 나왔다. 구조가 비어 있으면 `structure` 키를 버려 shipped config 와 같게 하고, 'Drop a Nastran .f06' 오버레이가 공력 평면도를 가리지 않게 했다.
- **보간(spline) 검사 오탐** — 보 모델(stick) 의 보간 점검이 모드 형상 기준을 잘못 잡아 거짓 경고를 냈다. 미리보기가 `mode_ref` 를 계산하고 verify.js 가 이를 쓰게 했다.
- **화면 갱신 지연** — 스크린샷에서 이전 Mach 수 등이 남아 있어 캡처 전 900 ms 대기를 넣었다 (도구 쪽 수정).
- **새 케이스 템플릿 키가 다른 경로로 새어 나옴** — 'New case' 템플릿이 넣어 둔 기본값(mach 0.3, density 1.225, velocities 10, 150, 36)이 freeplay 같은 경로에서 `Unknown key 'mach'` 경고를 냈다. 경로를 고를 때 그 경로가 모르는 키이면서 템플릿 기본값 그대로인 것은 버리도록 `dropTemplateKeys` 를 model_tab.js 에 추가했다.
- **판 날개 검사기 입력 (중복 키)** — 그린 평판의 두께·재료·요소 수·고정(clamp)을 입력할 때 접힌 그룹 안의 숨은 입력에 값이 들어가 `CFG-DUP-001` (thickness/material 중복) 오류가 났다. 접힌 'Root and tip coordinates' 를 먼저 열고 행 라벨로 입력을 찾도록 재생 엔진을 고쳤다 (GUI 쪽 오류 아님, 자동화 쪽 수정).
- **원본 Fortran 덱 폴더** — `legacy_pk` 는 structure_file 이 폴더다. 덱 파일(LEE_input, M_K, MODESHAPE_input, atmosphere_input)을 업로드하고 구조 종류를 `legacy` 로 지정한 뒤 업로드 폴더를 structure_file 로 넣어 GUI 에서 재현했다.
- **DLM 패널 미리보기가 조건 입력 전에 실패** — 거스트·기동·UVLM 경로는 속도, gust_length, command_table 같은 필수 키를 '조건' 단계(5번 이후)에서 입력한다. 그런데 4번 DLM 패널 단계의 미리보기가 'config has errors: Missing required key ...' 로 막혀 패널이 보이지 않았다. `studio/start_studio.py: preview_text` 가 설정 오류가 있어도 형상 빌드를 먼저 시도하고, 빌드가 실패할 때만 설정 오류를 보고하도록 고쳤다.
- **단면 plant 의 파라미터를 설정 키로 줄 수 없었음 (ICAS 케이스)** — `section` plant 는 Vasconcellos 2016 단면 하나만 내장되어 있어, 다른 단면(CSIR/Wits 피치-플런지 모델)은 스크립트로만 풀 수 있었다. `section_b/a/c/mass/total_mass/span/x_alpha/x_beta/r_alpha2/r_beta2/f_h/f_alpha/f_beta/zeta` 키를 specs.py (`SECTION_KEYS`), ext_routes.py (`_section_overrides`)에 추가하고 Studio 구조 단계에 'Section parameters' 입력란을 만들었다. 주지 않은 값은 Vasconcellos 값을 유지한다. goland_flap 에서 쓰면 경고(CFG-SECTION-001). 스크립트 결과와 같은 값 (21.50 / 18.59 / 27.36 m/s)을 재현한다.
- **gmsh `mesh_save` 폴더가 없으면 실행 실패 (제품 버그)** — `mesh_save ../modal/gmsh_plate/plate_wing.msh` 처럼 아직 없는 폴더를 가리키면 gmsh 가 'Unable to open file' 로 실행이 실패했다. shipped config 는 validation 폴더 구조에 기대고 있어 Studio(studio_runs/<이름>/)에서 처음 드러났다. `flaap/launcher/builder.py` 가 .msh 를 쓰기 전에 상위 폴더를 만들도록 고쳤다.
- **새 케이스 템플릿의 비행 조건이 modal/gust/maneuver/trim/aero 결과를 바꿈 (제품 버그)** — 'New case' 템플릿의 mach 0.3, density 1.225, velocities 10,150,36 이 `mach` 를 아는 작업(gust, maneuver 등)에 그대로 남아 있었다. shipped config 는 mach 를 쓰지 않아(기본 0) 결과가 다르다. 사용자가 손대지 않은 템플릿 값은 이 작업들로 바꿀 때 버리도록 `dropTemplateKeys` 를 넓혔다 (직접 입력한 값은 유지).
- **재생 엔진이 구조 거울/모니터 스테이션/폴더형 입력을 처리하지 못함 (자동화 쪽 수정)** — `struct_mirror y` 는 Orientation 카드의 Mirror 버튼, `stationN` 은 **+ Station** 과 Inspector 입력으로, `openradioss_eig` 의 폴더형 `structure_file` 은 안의 `.vtk` 파일들을 올려서 재현하도록 `tools/gui_cases/common.py` 를 고쳤다. `young/poisson/material_density/mesh_order/mesh_save/element/clamp` 도 입력란에 직접 넣는다.
- **여러 파일을 한꺼번에 올리면 보조 파일이 구조 파일로 잘못 잡힘 (제품 버그)** — Radioss /EIG 는 `.vtk` 모드 파일 묶음과 시작 덱 `.rad` 를 함께 올리는데, `.rad` 가 먼저 정렬되어 `structure_file` 이 되고 모드 파일은 무시되어 주파수가 1000배 작게(0.0085 Hz) 나왔다. 이제 `.vtk` 첫 파일이 `structure_file`, `.rad` 가 `bulk_file` 이 된다. 같은 방식으로 ANSYS 의 `.cdb` 는 `bulk_file`, CalculiX 의 `.dat` 는 `frequency_file` 로 자동 연결된다. 결과는 CLI 와 같다 (8.517, 20.876, 52.64, 67.07, 76.44, 133.95 Hz).
- **템플릿 비행 조건이 tsd/uvlm/flutter 결과에 남음 (자동화 쪽 수정)** — 이 경로들은 mach/density/velocities 를 아는 키로 취급하므로 템플릿 값(mach 0.3 등)이 그대로 남아 shipped config 와 다른 조건으로 계산되었다 (uvlm 기본 mach 0, tsd 기본 0.9). 재생 엔진이 shipped config 에 없는 템플릿 값은 입력란을 비우도록 했다.
- **실행 배지** — Run 버튼이 돌아온 직후 배지가 아직 'running' 일 때 캡처되었다. 배지가 바뀔 때까지 기다리게 했다.
- **ZONA6 동체(`bodyN`) 입력란이 없음 (GUI 결함)** — `aero_method zona6` 는 `bodyN = 이름, x_nose, y, z, length, radius [, ellipsoid|ogive|cylinder]` 로 3-D 동체를 받는데, Studio 에는 이를 넣을 곳이 없어 Config text 로만 입력할 수 있었다. 또 다른 작업으로 바꿨다 돌아오면 `bodyN` 이 'parked' 되어 사라질 수 있었다. DLM 패널 단계에 aero_method zona6/auto 일 때만 보이는 **Bodies (ZONA6 fuselage / stores)** 편집기(+ Body, 이름·기수 위치·길이·반경·형상, 잘못된 값 경고)를 model_tab.js 에 추가하고, `parkUnknownKeys` 가 `bodyN` 을 aero_method 를 아는 작업의 키로 인정하게 했다. 재생 엔진도 이 편집기로 동체를 넣는다.
- **whirl 작업에서 숨은 구조 단계 클릭 (자동화 쪽 수정)** — whirl flutter 는 파일런·로터 파라미터만 쓰므로 Studio 가 구조 단계를 숨기는데(정상 동작), 재생 엔진이 그 탭을 누르려다 시간 초과로 멈췄다. 구조 탭이 보일 때만 누르도록 고쳤다.

<a id="gaps"></a>
## GUI 로 재현하지 못한 것

- **ICAS 폐루프 LQG 플러터 억제** — 시험의 LQG 폐루프(53.9 m/s 까지 안정)는 논문의 서보/센서/제어기 모델이 필요해 FLAAP 검증에서도 재현하지 않는다 (validation/icas_pitch_plunge README). GUI 가이드는 개루프 플러터 속도만 다룬다.
- **Studio 숫자 입력은 소수 6자리** — NASA TP-1685 판의 팁 앞전 x (예 -0.13611818975501033)는 Studio 입력란에서 -0.136118 로 저장된다. 차이는 1e-6 m 이하라 결과에 영향이 없다 (config 비교에서 '~' 로 표시).
- **modal 설정의 density** — NASA 판 고유진동 config 에는 modal 경로가 쓰지 않는 `density 1.225` 가 들어 있다. 폼에 입력란이 없어 Run 단계 Config text 로 추가하고 각 걸음에 표시했다.
- **스크린샷의 로컬 경로** — 업로드한 파일은 `studio_runs/uploads/` 에 평탄하게 저장되어 화면에 절대 경로가 보인다. 내용에는 영향이 없다.
- **비공개 데이터** — 비공개 항공기 자료(validation 의 private 폴더)는 어떤 스크린샷, 문서, 업로드에도 쓰지 않았다. mAEWing2 는 공개 저장소(MIT)의 모델이다.
- **조종면은 Config text 로 입력 (자동화 한계)** — Studio 는 **+ Control** 도구와 Inspector 로 조종면을 그리고, trim control 의 `control` 선택 상자도 정의된 조종면 목록을 보여 준다. 재생 엔진은 평면도 위 드래그로 조종면을 그리지 않으므로 `controlN` 은 Config text 로 넣었고, 그래서 해당 걸음의 `control` 선택 상자는 비어 있다. GUI 결함은 아니다.
