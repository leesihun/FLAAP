# 41 선형 정적 공탄성 정상 롤 트림 (옆방향, 반대칭), 전진익 + 카나드 + 수직꼬리 비행기 (MSC Nastran HA144D), Mach 0.9

작성: 2026-12-16. 근거 수준: **다른 해석 프로그램** (MSC Nastran SOL 144의 인쇄된 출력). 실험 자료는 없다. 이 폴더의 숫자는 이 날짜의 코드로 다시 돌린 결과다.

## 검증하는 능력

FLAAP `trim` route `mode static` (DLM 정상 공력 + 구조 FE + 스플라인, 자유비행 반대칭 트림)이 보조익을 25° (0.436332 rad)로 고정했을 때의 정상 롤 상태, 곧 옆미끄럼각 (SIDES), 롤 각속도 (ROLL, pb/2V), 방향타 (RUDDER)를 MSC Nastran SOL 144와 같게 주는지 비교한다. 보조로 같은 덱의 옆방향 안정 · 조종 미계수 (`mode derivatives`)도 Nastran의 인쇄된 표와 비교했다.

구조는 Nastran 덱 `input/ha144d.bdf`의 보 모델 (FLAAP이 bulk 카드에서 직접 FE를 만든다), 강체 운동은 lateral, roll, yaw이고, 공력은 같은 덱의 CAERO1 세 면 (카나드 4×2, 날개 4×8, 수직꼬리 4×4, 패널 56개)과 AESURF AILERON / RUDDER이다. 반대칭 반쪽 모델 (AEROS의 −1)이고, 트림 조건은 YAW (요 각속도) 0, URDD2 = URDD4 = URDD6 = 0이다.

## 기준 자료

- MSC Nastran 2023.1 Aeroelastic Analysis User's Guide, Example HA144D, Listing 7-17 (`validation/gui_2026-12-10/sources/msc_aeroelastic_2023_1.pdf`).
  - 트림 변수: PDF 310쪽 (인쇄 296쪽), AEROELASTIC TRIM VARIABLES. SIDES −1.823546E-02, ROLL 2.600432E-01, RUDDER 2.058725E-02, AILERON 4.363320E-01 (입력).
  - 미계수 표: PDF 309쪽 (인쇄 295쪽), 반대칭 정적 하중, MACH 0.9, Q 1200 psf. 강체, restrained, unrestrained 열. 이번에 PDF 본문 텍스트에서 읽었다.
- 기준값은 `input/reference_msc_nastran_ha144d.txt`에 인쇄된 숫자 그대로 적혀 있다 (라디안, ROLL은 무차원 pb/2V).
- **주의**: `input/ha144d.bdf`는 MSC의 원본 덱 파일이 아니다. 가이드의 목록을 보고 (지금은 저장소에 없는) 스크립트가 쓴 덱이다. 옮겨 적는 중의 오류를 배제할 수 없고, 트림 값과 미계수가 맞는 것이 그 확인이다.
- 변수 대응: 가이드 SIDES = FLAAP beta, ROLL = roll_rate (무차원 pb/2V). 미계수는 Nastran CY, CMX, CMZ = FLAAP CY, Cl, Cn으로 읽었다 (강체 열이 부호까지 1e-6 안에서 일치한다).

## 결과 (현재 코드, MSC Nastran 대비 %)

설정: `input/config_ha144d_trim1.txt` (트림, 약 3 s), `input/config_ha144d_derivs.txt` (미계수, 약 2 s). 값은 `output/trim1_steady_roll/results.txt`의 `summary.trim_state.*`와 `output/derivs_q1200/derivatives.txt`이다. 차이 = 100 (FLAAP − Nastran) / |Nastran|.

| 항목 (V 306.27801 m/s, q 1200 psf) | FLAAP | MSC Nastran | 차이 |
|---|---:|---:|---:|
| 방향타 | 0.02057208 rad = 1.178694° | 0.02058725 rad = 1.179563° | −0.074 % |
| 롤 각속도 pb/2V | 0.2603025 (749.33 °/s) | 0.2600432 | +0.100 % |
| 옆미끄럼각 | −0.01857746 rad = −1.06441° | −0.01823546 rad = −1.04481° | −1.88 % (β가 크기로 더 큼) |
| 미계수, 강체 열 15개 (CY, Cl, Cn × beta, roll, yaw, aileron, rudder) | | | 모두 0.0001 % 안 |
| 미계수, restrained 열 15개 | | | 최대 1.84 % (Cn_roll_rate), 나머지 1.74 % (CY_roll_rate) 이하, 대부분 0.6 % 안 |
| 미계수, unrestrained 열 15개 | | | 최대 0.65 % (Cn_roll_rate) |

미계수의 대표 값 (restrained, FLAAP 대 Nastran): CY_beta −0.669410 대 −0.669750 (+0.05 %), Cn_beta 0.242413 대 0.242540 (−0.05 %), Cl_aileron 0.299042 대 0.299337 (−0.10 %), CY_roll_rate 0.118853 대 0.120962 (−1.74 %), Cn_roll_rate −0.039791 대 −0.040538 (+1.84 %), Cl_roll_rate −0.506059 대 −0.507022 (+0.19 %), CY_aileron −0.113548 대 −0.114221 (+0.59 %), Cn_aileron 0.041257 대 0.041495 (−0.57 %).

- 방향타와 롤 각속도는 0.1 % 안, 옆미끄럼각은 1.9 %로 모두 5 % 안이다. 그래서 "차이가 나는 이유" 슬라이드는 없다.
- 이전 덱의 옆미끄럼각 차이는 "+1.9 %"로 적혀 있었다 (크기가 1.9 % 더 크다는 뜻). 이번에 FLAAP − 기준의 부호 규약에 맞춰 −1.9 %로 고쳤다 (β가 음수이므로 FLAAP 값이 더 음수다).
- 기준 파일에 적힌 이전 benchmark의 미계수 차이 (CY_yaw_rate +0.10 %, Cl_aileron +0.08 %, Cn_beta −0.00 %)는 이번 비교와 열이 정확히 같은지 확인하지 못해 따르지 않았다. 위 표는 이번에 PDF 값과 `derivatives.txt`로 새로 계산한 것이다.

### 옆미끄럼각 1.9 % 차이는 어디서 오는가 (대수 확인)

트림 방정식 (CY = Cl = Cn = 0, 보조익 고정, 요 각속도 0, 가속도 0)을 미계수 표만으로 풀어 보았다.

- Nastran의 restrained 열로 풀면 β = −0.0182355, 롤 각속도 0.2600432, 방향타 0.0205872로, 인쇄된 트림 값을 재현한다.
- FLAAP의 restrained 열로 풀면 β = −0.018594, 0.2603020, 0.0205667이고, FLAAP의 실제 트림 결과 (−0.0185775 등)와 0.1 % 근처다.
- Nastran 표에서 roll_rate 열과 aileron 열 두 개만 FLAAP 값으로 바꿔 풀면 β = −0.0185778, 0.2603019, 0.0205707로 FLAAP 트림 결과 (−0.0185775, 0.2603025, 0.0205721)와 5자리까지 같다. roll_rate 열만 바꾸면 β = −0.018987, aileron 열만 바꾸면 −0.017827이다.

그러므로 옆미끄럼각의 1.9 % 차이는 restrained roll_rate 미계수 (CY, Cn에서 1.7 ~ 1.8 %)와 aileron 미계수 (CY, Cn에서 0.6 %)의 차이에서 나오는 것이 **확인됨** (표만으로 푼 대수 확인이다). β는 작은 값 (−1.04°)이라서 이 작은 미계수 차이가 상대 차이로 커진다. 이 미계수들이 왜 다른가는 **모름**이다 (롤 각속도와 보조익은 날개 휨이 가장 크게 기여하는 항이라 구조 강성, 스플라인, 공력 보간 중 어느 것인지 가려내지 않았다).

### 코드 변경 영향

두 config를 오늘 코드로 다시 돌려 이전 출력 (2026-12-14)과 비교했다. 트림 변수와 미계수는 모든 자리에서 같다. results.txt에는 새 키가 늘었다 (`summary.hinge_moments_Nm.aileron` −33322.01 N m, `summary.hinge_moments_Nm.rudder` −699.6952 N m, `summary.hinge_moment_basis`, `summary.laminate_shear`, 미계수 쪽 `restrained_valid` 등). 평형 잔차는 1.7e-15에서 2.3e-16으로, 질량 · 관성 값은 마지막 자리만 달라졌다. 최근 코드 변경은 이 케이스의 숫자를 바꾸지 않았다.

## 가정과 한계 (방법 차이, 숨기지 않음)

- Nastran은 이 덱을 SOL 144로 푼 값이고, FLAAP은 자체 보 FE, DLM (k = 0), 스플라인으로 푼다. 같은 덱 구성이지만 풀이기가 다르다.
- 덱은 원본이 아니라 가이드 목록에서 옮긴 것이다 (위 주의).
- 단일 운전점 (M 0.9, q 1200 psf, 정상 롤)이다. 요 각속도 · 가속도 트림 (TRIM 2, 급격한 롤)은 이 폴더에서 비교하지 않았다.
- 덱의 OMIT1, SUPORT는 FLAAP이 쓰지 않는다 (전체 모델을 푼다). 로그와 Studio 경고에 "OMIT1, SUPORT ignored"로 나온다. 강체 모드 3개 (lateral, roll, yaw)는 덱에서 자동으로 확인된다.
- 힌지 모멘트 (aileron −33322 N m, rudder −699.7 N m)는 FLAAP이 내는 값이지만 이 가이드 표에 비교할 값이 없다 (찾지 못함). 비교하지 않았다.
- Studio의 Interpolation 페이지는 수직꼬리 패널이 가장 가까운 보 절점에서 1.61 m (패널 크기의 1.49배) 떨어졌다고 경고한다 (보 모델 때문이고 덱의 SPLINE2 연결 그대로다).

## 실행

```
python -X utf8 FLAAP_main.py --config validation/41_trim_steady_roll_ha144d_sol144/input/config_ha144d_trim1.txt   # 정상 롤 트림, 약 3 s
python -X utf8 FLAAP_main.py --config validation/41_trim_steady_roll_ha144d_sol144/input/config_ha144d_derivs.txt  # 미계수, 약 2 s
```

Studio: Job 페이지의 Trim / static aeroelastic, Structure에서 Import file (Nastran) `ha144d.bdf`, Units `ft, slug, s`, 강체 운동 lateral, roll, yaw, Keep rigid-body modes Yes, Aero geometry / Aero panels는 덱에서 읽음 (패널 56개, DLM 자동 선택), Trim conditions에서 속도 306.27801 m/s, Mach 0.9, 밀도 1.225 kg/m³, TRIM card id 1 (보조익 25° 고정).

## 덱

`41_trim_steady_roll_ha144d_sol144.pptx` (14장)이 현재 덱이다. `build/build_tutorial.js` 가 2026-12-30 에 다시 찍은 Studio 화면(`output/gui_steps/`)으로 전체를 만든다. 비교 수치는 바뀌지 않았고, 옆미끄럼각 차이 −1.9 %와 부호 설명은 그대로다.
