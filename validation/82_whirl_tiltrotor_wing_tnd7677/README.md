# 82 틸트로터 날개 모드 안정성 (whirl route, 날개 모드 위 프로프로터, 블레이드 lag + 회전수 자유도), Bell 25-ft 로터, NASA TN D-7677

작성: 2026-12-22. 근거 수준: **실험** (NASA Ames 40 x 80 ft 풍동, 실물 크기 Bell 25-ft 짐벌 stiff-inplane 프로프로터를 외팔 날개 끝에 달고 windmilling). 2차 기준은 같은 보고서에 실린 Johnson의 이론 곡선 ("present theory")이다. 이 폴더의 숫자는 이 날짜의 코드로 돌린 결과다.

**시험은 플러터 경계에 닿지 않았다.** 풍동 최대 속도 (약 200 kn)까지 측정한 모든 감쇠비가 양수다 (보고서 p.149). 그래서 이 케이스는 플러터 속도가 아니라 **안정한 날개 모드 (q1 수직 굽힘, q2 시위 방향 굽힘, p 비틀림)의 감쇠비와 진동수**를 속도와 회전수에 따라 비교한다.

## 검증하는 능력

`model whirl`, `mode forward`의 결합 모델 (`flaap/whirl_coupled.py`): 날개 모드가 허브를 나르는 지지 (`support wing_modes`, `wing_modeN`), 짐벌 플랩 (주기 2 자유도), 등가 힌지의 블레이드 lag (주기 2 + 집합 1 자유도, `rotor_lag hinged`, 회전 lag 진동수가 V/ΩR에 따라 변하는 표 `rotor_lag_frequency_table`), 자유 회전수 (`rotor_speed_dof free`, autorotation), 준정상 날개 띠 공력 (`wing_span`, `wing_chord`, `wing_lift_slope`), 블레이드 요소 로터 하중 (트림: 축 토크 0, windmilling). 질량 행렬은 블레이드 점질량의 수치 Lagrangian, 로터 하중은 같은 블레이드 요소 식을 lag / 회전수 / 날개 운동까지 넣어 수치 미분한다.

## 기준 자료

- W. Johnson, "Dynamics of Tilting Proprotor Aircraft in Cruise Flight", NASA TN D-7677 (1974). 파일 `validation/research/run_2026-12-16/dl/tnd7677/tnd7677.pdf` (NTRS, 264쪽), SHA-256 `d4195b91d2dd4531c4ca209e98dc85894171d2a66309fde1938e8edd80df9a6c`. 인쇄 쪽 = PDF 쪽 - 14.
- 입력: Table 3 (인쇄 p.139-142 = PDF 153-156)과 본문 (p.13-14, 20, 49, 66, 109-122, 143-151). 모든 값, 쪽, SI 환산은 `input/reference_tnd7677.txt`에 있다. 쪽 이미지를 보고 옮겼다 (PDF 글자층은 C_q1 quarter를 '5590'으로 잘못 읽는다; 그림, ft-lb 값 2646 x 1.3558 = 3587, C* 0.35가 모두 3590이다).
- 기준 점과 곡선: 그림 28-31, 33 (인쇄 p.205-210)의 시험 기호와 Johnson 이론 곡선, 그림 14(a) 비틀림, 그림 16(b) lag 진동수를 `input/digitize_tnd7677.py`로 쪽 이미지에서 읽었다 (PyMuPDF 렌더, 기울기 보정, 축 눈금 보정, 기호 중심 / 곡선 추적). 결과 `input/digitized_tnd7677.txt`. 불확실성: 감쇠비 ±0.001 (시험 기호) / ±0.0007 (곡선), 진동수 ±0.01 /rev, 속도 ±0.5 kn, 그림 16(b) ν_ζ ±0.015 /rev.
- 시험 방법 (p.149-150): 날개 끝의 공력 가진 vane으로 흔든 뒤 멈추고 감쇠 진동에서 진동수와 감쇠를 구했다. q1에 가장 잘 맞는 방법이라 q2 감쇠는 2점, p는 흩어짐이 크다.
- Johnson 이론은 같은 Table 3 입력을 쓴 9 자유도 모델이다 (탄성 블레이드 모드, 날개 3 모드, 회전수 자유도). FLAAP와 독립된 계산이지만 입력이 같으므로 "다른 해석" 수준의 2차 기준이다.

## 결과 (FLAAP - 기준, 감쇠비는 절대 차이)

headline config: `input/config_tnd7677_bell_full_458rpm.txt` (전 강성 날개, 458 rpm, 30-215 kn). 전체 비교: `input/run_tnd7677.py` -> `output/tnd7677_comparison.txt`, 그림 `output/tnd7677_fig28.png ... fig33.png`.

등급: **limited** (case 81과 같은 기준: 공진대 밖의 q1 감쇠와 모든 진동수는 시험과 Johnson 이론 수준으로 맞지만, q1 / ζ-1 lag 공진 근처 (176-201 kn, 그림 29의 185 kn)는 +25 ~ +140 % 차이가 나고 185 kn rpm 스윕은 경향이 반대다).

### 그림 28: 속도 스윕, 전 강성 날개, 458 rpm (시험 = 1순위)

| 모드, 양 | n | FLAAP - 시험 평균 | 평균 \|차\| | 최대 \|차\| | Johnson 이론 - 시험 평균 \|차\| |
|---|---:|---:|---:|---:|---:|
| q1 감쇠비 (시험 평균 0.0315) | 10 | +0.0044 | 0.0054 | 0.0176 (176 kn) | 0.0046 |
| q1 진동수 [/rev] | 8 | +0.0195 (+4.9 %) | 0.0195 | +0.038 (+10 %, 201 kn) | - (곡선이 73 kn 위에서 가려짐) |
| q2 감쇠비 | 2 | -0.0023 | 0.0061 | 0.0084 | 0.0101 |
| q2 진동수 | 5 | -0.027 (-3.9 %) | 0.029 | -0.070 (-9.3 %) | - |
| p 감쇠비 | 8 | -0.0077 | 0.0143 | 0.0334 | 0.0144 |
| p 진동수 | 8 | +0.094 (+7.5 %) | 0.094 | +0.151 (+12.3 %) | - |

- q1 감쇠비는 80-165 kn의 8점에서 -0.005 ~ +0.007 안이다. 176 kn과 201 kn에서 +0.018 / +0.011 높다 (아래 원인 1).
- Johnson 이론 곡선 대비 (2순위): q1 감쇠 평균 +0.0023 (평균 \|차\| 0.0033, 최대 +0.016 at 185 kn), p 감쇠 +0.0012 (최대 0.0024), q2 감쇠 -0.0117 (-25 %, 원인 4). 진동수는 30-70 kn에서 q1 +0.008 (+1.9 %), q2 +0.014 (+2.1 %), p +0.036 (+2.7 %).
- q1 감쇠의 최대: FLAAP 0.0666 at 185 kn, Johnson 0.0519 at 175 kn, 시험 0.040 ~ 0.042 (176-201 kn).

### 그림 33: lag 운동의 영향 (q1 감쇠 vs V/ΩR)

- 전 강성 + lag: FLAAP - 시험 평균 +0.0033 (평균 \|차\| 0.0051, 10점). 1/4 강성 (229 rpm): +0.0089 (평균 \|차\| 0.0089).
- 주기 lag 자유도를 뺀 FLAAP (`rotor_lag none`) - Johnson의 "ζ1C, ζ1S 없음" 곡선: 평균 +0.0020, 최대 0.0030. 보고서 p.151이 말한 결과 ("lag 없는 전 강성 ≈ 1/4 강성")도 FLAAP에서 그대로 나온다 (그림 오른쪽 아래 두 점선).
- ζ - 1 (후퇴 lag) 모드 진동수: FLAAP - Johnson은 V/ΩR 0.1-0.3에서 -0.02 ~ 0, 0.35-0.6에서 +0.02 ~ +0.046 (+3.6 ~ +10.6 %). 이 차이가 q1/ζ-1 공진 위치를 옮긴다 (원인 1).

### 그림 30, 31: 1/4 강성 날개 (229 rpm, 155 kn 위는 V/ΩR = 0.840로 회전수 상승)

| 비교 | n | FLAAP - 시험 평균 (평균 \|차\|) | Johnson - 시험 평균 (평균 \|차\|) | FLAAP - Johnson 곡선 평균 (최대) |
|---|---:|---:|---:|---:|
| 그림 30 q1 감쇠 (속도 스윕) | 16 | +0.0114 (0.0114) | +0.0063 (0.0063), 150 kn까지 9점 | +0.0015 (0.0035) |
| 그림 30 p 감쇠 | 9 | +0.0158 (0.0163) | +0.0150 (0.0158) | +0.0023 (0.0058) |
| 그림 30 q1 진동수 | 13 | +0.036 /rev (+10 %) | - | - |
| 그림 31 q1 감쇠 (rpm 스윕 150, 170 kn) | 17 | +0.0027 (0.0060) | -0.0082 (0.0092), 14점 | +0.0084 (0.0105) |
| 그림 31 p 감쇠 | 10 | +0.0028 (0.0055) | -0.0027 (0.0045), 9점 | +0.0025 (0.0058) |

- lag 공진이 없는 1/4 강성에서 FLAAP는 Johnson 곡선을 0.002 안팎으로 따라간다. 시험과의 차이는 Johnson 이론과 같은 방향이다 (원인 5).

### 그림 29: 회전수 스윕, 전 강성 날개 (q1 감쇠)

| 속도 | FLAAP - 시험 (3점) | Johnson - 시험 | FLAAP - Johnson 곡선 평균 |
|---|---|---|---:|
| 185 kn | +0.017, +0.039, +0.046 | 평균 \|차\| 0.0116 | +0.027 |
| 162 kn | -0.004, +0.002, +0.016 | 0.0065 | -0.001 |
| 150 kn | +0.002, +0.004, +0.013 | 0.0120 | -0.007 |

- 185 kn에서 FLAAP는 회전수가 오를수록 감쇠가 오르고 565 rpm에서 0.083으로 최대가 된다. 시험과 Johnson은 내려간다. FLAAP의 q1/ζ-1 공진이 이 속도에서 높은 회전수 쪽에 있기 때문이다 (원인 1). 162, 150 kn에서는 경향이 맞다.

### 변형 (그림 28, q1 / q2 / p 감쇠의 FLAAP - 시험 평균, q1 최대)

| 변형 | q1 | q2 | p | q1 최대 |
|---|---:|---:|---:|---|
| baseline | +0.0044 | -0.0023 | -0.0077 | 0.0666 at 185 kn |
| `nolag` (lag 없음) | -0.0041 | -0.0028 | -0.0106 | 0.0409 at 215 kn |
| `fixedrpm` (회전수 고정) | +0.0108 | -0.0021 | -0.0047 | 0.0802 at 190 kn |
| `cla2pi` (날개 C_Lα 2π) | +0.0071 | -0.0023 | -0.0055 | 0.0716 at 185 kn |
| `nowingaero` (날개 공력 없음) | -0.0045 | -0.0023 | -0.0147 | 0.0497 at 185 kn |
| `cut10` (로터 root cutout 0.1) | +0.0026 | -0.0025 | -0.0083 | 0.0632 at 185 kn |
| `frozen` (유도속도 섭동 없음) | +0.0044 | +0.0007 | -0.0077 | 0.0666 at 185 kn |
| `nu_m003` (ν_ζ - 0.03 /rev, 민감도) | +0.0063 | -0.0025 | -0.0076 | 0.0693 at 170 kn |

- lag와 회전수 자유도가 q1 감쇠를 크게 바꾼다: lag을 빼면 공진 봉우리가 없어지고 (Johnson의 그림 33과 같은 결론), 회전수를 고정하면 봉우리가 0.067 -> 0.080으로 커진다. 과제가 요구한 "lag 없이"와 "회전수 고정"이 이 두 줄이다.
- 날개 공력은 q1 감쇠를 약 0.009, p 감쇠를 약 0.007 올린다. 날개 C_Lα는 보고서에 값이 없다 (가정 참고).

## 가정과 한계

보고서에 없어서 가장 단순한 값을 골랐다 (모두 `config` 머리말과 `reference_tnd7677.txt`에 적었다):

- 로터 root cutout 0, tip end 1 (보고서에 없음). 허브 질량과 허브 회전 관성 0 (Table 3에 없음; Johnson의 q1 관성식 (182)도 로터는 블레이드만).
- 블레이드: 짐벌 플랩은 강체, lag는 **등가 힌지** e/R = 0.118 (M e² + 2 S_ζ e + I_ζ = I_0에서), S_ζ = S*_ζ I_b/R, I_ζ = I*_ζ I_b. Johnson은 탄성 블레이드 모드를 쓴다. 집합 플랩 (coning, ν_β0 1.85)은 FLAAP 짐벌 모델에 없다 (보고서 p.143: coning은 거의 참여하지 않음).
- 회전 lag 진동수: 그림 16(b) 표. V/ΩR 0.3 아래는 첫 구간 기울기로 0.1까지 연장 (Johnson의 그림 33(b) ζ-1 0.77 /rev at 0.1이 ν ≈ 1.77을 뜻하고, 연장값은 1.75). 다른 회전수는 네 곡선 (229, 350, 458, 550 rpm)을 같은 V/ΩR에서 ν²를 1/Ω²에 대해 선형 보간 (Southwell 형태, 550 rpm 위와 229 rpm 아래는 외삽).
- Autorotation: ζ0는 회전수 섭동 (`rotor_speed_dof free`, p.66). FLAAP는 그와 별도로 집합 lag 모드 (lag_0, 스프링 있음)를 가진다. 허브 관성이 0이라 이 모드는 6-7 /rev에 있어 날개 모드와 섞이지 않는다. 다른 로터 모드의 저속 진동수는 Johnson 그림 18과 맞는다 (β+1 1.92, ζ+1 2.85 /rev at 30 kn).
- 공력: 선형 양력 (a 5.7, stall 없음: `rotor_cl_max 50`), c_d0 0.0065 상수 (식 (56a)의 상수항, p.49; 이론은 상수 c_d0, p.20), 2D 준정상, momentum 유도속도 (섭동 상태마다 다시 풂; Johnson은 유도속도 섭동을 넣지 않음, p.13-14 -> 변형 `frozen`). 밀도 1.2586 kg/m³은 Lock 수에서 (시험 밀도는 인쇄되지 않음).
- 날개: 모드는 Table 3의 일반화 질량 / 강성 / 감쇠 그대로. 허브 이동은 q1: 수직 y_T, roll 1.74; q2: 길이 방향 y_T, yaw -1.74 (오른쪽 날개); p: pitch 1. 기준점은 날개 끝 유효 탄성축 (허브 뒤 h_EA = 0.342 R)이고, q2의 yaw는 spar (h = 0.261 R)를 축으로 돌도록 허브 옆 이동 -1.74 (h_EA - h)를 더했다 (식 (183), (191)). 파일론 질량 m_P = m*_P (N/2) I_b / y_T², 무게중심 z_PEA 0.191 m 앞, 관성 I_Py, I_Px (탄성축 기준, p.114), 파일론 roll 관성 0 (식 (182)에 없음).
- 날개 공력: 준정상 띠 이론, 모드 형상 (y/y_T)² (굽힘)과 y/y_T (비틀림) (p.115). **C_Lα = 2π AR/(AR+2) = 4.82 (AR 6.6)는 가정**이다 (보고서 식 (193)-(195)는 C_Lα, C_L0, C_D0를 쓰지만 값을 주지 않음). C_L0 = C_D0 = 0.
- 후퇴각 -6.5°, 상반각, 받음각에 의한 결합 (식 (181), (191)의 δ_w 항)은 유효 탄성축 위치 (h_EA) 외에는 넣지 않았다.
- 1/4 강성의 155 kn 위: 모든 점을 V/ΩR = 0.840으로 계산 (곡선). 시험 점 비교는 각 점에 인쇄된 V/ΩR (.840, .832, .853)을 쓴다.
- 디지털화 불확실성 (위)은 비교에 그대로 남는다. 시험 데이터의 측정 불확실성은 보고서에 없다.

## 왜 안 맞는가

| # | 항목 | 크기 | 원인 | 상태 |
|---|---|---|---|---|
| 1 | q1 감쇠 봉우리 (176-201 kn)와 그림 29의 185 kn | 봉우리 0.067 vs Johnson 0.052, 시험 0.040; 185 kn rpm 스윕 +0.017 ~ +0.046 | q1과 ζ-1 lag 모드의 공진. 같은 ν_ζ (그림 16(b))를 넣었는데 FLAAP의 결합 ζ-1 진동수가 V/ΩR 0.35-0.6에서 Johnson보다 0.02-0.046 /rev 높다. Johnson의 ν - 1 - ζ-1 차이는 콜렉티브 (25-40°)가 커질수록 커진다 (0.014 at 0.3 -> 0.096 at 0.6). FLAAP는 0.011 -> 0.062. 후보: 탄성 stiff-inplane 블레이드의 lag 굽힘은 큰 피치에서 시위 방향 (원판면에서 25-40° 기운 방향)으로 일어나 면외 성분을 갖는데, FLAAP의 등가 힌지는 순수 면내 회전이다. 공진 위치는 매우 민감하다: ν_ζ를 0.03 /rev (디지털화 불확실성의 2배) 낮추면 봉우리가 185 -> 170 kn으로 옮겨지고 185 kn 시험 3점의 차이가 +0.001, +0.018, +0.001로 준다 (대신 162, 150 kn에서 공진이 높은 회전수로 들어와 그림 29 전체 평균은 +0.015 -> +0.013). | candidate |
| 2 | q1 진동수 (전 강성, 1/4 강성) | +1 ~ +10 % (고속일수록 큼); 1/4 강성 +10 % | 시험의 q1은 속도에 따라 0.41 -> 0.38 /rev로 내려가지만 FLAAP는 0.415 -> 0.408로 거의 그대로다 (공진 근처에서는 오른다). Johnson 이론도 저속에서 FLAAP보다 1.9 % 낮을 뿐이고 (73 kn 위 곡선은 그림에서 가려져 비교 못함) 1/4 강성 Table 3 "typical" 0.40 /rev도 시험 0.37보다 높다. 시험 쪽 (감쇠 진동에서 읽은 진동수, 측정 불확실성 없음)인지 모델 (날개 공력 강성, 후퇴각 결합)인지 분리하지 못했다. | unknown |
| 3 | p 진동수 | +7.5 % vs 시험 (흩어짐 1.22-1.36), +2.7 % vs Johnson | 시험 점이 ±0.07 /rev 흩어진다. Johnson과의 +2.7 %의 후보: 후퇴각에 의한 비틀림-굽힘 결합 (δ_w3, ξ_w 항)을 넣지 않음, 파일론 관성 기준점. 확인하지 못함. | unknown |
| 4 | q2 감쇠 vs Johnson | -0.012 (-25 %) | 유도속도 섭동: Johnson은 유도속도 섭동을 넣지 않는다 (p.13-14). `frozen`이면 차이가 -0.0086으로 줄고 저속 (30 kn)에서 0.030 -> 0.040 (Johnson 0.048). 나머지는 모른다. 시험은 2점 (0.044, 0.032)이 FLAAP (0.036)를 사이에 둔다. | candidate |
| 5 | 1/4 강성 q1 / p 감쇠 vs 시험 | +0.011 / +0.016 | Johnson 이론도 같은 방향 (+0.006 / +0.015)이고 FLAAP - Johnson은 +0.0015 / +0.0023이다. 공통 원인 후보: 날개 구조 감쇠 (p.144: "not well known", 로터 없이 V = 0에서 측정)와 날개 C_Lα (가정; `nowingaero`는 q1 감쇠를 0.009 낮춤). | candidate |
| 6 | p 감쇠 vs 시험 (전 강성) | 평균 \|차\| 0.014 | 시험 점이 0.025-0.068로 흩어진다. Johnson 이론의 평균 \|차\| (0.0144)도 같다. 시험 흩어짐이다. | confirmed |

## 일관성 확인 (검증이 아님)

- 수치 Lagrangian 질량 / 자이로 / 강성 행렬이 해석식 플랩 모델과 1e-6 안에서 같다 (힌지, 짐벌, 허브 관성 포함), 공력 미분도 같다 (`tests/test_whirl_lag.py`, 16개). lag 진공 진동수 |1-ν|, ν, 1+ν, 구동계 진동수 √(k/I_p), 날개 띠 heave 감쇠 ½ρVcC_Lα s/5를 확인한다.
- 이 케이스를 위한 코드 변경 (결합 모델, 새 키) 뒤에도 whirl 케이스 80, 81의 비교 파일 (`tnd1807_comparison.txt`, `tp1047_comparison_tp.txt`)이 case_id 줄을 빼고 모든 숫자가 같다.
- 날개 모드의 비결합 진동수 (모드 + 파일론 + 블레이드 질량): q1 3.17 Hz, q2 5.16 Hz (Table 3 typical 3.2, 5.35 Hz); 결합 저속 q1 0.418, q2 0.684, p 1.389 /rev (Table 3 typical 0.42, 0.70, 1.30).

## 실행

```
python -X utf8 FLAAP_main.py --config validation/82_whirl_tiltrotor_wing_tnd7677/input/config_tnd7677_bell_full_458rpm.txt   # 약 10 s
python -X utf8 validation/82_whirl_tiltrotor_wing_tnd7677/input/run_tnd7677.py      # 그림 28-31, 33 전부, 약 3 min
python -X utf8 validation/82_whirl_tiltrotor_wing_tnd7677/input/run_tnd7677.py --only fig28 --quick   # 약 10 s
python -X utf8 -I validation/82_whirl_tiltrotor_wing_tnd7677/input/digitize_tnd7677.py <tnd7677.pdf> [--check]   # 디지털화 다시
```

## Studio에서 설정할 화면과 키

Job 화면에서 whirl flutter (forward)를 고르고 `mode forward`.

1. Rotor: `rotor_blades 3`, `rotor_radius`, `rotor_chord`, `rotor_lift_slope 5.7`, `rotor_cd0`, `rotor_cl_max`, `rotor_root_cutout`, `rotor_tip_end`, `rotor_twist_table` (r/R, θ-θ75 쌍), `rotor_rpm`, `rotor_torque 0` (windmilling), `rotor_inflow`.
2. Flapping blades: `rotor_flap gimballed`, `rotor_blade_mass`, `rotor_blade_static_moment`, `rotor_blade_inertia`, `rotor_flap_spring`, `rotor_flap_damping`, `rotor_delta3_deg`.
3. Lag (rotor_flap을 고르면 보임): `rotor_lag hinged`, `rotor_lag_offset`, `rotor_lag_static_moment`, `rotor_lag_inertia`, `rotor_lag_frequency_table` (V/ΩR, ν 쌍; 또는 상수 `rotor_lag_frequency` / `rotor_lag_spring`), `rotor_lag_damping`.
4. Rotor speed: `rotor_speed_dof free` (windmilling) / `fixed` / `drivetrain` (+ `rotor_drive_stiffness`, `rotor_drive_damping`).
5. Wing-mode mount: `support wing_modes`, `pivot_distance` (허브 -> 날개 기준점), `wing_mode1..3` (name, mass, stiffness 또는 frequency, damping 또는 zeta, translation, rotation), `wing_pylon_mass`, `wing_pylon_cg`, `wing_pylon_inertia`, 날개 공력 `wing_span`, `wing_chord`, `wing_lift_slope`, `wing_ac_offset` (선택 `wing_cl0`, `wing_cd0`, `wing_bending_exponent`, `wing_torsion_exponent`).
6. Flight: `density`, `velocities` (시작, 끝, 개수 [m/s]).

결과: `flutter_whirl.txt` (가지별 감쇠 / 진동수), `curves_whirl_damping.txt` (감쇠비와 /rev 진동수), `curves_whirl_trim.txt` (콜렉티브, 추력), `results.txt`의 `summary.coupled` (자유도, lag 진동수 범위)와 `summary.rotor.uncoupled_hz`.
