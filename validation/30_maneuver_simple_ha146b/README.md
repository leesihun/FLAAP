# 30. 보조익 롤 기동 (정적 롤 + 과도 롤), 날개 -- MSC Nastran HA144B / HA146B와 비교

## 무엇을 검증하는가
- 보조익을 돌렸을 때의 롤 거동: 정적 롤(롤 안정 미계수, 보조익 효율, 정상 롤 pb/2V, 힌지 모멘트, 박스 압력, 변위)과 시간 영역 롤 응답(보조익 펄스 후 롤각, 롤 각속도).
- 탄성 보조익 효율 대 동압 q, 보조익 반전(reversal) 동압.
- 레벨: **다른 코드(MSC Nastran)**. 실험값 아님. 기준 숫자는 모두 가이드에 인쇄된 값을 옮겨 적은 것(`input/reference_*.txt`, 쪽 번호 포함).

## 출처
MSC Nastran 2023.1 Aeroelastic Analysis User's Guide (`validation/gui_2026-12-10/sources/msc_aeroelastic_2023_1.pdf`).
- HA144B (SOL 144, 정적 롤): Listing 7-7/7-8 입력(PDF pp.265-269), Listing 7-9 결과(pp.270-272), Figure 7-9(p.259).
- HA146B (SOL 146, 과도 롤): Listing 9-4/9-5 입력(pp.686-690), Listing 9-6 결과(pp.690-693), 본문(pp.684-686).
- 가이드에는 .bdf 파일이 없다. `input/ha144b.bdf`, `ha146b.bdf`는 인쇄된 카드를 한 장씩 옮긴 것이다 (GENEL 행렬은 HA146A 입력과 필드 단위로 대조). 설명은 `input/INPUT_SOURCE.txt`.

## 결과 (FLAAP / Nastran - 1, 단위 %)
### HA144B 정적 롤 (보조익 1 rad, q = 4.0075 psi, M 0) -- `compare_ha144b.py` -> `output/ha144b_compare.txt`
| 양 | FLAAP | MSC Nastran | 차이 |
|---|---|---|---|
| Cl_p, 강체 | -0.4414531 | -0.4414531 | 0.0000 % |
| Cl_p, 자유-자유 탄성(unrestrained) | -0.5059589 | -0.5059597 | -0.0002 % |
| Cl_보조익, 강체 | 0.1448708 | 0.1448708 | 0.0000 % |
| Cl_보조익, 탄성 | 0.1028539 | 0.1028534 | +0.0005 % |
| 정상 롤 pb/2V (trim) | 0.2032851 | 0.2032838 | +0.0006 % |
| 58개 박스 dCp (상대 RMS / 최대) | | | 0.0016 % / 0.0041 % |
| 격자 7,8,9,10,12 T3 변위 (최대) | | | 0.0010 % (아래 가정 3 적용 후) |
| 보조익 회전 R2(격자 12) | 0.0506445 rad | 0.0506450 rad | -0.0011 % |
| 보조익 힌지 모멘트 | 29,280.6 N m | k_act x R2 = 29,426.9 N m | -0.50 % |
| 반전 동압 | 11.0574 psi | 11.06 psi (본문) | -0.02 % |
| 반전 속도 | 789.0 mph | 789 mph (본문) | -0.01 % |

### 보조익 효율 pb/2V 대 q (Figure 7-9, 그림에서 읽은 값, 읽기 오차 약 +-0.001) -- 액추에이터 모드 없이(nmodes 10)
| q [psi] | 그림 | FLAAP | 차이 |
|---|---|---|---|
| 0 | 0.3331 | 0.3282 | -1.5 % |
| 2.05 | 0.2750 | 0.2705 | -1.6 % |
| 4.04 | 0.2156 | 0.2132 | -1.1 % |
| 6 | 0.1583 | 0.1555 | -1.7 % |
| 8 | 0.0964 | 0.0952 | -1.2 % |
| 10 | 0.0327 | 0.0334 | +2.3 % |
| 12 | -0.0285 | -0.0299 | -5.0 % (값이 더 작은 쪽, 크기로는 5.0 % 큼. 영 교차 근처, 아래 "왜 안 맞는가" 2) |

액추에이터 모드(11번째 모드, 60 Hz)를 넣으면(`config_ha144b_effectiveness.txt`) q = 4.0075 psi에서 pb/2V = 0.20329 (목록 0.203284; 정확한 trim 값은 위 표의 +0.0006 %), 반전 11.058 psi.

### HA146B 과도 롤 (보조익 펄스 1 rad, 1 s 유지 후 반전) -- `compare_ha146b.py` -> `output/ha146b_compare.txt`
격자 11의 R1(t) - R1(0.2 s) [rad] (Nastran R1은 오른 날개 아래가 +, FLAAP 뱅크각은 오른 날개 위가 +이므로 부호 반대로 비교).
| t [s] | Nastran | FLAAP | 차이 |
|---|---|---|---|
| 0.3 | 0.00898 | 0.04885 | +443.8 % (왜 안 맞는가 1) |
| 0.4 | 0.16463 | 0.16395 | -0.41 % |
| 0.6 | 0.56247 | 0.56392 | +0.26 % |
| 0.8 | 1.08281 | 1.09181 | +0.83 % |
| 1.0 | 1.69926 | 1.70745 | +0.48 % |
| 1.1 | 2.03604 | 2.03092 | -0.25 % |
| 1.2 | 2.36364 | 2.36743 | +0.16 % |

0.2 ~ 1.2 s 전체: 차이의 RMS는 최대 |R1 증가|의 0.64 %, 최대 1.69 %.
롤 각속도 1.18~1.20 s: Nastran 3.2999 rad/s (가이드 3.30), FLAAP 3.3746 (+2.26 %). 1.0~1.2 s 평균: 3.3219 대 3.2999 (-0.66 %).
pb/2Va (b = 1000 in, 가이드 방식): 가이드 0.197, Nastran 표본 0.1974, FLAAP 0.2018 (+2.5 %).
고유진동수 12개: 최대 0.0001 % 차이 (`reference_msc_nastran_ha146b.txt`).

## 가정 (입력에 없어서 내가 정한 것)
1. HA146B의 보조익 강제 회전(EPOINT 115 + DMIG ENFORCE)은 FLAAP의 FE 해석기가 읽지 못한다 -> 같은 회전을 힌지 축 기준 강체 회전으로 넣기 위해 `ha146b.bdf` 끝에 AELIST 2005 / AESURF 503 / CORD2R 10 (HA144B와 같은 카드)을 추가했다. `unsupported_cards ignore`.
2. 감쇠: Nastran TABDMP1 g = 0.03 (구조 감쇠) -> FLAAP `damping 0.015` (점성 zeta = g/2). 강체 롤 모드는 감쇠 없음.
3. 정적 변위 비교: Nastran 변위는 SUPORT(격자 11) 기준, FLAAP trim은 평균축 기준이라 강체 롤 한 값(phi0 = -0.010954 rad)을 격자 5개에 맞추어 뺐다. 이 값 하나만 맞춤(비교 양과 무관한 자유도 1개).
4. SPLINE 겹침 규칙: HA144B에서 SPLINE2 102(격자 1..11, 박스 2001..2016)와 SPLINE1 104(격자 8, 10, 12, 박스 2005..2018)가 박스를 같이 가진다. 가이드는 겹침 처리를 설명하지 않는다. 구현한 규칙(`flaap/io/nastran_aero.py:992 _spline_owner`): 보조익 AELIST 박스는 격자 수가 가장 적은 스플라인(전용 스플라인), 그 밖의 겹친 박스는 격자가 가장 많은 스플라인. 이것은 **해석(추정)**이며 HA144B 목록으로 확인된다: 예전 규칙("나중 것이 이김")은 Cl_보조익 +3.8 %, pb/2V +3.2 %, 박스 dCp +3.4 %였고, 합산 / 평균 / 104가 14박스 전부를 가짐은 각각 -2.42 / -0.593 / -2.34 배로 크게 어긋났다. 104를 보조익 6박스에 한정하면 1e-5로 일치한다 (이 입력에 대해서만 확인).
5. Figure 7-9는 그림 읽기값이다 (+-0.001). 표의 q=0, 2.05, 4.04, 6, 8, 10, 12 psi.
6. 부호: FLAAP 제어 +는 뒷전 아래, FLAAP roll_rate = -Nastran ROLL, Cl_보조익 크기만 비교.
7. 모드 수: HA144B는 11(액추에이터 포함) 또는 10(그림 기준), HA146B는 10(+강체 롤). 60 Hz 보조익 모드는 HA146B에서 입력 자체이므로 응답 모드에서 뺐다.

## 한계 / 하지 못한 것
- 구속(restrained) 미계수(Cl_p -0.5189431, Cl_보조익 0.1054927, URDD4 -0.1064108)는 **비교하지 못했다**: `flaap/restrained.py`가 GENEL 모델을 거절한다(날개 격자에 T3만 있음). 허용된 수정 범위 밖(restrained.py)이라 손대지 않았다.
- 가이드 목록에는 SPC 반력, 단면 전단력/굽힘모멘트가 인쇄되어 있지 않다 -> 구조 단면 하중은 비교 불가. 비교한 "기동 하중"은 박스 압력, 힌지 모멘트, 변위, 롤 응답이다.
- 본문의 교재 값 pb/2V = 0.061(BAH 1955)은 다른 설정(스트립 이론)이라 비교하지 않았다.

## 왜 안 맞는가 (5 % 넘는 양과 못한 것)
1. **HA146B t = 0.3 s, +444 %** (절대 차이 0.04 rad = 전체 크기 2.36 rad의 1.7 %). 0.4 s부터는 0.4~0.8 %로 일치한다. 원인 **unknown**. 시험한 것(하나씩): 명령을 0.05 / 0.1 / 0.2 s 램프로 부드럽게 하면 t = 0.3 s 값은 0.0302 / 0.0177 / 0.0088로 Nastran 0.00898에 가까워지지만 전체 RMS가 2.40 / 4.93 / 9.80 %로 악화 -> "명령이 부드러워서" 가설 기각. 후보(미확인): Nastran은 0~10 Hz 푸리에 합(FREQ1 40 0 0.2 50, 간격 0.2 Hz)으로 푸는 대역 제한 해라 0.2 s 이전에 선행 진동이 보이고(R1(0) = -0.718 rad가 정지 상태가 아님), 시작 직후 곡선이 FLAAP의 시간 적분과 다르다. 결정하려면 같은 입력을 더 촘촘한 주파수(예 FREQ1 간격 0.1 Hz, 상한 20 Hz)로 Nastran에서 다시 돌린 결과가 필요(이 저장소에는 없음). 다른 코드의 같은 격차 문헌: 확인 못함.
2. **Figure 7-9, q = 12 psi, -5.0 % (크기로는 5.0 % 큼)**: 값이 영 교차(11.06 psi) 근처이고 절대 차이 0.0014는 그림 읽기 오차(+-0.001)의 크기다 -> 읽기 불확실성이 지배적(상태: candidate). 또 모든 q에서 FLAAP이 그림보다 약 -1.1 ~ -1.7 % 낮다. q = 0에서는 탄성 효과가 없으므로 강체 비율 0.1448708/0.4414531 = 0.32817이어야 하는데, 이것은 FLAAP 0.3282와 같고 그림은 0.3331(+1.5 %)이다 -> 가이드의 목록 숫자와 Figure 7-9가 서로 1.5 % 어긋남 (Nastran 문서 안의 불일치, 원인 unknown: 그림이 다른 실행에서 나왔을 가능성). 반전 동압은 -0.02 %로 일치하므로 이 격차는 반전 예측에는 영향이 없다.
3. **정상 롤 pb/2V, 액추에이터 모드 없는 계산 0.2142 대 Nastran 정적 0.2033 (+5.4 %)**: HA144B 입력에서 모드 11개(60 Hz 액추에이터 모드 포함)로 한 번 바꾸면 0.2032851(+0.0006 %)이 되므로 이 격차의 원인은 액추에이터 유연성(확인됨, 한 번의 변경으로 닫힘). HA146B 시간 응답(모드 10개)의 t = 1.2 s 값은 가이드 0.197과 +2.5 %로 5 % 미만이다. Nastran 자체의 동적 0.197과 정적 0.203도 3 % 다르다. HA146B의 Nastran 계산이 액추에이터 유연성을 같은 방식으로 포함하는지는 입력만으로 판단하지 못했다(unknown).
4. 구속 미계수 / URDD4 / SPC 반력 / 단면 하중: 위 "한계"의 이유로 **하지 못함** (FLAAP 결함이 아니라 입력 형식/인쇄 부재/범위 제한). 정할 수 있는 방법: Nastran 출력에 GPFORCE 또는 SPC 반력이 있는 실행, 또는 restrained.py가 GENEL 입력을 처리하도록 수정.

## 코드 변경 (이 사례 때문에)
- `flaap/maneuver.py`: `body_axes_model`의 `fit`이 모드가 실제로 움직이는 자유도에서만 강체 운동을 맞춘다(GENEL 날개 격자는 T3만 있어 "roll is not spanned" 오류가 있었음). `flight_states`가 `phi`, `p`를 돌려준다.
- `flaap/launcher/runner.py` (`route_maneuver`): `phi [deg]`, `p [deg/s]` 시계열을 출력.
- `flaap/launcher/specs.py`: maneuver 경로가 `aero_deck` 키를 받음(`_aero_deck_rules`), aero_deck가 있으면 "제어면 필요" 검사(CFG-REQ-002)를 건너뜀.
- `flaap/io/nastran_aero.py:992` `_spline_owner`, `deck_spline_modes`: 위 가정 4의 겹침 규칙(로그에 어느 스플라인이 겹친 박스를 구동하는지 기록).
- 시험: `tests/test_nastran_ha144b.py` (4개 통과).

## 실행 방법
```
python -X utf8 FLAAP_main.py --config validation/30_maneuver_simple_ha146b/input/config_ha144b_trim.txt
python -X utf8 FLAAP_main.py --config validation/30_maneuver_simple_ha146b/input/config_ha144b_derivatives.txt
python -X utf8 FLAAP_main.py --config validation/30_maneuver_simple_ha146b/input/config_ha144b_effectiveness.txt
python -X utf8 FLAAP_main.py --config validation/30_maneuver_simple_ha146b/input/config_ha144b_effectiveness_noact.txt
python -X utf8 FLAAP_main.py --config validation/30_maneuver_simple_ha146b/input/config_ha146b_roll.txt
python validation/30_maneuver_simple_ha146b/input/compare_ha144b.py
python validation/30_maneuver_simple_ha146b/input/compare_ha146b.py
```
Studio: Maneuver(command) 또는 Trim(static / derivatives)에서 같은 config를 열면 된다. 결과는 `output/`.
