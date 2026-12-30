# 84 지상 공진 (블레이드 리드래그 + 기체 지지, 진공): NASA CP-10007 Bousman 탄탈 막대 로터

작성: 2026-12-23. 등급: **usable**.

## 검증하는 능력

`model whirl`, `mode upward`: 힌지 블레이드의 flap + lag 자유도와 지지 (짐벌 위 몸체 pitch + roll)를 묶은 고유치 해석 (`flaap/whirl.py`, `flaap/whirl_coupled.py`, `flaap/launcher/whirl_routes.py`). 공력은 진공이라 0이다. 회전수를 올리며 재생 lag 모드의 진동수와 감쇠, 지상 공진 (재생 lag와 body pitch의 합체) 시작 회전수를 시험과 비교한다.

## 기준

- NASA CP-10007, W. G. Bousman (1988), "A comparison of theory and experiment for coupled rotor-body stability of a hingeless rotor model in hover under simulated vacuum conditions", pp. 27-40. 파일 `validation/research/benchmark_search_2026-12-22/3_rotor_ground_air_resonance/NASA_CP10007_Bousman_1988_rotor_body_vacuum.pdf` (SHA-256 `0d03ace3bc17ab2012bd9ef62f9540faefd1c388e460a012b203476746286cd2`). 인쇄 쪽 = PDF 쪽 + 26.
- 1순위 **시험**: 탄탈 막대 3엽 로터 (R 38.01 cm, e/R 0.224, Lock 수 0.0182)가 피치 / 롤 짐벌에 있는 소형 모형. 표 11 (Case 1: 롤만, p.37)과 표 12 (Case 2: 피치 + 롤, p.38)의 측정값을 모두 옮겼다 (`input/data_bousman_cp10007_vacuum_case*_table1*.csv`, 쪽 이미지와 대조함).
- 2순위 **다른 코드**: 같은 보고서의 E927-1, FLAIR, DART 곡선. 표가 없고 그림 10, 12 (p.40)뿐이라 쪽 이미지를 픽셀로 읽었다 (`input/digitize_cp10007.py`, 결과 `input/digitized_cp10007_figs.txt`). 읽기 불확실성: 진동수 ±0.10 Hz, 감쇠 ±0.015 1/s, 회전수 ±10 rpm. 그림 12에서 세 코드와 시험 띠가 감쇠 0을 지나는 곳은 862-867 rpm으로 읽히는데 표 12는 870 안정, 880 불안정이라, 그림 읽기에 약 -10 rpm 치우침이 있을 수 있다.

## 모델과 입력

모든 입력과 쪽 번호는 `input/reference_bousman_cp10007.txt`, 사용한 값은 `input/config_bousman_case2_875rpm.txt` 머리말에 있다. 이번에 PDF 쪽 이미지와 글자층으로 다시 확인한 것: 표 1, 2, 3, 8, 9, 10과 본문 (p.31) 값, 표 11, 12 전체.

- 블레이드: 강체, flap과 lag 힌지가 같은 위치 (플렉셔 중심선 B.S. 3.35 in, e/R 0.22386). 질량 1.570 lbm, 질량중심 8.594 in, 관성 59.87 lbm in2 (표 8 "조정값"), 정적 모멘트 m (8.594 - 3.35)는 표에 없어서 계산했다. 힌지 스프링은 측정한 비회전 진동수에서 K = I w^2 (flap 3.01 Hz, lag 6.39 Hz, 표 9; 보고서가 권하는 방법, p.31). lag 감쇠 0.185 % (p.31), flap 감쇠 없음 (p.28).
- 몸체: 짐벌 중심이 로터면 아래 24.1 cm. 스프링 pitch 1480, roll 849 in-lb/rad, 관성 1710, 603 lbm in2 (표 10). 이 관성은 로터를 **포함하지 않는다** (표 10 각주와 p.31: "로터 관성을 더하면 비결합 진동수가 2.54, 2.69 Hz"; 검색 메모의 "포함"은 틀렸다). FLAAP가 블레이드를 점질량으로 더해 로터 관성은 623 lbm in2 (표 10은 543). 몸체 감쇠 3 % (보고서의 가정).
- 진공: `in_vacuo true` (공력 없음, 공력 키는 쓰지 않는다). 예전에는 `density 1e-9`와 `rotor_lift_slope 1e-6`으로 대신했고 (밀도 경고 CFG-FLIGHT-001가 나왔다) 결과는 같다 (875 rpm 점의 진동수와 감쇠비가 같고, 확인은 아래 "일관성 확인"). 다만 `run_bousman.py`의 항력 변형은 875 rpm config에서 `in_vacuo`를 끄고 공력 값 (양력 기울기 1e-6, c_d0 1.0, 뿌리 절단 0.3624)을 스크립트 안에서 넣는다.
- 회전수 스윕: 이제 whirl의 forward / upward 모드가 `rpm_range 시작, 끝, 개수`로 회전수를 직접 훑는다. `input/config_bousman_case2_rpm_sweep.txt` (`in_vacuo`, `rpm_range 250, 1000, 76`, lag 감쇠 `rotor_lag_damping 0.00185`, `rotor_lag_damping_basis nonrotating` = 일정한 점성 감쇠, 나머지 모델은 875 rpm config와 같다)가 지상 공진 시작 회전수를 바로 준다: 900.4014 rpm, 3.0719 Hz (`summary.whirl_rpm`), `input/run_bousman.py`의 시작 회전수 (900.40135 rpm)와 같다. `run_bousman.py`는 시험과의 모드별 비교 (가지를 재생 lag, body pitch 등 족으로 나눔)와 변형 (항력, 표 8 계산값 등)의 근거로 남아 있고 875 rpm config의 모델 생성 함수 (`whirl_routes.build_model`)에 회전수와 lag 감쇠를 바꿔 넣는다. 875 rpm config는 한 점이다.
- 가지 이름: 경로가 가지 이름을 자유도 묶음의 운동에너지로 붙인다. 시험 비교에서 "재생 flap"이라 부른 1.07 Hz 모드는 FLAAP에서 "body roll"로 나온다 (875 rpm에서 운동에너지 98 %가 몸체: pitch 0.48 + roll 0.50 + flap 0.02). 이름 차이이지 수치 차이가 아니다. `run_bousman.py`는 사람이 정한 족 규칙으로 부른다. 회전수 스윕의 곡선 이름은 첫 (순수한) 점에서 정해지고, 약 400 rpm 근처에서 lag 모드와 body roll 뿌리가 맞닿아 가지의 정체가 바뀌어, 스윕 그림에서 "body roll" 곡선이 900 rpm에서는 불안정한 lag 모드다. 시작점의 이름 (`summary.whirl_rpm.name` = regressing lag)은 그 점에서 다시 정하므로 맞다.
- Case 1: 보고서에 Case 1 몸체 값이 없다. 피치를 27.0 Hz로 잠근 것 (표 2)은 전체 pitch 관성에 맞춘 pitch 스프링으로, roll은 Case 2 값 그대로 두었다.
- 입력은 어느 것도 시험에 맞춰 고치지 않았다. 아래 변형은 민감도이며 결과가 아니다.

## 실행

```
python -X utf8 FLAAP_main.py --config validation/84_ground_resonance_lag_bousman_vacuum/input/config_bousman_case2_rpm_sweep.txt   # 회전수 스윕 250-1000 rpm, 시작 회전수, 약 10 s
python -X utf8 FLAAP_main.py --config validation/84_ground_resonance_lag_bousman_vacuum/input/config_bousman_case2_875rpm.txt   # 875 rpm 한 점, 약 3 s
python -X utf8 validation/84_ground_resonance_lag_bousman_vacuum/input/run_bousman.py   # 모드별 비교와 변형 전부, 약 90 s
python -I validation/84_ground_resonance_lag_bousman_vacuum/input/digitize_cp10007.py <PDF> <임시 폴더>   # 그림 읽기 다시
```

결과: `output/case2_rpm_sweep/` (경로의 스윕: `curves_whirl_rpm*.txt`, `figures/flutter_whirl_rpm.png`, `results.txt`의 `summary.whirl_rpm`), `output/comparison_bousman.txt` (모든 점), `output/bousman_case2_comparison.png`, `output/bousman_case1_comparison.png`, `output/sweep_case*_*.txt`.

## 결과

Case 2 (피치 + 롤), 시험은 표 12 반복 점 평균:

| 양 | FLAAP | 시험 | 차이 |
|---|---:|---:|---:|
| 지상 공진 시작 회전수 | 900.4 rpm | 875 rpm (870 안정, 880 불안정) | +2.9 % |
| 같은, 다른 코드 3종 (그림 읽음) | 900.4 | 865 ±10 | +4.1 % |
| 재생 lag, 870 rpm | 2.819 Hz | 3.257 Hz | -13.4 % |
| 재생 lag, 700 rpm | 1.494 Hz | 1.763 Hz | -15.3 % |
| 재생 lag, 250 rpm | 2.726 Hz | 2.770 Hz | -1.6 % |
| body pitch, 870 rpm | 3.555 Hz | 3.383 Hz | +5.1 % |
| body roll, 870 rpm | 6.098 Hz | 5.693 Hz | +7.1 % |
| 재생 flap, 870 rpm | 1.074 Hz | 1.107 Hz | -2.9 % |
| 재생 lag 감쇠 평균 (250-850 rpm), 진공 | -0.081 1/s | -0.132 1/s | 38.5 % 덜 감쇠 |
| 같은, 막대 항력 포함 (민감도) | -0.150 1/s | -0.132 1/s | 13.9 % 더 감쇠 |

- 진동수 f > 0.6 Hz 점의 평균 절대 차이: 재생 lag 12.5 %, body pitch 2.8 %, body roll 5.4 %, 재생 flap 2.5 %.
- FLAIR 곡선 (그림 읽음) 대비 780 rpm: 재생 lag -9.5 %, body pitch +1.2 %, body roll +7.0 %. FLAIR와 E927-1은 시험과 잘 맞고 (보고서 p.28), DART는 lag 진동수를 3.3 % 낮게 계산해 곡선이 약 50 rpm 밀렸다고 보고서가 쓴다. FLAAP의 lag 차이는 DART와 같은 종류이고 더 작다 (lag 진동수가 0이 되는 회전수는 FLAAP 522 rpm, 시험 점에 맞춘 진단값 약 505 rpm, DART는 곡선이 약 50 rpm 밀림).
- 시작 회전수의 +2.9 %는 재생 lag 진동수 -13 %와 body pitch +5 %, roll +7 %가 상쇄한 값이다. FLAAP는 시작 회전수에서 재생 lag 3.07 Hz, body pitch 3.56 Hz로 서로 0.5 Hz 떨어져 있고 시험은 3.35, 3.38 Hz로 합쳐진다. 두 모드 진동수가 0.1 Hz 안으로 들어오는 회전수는 FLAAP 약 940 rpm이다 (불안정은 그 앞 900 rpm부터).

Case 1 (롤만): 평균 절대 차이 재생 lag 12.7 %, body roll 2.4 %, 재생 flap 2.2 %. flap-lag 합체의 약한 불안정은 FLAAP에서 700-716 rpm, 최대 0.142 1/s (항력을 넣으면 0.076, 10 rpm 간격)로 나오고 시험은 670 rpm 한 점에서만 +0.010 1/s다 (표 11. 본문 p.29는 675, 680 rpm이라 써서 표와 어긋난다).

### 민감도 (Case 2 시작 회전수)

| 변형 | 시작 회전수 | 870 rpm 재생 lag |
|---|---:|---:|
| 기본 (표 8 조정값) | 900.4 | 2.819 Hz |
| 표 8 계산값 열 (1.574 lbm, 8.580 in, 61.99 lbm in2) | 876.9 | 2.985 Hz |
| 블레이드 무게 (몸체 스프링 감소) | 895.4 | 2.822 Hz |
| 회전부 관성 543 (표 10) | 911.0 | 2.814 Hz |
| 막대 항력 (밀도 1.212 kg/m3, cd0 1.0) | 923.2 | - |

계산값 열에서 시작 회전수가 시험과 겹치지만 lag 진동수는 여전히 -8 %라서 맞췄다고 할 수 없다. 밀도 1.212 kg/m3는 Lock 수 0.0182와 cd0 1.0 (표 3)에서 환산한 것으로 시험 막대가 공기 중에 있다는 뜻이다.

## 차이가 나는 이유

| 항목 | 차이 | 이유 | 확인 정도 |
|---|---|---|---|
| 재생 lag 진동수 | -9 ~ -15 % (영점 부근은 절대차 0.15-0.2 Hz) | 회전 lag 진동수를 정하는 e S / I가 입력 0.461, 시험 Case 1 점에서 거꾸로 구하면 0.423 (-8 %, 진단이며 결과 아님). 보고서도 표의 질량 / 강성 값에 오차가 있다고 쓴다. 후보: 막대와 플렉셔의 탄성 변형을 등가 힌지 한 개로 줄임. 계산값 열을 쓰면 -8 % | 유력한 후보 |
| body pitch, roll 진동수 | +5 %, +5 ~ +8 % | 표 10 자체의 roll 계산값이 측정보다 +5.5 %. 회전부 관성 623 대 543은 방향이 반대 | 유력한 후보 |
| 재생 lag 감쇠 | 진공 계산이 38 % 작음 | 시험 막대의 공기 항력 (cd0 1.0). 항력을 넣으면 14 % 큼. 몸체 감쇠 3 %는 가정 (실제는 쿨롱 마찰) | 유력한 후보 |
| Case 1 flap-lag 불안정 | 회전수 +5.7 %, 크기 0.142 대 0.010 | 회전수는 lag 진동수와 같은 방향. 크기는 항력으로 일부 (0.076)만 줄고 나머지는 모름 | 모름 |

## 하지 못한 것과 FLAAP에 없는 것

- **탄성 블레이드 / 플렉셔**: 이 모델은 강체 블레이드와 등가 힌지 하나다 (`flaap/whirl_coupled.py:69` LagBlade: 오프셋, 스프링, 감쇠비). 시험은 짧은 플렉셔와 탄성 막대라서 첫째 차이의 후보 원인을 확인하려면 블레이드 모드 형상 (정적 모멘트, 관성, 원심 강성, 코리올리 결합)을 넣어야 하고, 들어갈 곳은 같은 파일의 `lag_section` (:312)와 질량 / 강성 조립부, 키는 `whirl_spec.py`다. 지금은 확인하지 못했다.
- 회전수 스윕은 이제 경로의 `rpm_range`로 되지만 곡선 이름이 첫 점에서 정해져 가지가 바뀌는 곳 (약 400 rpm)에서 이름이 뒤바뀐다 (위 "가지 이름"). 모드별 비교의 족 분류는 `run_bousman.py`가 한다.
- 중력 (블레이드 무게가 몸체 스프링을 줄임)은 스프링을 직접 줄여 민감도만 봤다 (시작 회전수 -5 rpm).
- 로터 허브의 회전 관성 (표 8 polar 414.0, 블레이드만 약 398 lbm in2): 넣지 않았다. 영향은 계산하지 않았다.
- flap 정지 장치 (표 9 주: flap 3.01 Hz는 정지 때문에 직접 못 재고 비로 구함)와 짐벌 베어링의 쿨롱 마찰: 선형 모델에 없다.
- 몸체 모드 감쇠는 시험에서 얻지 못했다 (비선형). 비교는 재생 lag 감쇠뿐이다.
- Case 1의 몸체 값은 보고서에 없어 위 가정을 썼다.

## 일관성 확인 (검증이 아님)

`input/run_bousman.py`는 875 rpm config의 값이 보고서 입력에서 환산한 값과 2e-4 안에서 같은지 시작할 때 검사한다. 이전 작업에서 나온 숫자 (900.4, 876.9 등)는 오늘 코드로 다시 돌려 같음을 확인했다. 875 rpm config를 `in_vacuo true`로 바꾸고 (밀도 1e-9 대신) `run_bousman.py`에 진공 (`op None`, 공력 없음)을 맞춘 뒤에도 `comparison_bousman.txt`는 한 글자도 바뀌지 않았다. 회전수 스윕 config (`rpm_range`, 비회전 기준 감쇠)의 시작 회전수는 900.4014 rpm, 3.0719 Hz로 `run_bousman.py`의 900.4 rpm과 같다.

## Studio

`output/gui_steps/` (회전수 스윕 config로 다시 찍음): 1 Job (Whirl flutter, Rotor axis upward), 2 Rotor, nacelle and flight (2화면: 로터 / 진공, 회전수 스윕, 감쇠), 3 Run (점검, 실행), 4 Results (Summary, Curves). "Case so far"와 결과의 CASE 패널은 "250 to 1000 rpm, 76 points at 0 m/s", 추력 "none (in vacuo)", air "none (in vacuo)"를 보여 주고, 점검 알림은 회전수 스윕 하나이며, 실행 로그의 "model assumptions"는 "in vacuo: no rotor or wing aerodynamics"라고 쓴다. 남은 점: "Rotor, nacelle and flight" 화면의 Main settings에 회색 Velocity sweep (10, 200, 96)이 그대로 보이고 (회전수 스윕이라 쓰이지 않음), Summary 그림의 "body roll" 곡선이 900 rpm에서는 불안정한 lag 모드다 (위 "가지 이름").
