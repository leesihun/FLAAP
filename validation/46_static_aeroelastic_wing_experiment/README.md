# 46 유연 날개의 정적 공탄성 응답 (양력 분포 + 대변형 처짐, 실험 대비)

Written for: FLAAP 검증 담당자.

## 무엇을 검증하나
받음각 5도, 10도로 놓인 유연 날개의 정적 양력(저울), 스팬 방향 양력계수 분포(PIV 순환), 팁 처짐을 FLAAP (정상 VLM + 대변형 탄성보, `aero steady` + `elastica_*`)로 계산해 실험과 비교한다.

- 기준 수준: **실험** (TU Delft Open Jet Facility, 날개 Delft-Pazy, 18.3 m/s, Re 약 122 000).
- 출처: 4TU.ResearchData 10.4121/17817476.v1 (CC0). 논문 Delft2022.pdf (AIAA 2022-1344), Delft.pdf (2023). 파일별 SHA-256 은 `../research/benchmark_search_R3/A4/SOURCE.md`, 사본은 `input/reference_data/` (Balance, Deflect, cl, cl_span; Case 1 = 5도, Case 2 = 10도). FEM_model.dat (같은 데이터셋, SHA-256 6b4e4e466bac69336327fd587bcd57918ace20dc175517ac2d1cab029b3d9a85) 도 input/reference_data/ 에 있다.
- 날개: NACA 0018 직사각, 시위 0.09885 m, 반스팬 0.54984 m. 굽힘 EI = 2.0232 N m^2, 비틀림 GJ = 3.4282 N m^2, 탄성축 시위의 39.9 % 는 데이터셋의 FEM 덱에서 구했다 (`input/stiffness_from_fem.json`, 유도 스크립트 `input/derive_stiffness_from_fem.py` 는 이 저장소의 다른 폴더 경로를 읽으므로 참고용 사본이다).
- 비교 스크립트 `compare.py` -> `output/comparison.txt`, `output/diagnosis.txt`.

## 결과 (현재 코드)
기준값은 파일에서 그대로: 저울 5도 4.1126 N, 10도 7.8282 N; 팁 처짐 46.56 mm, 87.61 mm (날개 끝 표지, 앞전 뒤 0.05 m). 차이 % = 100 (FLAAP/실험 - 1).

| 받음각 | 모델 | 양력 FLAAP [N] | 저울 [N] | 양력 차이 | 팁 처짐 FLAAP [mm] | 측정 [mm] | 팁 차이 | cl 차이 rms |
|---|---|---|---|---|---|---|---|---|
| 5도 | 뿌리 거울상(대칭면, 기본 설정) | 5.018 | 4.113 | **+22.0 %** | 45.28 | 46.56 | -2.8 % | 0.113 |
| 5도 | 뿌리 자유(거울상 없음) | 4.197 | 4.113 | **+2.0 %** | 42.14 | 46.56 | -9.5 % | 0.034 |
| 10도 | 거울상 | 9.833 | 7.828 | **+25.6 %** | 88.86 | 87.61 | +1.4 % | 0.259 |
| 10도 | 뿌리 자유 | 8.228 | 7.828 | **+5.1 %** | 82.84 | 87.61 | -5.4 % | 0.105 |
| 5도 | 2차원 Timmer 극곡선(Re 15만) 보정 (민감도) | 5.567 | 4.113 | +35.4 % | 49.04 | 46.56 | +5.3 % | 0.164 |

- 저울의 측정 불확도 논문 Table 4: 5도 +-0.17 N (+-4.1 %), 10도 +-0.10 N (+-1.3 %) (Delft.pdf Table 4, 7.64 N 값 기준).
- 실험 내부 정합: 측정 cl 분포를 적분하면 5도 3.978 N, 10도 7.406 N (저울 대비 -3.3 %, -5.4 %). 논문은 같은 방법으로 Table 3 (Delft2022.pdf) 4.03 N / 7.49 N, Table 4 (Delft.pdf) 4.14 N / 7.77 N 을 보고한다.
- 10도는 큰 처짐 때문에 정성 확인용으로만 본다 (구조 입력 한계, 아래).

## 가정 / 한계
- 공기 밀도 1.225 kg/m^3 가정 (논문에 밀도 없음). 밀도 -2 % ~ +2 % 는 양력을 같은 비율로만 움직인다.
- 탄성보는 FEM 덱(`input/reference_data/FEM_model.dat`)을 보로 환산한 값이다 (`input/derive_stiffness_from_fem.py`, 두 번의 정적 컴플라이언스 시험, 측정값으로 맞추지 않음; 다시 돌려 같은 값 확인). 덱 자체(FLAAP `nastran_fe`, 선형)에 측정 cl 를 걸면 팁이 측정보다 -16 % 작고, 환산 보는 덱보다 3.4 % 더 유연하다. 즉 구조가 약 13~16 % 뻣뻣한 것은 환산 탓이 아니라 덱(실제 날개 대비) 쪽이다 (아래 "왜 안 맞는가", `output/deck_check.txt`).
- 표피(Oralight 포일, 진동수를 약 10 % 올림, Delft2022.pdf)와 팁 로드(300 mm)는 FEM 덱에 들어 있어 환산 보의 강성에 반영된다. 보 해석에는 팁 로드의 공기력이 없다 (양력은 날개 스팬에만 적용).
- 공력 이상화: 날개는 이상적 NACA 0018 직사각, 정상 VLM (점성·박리·층류박리기포 없음). 실제 날개는 리브 사이 표피가 처지고 앞전에 꺾임이 있어 조기 천이와 층류박리기포가 생긴다 (Ritter 외, DLR.pdf).
- 거울상 모델 / 뿌리 자유는 FLAAP 의 `symmetry symmetric` / `symmetry none` 이다. 실제 뿌리 경계는 둘 사이 (분할판 구멍, 판 위 경계층, 틈).

## 왜 안 맞는가
대상 1: **양력 +22 % (5도), +25.6 % (10도)** (기본 설정, 기준 수준 실험).
대상 2: 팁 처짐 -9.5 % (양력이 맞는 설정에서), 구조 입력.

한 번에 하나씩 시험한 것 (5도 양력 5.018 N, 저울 4.113 N):

| 시험 | 5도 양력 차이 | 판정 |
|---|---|---|
| 영각 영점 오프셋 | (계산 안 함, 이론적으로 제외) | 5도와 10도에서 필요한 보정각이 같아야 하는데 0.78도 / 2.37도로 다름. 저울 CL(0) 도 0 (Delft2022 Fig. 10), 제외 |
| 밀도 가정 | 최대 +-2 % | 원인 아님 (크기 부족) |
| 열린 제트 간섭 | 각 보정 약 0.06도 | 원인 아님 |
| 2차원 극곡선 (Timmer Re 15만 자유천이, 앞전 기포가 만드는 가파른 기울기) | +35.4 % | 더 나빠짐. 이 극곡선은 Re 12만 날개의 대표값이 아님 (DLR.pdf: Re 12만에서 CFD 도 2차원 NACA 0018 의 양력 / 기울기 / 최대양력을 못 맞춤) |
| **뿌리 경계: 거울상 제거 (자유 뿌리)** | **+2.0 %** (저울 불확도 +-4.1 % 안), cl 분포 rms 0.113 -> 0.034, 뿌리 20 % 구간 평균 cl 차이 +0.190 -> -0.012 | 한 가지 변경으로 5도 간격이 닫힘. 10도는 +5.1 %. |

판독:
- 기본 설정(거울상)은 뿌리 cl 0.50 인데 측정은 0.18 (스팬 0.01 위치), 자유 뿌리는 0.14 이다. 측정은 두 극단 사이에 있다. 논문(Delft.pdf, Fig. 25 설명)도 뿌리 쪽 양력 감소를 "테이블 위 경계층"으로 설명한다 (경계층 두께는 주어지지 않음).
- 가상 거울상(완전 반사판)이 실제 분할판보다 훨씬 강한 가정이라 날개 하중을 과대평가한다. 자유 뿌리는 반대 극단이라 5도는 +2 %, 10도는 +5 % 로 약간 과대 이다. 따라서 실제 판의 부분 반사를 모델링해야 하지만 판 틈, 경계층 두께의 독립 자료가 없어 계수를 맞추지 않았다.
- 거울상 모델의 중간 스팬에서도 필요 각이 기하각의 0.85배 (5도), 0.77배 (10도) 로 나오는 것은 거울상 가정이 유도 하향류를 크게 만드는 효과와 방향이 같다 (추정). 자유 뿌리에서는 0.90배, 0.82배로 줄지만 완전히 사라지지는 않는다 (남은 부분은 점성 양력기울기 감소 후보).

**상태**: 거울상 경계가 +22 % 중 약 20 %p 를 설명하는 **후보 (candidate)**. 극단 모델이어서 "confirmed" 로 쓰지 않는다. 성격: 이론 한계 + 입력 부족 (판 경계 정보 없음), FLAAP 구현 결함은 아님 (VLM 은 입력대로 계산).
**다른 공개 코드도 같은 간격인가**: 이 데이터셋(Delft)의 저울 양력과 다른 코드를 비교한 공개 결과를 찾지 못했다 (unknown). DLR 의 전이 CFD 는 Delft 날개 형상을 다루나 Re 34만에서 정성 비교만 했고 저울 양력과 직접 비교하지 않았다 (DLR.pdf).
**확정하려면**: 분할판 위 경계층 속도 분포와 날개-판 틈 크기, 또는 같은 설비의 Re 12만 2차원 극곡선, 측정된 공기 밀도.

대상 2 (팁 처짐): 양력이 맞는 설정(자유 뿌리)에서 팁이 -9.5 % 작다. 구조 입력을 직접 시험했다 (`deck_check.py` -> `output/deck_check.txt`). 데이터셋의 FEM 덱 자체에 측정 cl 분포(q = 205.1 Pa, 4.017 N / 7.491 N)를 걸어 선형 정적 해석 한 결과:

| 받음각 | 덱 팁 [mm] | 환산 보 팁 [mm] | 측정 [mm] | 덱 - 측정 | 보 - 측정 | 보 - 덱 |
|---|---|---|---|---|---|---|
| 5도 (4.017 N) | 39.12 | 40.47 | 46.56 | **-16.0 %** | -13.1 % | +3.4 % |
| 10도 (7.491 N) | 73.04 | 75.54 | 87.61 | **-16.6 %** | -13.8 % | +3.4 % |

- 환산은 원인이 아니다: 보가 덱보다 3.4 % 더 유연하다. 덱 자체의 하중 3번 (덱에 적힌 7.4899 N 분포)은 팁 67.5 mm 이다 (측정 10도 87.6 mm 대비 -23 %).
- 덱은 표피 포함 모델이다. FLAAP 로 계산한 덱 고유진동수: 1차 굽힘 3.294 Hz (논문 FEM 3.3 Hz, -0.2 %; 논문 GVT 3.2 Hz, +2.9 %), 2차 22.06 Hz (논문 FEM 21.9, GVT 22.5), 1차 비틀림 30.57 Hz (FEM 28.1, +8.8 %; GVT 29.5, +3.6 %), 3차 굽힘 63.42 Hz (FEM 63.1, GVT 65.0). 논문 Delft2022.pdf Table 2 (표피 포함 열). 덱은 논문의 FEM 과 진동수가 일치한다.
- 진동수로 본 덱의 굽힘 강성/질량 비는 실제 날개의 1.06배 (f 비 제곱) 이다. 정적 팁 처짐의 -16 % 는 이보다 크다.
- 거울상 설정의 -2.8 % 는 양력 +22 % 와 뻣뻣한 구조(-13 %) 가 서로 상쇄된 우연이다.

**상태 (대상 2)**: 덱이 실제 날개보다 정적으로 약 16 %, 진동수 기준으로 약 6 % 뻣뻣하다 (원인은 unknown). 환산 오류는 시험으로 제외되었다. 후보: (a) 실제 뿌리 고정의 유연성 (저울, 회전 테이블; 덱은 SPC 로 고정), (b) 표피(Oralight 포일)가 덱 가정보다 약하게 하중을 분담, (c) 팁 로드와 질량 분포, (d) 하중 가정 (밀도 1.225, 측정 cl 의 PIV 오차: 적분이 저울보다 -3 %), (e) 측정 처짐의 기준점 정의 (팁 로드 중심). 논문이 이 FEM 의 정적 처짐을 측정과 비교했는지는 확인하지 못했다 (unknown). 확정하려면 뿌리 고정 실측 강성(정적 하중 시험)이 필요하다. 강성을 측정 처짐에 맞춰 조정하지 않았다.
**다른 공개 코드도 같은 간격인가**: 같은 덱을 쓰는 다른 코드의 정적 처짐 비교는 못 찾았다 (unknown).

## 실행
```
python -X utf8 FLAAP_main.py --config validation/46_static_aeroelastic_wing_experiment/input/config_delft_pazy_alpha5.txt
python -X utf8 FLAAP_main.py --config validation/46_static_aeroelastic_wing_experiment/input/config_delft_pazy_alpha10.txt
python -X utf8 FLAAP_main.py --config validation/46_static_aeroelastic_wing_experiment/input/config_delft_pazy_alpha5_free_root_sensitivity.txt
python -X utf8 FLAAP_main.py --config validation/46_static_aeroelastic_wing_experiment/input/config_delft_pazy_alpha10_free_root_sensitivity.txt
python -X utf8 FLAAP_main.py --config validation/46_static_aeroelastic_wing_experiment/input/config_delft_pazy_alpha5_timmer_polar_sensitivity.txt
python -X utf8 validation/46_static_aeroelastic_wing_experiment/compare.py
python -X utf8 validation/46_static_aeroelastic_wing_experiment/deck_check.py   # FEM 덱 직접 시험, 약 20초
python -X utf8 validation/46_static_aeroelastic_wing_experiment/input/derive_stiffness_from_fem.py   # EI/GJ/ea 재유도 (output/stiffness_rederived.json)
```
각 실행은 20 ~ 90 초, 결과는 `output/alpha5`, `output/alpha10`, `output/alpha*_free_root`, `output/alpha5_timmer`.

## 발표에 쓸 수치
5도 양력 +22.0 % (거울상) -> +2.0 % (뿌리 자유), 팁 -2.8 % / -9.5 %, 10도 +25.6 % -> +5.1 %. 거울상 경계가 가장 큰 원인 후보, 실제 판은 부분 반사라 둘 사이에 있음. 구조는 별도 문제: FEM 덱 자체가 측정보다 -16 % (환산 보 -13 %), 환산 오류 아님.
