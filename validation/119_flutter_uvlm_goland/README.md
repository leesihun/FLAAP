# 119 UVLM 플러터 (시간 영역 와류 격자) — Goland 날개

## 무엇을 검증하나
FLAAP의 선형화 UVLM 플러터 (`model uvlm`, `mode flutter`): 와류 고리 격자와 이산시간 후류로 만든 일반화 공력(GAF)에
PK법을 풀고, 같은 격자의 이산시간 상태공간 고유값으로도 플러터를 찾는다.
- 사례: Goland 날개 (고정단 균일 보, 직사각형 평면, 비압축성).
- 기준의 종류: **다른 해석 코드** (실험 아님). 실험 기준은 이 날개에 없다.
  - SHARP UVLM (Murua 2012 박사 논문): 시간전진 165 m/s, 69 rad/s; 상태공간 고유값(대칭) 166 m/s, 72 rad/s.
  - SHARPy 선형 UVLM (Maraniello & Palacios 2019): 167.8 m/s, 73.2 rad/s, 고도 1500 m — 부분 비교 (아래).
  - ZAERO 174.3 m/s, Wang et al. UVLM 163.8 m/s (Murua 표 5.2의 인용; 원 논문은 유료라 조건 확인 불가).
  - Goland 해석해 137.2 m/s (Murua 표 5.2)는 2차원 공력(날개 끝 손실 없음)이라 같은 모델이 아니다. 비교에 넣지 않고 참고로만 둔다.
- 해석해 수준의 기준은 쓰지 않았다. 실험 수준의 기준은 없다.

## 입력과 출처
`input/`
- `config_goland_uvlm_flutter.txt`: 결과 계산 (UVLM, ρ = 1.02 kg/m³, 격자 16 × 16, 후류 10 시위, 120–220 m/s 21점).
- `config_goland_dlm_pk.txt`: 같은 모델의 DLM + PK (마하 0). FLAAP의 두 번째 방법; FLAAP끼리의 비교라 검증이 아니라 일치성 확인.
- `config_goland_uvlm_flutter_1500m.txt`: Maraniello 2019 조건 (고도 1500 m 표준대기, 후류 18 시위).
- `config_goland_uvlm_flutter_studio.txt`: Studio 따라하기용 (내장 `structure goland`; 아래 "Studio" 참조).
- `sensitivity/`: 격자·후류 민감도 설정과 실행 스크립트 `make_and_run.py`, `configs/uvlm/ex6` 원본 복사 (`config_ex6_original.txt`, output_dir만 바꿈).
- `reference_goland_uvlm.csv`: 기준 값과 쪽/표/행. 문서 원본은 저장소의
  `validation/research/benchmark_search_2026-12-22/2_uvlm/` (Murua 2012 PDF, Maraniello 2019 PDF, SHARPy 파일 `sharpy_goland/*.txt`; SHA-256은 그 폴더의 `SOURCE.md`).
  값은 CSV에서 옮기고 PDF 쪽을 다시 열어 확인했다 (Murua p.110 표 5.1, p.111, p.112, p.113 표 5.2; Maraniello p.25–26).
- `compare_goland_uvlm.py`: 비교 표와 그림을 만든다 (새로 계산하는 것은 백분율과, 상태공간 교차가 맞는지 확인하는 주파수 연속성 재짝짓기뿐).

### 입력 점검 (SHARPy 시험 파일, Murua 표 5.1 대 `configs/uvlm/ex6`)
| 항목 | 출처 값 | configs/uvlm/ex6 | 이 사례 |
|---|---|---|---|
| 반스팬, 시위 | 6.096 m, 1.8288 m (Murua 표 5.1; SHARPy flying_wings.py 861–862행) | 내장 goland: 같음 | 같음 |
| 탄성축, 무게중심 | 33 %, 43 % 시위 (표 5.1; 892–893행) | 같음 | 같음 |
| EI | 9.77e6 (표 5.1, 반올림), 9.77221e6 N·m² (914행) | 9.77e6 | **9.77221e6** |
| GJ | 0.99e6 (표 5.1, 반올림), 0.987581e6 N·m² (913행) | 0.987e6 | **0.987581e6** |
| 질량, 비틀림 관성 | 35.71 kg/m, 8.64 kg·m (표 5.1; 921–922행) | 같음 (8.64는 탄성축 기준) | 같음. SHARPy는 8.64를 보 기준선(탄성축)의 관성 행렬에 넣는다. 표 5.1은 기준축을 적지 않았다 |
| 다른 축 회전 관성 | SHARPy: 0.1 × 8.64, 0.9 × 8.64 kg·m (921–926행) | 없음 (Euler–Bernoulli 보) | 없음 (FLAAP 보에 해당 입력 없음) |
| 공기 밀도 | 1.02 kg/m³ (SHARPy 시험 14행). **Murua 논문에는 밀도가 없다** | 1.02 | 1.02 (SHARPy 값을 가정으로 사용) |
| 시위 방향 격자 | M = 16 (시험 18행) | **8** | 16 |
| 스팬 방향 격자 | N = 32, 전체 스팬 (반스팬 16; 시험 19행, 템플릿 89행) | **12** | 16 |
| 후류 길이 | 10 시위 (M_star_fact = 10, 시험 20행) | **30** | 10 |
| 시간 간격 | dt = c / M / U, 시위 격자 하나 (템플릿 213행) | FLAAP: 후류 행 = 뒷전 패널 길이 (같은 정의) | 같음 |
| 대칭 | Murua 대칭 결과 166 m/s (p.112); SHARPy는 전체 스팬 + remove_sym_modes | 대칭 반모델 | 대칭 반모델 |
| 받음각, 중력 | α = 0; SHARPy 시험은 중력 켬 (145, 185행), Murua 고유값은 중력 없음 (p.111) | 0, 없음 | 0, 없음 |
| 속도 | Murua 35–166 m/s 1 m/s 간격; SHARPy 160–180 | 120–220, 11점 | 120–220, 21점 |
| 구조 모드 | 4개 (시험 15행) | 4 | 4 |

Murua 논문은 플러터 계산의 격자를 적지 않았다. Maraniello 2019는 격자 30 × 120 (전체 스팬), 후류 18 시위를 썼다.
`configs/uvlm/ex6` 머리 주석의 "Murua 165 m/s, 10.98 Hz"는 Murua의 시간전진 값(69 rad/s)과 같다.

## 실행
```
set OMP_NUM_THREADS=1
python FLAAP_main.py --config validation/119_flutter_uvlm_goland/input/config_goland_uvlm_flutter.txt        (약 2–4분)
python FLAAP_main.py --config validation/119_flutter_uvlm_goland/input/config_goland_dlm_pk.txt              (약 20초)
python FLAAP_main.py --config validation/119_flutter_uvlm_goland/input/config_goland_uvlm_flutter_1500m.txt  (약 2분)
python -X utf8 validation/119_flutter_uvlm_goland/input/sensitivity/make_and_run.py                          (민감도, 수십 분)
python -X utf8 validation/119_flutter_uvlm_goland/input/compare_goland_uvlm.py
```
결과: `output/uvlm_rho102`, `output/dlm_pk_rho102`, `output/uvlm_h1500`, `output/uvlm_rho102_preset` (Studio 실행 복사),
`output/sens_*`, 비교 `output/compare_goland_uvlm.txt`, 그림 `output/compare_goland_uvlm.png`.
기계 부하 때문에 민감도 실행은 속도 150–185 m/s 8점으로 줄였다 (플러터 점 주변만).

## 결과 (ρ = 1.02 kg/m³, 비압축성)
FLAAP UVLM: 상태공간 169.52 m/s, 68.58 rad/s (10.915 Hz); PK 169.44 m/s, 68.46 rad/s. 임계 가지는 모드 2 (1차 비틀림)에서 시작한다.

| 비교 | FLAAP | 기준 | 차이 | 기준 출처 |
|---|---|---|---|---|
| 플러터 속도 (UVLM 상태공간 대 SHARP 고유값, 대칭) | 169.52 m/s | 166 | **+2.12 %** | Murua p.112 |
| 플러터 주파수 (같음) | 68.58 rad/s | 72 | **−4.75 %** | Murua p.112 |
| 플러터 속도 (대 SHARP 시간전진) | 169.52 | 165 | +2.74 % | Murua p.111, 표 5.2 |
| 플러터 주파수 (대 SHARP 시간전진) | 68.58 | 69 | −0.61 % | Murua p.111 |
| 플러터 속도 (UVLM PK 대 SHARP 고유값) | 169.44 | 166 | +2.07 % | Murua p.112 |
| 플러터 속도 (대 SHARPy 회귀 시험, 같은 격자) | 169.52 | 166 | +2.12 % | test_goland_flutter.py 241, 263행 (1 % 허용, 출판 값 아님) |
| 플러터 속도 (대 Wang UVLM) | 169.52 | 163.8 | +3.49 % | Murua 표 5.2 |
| 플러터 속도 (대 ZAERO) | 169.52 | 174.3 | −2.74 % | Murua 표 5.2 |
| 플러터 속도 (FLAAP DLM PK, 마하 0, 대 ZAERO) | 166.57 | 174.3 | −4.44 % | Murua 표 5.2 |
| 플러터 속도 (FLAAP DLM PK 대 SHARP 고유값) | 166.57 | 166 | +0.34 % | Murua p.112 |
| 고유 진동수 1 / 2 / 3 / 4 (보 20요소 대 SHARPy 보) | 48.16 / 95.75 / 244.21 / 348.07 rad/s | 47.8 / 95.5 / 241.5 / 332.2 | +0.75 / +0.26 / +1.12 / **+4.78 %** | Maraniello p.25 |

### Maraniello & Palacios 2019 (부분 비교)
논문은 고도 1500 m만 적고 밀도를 적지 않았다. FLAAP은 표준대기 1500 m (ρ = 1.0581 kg/m³, 가정)로, 후류 18 시위로 계산했다.
격자는 논문의 30 × 120이 아니라 16 × 16 (반스팬)이다. 구조는 논문이 고유 진동수로만 주므로 같은 Goland 보를 썼다.
| | FLAAP | 기준 | 차이 |
|---|---|---|---|
| 플러터 속도 (UVLM 상태공간) | 167.17 m/s | 167.8 | −0.37 % |
| 플러터 주파수 (UVLM 상태공간) | 68.59 rad/s (10.917 Hz) | 73.2 | **−6.29 %** |
| 플러터 속도 (UVLM PK) | 167.10 m/s | 167.8 | −0.42 % |
| 플러터 주파수 (UVLM PK) | 68.46 rad/s | 73.2 | **−6.47 %** |

상태공간 값은 `output/uvlm_h1500/results.txt`의 `flutter_uvlm_state_space` (167.1727 m/s, 10.91717 Hz, 모드 2)이다. PK와 속도 0.04 %, 주파수 0.19 % 안에서 같다.
이전 실행에서는 FLAAP 상태공간이 169.80 m/s, 10.759 Hz를 보고했다. 165 m/s와 170 m/s 사이에서 굽힘과 비틀림 가지의 열이 뒤바뀌어
교차 계산이 뒤바뀐 열 사이를 보간한 것으로, `flaap/aero/uvlm.py` 가지 추적의 오류였다. **2026-12-23에 고쳤고** (아래 "FLAAP 문제"),
고친 코드로 `uvlm_h1500`을 다시 계산한 값이 위의 167.17 m/s, 10.917 Hz이다. 주파수 연속성으로 열을 다시 짝지은 후처리 값 (167.16 m/s)과도 0.01 % 안이다.
이 비교 말고 다른 UVLM 결과 (ρ = 1.02 등)는 이 수정으로 바뀌지 않았다.

## 일치성 (FLAAP끼리, 검증 아님)
| 항목 | 값 | 차이 |
|---|---|---|
| UVLM PK 대 UVLM 상태공간 | 169.44 / 169.52 m/s | −0.05 % |
| DLM PK 대 UVLM 상태공간 (같은 격자 16 × 16) | 166.57 / 169.52 m/s; 69.69 / 68.58 rad/s | −1.75 %; +1.63 % |
| 내장 Goland (Studio 실행) 대 SHARPy 단면 값 | 169.46 / 169.52 m/s | −0.04 % |

격자·후류 민감도 (ρ = 1.02; 결과가 아니라 민감도; 한 번에 하나만 바꿈; `output/compare_goland_uvlm.txt`):
| 실행 | PK [m/s] | 상태공간 [m/s] | PK 주파수 [Hz] |
|---|---|---|---|
| UVLM 시위 8, 스팬 16, 후류 10 c | 170.875 | 171.05 | 10.812 |
| **UVLM 시위 16, 스팬 16, 후류 10 c (결과)** | 169.441 | 169.52 | 10.895 |
| UVLM 시위 24, 스팬 16, 후류 10 c | 168.920 | 168.98 | 10.928 |
| UVLM 시위 32, 스팬 16, 후류 10 c | 168.649 | 168.70 | 10.945 |
| UVLM 시위 16, 스팬 32, 후류 10 c | 171.006 | 171.10 | 10.867 |
| UVLM 시위 16, 스팬 16, 후류 30 c | 169.491 | 169.58 | 10.892 |
| configs/uvlm/ex6 그대로 (시위 8, 스팬 12, 후류 30 c, 내장 goland) | 169.899 | 170.07 | 10.824 |
| DLM 시위 8, 스팬 12 | 165.176 | – | 11.178 |
| DLM 시위 16, 스팬 16 (두 번째 방법) | 166.566 | – | 11.092 |
| DLM 시위 24, 스팬 24 | 167.670 | – | 11.059 |
| DLM 시위 32, 스팬 16 | 166.670 | – | 11.072 |

- 시위 방향: UVLM은 1/nchord에 1차로 내려간다 (24, 32에서 외삽 약 167.9 m/s, SHARP 166 m/s보다 +1.1 %).
- 스팬 방향: 16 → 32로 +0.9 % 올라간다 (UVLM). DLM도 24 × 24에서 올라간다. 그래서 수렴 값은 시위·스팬을 함께 늘려야 정해지며 이번에 계산하지 못했다 (상태 수가 커서 시간).
- 후류 10 → 30 시위: +0.03 %, 무시할 만하다.

## 차이와 원인
플러터 속도는 모든 기준과 5 % 이내다. 5 %를 넘거나 그 근처인 항목:

| 항목 | 차이 | 원인 | 확인 정도 |
|---|---|---|---|
| 플러터 주파수 대 Maraniello 2019 (1500 m) | −6.29 % (상태공간), −6.47 % (PK) | 기준 쪽의 흩어짐이 크다: 같은 SHARP 코드의 시간전진 69 rad/s와 고유값 72 rad/s가 이미 4.3 % 다르고, FLAAP 68.6 rad/s는 시간전진 값과 0.6 % 안이다. 밀도(인쇄 안 됨), 격자(30 × 120), 보 모델(아래 4차 진동수)이 다르다. 어느 것이 원인인지는 가르지 못했다 | 모름 |
| 플러터 주파수 대 SHARP 고유값 | −4.75 % | 위와 같다 | 모름 |
| 4차 고유 진동수 대 SHARPy 보 | +4.78 % | SHARPy 보는 다른 두 축의 회전 관성(0.1, 0.9 × 8.64 kg·m)과 기하 비선형 보를 쓰고 FLAAP Euler–Bernoulli 보에는 없다. 크기를 따로 확인하지 못했다. 플러터는 1차 굽힘–1차 비틀림 결합이라 영향은 작을 것으로 본다 (1, 2차 진동수는 1 % 안) | 모름 |
| UVLM 플러터 속도가 SHARP보다 +2.1–2.7 % | (5 % 안) | 같은 격자(16 × 16, 후류 10 시위, SHARPy 시험)에서도 +2.1 %라 격자 차이로는 설명되지 않는다. 시위 방향을 촘촘히 하면 내려가고 (외삽 약 167.9 m/s) 스팬 방향을 촘촘히 하면 올라간다 (171.0 m/s). SHARPy 시험의 중력·정적 변형, SHARPy 보의 추가 관성, 선형화 방식의 차이는 확인하지 못했다 | 모름 |
| FLAAP DLM 대 ZAERO −4.44 %, FLAAP UVLM 대 ZAERO −2.74 % | (5 % 안) | Murua 표 5.2는 ZAERO의 마하 수, 밀도, 격자를 적지 않았고 원 논문(Wang et al.)은 구하지 못했다 | 모름 |

## 예전 기록과 다른 점
`configs/uvlm/ex6`의 주석 (nchord 8: PK 169.9 m/s, 상태공간 170.1 m/s; nchord 8/16/24에서 169.9/168.5/167.9 m/s; DLM 165.1–165.6 m/s)을
현재 코드로 다시 돌렸다: ex6 그대로는 PK 169.899 m/s, 상태공간 170.07 m/s로 주석과 같다. 시위 16, 24 (스팬 16, 후류 10)에서는
169.44 / 168.92 m/s로 주석의 168.5 / 167.9 m/s보다 높다 (주석의 스팬 격자와 후류 길이가 적혀 있지 않아 같은 조건인지 확인할 수 없다).
DLM은 165.2–167.7 m/s (격자에 따라)로 주석의 165.1–165.6 m/s와 겹치거나 조금 높다.

## Studio
포트 8788의 Studio로 `config_goland_uvlm_flutter_studio.txt`를 따라했다 (`output/gui_steps/`, 덱 `119_flutter_uvlm_goland.pptx`).
결과 설정(`structure beam`)은 따라하기 도구(`tools/gui_cases/common.py`)가 Studio의 "Beam" 카드를 채우지 못해 (366행: 모든 내장
구조를 "Built-in example" 목록에서 고르며 `beam`은 그 목록에 없음 → `#structureType` 선택 시간 초과) 내장 Goland 예제로 대신했다.
차이는 GJ 0.06 %, EI 0.02 %, 플러터 속도 −0.04 %다. Studio에서 본 것:
- 4 Aero panels에 "Panel aspect ratio 3.33 (limit about 3)" 경고가 뜬다. 기준 격자(16 × 16, 반스팬)가 그 값이라 그대로 두었다.
- 4 Aero panels의 고급 설정에 TSD 관련 칸("Carry TSD pressure onto the panels", "Surfaces with a TSD correction")과 "Strip circulation function"이 UVLM 플러터에서도 보인다 (UVLM에서는 쓰이지 않는 키).

## 하지 못한 것
- Maraniello 2019의 격자 30 × 120, 후류 18 시위: 메모리와 시간 때문에 계산하지 않았다 (상태 약 8만 개). 1500 m 비교는 16 × 16 격자로만 했다.
- Wang et al. (ZAERO, UVLM)의 원 논문과 조건: 유료라 구하지 못했다.
- Murua의 반대칭 플러터 (162 m/s, 73 rad/s): FLAAP 대칭 반모델과 다른 경우다. 반대칭 계산은 하지 않았다.
- Murua 그림 5.7 (피칭 CL 전달함수, ZAERO 대 UVLM): 그림에서 값을 읽어야 해서 이번에는 하지 않았다.
- 실험 기준은 없다.

## FLAAP 문제
- 해결됨 (2026-12-23): `flaap/aero/uvlm.py` `flutter_eigen_sweep`의 가지 추적이 `config_goland_uvlm_flutter_1500m.txt`에서 165→170 m/s 사이에 굽힘과 비틀림 가지를 바꾸고,
  `flutter_crossing`이 바뀐 열 사이를 보간해 169.80 m/s, 10.759 Hz를 보고했다 (PK 167.10 m/s). 수정 후 다시 계산한 값은 167.17 m/s, 10.917 Hz이다.
- 열린 FLAAP 문제는 이 사례에서 없다.
