# 10 선형 아음속 플러터 (DLM + PK), AGARD 445.6 약화 날개, Mach 0.499

작성: 2026-12-16. 근거 수준: **실험** (NASA Langley 풍동, Yates 1987). 이 폴더의 숫자는 이 날짜의 코드로 다시 돌린 결과다.

## 검증하는 능력

FLAAP `flutter` route `mode pk` (DLM 비정상 공력, k 방법 GAF + PK 해, Mach 0.499)의 플러터 속도와 플러터 주파수를 풍동 시험과 비교한다. 구조는 Yates가 발표한 FE 모드 4개 (`input/agard445_yates1987_modes.txt`)이고, 공력 날개 형상은 구조 절점에서 자동으로 만든다 (surface 행 없음).

## 기준 자료

- Yates, E. C., NASA TM-100492 (1987), Table II "Flutter data measured in air" (보고서 49쪽 = PDF 51쪽, 모델 3, M .499). 쪽 이미지를 보고 옮겼다 (OCR 아님). 값: V 565.8 ft/s = 172.46 m/s, omega 128.1 rad/s = 20.388 Hz, rho 0.000830 slug/ft³ = 0.42776 kg/m³, mu 33.465. PDF와 해시는 `input/reference_yates1987.txt`.
- 구조 모드: 같은 보고서 Table 2 (절점), Table 4 (약화 모델 3의 모드와 진동수 9.5992 / 38.1650 / 48.3482 / 91.5448 Hz).
- 독립 해석 (주파수 격차의 성격 확인용): NASA, "Evaluation of Linear, Inviscid, Viscous, and Reduced-Order Modeling Aeroelastic Solutions of the AGARD 445.6 Wing Using Root Locus Analysis", NTRS 20140007309, 19쪽 Fig. 23. FUN3D Navier-Stokes 미세 격자 약 22.0 Hz (그림에서 읽음, ±0.3 Hz).

## 결과 (현재 코드, 시험 대비 %)

headline 설정: `input/config_agard445_M0499_yates_auto.txt` (패널 10 x 12 = 120개). 값은 `output/<run>/results.txt`의 `summary.flutter_pk.velocity` / `freq_hz` (스윕 교차점)이다.

| 격자 (코드 x 스팬) | config | V [m/s] | 시험 172.46 대비 | f [Hz] | 시험 20.388 대비 |
|---|---|---:|---:|---:|---:|
| 10 x 12 (headline) | `..._yates_auto` | 171.94 | -0.3 % | 22.39 | +9.8 % |
| 12 x 20 | `..._yates_12x20` | 173.71 | +0.7 % | 22.29 | +9.3 % |
| 20 x 32 | `..._yates_20x32` | 174.80 | +1.4 % | 22.12 | +8.5 % |
| 30 x 48 | `..._yates_30x48` | 175.36 | +1.7 % | 22.03 | +8.1 % |

- 속도는 모든 격자에서 시험의 ±2 % 안이다. 주파수는 +8 ~ +10 % 높고, 격자를 세밀하게 해도 닫히지 않는다.
- 12 x 20, 20 x 32, 30 x 48 결과는 `validation/research/run_2026-12-16/agard/out/`의 같은 날 실행을 `output/grid_*`로 복사한 것이다 (30 x 48은 477 s라서 이번에 다시 돌리지 않았다). config는 그 실행과 같고 output_dir만 바꿨다.
- 이전 설정 (FLAAP 구조 모드 + 시험 측정 진동수 9.60 / 38.10 / 50.70 / 98.50 Hz, 밀도 0.3915, `config_agard445_M0499_dlm_pk.txt` 8 x 10 / `..._dlm_pk_fine.txt` 16 x 20)을 다시 돌린 값: V 174.37 / 176.84 m/s (+1.1 / +2.5 %), f 22.95 / 22.60 Hz (+12.6 / +10.9 %). 이전 덱 v2가 이 값을 썼다. 대표값은 Yates 모드 + 세밀한 격자의 값으로 적는다.

### 코드 변경 영향

세 config (`yates_auto`, `dlm_pk`, `dlm_pk_fine`)를 오늘 코드로 다시 돌렸고, 이전 results.txt (12-12)와 `flutter_pk_boundary.V_tas`, `f_hz`가 모든 자리에서 같았다 (171.9247 / 22.38802, 174.3749 / 22.95283, 176.8403 / 22.60143). 최근 코드 변경은 이 케이스의 숫자를 바꾸지 않았다. 이전 덱 v3의 171.94 m/s는 같은 값의 스윕 교차점 (Newton 해 171.92 m/s와 0.006 % 차이)이다.

## 가정과 한계

- 구조는 보고서의 FE 판 모델 모드이고 시험 모델 자체의 진동수와는 약간 다르다 (시험 측정 9.60 / 38.10 / 50.70 / 98.50 Hz, Table I). 이 비교는 FE 모드를 쓴다.
- 풍동 공기 온도: ISA 온도 편차 72 K로 음속을 시험과 같은 345.6 m/s (= 172.46 / 0.499)로 맞췄다. 마하와 밀도는 시험 조건 그대로다.
- 구조 감쇠 0, 4개 모드, 대칭 반쪽 모델, IPS 보간. 선형 DLM이라 두께와 점성은 없다.
- 시험은 플러터 한 점 (Table II 한 줄)이다. 불확실성은 보고서에 없다.

## 왜 안 맞는가 (5 %를 넘는 항목)

### 플러터 주파수 +8 ~ +10 %

- 크기: +9.8 % (10 x 12), +9.3 / +8.5 / +8.1 % (12 x 20 / 20 x 32 / 30 x 48).
- 시험한 원인 (한 번에 하나): (1) 공력 격자 세분화 10 x 12 -> 30 x 48 (패널 12배): 주파수 -1.7 %p, 속도 +2.0 %p, 격차는 닫히지 않음. (2) 구조 모드 입력을 FLAAP 모드와 시험 측정 진동수로 바꿈: +10.9 ~ +12.6 %로 오히려 더 큼.
- 다른 해석: NASA의 FUN3D Navier-Stokes 미세 격자 계산도 같은 조건에서 약 22.0 Hz (시험 20.4 Hz)이다. 같은 논문 19쪽은 아음속에서 선형 CAP-TSD 주파수도 시험과 FUN3D 값보다 높다고 쓴다. 즉 격차는 FLAAP만의 것이 아니다.
- 상태: **unknown** (원인은 확정하지 못함). FLAAP 결함의 증거는 없지만, 시험 모델과 FE 모델의 차이 (질량 분포, 강성, 고정 조건)와 공력의 차이를 이 데이터로 분리할 수 없다. 확정에 필요한 것: 시험 모델의 측정 모드 형상 (FE 모드가 아니라), 또는 같은 FE 모드를 쓰는 다른 코드의 주파수.
- 분류: 이론의 한계 또는 입력 정보 부족 (분리 안 됨). 다른 발표 코드에서도 같은 방향의 격차가 있다.

### 플러터 속도는 5 % 안이다

속도 -0.3 ~ +1.7 %로 기준의 5 % 안이다. 격자를 세밀하게 하면 +1.7 %까지 올라간다.

## 실행

```
python -X utf8 FLAAP_main.py --config validation/10_flutter_subsonic_agard445_M0499/input/config_agard445_M0499_yates_auto.txt   # 약 20 s
python -X utf8 FLAAP_main.py --config validation/10_flutter_subsonic_agard445_M0499/input/config_agard445_M0499_yates_12x20.txt  # 약 25 s ... 30x48은 약 8 min
```

Studio: Flutter -> PK method -> Import file `agard445_yates1987_modes.txt` (FLAAP modal text), Mach 0.499, density 0.42776, ISA temperature offset 72 K, 속도 100 ~ 300 m/s 101점.

## 덱

`10_flutter_subsonic_agard445_M0499.pptx`가 현재 덱이다. `..._v3.pptx` (사용자가 고친 판, 16장, 숫자는 같음)와 `..._v2.pptx` (20장, FLAAP 모드 + 측정 진동수, +12.6 %, 다른 해석 목록 포함)는 이전 판이라 그대로 두었다.
