# 13 선형 초음속 플러터 (ZONA7 패널 + PK), AGARD 445.6 약화 날개, Mach 1.141

작성: 2026-12-16. 근거 수준: **실험** (NASA Langley 풍동, Yates 1987). 이 폴더의 숫자는 이 날짜의 코드로 다시 돌린 결과다 (격자 세분화 3개는 같은 날 별도 실행의 복사, 아래 표 참고).

## 검증하는 능력

FLAAP `flutter` route `mode pk`에서 `aero_method zona7` (ZONA51형 초음속 패널 공력, 마하 1.141) + PK 해로 얻는 플러터 속도와 플러터 주파수를 풍동 시험과 비교한다. 구조는 Yates가 발표한 FE 모드 4개 (`input/agard445_yates1987_modes.txt`)이고, 공력 날개 형상은 구조 절점에서 자동으로 만든다.

## 기준 자료

- Yates, E. C., NASA TM-100492 (1987), Table II "Flutter data measured in air" (보고서 49쪽 = PDF 51쪽, 모델 3, M 1.141). 쪽 이미지를 보고 옮겼다 (OCR 아님). 값: V 1195.3 ft/s = 364.33 m/s, omega 109.9 rad/s = 17.491 Hz, rho 0.000152 slug/ft³ = 0.07834 kg/m³, mu 182.740, 속도지수 0.4031. 표의 q 105.3 psf는 0.5 rho V²(108.6 psf)와 맞지 않는다 (인쇄된 rho가 반올림된 값). FLAAP은 시험 밀도에서 속도를 비교하므로 q는 쓰지 않는다. PDF와 해시는 `input/reference_yates1987.txt`.
- 구조 모드: 같은 보고서 Table 2 (절점), Table 4 (약화 모델 3의 모드와 진동수 9.5992 / 38.1650 / 48.3482 / 91.5448 Hz).
- 독립 해석 (격차의 성격 확인용): NASA, "Evaluation of Linear, Inviscid, Viscous, and Reduced-Order Modeling Aeroelastic Solutions of the AGARD 445.6 Wing Using Root Locus Analysis", NTRS 20140007309, 19쪽 Fig. 22 (플러터 동압), Fig. 23 (주파수). 그림에서 읽은 값이라 읽기 오차가 약 ±5 psf / ±0.3 Hz이다.

## 결과 (현재 코드, 시험 대비 %)

headline 설정: `input/config_agard445_M1141_zona7_yates_auto.txt` (패널 12 x 20 = 240개, ISA 온도 편차 36.3 K로 음속을 시험과 같게 맞춤). 값은 `output/<run>/results.txt`의 `summary.flutter_pk.velocity` / `freq_hz` (스윕 교차점)이다.

| 격자 (코드 x 스팬) | config | 패널 | V [m/s] | 시험 364.33 대비 | f [Hz] | 시험 17.491 대비 | 실행 시간 |
|---|---|---:|---:|---:|---:|---:|---:|
| 12 x 20 (headline) | `..._zona7_yates_auto` | 240 | 398.18 | +9.3 % | 18.16 | +3.8 % | 70 s |
| 12 x 20 | `..._zona7_yates_12x20` | 240 | 398.18 | +9.3 % | 18.16 | +3.8 % | 87 s |
| 20 x 32 | `..._zona7_yates_20x32` | 640 | 404.02 | +10.9 % | 18.41 | +5.3 % | 288 s |
| 30 x 48 | `..._zona7_yates_30x48` | 1440 | 408.42 | +12.1 % | 18.60 | +6.3 % | 897 s |

- `yates_auto`와 `yates_12x20`은 같은 설정이고 (output_dir만 다름) 결과가 모든 자리에서 같다. 20 x 32와 30 x 48은 시간이 걸려서 이번에 다시 돌리지 않고, `validation/research/run_2026-12-16/agard/out/z7_*`의 같은 날 (2026-12-16) 실행 결과 (results.txt, flutter_pk.txt)를 `output/grid_*`로 복사했다. config는 그 실행과 같다.
- 속도는 +9.3 %에서 +12.1 %로 격자를 세밀하게 할수록 계속 올라간다. 수렴하지 않았으므로 격자 수렴이라고 말하지 않는다. 격자를 늘려도 시험에 가까워지지는 않는다는 것만 확인했다.
- 이전 설정 (FLAAP 구조 모드 + 시험 측정 진동수, 밀도 0.0717 = 시험 밀도 x 모델 질량 / 시험 질량): `config_agard445_M1141_zona7.txt` (ZONA7, 12 x 20) V 393.90 m/s (+8.1 %), f 17.93 Hz (+2.5 %). `config_agard445_M1141_machbox.txt` (Mach box, 192개) V 415.05 m/s (+13.9 %), f 18.97 Hz (+8.4 %). 이전 덱이 이 설정을 썼다. 대표값은 Yates 모드 + ZONA7로 적는다.
- 참고: 동압비 (V비의 제곱)로 쓰면 ZONA7 +19 % (12 x 20) ~ +26 % (30 x 48), Mach box +30 %이다.

### 코드 변경 영향

세 config (`yates_auto`, `zona7`, `machbox`)를 오늘 코드로 다시 돌렸고, 이전 결과와 모든 자리에서 같았다 (`flutter_pk_boundary.V_tas` / `f_hz`: 398.1899 / 18.16362, 393.9102 / 17.93001, 415.0558 / 18.96771). 최근 코드 변경은 이 케이스의 숫자를 바꾸지 않았다. 이전 덱의 398.18 m/s, 18.16 Hz는 같은 값 (스윕 교차점)이다.

## 가정과 한계

- 구조는 보고서의 FE 판 모델 모드이고 시험 모델 자체의 진동수와는 약간 다르다. 이 비교는 FE 모드를 쓴다.
- 풍동 공기 온도: ISA 온도 편차 36.3 K로 음속을 시험과 같은 319.3 m/s로 맞췄다. 마하 1.141과 밀도 0.07834 kg/m³는 시험 조건 그대로다.
- 구조 감쇠 0, 4개 모드, 대칭 반쪽 모델, IPS 보간. 선형 공력이라 두께, 점성, 비선형 천음속 효과는 없다.
- 플러터 속도에서 비행 마하수는 1.25이지만 (음속 319.3 m/s, 398.2 m/s) 공력은 마하 1.141로 계산한다. Studio의 요약 화면이 "not a matched point" 알림으로 알려 준다. 이 케이스는 시험과 같은 마하와 밀도에서 속도를 비교하는 고정 마하 비교이고, 같은 차이를 "같은 마하, 같은 밀도에서 동압이 20 % 남짓 높다"로 말할 수도 있다.
- 시험은 플러터 한 점 (Table II 한 줄)이다. 불확실성은 보고서에 없다.

## 왜 안 맞는가 (5 %를 넘는 항목)

### 플러터 속도 +9 ~ +12 %

- 크기: +9.3 % (12 x 20), +10.9 % (20 x 32), +12.1 % (30 x 48).
- 시험한 원인 (한 번에 하나): (1) 공력 격자 세분화 12 x 20 -> 30 x 48 (패널 6배): 속도 +2.8 %p 더 올라감, 격차는 닫히지 않음 (격자 수렴 아님). (2) 공력 방법을 ZONA7에서 Mach box로 바꿈 (이전 설정 같은 구조 입력): +8.1 -> +13.9 %로 더 커짐. (3) 구조 모드 입력을 Yates 모드에서 FLAAP 모드 + 측정 진동수로 바꿈: 속도 +9.3 -> +8.1 %로 약간 작아지지만 그래도 5 %를 넘음.
- 다른 해석: 같은 논문의 같은 마하수 시험 대비 동압은 선형 CAP-TSD 약 135 ~ 140 psf (시험 약 105 psf, 약 +33 %), FUN3D Navier-Stokes 약 144 psf (약 +37 %), FUN3D Euler 약 300 psf 이상 (약 +190 %)이다 (그림 읽기 값). FLAAP ZONA7은 동압 +19 ~ +26 %로 독립 해석들과 같은 방향이고, 그 범위 안 또는 더 시험에 가깝다. 즉 격차는 FLAAP만의 것이 아니다.
- 상태: **unknown** (원인은 확정하지 못함). FLAAP 결함의 증거는 없다. 선형 포텐셜 공력의 한계인지, 시험 모델과 FE 모델의 차이인지, 천음속에 가까운 마하수의 효과인지를 이 데이터로 분리할 수 없다. 확정에 필요한 것: 시험 모델의 측정 모드 형상, 또는 격자 수렴한 다른 코드의 같은 FE 모드 계산.
- 분류: 이론의 한계 또는 입력 정보 부족 (분리 안 됨). 다른 발표 코드에서도 같은 방향의 더 큰 격차가 있다.

### 플러터 주파수 +3.8 ~ +6.3 %

headline 격자 (12 x 20)에서 +3.8 %로 5 % 안이다. 20 x 32 (+5.3 %)와 30 x 48 (+6.3 %)에서는 5 %를 넘는다. 속도와 같이 격자를 세밀하게 할수록 올라간다. 상태: unknown (속도와 같은 이유로 보이지만 분리하지 못함).

## 실행

```
python -X utf8 FLAAP_main.py --config validation/13_flutter_supersonic_agard445_M1141/input/config_agard445_M1141_zona7_yates_auto.txt   # 약 30 ~ 70 s (PC 부하에 따라)
python -X utf8 FLAAP_main.py --config validation/13_flutter_supersonic_agard445_M1141/input/config_agard445_M1141_zona7_yates_20x32.txt   # 약 5 min ... 30x48은 약 15 min
```

Studio: Flutter -> PK method -> Import file `agard445_yates1987_modes.txt` (FLAAP modal text), Aero method "Supersonic panels (ZONA7)" 코드 12 x 스팬 20, Mach 1.141, density 0.07834, ISA temperature offset 36.3 K, 속도 150 ~ 700 m/s 221점.

Studio 참고: Aero panels 화면의 미리보기 배지는 ZONA7를 골라도 "DLM (doublet lattice)"로 표시된다 (같은 패널 격자 그림이며 마하수는 6단계에서 입력하므로). 계산은 ZONA7로 한다.

## 덱

`13_flutter_supersonic_agard445_M1141.pptx`가 현재 덱이다 (이전 덱의 슬라이드 구성을 유지하고 화면과 숫자를 현재 판으로 바꿈, 격자 비교 슬라이드와 "차이가 나는 이유" 슬라이드 추가). 갱신 전 덱은 `validation/research/run_2026-12-16/ppt/13/orig/`에 보관했다.
