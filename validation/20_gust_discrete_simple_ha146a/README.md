# 20 선형 이산 돌풍 하중 (DLM + RFA 시간 영역), BAH 날개 (MSC Nastran HA146A), Mach 0.62

작성: 2026-12-16. 근거 수준: **다른 해석 프로그램** (MSC Nastran SOL 146의 인쇄된 출력). 실험 자료는 없다. 이 폴더의 숫자는 이 날짜의 코드로 다시 돌린 결과다.

## 검증하는 능력

FLAAP `gust` route `mode discrete` (DLM 비정상 공력 + Roger RFA 상태공간, 시간 영역)가 사각형 돌풍에 대한 날개 뿌리 굽힘 모멘트를 MSC Nastran SOL 146 (주파수 영역 Fourier 해)과 같게 주는지 비교한다. 구조는 Nastran 덱의 GENEL 유연도 행렬 + CMASS2 / CONM1 (모드 11개: 강체 상하 운동 1개 + 탄성 10개)이다.

## 기준 자료

- MSC Nastran 2023.1 Aeroelastic Analysis User's Guide, Example HA146A, Listing 9-1 (입력), 9-2 (정렬된 bulk data), 9-3 (출력), PDF 673 ~ 681쪽 (`validation/gui_2026-12-10/sources/msc_aeroelastic_2023_1.pdf`).
- 이번에 PDF 본문 텍스트에서 다시 확인한 값: 고유진동수 (677쪽) 2.436702 / 3.566442 Hz 등, GRID 11 SPC 힘의 R3 (681쪽) t = 0.425001 s에서 2.757133E+08 in-lb (인쇄된 표본 중 최대). 나머지 기준값은 `input/reference_msc_nastran_ha146a.txt`에 기록되어 있다 (같은 출처).
- R3를 날개 뿌리 굽힘 모멘트로 읽는 것은 기존 README의 해석을 따른 것이다. 가이드 본문은 이번에 다시 읽지 않았다.

## 결과 (현재 코드, MSC Nastran 대비 %)

설정: `input/config_ha146a_gust.txt`. 값은 `output/ha146a/timehist_loads_gust.txt`의 `root45.Mx.fsm / mdm / mam` (N m를 8.850745791로 곱해 in-lb)이다.

| 항목 | FLAAP | MSC Nastran | 차이 |
|---|---:|---:|---:|
| 뿌리 굽힘 최대, 힘 합산 (fsm) | 2.79893E+08 in-lb (t_Nastran 0.403 s) | 2.757133E+08 in-lb (0.425 s) | +1.52 % |
| 뿌리 굽힘 최대, 모드 변위 (mdm) | 2.79266E+08 in-lb | 같음 | +1.29 % |
| 뿌리 굽힘 최대, 모드 가속도 (mam) | 2.79685E+08 in-lb | 같음 | +1.44 % |
| 두 번째 최대 (fsm) | 1.3209E+08 in-lb (0.792 s) | 1.283763E+08 in-lb (0.800 s) | +2.89 % |
| 인쇄된 전체 기록 (t 0.2 ~ 1.2 s, 41점) | RMS 0.83 % (fsm), 0.92 % (mdm), 0.83 % (mam) | | 최대 2.71 / 2.87 / 2.75 % (t = 1.2 s) |
| 1차 탄성 모드 진동수 | 2.436702 Hz | 2.436702 Hz | +0.00001 % |
| 모드 2 ~ 11 진동수 | | | 모두 0.0001 % 안 |

- 전체 기록의 RMS와 최대값은 이번에 PDF 681쪽의 R3 표 (t = 0.2 ~ 1.2 s)를 다시 읽어 FLAAP 기록 (시간축 + 0.190580 s)과 선형 보간으로 비교해 다시 얻었고, 기록된 값 (0.83 / 0.92 / 0.83 %, 최대 2.71 / 2.87 / 2.75 %)과 같았다.
- 표의 가장 큰 차이는 t = 1.2 s에서 나온다 (돌풍이 반전한 직후, t_Nastran 1.1906 s).
- 모든 항목이 5 % 안이므로 "왜 안 맞는가" 절은 없다.

### 코드 변경 영향

config를 오늘 코드로 다시 돌려 이전 출력 (2026-12-13)과 비교했다. 세 방법의 최대값과 시각이 모든 자리에서 같았다 (fsm 279893329.67 in-lb @ 0.212461 s, mdm 279265811.79 @ 0.213487 s, mam 279685337.14 @ 0.212461 s). results.txt는 새 키 두 개 (`summary.laminate_shear`, `summary.gust_phase_step_rad`)가 늘고 마지막 자리 반올림만 다르다. 최근 코드 변경은 이 케이스의 숫자를 바꾸지 않았다.

## 가정과 한계 (방법 차이, 숨기지 않음)

- Nastran은 주파수 영역 해 (FREQ1 0 ~ 10 Hz, df 0.125 Hz, Fourier 역변환, 주기 8 s, MKAERO1 k .001 .02 .10 .50 보간)이고, FLAAP은 Roger RFA (4 lag, 같은 k에서 맞춤)를 시간 적분한다. Nastran의 인쇄 간격은 0.025 s라서 최대값은 그 간격으로만 알려져 있다 (0.400 s에서 2.748986E+08, 0.425 s에서 2.757133E+08 in-lb). 진짜 최대는 그 사이에 있다.
- Nastran의 Fourier 해는 주기적이라서 돌풍이 오기 전에도 작은 R3 (최대 1.28E+06 in-lb)가 인쇄된다. FLAAP은 그 구간에서 0이다.
- 감쇠: TABDMP1 g = 0.02는 가이드가 "대략 임계감쇠비 1 %"라고 한 값이고, FLAAP은 `damping 0.01` (점성 감쇠비)을 쓴다.
- 돌풍: GUST 카드의 WG 1.0은 돌풍 각이므로 돌풍 속도 = 비행 속도 212.344 m/s로 넣었다. TABLED1의 1 -> -1 점프는 한 시간 간격 동안의 경사로 들어간다.
- 날개 뿌리 패널 4개 (y 0 ~ 45 in)는 덱의 어느 스플라인에도 없다 (Nastran도 같음). 돌풍 하중은 받지만 움직이지 않는다. Studio의 경고 목록에도 나온다.
- 시간 기준: FLAAP의 t = 0은 돌풍 앞이 뿌리 앞전에 닿는 때이고, Nastran은 0.190580 s 앞서 있다 (t_Nastran = t_FLAAP + 0.190580 s).
- R3는 SPC 힘 출력이 아니라, y = 45 in (GRID 11)에서 자른 하중 단면 `root45`의 x축 모멘트로 얻는다. FLAAP 굽힘 모멘트 (날개 끝이 위일 때 양)와 R3의 부호가 같다는 가정은 기록 전체가 맞는 것으로 확인된다 (위 RMS).
- 시간 적분 간격은 자동 (약 1 ms)이고 따로 지정하는 키가 없다. 이전 README의 -0.3 %는 이 폴더에 없는 스크립트의 값이라 재현하지 않았다.
- aero fit 민감도: 조밀한 k (0 ~ 2.5)에서 4 lag는 fsm 최대 +1.04 %, 6 lag는 +1.51 % (실행 기록 `reference_msc_nastran_ha146a.txt`). 1 ~ 1.5 %는 방법 차이의 크기이고 수렴한 오차가 아니다.

## 실행

```
python -X utf8 FLAAP_main.py --config validation/20_gust_discrete_simple_ha146a/input/config_ha146a_gust.txt   # 약 14 s
```

Studio: Job 페이지의 Gust -> Discrete gust, Structure: Import file (Nastran) `ha146a.bdf` + Units `in, lbf·s²/in, s` + 모드 10개 + 감쇠비 0.01 + Keep rigid-body modes Yes, Aero geometry에서 + Station으로 root45 (0, 1.143, 0)과 축 (0, 1, 0), Aero panels (DLM, Reduced frequencies 0, 0.001, 0.02, 0.10, 0.50), Gust conditions (속도 212.344 m/s, Mach 0.62, 밀도 1.22557 kg/m³, Gust shape From a file `ha146a_gust_profile.txt`, Write net structural loads Yes, Load recovery All three).

## 덱

`20_gust_discrete_simple_ha146a.pptx` (15장)이 현재 덱이고 `build/build_tutorial.js`가 만든다. Studio 화면과 설명선을 2026-12-30 판으로 바꾸고 하중 출력 화면 한 장을 추가했으며, Summary 카드의 값(절대값 최대, 음수)과 비교 값(양의 최대)의 차이를 화면에 적었다. 비교 숫자는 그대로다. 2026-12-16 갱신 전 덱은 `validation/research/run_2026-12-16/ppt/20/orig/`에 있다.
