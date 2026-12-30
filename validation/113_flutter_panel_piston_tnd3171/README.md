# 113 피스톤 이론 판 플러터 (PK), 사방 단순지지 정사각형 판, 마하 2와 3

작성: 2026-12-22. 근거 수준: **다른 해석 코드** (MSC Nastran, 같은 판)와 **해석해** (NASA TN D-3171, Hedgepeth). **판 플러터의 시험값은 이 저장소에 없어서 실험과의 비교는 하지 못했다.** 이 폴더의 숫자는 이 날짜의 코드로 돌린 결과다. 등급: **usable** (Nastran과 TN D-3171 해석해 대비 headline은 모두 5 % 안이지만 Hedgepeth 값 대비 λ가 +9.0 %, +6.4 %로 5 %를 넘는다. 같은 판의 Nastran 피스톤 이론도 같은 정도 벗어나서 FLAAP만의 문제는 아니다).

## 검증하는 능력

FLAAP `flutter` route의 초음속 피스톤 이론 공력 (`aero_method piston`)과 PK 해로 얻는 판 플러터 속도, 주파수, 판 안정 변수 λ = 2 q a³ / (β D)를 검증한다. 구조는 FLAAP 자체 쉘 유한요소 (`structure nastran` + 벌크 데이터)로 푼다.

## 모델

- 구조: MSC Nastran 가이드 예제 HA145HA의 판. 한 변 254 mm (10 in), 두께 0.041 in 알루미늄 (E 1.03e7 psi, G 3.9e6 psi), CQUAD4 10 x 10, 사방 단순지지, 모드 15개. 입력은 가이드 인쇄본의 정렬된 벌크 데이터 (PDF 557~560쪽)를 옮겨 적은 `input/ha145ha_panel.bdf` (옮기는 스크립트 `build/transcribe_guide_deck.py`). 굽힘 강성 D = 7.4491 N·m. FLAAP은 모드 1 = 79.136 Hz, 모드 2 = 203.75 Hz.
- 공력: 3차 피스톤 이론 + Van Dyke 계수 (`piston_order 3`, `piston_coefficients van_dyke` = Nastran CAERO5 NTHRY 1), 평판이라 두께 보정 없음. 공력 패널 10 x 10, k 17점.
- 밀도: 해면 밀도의 절반 (0.612787 kg/m³). 판의 한 면에만 유동이 있는 것을 양면 모델로 바꾸는 가이드 방식 (FLFACT 0.5)이다. 속도 스윕 600 ~ 900 m/s (마하 2는 450 ~ 750 m/s) 301점, 구조 감쇠 0.
- 해석해와 비교하는 "무감쇠 극한" 계산: 밀도 3.3e-5 kg/m³, 속도 약 1e5 m/s로 같은 동압에서 공기 감쇠를 없앤다. 실제 비행 조건이 아니라 수치적 극한이다. 요소는 10 x 10 (모드 15), 20 x 20 (모드 40), 40 x 40 (모드 40) 세 가지 (`input/ha145ha_panel_20x20.bdf`, `_40x40.bdf`, 만드는 스크립트 `build/make_refined_meshes.py`).

## 기준 자료

- Nastran 같은 판: MSC Nastran Aeroelastic Analysis User's Guide 2023.1 (`validation/gui_2026-12-10/sources/msc_aeroelastic_2023_1.pdf`) 예제 HA145HA. PDF 546쪽 본문: 마하 2 플러터 1919 ft/s, 171 Hz, λ 532. 마하 3 플러터 2436 ft/s, 173 Hz, λ 526. 실고유치 (PDF 561쪽) 78.575 Hz, 본문 (PDF 545~546쪽) 모드 2 = 200.43 Hz.
- 해석해: NASA TN D-3171 Table II (인쇄 30쪽, PDF 32쪽): a/b = 1, kx = 0, r = 0에서 λ_cr = 512.5, φ_cr = 19.22 (사본 `validation/research/benchmark_search_R3/A2/`). Hedgepeth (1957) 값은 가이드 Table 8-4 (PDF 551쪽)에 있다: 피스톤 / ZONA51 / Hedgepeth = 마하 2에서 532 / 507 / 492, 마하 3에서 526 / 515 / 499. 가이드 해석식 f1 = 78.28 Hz, 모드 2 = 195.70 Hz (PDF 545~546쪽).
- 두 번째 Nastran 기준: 공개된 SOL 145 CAERO5 예제의 f06 (MSC Student Edition 2021.1, 300 x 300 x 1.5 mm 판, 마하 3). `input/sources/flutter-f06-result.txt`에 결과가 있다. 제3자 예제이고 입력의 세부는 확인하지 못했다.
- 숫자와 쪽 번호는 `case.txt`의 표에 있다.

## 결과

값은 `output/<run>/results.txt`의 `summary.flutter_pk` (임계점, 스윕 교차점)이다 (`build/summarize.py`가 읽고, `flutter_pk.txt`의 첫 `flutter` 행과 같은지 확인한다). 2026-12-23에 모든 설정을 다시 돌렸고 숫자는 이전과 같다. 비교 표와 그림: `output/comparison.txt`, `output/comparison.png`.

| 항목 | 조건 | FLAAP | 기준 | 차이 | 기준 출처 |
|---|---|---:|---:|---:|---|
| 플러터 속도 | 마하 2, 15모드 (headline) | 1925.9 ft/s | 1919 (Nastran) | +0.4 % | 가이드 546쪽 |
| 플러터 주파수 | 마하 2 | 174.45 Hz | 171 (Nastran) | +2.0 % | 같음 |
| 플러터 속도 | 마하 3, 15모드 (headline) | 2448.4 ft/s | 2436 (Nastran) | +0.5 % | 같음 |
| 플러터 주파수 | 마하 3 | 174.05 Hz | 173 (Nastran) | +0.6 % | 같음 |
| λ | 마하 2 / 3, Nastran과 | 536.37 / 530.89 | 532 / 526 (Nastran) | +0.8 / +0.9 % | 같음 |
| λ | 마하 2 / 3, Hedgepeth와 | 536.37 / 530.89 | 492 / 499 (Hedgepeth) | +9.0 / +6.4 % | 가이드 Table 8-4 (551쪽) |
| λ | 무감쇠 극한, 10 x 10, 마하 3 / 마하 2 | 522.40 / 522.37 | 512.5 (해석해) | +1.9 / +1.9 % | TN D-3171 Table II |
| λ | 무감쇠 극한, 20 x 20, 40모드, 마하 3 | 516.63 | 512.5 (해석해) | +0.8 % | 같음 |
| λ | 무감쇠 극한, 40 x 40, 40모드, 마하 3 | 514.57 | 512.5 (해석해) | +0.4 % | 같음 |
| λ | 무감쇠 극한, 10 x 10 판 프리셋 (`plate_supports all simple`), 마하 3 | 522.21 | 512.5 (해석해) | +1.9 % | 같음 |
| 플러터 주파수 | 무감쇠 극한, 10 x 10, 마하 3 | 173.44 Hz | 171.59 (환산값) | +1.1 % | TN D-3171 φ_cr 19.22에서 **내가 환산** (√φ × f1 / 2, f1 = 78.28 Hz) |
| 플러터 속도 / 주파수 | 300 mm 판, 마하 3, 20 x 20 | 992.81 m/s / 174.84 Hz | 999.5 / 175.88 (Nastran f06) | −0.7 / −0.6 % | 공개 f06 (두 행 선형 보간) |
| 모드 1 / 2 진동수 | 10 x 10 요소 vs Nastran | 79.136 / 203.75 Hz | 78.575 / 200.43 | +0.7 / +1.7 % | 가이드 561, 545~546쪽 |
| 모드 1 / 2 진동수 | 10 x 10 요소 vs 해석식 | 79.136 / 203.75 Hz | 78.28 / 195.70 | +1.1 / +4.1 % | 가이드 545~546쪽 |

- 마하 2의 10 x 10 무감쇠 극한 λ (522.37)와 마하 3 (522.40)가 같아서 λ의 β = √(M² − 1) 환산이 맞음을 확인했다 (마하 2 극한 속도 78940 m/s, 마하 3 극한 속도 100880 m/s).
- 공기 감쇠는 λ를 약 +1.6 % 올린다 (10 x 10, 마하 3: 무감쇠 522.4, 감쇠 포함 530.9).
- 요소를 촘촘히 할수록 해석해에 가까워진다 (+1.9 → +0.8 → +0.4 %).
- 판 프리셋 경로 (일관성 확인, `input/config_tnd_limit_plate_10x10_M3.txt`): 같은 판을 벌크 데이터 대신 `structure plate` + `plate_supports all simple` (네 변의 w만 구속, 회전 자유)로 만든다. 무감쇠 극한 V 100861.7 m/s, 173.30 Hz, λ 522.21로 벌크 데이터 경로 (100880.0 m/s, 173.44 Hz, λ 522.40)와 −0.018 %, −0.08 %, −0.04 % 차이다. 모드 1 79.124 Hz, 모드 15 1145.89 Hz로 벌크 데이터 경로 (79.136, 1147.08)보다 0.014 ~ 0.10 % 낮다. 판 프리셋 요소에는 횡전단 유연성이 있고 벌크 데이터의 PSHELL은 MID3가 비어 있어 횡전단이 없기 때문이다 (PSHELL에 MID3를 넣은 사본과는 0.022 % 이내라는 2026-12-22의 확인이 있고, 그 사본은 이번에 다시 돌리지 않았다). 두 구조 경로가 같은 답을 주므로 판 프리셋으로도 이 검증을 할 수 있다. 같은 FLAAP 안의 비교라 검증 수준은 해석해 대비 λ (+1.9 %)이다.
- 이전 계산 (`validation/research/run_2026-12-14`의 bench_a2)의 40모드 40 x 40 무감쇠 λ는 512.31 (−0.04 %)이었고 이번 재계산은 514.57 (+0.4 %)이다. 0.4 % 차이의 원인은 모른다 (5 % 이하).
- 플러터 때의 비행 마하는 2.38 (마하 3 계산)이다. 공력은 마하 3 고정이다 (FLAAP이 "unmatched sweep" 경고를 낸다). 가이드도 같은 방식이어서 Nastran과의 비교는 같은 조건이다.
- 판 한 면의 동압을 q = (입력 밀도) × V²로 두어 λ를 계산했다. `summarize.py`가 계산한다.

## 왜 안 맞는가 (5 %를 넘는 항목)

### λ가 Hedgepeth 값보다 +9.0 % (마하 2), +6.4 % (마하 3) 높다

- 같은 판의 Nastran 피스톤 이론도 Hedgepeth 492, 499에 대해 532, 526으로 +8.1 %, +5.4 % 벗어난다. FLAAP은 Nastran과 +0.8 %, +0.9 %로 같다. 즉 FLAAP만의 문제가 아니다.
- 피스톤 이론이 Hedgepeth의 기준값보다 λ를 크게 주는 것으로 보인다. 가이드도 ZONA51 값 (507, 515)이 Hedgepeth에 더 가깝다고 적는다. Hedgepeth가 쓴 공력 이론의 종류는 확인하지 못했고, 같은 판을 FLAAP의 ZONA51 패널 (`aero_method zona7`)로 돌려 보지는 않았다. 상태: **유력한 후보**.

## 안 한 것

- 실험과의 비교: 판 플러터의 시험값이 이 저장소에 없다.
- FLAAP의 ZONA51 / 다른 초음속 공력으로 같은 판을 돌리는 것 (Hedgepeth와의 차이 원인 확인용).
- TN D-3171의 플러터 주파수는 표에 φ_cr만 있어서 내가 환산한 값 (171.59 Hz)이고 표의 값이 아니다.
- f06 예제는 입력이 모두 공개되어 있지 않아 같은 입력 조건의 보증이 없다.
- `piston_coefficients`, CAERO5 카드: `aero_deck`가 CAERO5 / PAERO5를 읽지 못해 (`flaap/io/nastran_aero.py`의 미지원 카드 목록) `surface1`로 판을 다시 입력했다.
- 주 계산은 `structure nastran` + 벌크 데이터 파일 (가이드 덱 그대로)이다. 판 프리셋 (`plate_supports all simple`, 2026-12-22 추가) 경로는 결과 표의 일관성 행으로 넣었다.
- Studio 안내: 4단계에서 붉은 "Mach 0 is not supersonic" 안내는 마하수를 6단계에서 입력해서 생기고, 주황 "Half model without symmetry?"는 이 케이스가 판 전체 (y 0 ~ 0.254 m, 대칭 없음)라서 맞지 않는 안내다. 실행에는 영향이 없다.
- 무감쇠 극한 계산은 CFG-FLIGHT-001 (비현실적인 밀도) 경고가 나는 것이 정상이고, 20 x 20과 40 x 40 (40모드) 계산은 각각 약 350 s가 걸린다.

## 실행

```
python -X utf8 FLAAP_main.py --config validation/113_flutter_panel_piston_tnd3171/input/config_ha145ha_M3.txt   # 약 30 s (Studio 실행은 9 s)
python -X utf8 FLAAP_main.py --config validation/113_flutter_panel_piston_tnd3171/input/config_ha145ha_M2.txt
python -X utf8 FLAAP_main.py --config validation/113_flutter_panel_piston_tnd3171/input/config_tnd_limit_40x40_M3.txt   # 무감쇠 극한 (느림)
python -X utf8 validation/113_flutter_panel_piston_tnd3171/build/summarize.py                                          # 비교 표 / 그림 다시 만들기
```

그 밖의 config (`input/`): `config_tnd_limit_10x10_M3` / `_M2`, `_20x20_M3`, `config_f06_plate_M3` (300 mm 판).

Studio: Flutter -> PK method -> Import file (Nastran .f06 / .bdf) `ha145ha_panel.bdf`, 단위 "in, lbf·s²/in, s", 모드 15, 감쇠 0 -> Aero geometry: `surface1` 직접 입력 (루트 앞전 (0, 0, 0) 코드 0.254, 팁 앞전 (0, 0.254, 0) 코드 0.254, 패널 10 x 10, 대칭 없음) -> Aero panels: Piston theory, high supersonic, b = 0.127, k 직접 입력 -> Flight conditions: Mach 3.0, 속도 600~900 m/s 301점, Density 0.612787. Studio 화면은 `output/gui_steps/` (18장).

## 덱

`113_flutter_panel_piston_tnd3171.pptx` (21장, 빌더 `build/build_tutorial.js`).
