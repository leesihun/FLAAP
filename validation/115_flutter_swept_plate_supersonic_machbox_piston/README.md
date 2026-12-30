# 115 초음속 플러터: Mach box / ZONA51 패널 (M 1.3)과 피스톤 이론 (M 3.0), 후퇴각 15° 판 날개

작성: 2026-12-22, 다시 돌림: 2026-12-23 (FLAAP 코드 수정 뒤, 아래 "이전 결과와 달라진 점"). 근거 수준: **실험** (NASA 풍동, Tuovila & McCarty 1955)과 **다른 해석 코드** (MSC Nastran, 같은 모델). 이 폴더의 숫자는 2026-12-23 코드로 돌린 결과다. 등급: **limited** (마하 1.3은 시험과 22 % 이상 차이, 마하 3.0은 시험과 5 % 안).

## 검증하는 능력

FLAAP `flutter` route의 초음속 공력 (`aero_method machbox`, `zona7`, `piston`)과 PK 해로 얻는 플러터 속도와 주파수를 풍동 시험과 비교한다. 구조는 MSC Nastran 가이드의 판 날개 모델을 FLAAP의 쉘 유한요소로 직접 풀어서 쓴다 (모드를 입력으로 주지 않는다).

## 모델

- **마하 1.3 (HA145F, FA, FB)**: **알루미늄** 판 날개 (후퇴각 15°, 두께 0.041 in, 앞전·뒷전 모따기). 가이드 HA145FA의 벌크 데이터 (CAERO1 10 x 10, SPLINE1 20 절점)를 옮겨 적은 `input/ha145fa_deck.bdf`. 공력은 Mach box (코드 방향 11개, `machbox_nx 11`), ZONA51형 패널 (`aero_method zona7`), 그리고 ZONA51 + 두께 (`thickness_section`)의 세 가지.
- **마하 3.0 (HA145G)**: **마그네슘** 판 날개 (E 6.3604e6 psi, 0.0626202 lb/in³, 시험 무게 0.0257 lb에 맞춘 값). 구조만 옮겨 적은 `input/ha145g_structure.bdf`. 공력은 CAERO5 카드를 FLAAP이 읽지 못해서 `surface1` (8 x 12 패널)과 3차 피스톤 이론 (`piston_order 3`, `piston_coefficients van_dyke_sweep` = Nastran NTHRY 2) + 모따기 단면 두께 (`thickness_section bevel`)로 입력한다.
- 모따기는 CQUAD4의 모서리 두께 T1~T4로 들어 있다. 기본값 `nastran_corner_thickness mean`에서 강성은 요소 평균 두께, 질량은 모서리 두께를 따른다 (2026-12-23부터; 그 전에는 질량도 평균 두께).
- 구조 감쇠비 0.005 (가이드 g = 0.01), 모드 4개 (마그네슘은 5개), 단위 in·lbf·s²/in. 공력 k 목록은 직접 입력한다.
- 시험 조건: 행 C (알루미늄) 마하 1.30, 밀도 0.00049 slug/ft³ = 0.252536 kg/m³, 음속 = 1280 ft/s ÷ 1.3 = 300.1 m/s. 행 A (마그네슘) 마하 3.00, 밀도 0.00093 slug/ft³ = 0.479301 kg/m³, 음속 = 2030 ft/s ÷ 3.0 = 206.26 m/s.

> 주의: 작업 지시에는 F / FA / FB가 마그네슘이라고 되어 있었으나 가이드와 시험 표에서는 **알루미늄 판 (행 C, 마하 1.30)**이다. 마그네슘은 HA145G (행 A, 마하 3.00)뿐이다. 가이드 PDF 500, 524쪽과 시험 표 I(a)로 확인했다.

## 기준 자료

- 실험: W. J. Tuovila, J. L. McCarty, NACA RM L55E11 (1955), Table I(a) 행 C와 행 A (PDF 9쪽; 파일 `validation/ppt_2026-12-10/sources/swept15.pdf`). 쪽 이미지를 확대해 읽었다 (OCR 아님). 행 C: 마하 1.30, 밀도 0.00049 slug/ft³, 플러터 속도 1280 ft/s, 주파수 102 Hz, 모델 진동수 36 / 210 / 254 Hz. 행 A: 마하 3.00, 밀도 0.00093, 2030 ft/s, 146 Hz, 37 / 218 / 270 Hz. 시험 불확실성은 보고서에 없다.
- 다른 해석 코드: MSC Nastran Aeroelastic Analysis User's Guide 2023.1 (`validation/gui_2026-12-10/sources/msc_aeroelastic_2023_1.pdf`). HA145F (Mach box, PDF 498쪽): 1582 ft/s, 128 Hz. HA145FA (ZONA51, PDF 507쪽): 표에서 선형 보간한 1576 ft/s, 132 Hz (**보간값**이며 가이드 본문 숫자는 아님). HA145FB (WKK 두께 보정, PDF 510쪽): 1405 ft/s, 129 Hz. HA145G (PDF 528쪽): 2077 ft/s, 148.6 Hz. 실고유치 (PDF 506, 536쪽).
- 숫자와 쪽 번호는 `input/reference_swept15_supersonic.txt`에 있다.

## 결과

headline: `input/config_ha145f_machbox.txt` (마하 1.3 Mach box)과 `input/config_ha145g_piston.txt` (마하 3.0 피스톤). 값은 `output/<run>/results.txt`의 `summary.flutter_pk` (스윕 교차점)이다. 비교 표와 그림: `output/comparison.txt`, `output/comparison.png` (`build/summarize.py`). 마하 1.3 해석은 가이드와 같이 마하 고정 속도 스윕이다.

| 항목 | 조건 | FLAAP | 기준 | 차이 | 기준 출처 |
|---|---|---:|---:|---:|---|
| 플러터 속도 | 마하 1.3 Mach box | 1575.4 ft/s | 1280 (시험) | +23.1 % | 표 I(a) 행 C |
| 플러터 주파수 | 마하 1.3 Mach box | 128.93 Hz | 102 (시험) | +26.4 % | 같음 |
| 플러터 속도 / 주파수 | 마하 1.3 Mach box vs Nastran | 1575.4 / 128.93 | 1582 / 128 (Nastran) | −0.4 % / +0.7 % | 가이드 498쪽 |
| 플러터 속도 | 마하 1.3 ZONA51 패널 | 1573.3 ft/s | 1280 (시험) | +22.9 % | 행 C |
| 플러터 주파수 | 마하 1.3 ZONA51 패널 | 130.93 Hz | 102 (시험) | +28.4 % | 행 C |
| 플러터 속도 / 주파수 | ZONA51 vs Nastran | 1573.3 / 130.93 | 1576 / 132 (Nastran, 보간) | −0.2 % / −0.8 % | 가이드 507쪽 |
| 플러터 속도 | ZONA51 + 두께 (FLAAP thickness_section) | 1412.0 ft/s | 1280 (시험) | +10.3 % | 행 C |
| 플러터 주파수 | ZONA51 + 두께 | 124.48 Hz | 102 (시험) | +22.0 % | 행 C |
| 플러터 속도 / 주파수 | ZONA51 + 두께 vs Nastran (WKK) | 1412.0 / 124.48 | 1405 / 129 (Nastran) | +0.5 % / −3.5 % | 가이드 510쪽 |
| 플러터 밀도 | 마하와 V = M a 고정, Mach box / ZONA51 / ZONA51 + 두께 | 0.3825 / 0.3814 / 0.3073 kg/m³ | 0.2525 (시험) | +51.4 / +51.0 / +21.7 % | 행 C |
| 플러터 속도 | 마하 3.0 피스톤 3차 + 두께 | 1954.8 ft/s | 2030 (시험) | −3.7 % | 행 A |
| 플러터 주파수 | 마하 3.0 피스톤 | 144.15 Hz | 146 (시험) | −1.3 % | 행 A |
| 플러터 속도 / 주파수 | 마하 3.0 피스톤 vs Nastran | 1954.8 / 144.15 | 2077 / 148.6 (Nastran) | −5.9 % / −3.0 % | 가이드 528쪽 |
| 플러터 밀도 | 마하 3.0, 마하와 V = M a 고정 | 0.4438 kg/m³ | 0.4793 (시험) | −7.4 % | 행 A |
| 민감도 (맞추려고 고른 것이 아님) | 피스톤 2차, 두께 없음 | 2388.5 ft/s / 141.77 Hz | 2030 / 146 (시험) | +17.7 % / −2.9 % | 행 A |
| 민감도 | Ashley-Zartarian 계수, 3차 | 2015.7 ft/s / 144.09 Hz | 2030 / 146 (시험) | −0.7 % / −1.3 % | 행 A |
| 민감도 | Van Dyke, 후퇴각 보정 없음 | 1959.5 ft/s / 144.16 Hz | 2030 / 146 (시험) | −3.5 % / −1.3 % | 행 A |
| 모드 1 / 2 / 3 / 4 진동수 | 마그네슘 FE 모델, 같은 파일 | 35.57 / 221.02 / 274.94 / 682.12 Hz | 35.47 / 218.00 / 273.68 / 655.21 (Nastran) | +0.3 / +1.4 / +0.5 / +4.1 % | 가이드 536쪽 |
| 모드 1 / 2 / 3 진동수 | 마그네슘, 시험 모델과 | 35.57 / 221.02 / 274.94 Hz | 37 / 218 / 270 (시험) | −3.9 / +1.4 / +1.8 % | 행 A |

- 플러터 때의 비행 마하 (플러터 속도 ÷ 시험 음속)는 마하 1.3 계산에서 1.60 (F, FA), 1.43 (FB)이고 FLAAP이 "unmatched sweep" 경고를 낸다 (`summary.flutter_pk.mach_matched false`). 마하 3.0 계산에서는 2.89이다. FLAAP은 압축성 계수 √|1−M²|의 차이가 5 % 안이면 맞는 것으로 보는데, 2.89와 3.0은 4.2 % 차이라서 `mach_matched true`이고 경고가 없다 (이전 결과 2.87은 5.07 %로 경고가 났다). 경계에 가까운 값이므로 마하 3.0도 엄밀히는 고정 마하 스윕이다. 마하와 속도를 함께 맞춘 비교는 밀도 스윕 (`*_matched_density.txt`)이고 위 표의 플러터 밀도 줄이다.
- 마하 3.0 민감도 (헤드라인 값 595.81 m/s 기준): 패널 16 x 24는 598.54 m/s (+0.46 %), 모드 8개는 595.64 m/s (−0.03 %), 구조 감쇠 0은 593.68 m/s, 146.36 Hz (−0.36 %).
- 두께 효과 (마하 3.0): 두께 없는 2차 이론은 2389 ft/s로 시험보다 +17.7 % 높다. 3차 + 두께가 시험에 가깝다.
- 마그네슘 모드의 MSC 대비 차이 (+0.3 / +1.4 / +0.5 / +4.1 %)는 114의 알루미늄 판 (+0.1 / +1.1 / +0.4 / +3.6 %)과 같은 경향이다. 원인은 114 README의 "진동수 차이" 절 (절점 질량은 MSC와 같음 확인됨; 모따기 요소의 강성 처리와 요소 정식화가 유력한 후보).

### 이전 결과와 달라진 점 (2026-12-22 -> 2026-12-23)

FLAAP 코드 수정: CQUAD4의 질량이 기본값 `nastran_corner_thickness mean`에서도 모서리 두께 T1~T4를 따른다 (강성은 그대로 평균 두께). 질량 분포가 MSC와 같아졌고 (03 사례의 GRAV 절점 힘이 MSC와 ±0.03 % 안), 그 결과 모드 2~4 진동수가 오르고 플러터 속도가 0.2~0.8 % 올랐다.

| 항목 | 이전 | 지금 |
|---|---:|---:|
| 마하 1.3 Mach box 플러터 속도 / 주파수 | 1565.2 ft/s / 128.35 Hz | 1575.4 ft/s / 128.93 Hz |
| 마하 1.3 ZONA51 | 1563.1 / 130.31 | 1573.3 / 130.93 |
| 마하 1.3 ZONA51 + 두께 | 1403.4 / 123.86 | 1412.0 / 124.48 |
| 마하 1.3 플러터 밀도 (Mach box / ZONA51 / + 두께) | 0.3775 / 0.3764 / 0.3035 | 0.3825 / 0.3814 / 0.3073 |
| 마하 3.0 피스톤 플러터 속도 / 주파수 | 1938.9 ft/s / 143.55 Hz | 1954.8 ft/s / 144.15 Hz |
| 마하 3.0 vs 시험 / vs Nastran | −4.5 % / −6.6 % | −3.7 % / −5.9 % |
| 마하 3.0 플러터 밀도 | 0.4366 (−8.9 %) | 0.4438 (−7.4 %) |
| 마그네슘 모드 2 / 3 / 4 | 219.53 / 271.29 / 677.55 Hz | 221.02 / 274.94 / 682.12 Hz |
| 마하 3.0 `mach_matched` (비행 마하) | false (2.87) | true (2.89) |

등급은 바뀌지 않는다 (마하 1.3이 시험과 20 % 넘게 다르다).

## 왜 안 맞는가 (5 %를 넘는 항목)

### 마하 1.3 플러터 속도 +23 % (시험 대비)

- Mach box 1575 ft/s, ZONA51 1573 ft/s 모두 시험 1280 ft/s보다 높다. 같은 입력의 Nastran도 1582, 1576 ft/s (+24 %)로 FLAAP과 0.5 % 안에서 같다. 즉 FLAAP만의 문제가 아니고 같은 공력 이론과 모델이 가지는 차이다.
- 두께를 반영하면 FLAAP 1412 ft/s (+10.3 %), Nastran 1405 ft/s (+9.8 %)로 둘 다 크게 줄어든다. 판 단면의 두께 (앞전·뒷전 모따기) 효과가 큰 원인으로 보인다. 두 코드의 두께 보정 방법이 다르므로 (Nastran은 가이드 Table 8-3의 WKK 보정 계수를 DMI로 적용, FLAAP은 `thickness_section`) 같은 계산은 아니다. 상태: **유력한 후보**.

### 마하 1.3 플러터 주파수 +26 % ~ +28 % (시험 대비)

- FLAAP 128.9, 130.9 Hz와 Nastran 128, 132 Hz가 같고 시험 102 Hz보다 높다. 두께를 반영해도 +22 %다. 원인은 확인하지 못했다. 상태: **모름**.

### 마하 3.0 플러터 속도 −5.9 % (Nastran 대비)

- FLAAP 1955 ft/s, Nastran 2077 ft/s. 시험 2030 ft/s와는 −3.7 %로 5 % 안이다. 공력 패널 수, 모드 수, 구조 감쇠를 바꿔도 속도가 0.5 % 이하로 움직여서 원인이 아니다. 질량 수정으로 차이가 −6.6 %에서 −5.9 %로 줄었지만 대부분 남는다.
- 후보로, Nastran은 모따기 단면을 네 개 CAERO5 구간 (모따기, 가운데, 가운데, 모따기)의 계단 기울기로 두는데 FLAAP은 연속 곡면 하나로 다룬다. 마그네슘 모드 4가 MSC보다 4.1 % 높은 것도 영향이 있을 수 있다. 확인하지 못했다. 상태: **모름**.

### 플러터 밀도 +51 % (마하 1.3), −7.4 % (마하 3.0)

- 시험 속도에서 마하를 유지하며 구한 플러터 밀도이다. 위 속도 차이를 밀도로 바꿔 본 같은 양이다 (동압 ~ 밀도 x 속도²). 새 원인이 아니다. 상태: **확인됨**.

## 안 한 것

- **HA145F의 CAERO3 카드를 FLAAP이 읽지 못해서** (`aero_deck`은 CAERO3 / CAERO5 / PAERO5를 지원하지 않는다) HA145F 공력은 HA145FA 파일의 CAERO1 패널 + `aero_method machbox`로 대신했다. 가이드의 CAERO3와 같은 입력이 아니다. `input/ha145f_deck.bdf`는 참고용 사본이다.
- HA145FB의 WKK 보정 (Nastran DMI)은 재현하지 못했고 FLAAP `thickness_section`으로 대신했다.
- HA145FA의 Nastran 값 1576 ft/s, 132 Hz는 가이드 PDF 507쪽 표의 선형 보간값이다 (본문에 숫자가 없다).
- Studio 안내: 4단계에서 붉은 안내 "Mach 0 is not supersonic"이 보인다. 마하수를 6단계에서 입력하기 때문이고 실행에는 영향이 없다. 실행 전 점검 CFG-MACHBOX-002는 `machbox_nx 11`의 Mach box 오차 (nx 10에서 약 +5 %, nx 20에서 +1.5~3 % 정도)를 알려 준다. `machbox_nx`는 Studio 화면에 입력칸이 없어서 config 텍스트로 넣었다.
- 마하 3.0은 가이드와 같은 CAERO5 카드를 읽는 경로가 없어 `surface1`로 다시 입력했다. 패널은 8 x 12 (Nastran은 4 구간 x 6 스트립).
- 시험 모델의 측정 모드 형상과 MAC 비교는 하지 않았다 (보고서에 형상이 없다).

## 실행

```
python -X utf8 FLAAP_main.py --config validation/115_flutter_swept_plate_supersonic_machbox_piston/input/config_ha145f_machbox.txt   # 약 6 s
python -X utf8 FLAAP_main.py --config validation/115_flutter_swept_plate_supersonic_machbox_piston/input/config_ha145g_piston.txt     # 약 6 s
python -X utf8 validation/115_flutter_swept_plate_supersonic_machbox_piston/build/summarize.py                                          # 비교 표 / 그림 다시 만들기
```

그 밖의 config (`input/`): `config_ha145fa_zona7.txt`, `config_ha145fb_zona7_thickness.txt`, 마하 3.0 민감도 `config_ha145g_piston_flat_order2`, `_coef_piston`, `_coef_vandyke`, `_boxes_16x24`, `_8modes`, `_undamped`, `_modal`, 그리고 마하와 속도를 맞춘 `*_matched_density`.

Studio: Flutter -> PK method -> Import file (Nastran .f06 / .bdf) `ha145fa_deck.bdf`, 단위 "in, lbf·s²/in, s", 모드 4, 감쇠 0.005 -> Aero geometry: 파일에서 읽음 -> Aero panels: Mach box, supersonic -> Flight conditions: Mach 1.3, 속도 200~700 m/s 251점, Density 0.252536, 음속 300.1 m/s. 마하 3.0은 `surface1`을 직접 입력하고 Piston theory를 고른다. Studio 화면은 `output/gui_steps/` (마하 1.3은 `NN_*.png`, 마하 3.0은 `p_NN_*.png`). 2026-12-23에 숫자가 바뀐 화면 (05, 12, 14, 15, p_16)만 다시 찍었다.

## 덱

`115_flutter_swept_plate_supersonic_machbox_piston.pptx` (21장, 빌더 `build/build_tutorial.js`).
