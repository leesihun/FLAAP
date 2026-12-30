# 02 셸과 보 FE 모델의 고유진동수를 지상 진동 시험 (GVT) 과 비교

작성: 2026-12-22. 근거 수준: **실험** (지상 진동 시험, GVT). 시험 진동수는 논문 표에서 옮겼고, 시험 모드 형상은 저장소에 없어서 **FLAAP이 계산한 MAC은 없다** (논문이 적은 MAC만 참고로 옮겼다). 이 폴더의 숫자는 이 날짜의 코드로 다시 돌린 결과다.

## 검증하는 것

FLAAP `model modal` (`structure nastran`, 입력은 Nastran bulk 덱)이 덱에서 직접 만든 셸 + 보 FE 모델의 고유진동수가 시험으로 잰 진동수와 얼마나 맞는지 본다. 모델 둘:

| 모델 | 덱 | 시험 (GVT) 출처 |
|---|---|---|
| Delft-Pazy 날개, 표피 있음 / 없음 | 4TU 자료 모음의 `FEM_model.dat` (SOL 101 덱, 단위 mm, kg; CC0, `input/delft_pazy/readme_4TU.txt`). 셸 (CQUAD4, CTRIA3), 보 (PBEAM), RBE2, RBE3 | Mertens 외, AIAA 2022-1344 (`input/sources/Delft2022.pdf`) **Table 2, 인쇄 6쪽 (PDF 7쪽)**; 표피 있는 쪽은 Mertens 외, AIAA J. 61(7) 2023 (`input/sources/Delft.pdf`) **Table 1, 인쇄 3065쪽 (PDF 5쪽)**에도 같은 값 |
| 원래 Pazy 날개 (유연 팁 막대) | Riso, Nastran-Examples `01_Modal/01_FlexibleRod` (SOL 103). 사본: `input/pazy_flex_riso/`. **라이선스 파일이 없다**: 이 저장소 안의 검증용으로만 쓰고 밖에 내보내지 않는다 (01번 폴더와 같음) | Riso 강의 슬라이드 (`input/sources/Riso_AE6200_slides_Modal_Flutter.pdf`) **17쪽** |

**슬라이드는 논문보다 약한 출처다.** 17쪽의 GVT 값 (4.26 / 28.50 / 42.00 / 81.50 Hz)은 슬라이드가 Avin 외 (AIAA J. 2022)에서 가져왔다고 적은 값인데, 그 논문은 저장소에 없어서 값을 원문과 대조하지 못했다. 시험 때의 표피와 팁 질량 조건도 슬라이드에 없다. 그래서 원래 Pazy 쪽은 Delft 논문 표보다 낮은 신뢰로 읽는다. 논문 표의 숫자 (Delft2022 Table 2)는 렌더한 쪽 그림을 눈으로 읽어 옮겼다 (텍스트 층에서 열이 섞인다). 모든 기준 숫자와 출처는 `input/reference_gvt.txt`에 있다.

## 비교 방법

- 모드 대응은 모드 모양의 종류 (굽힘, 비틀림 등)로 한다: 덱의 리브 절점 14개 (FORCE 집합 3의 절점)에서 `flaap.structures.wing_modes.section_modes`가 모드마다 굽힘, 비틀림, 시위 방향 움직임의 비율을 잰다. 시험의 1 ~ 5번 (굽힘 1, 2, 비틀림 1, 굽힘 3, 비틀림 2)에 해당하는 FE 모드를 고른다 (`input/compare_gvt.py`가 `output/comparison_gvt.txt`, `.png`를 만든다). 표의 `share`는 그 모드의 움직임 중 해당 종류의 비율이다.
- 표피 없는 경우: FLAAP config에는 카드를 지우는 기능이 없다. 표피 셸 (PSHELL 10011, 두께 0.012 mm)의 두께를 0.1 %로 줄이는 `fe_factors T:10011, 0.001`로 대신했다. 이것이 논문의 "표피 없는 FE 모델"과 같은 모델인지는 확인하지 못했다.
- 시험 진동수는 소수 한 자리 (Delft) 또는 두 자리 (슬라이드)로 적혀 있다. 그 반올림이 차이에 최대 1.7 % 들어 있다 (2.9 Hz 한 자리 반올림 = ±1.7 %, 119.7 Hz는 ±0.04 %).
- 차이 = 100 (FLAAP − 시험) / 시험.

## 결과 (이 날짜의 코드)

| 모드 | 시험 (Hz) | FLAAP (Hz) | FLAAP − 시험 | 논문 / 슬라이드의 FE − 시험 | 논문의 MAC (FE 대 시험) |
|---|---|---|---|---|---|
| **Delft-Pazy, 표피 있음** | | | | | |
| 굽힘 1 | 3.2 | 3.294 | +2.95 % | +3.12 % | 0.96 |
| 굽힘 2 | 22.5 | 22.063 | −1.94 % | −2.67 % | 0.99 |
| 비틀림 1 | 29.5 | 30.567 | +3.62 % | −4.75 % | 0.97 |
| 굽힘 3 | 65.0 | 63.419 | −2.43 % | −2.92 % | 0.96 |
| 비틀림 2 (FE 6번 모드) | 119.7 | 116.58 | −2.61 % | −11.53 % | 0.73 |
| **Delft-Pazy, 표피 없음** | | | | | |
| 굽힘 1 | 2.9 | 2.834 | −2.26 % | −3.45 % | 0.92 |
| 굽힘 2 | 19.7 | 19.048 | −3.31 % | −4.06 % | 0.98 |
| **비틀림 1** | 25.0 | 27.581 | **+10.32 %** | −0.40 % | 0.97 |
| 굽힘 3 | 57.2 | 55.065 | −3.73 % | −4.37 % | 0.97 |
| 비틀림 2 (FE 6번 모드) | 103.5 | 102.86 | −0.62 % | −8.79 % | 0.82 |
| **원래 Pazy (유연 팁 막대, 시험은 슬라이드 값)** | | | | | |
| 굽힘 1 | 4.26 | 4.195 | −1.53 % | −1.64 % | - |
| 굽힘 2 | 28.50 | 28.491 | −0.03 % | −0.14 % | - |
| 비틀림 1 | 42.00 | 40.974 | −2.44 % | −3.00 % | - |
| 굽힘 3 | 81.50 | 82.495 | +1.22 % | +1.08 % | - |

그림: `output/comparison_gvt.png` (막대는 시험에 대한 진동수 차이; 회색은 논문 / 슬라이드의 FE, 초록은 FLAAP).

해석:
- 표피 있는 Delft-Pazy는 5개 모드 모두 −2.6 ~ +3.6 % 안이다. 논문의 FE (같은 덱으로 SimCenter 3D에서 푼 것)는 비틀림 1이 −4.75 %, 비틀림 2가 −11.5 %이고 FLAAP이 비틀림 2에서 더 시험에 가깝다. FE 5번 모드 (101.26 Hz)는 시위 방향 모드라서 시험의 5번 (비틀림 2)과 짝짓지 않고 FE 6번 (116.58 Hz)과 짝지었다 (이전 기록 `bench_r3_a4/FINDINGS.md`의 2026-12-15 정정과 같은 짝짓기).
- 표피 없는 Delft-Pazy는 비틀림 1 (+10.3 %)만 5 %를 넘는다. 나머지 4개는 −3.7 ~ −0.6 %이다.
- 원래 Pazy (Riso 덱)는 4개 모드 모두 2.5 % 안이다. FLAAP의 1 ~ 4번 모드는 같은 덱의 Nastran 고유벡터와 MAC 0.9997 이상으로 맞는다 (01번 폴더).
- 논문 MAC 중 가장 낮은 것은 표피 있을 때 비틀림 2의 0.73, 표피 없을 때 0.82다. 이 모드는 FE와 시험의 모양이 이미 다르다 (논문 값).

## 5 % 넘는 차이와 이유

| 항목 | 차이 | 이유 | 확인 정도 |
|---|---|---|---|
| 표피 없는 Delft-Pazy, 비틀림 1 (시험 25.0, FLAAP 27.58 Hz) | +10.3 % | 모름. 논문의 FE는 같은 모드에서 −0.4 %이고 (24.9 Hz), FLAAP은 표피 있는 경우에도 논문 FE보다 비틀림 1이 +8.8 % 높다 (30.57 대 28.1 Hz). 같은 덱의 Riso 원래 Pazy 쪽 비틀림은 Nastran과 0.57 % 안으로 맞으므로 셸 + 보 비틀림 일반이 어긋난 것은 아니다. 이전 조사 (`solver_corrections_2026-12-15/REPORT.md`, `bench_r3_a4/FINDINGS.md`)도 같은 방향의 차이를 보았다. 유력한 후보는 PBEAM의 N1 / N2 (중립축 위치)와 전단 중심 처리, 그리고 표피 없는 모델을 두께 0.1 %로 흉내 낸 것이 논문의 모델과 다를 가능성이다. 앞의 N 오프셋 시험은 이 모드를 2.2 %만 움직였다. | 모름 |

표피 있는 경우의 비틀림 1은 +3.6 %로 5 % 안이지만, 논문 FE (−4.75 %)와 부호가 반대다. 같은 원인의 일부일 수 있으나 확인하지 못했다.

## 이전 기록과 달라진 숫자

- 표피 있는 Delft 모델의 비틀림 1은 이전 조사에서 (PBEAM N1 / N2를 프로세스 안에서 덧댄 코드로) 29.615 Hz였다. 지금 코드는 PBEAM의 N1 / N2를 파일에서 직접 읽어 30.567 Hz다.
- 원래 Pazy의 6 ~ 8번 모드가 이전에 Nastran보다 +2.7 ~ +3.4 %였던 것도 지금은 +2.2 ~ −0.1 % (01번 폴더).

## 하지 못한 것

- **시험 모드 형상이 저장소에 없다** (시험점 데이터 없음). 그래서 FLAAP의 correlation (`mode correlation`, `test_modes_file`)을 돌릴 수 없었고, FLAAP이 계산한 MAC은 이 폴더에 없다. 논문의 MAC은 논문의 FE 모델과 시험 사이의 값이라 FLAAP의 모양 일치도를 말하지 않는다. 모양은 같은 덱의 Nastran 고유벡터와 비교한 01번 폴더의 MAC이 유일한 근거이다.
- 표피 없는 모델이 논문의 FE와 같은지 확인하지 못했다.
- 원래 Pazy의 시험 값은 슬라이드 값이다 (원논문 대조 불가). 시험 때의 표피 · 팁 질량 조건도 모른다.
- FE 5번 모드 (101.26 Hz, 시위 방향)에 대응하는 시험 모드는 논문 표에 없다.

## 실행

```
set OMP_NUM_THREADS=1
python -X utf8 FLAAP_main.py --config validation/02_modal_pazy_gvt/input/config_delft_pazy_skin.txt
python -X utf8 FLAAP_main.py --config validation/02_modal_pazy_gvt/input/config_delft_pazy_noskin.txt
python -X utf8 FLAAP_main.py --config validation/02_modal_pazy_gvt/input/config_pazy_flex_riso.txt
python -X utf8 validation/02_modal_pazy_gvt/input/compare_gvt.py      # output/comparison_gvt.txt, .png
```

Studio: Job에서 Modal, Modal analysis, Structure에서 Import file (Nastran) Model file에 `FEM_model.dat`를 올리고 Units를 **mm, kg, s**로 고른다 (목록에는 "mm, tonne, s (N, MPa)"도 있지만 이 덱은 kg이고 탄성계수가 kPa 단위라서 맞지 않다). 모드 수 12, 표피 있음 한 번 계산이 약 35초 (Studio 안, 1 스레드).

## 덱

`02_modal_pazy_gvt.pptx`는 Studio 화면 (Delft-Pazy, 표피 있음)과 시험 대비 비교를 보여준다. 화면 사진은 `output/gui_steps/`.
