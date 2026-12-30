# 22. 연속(랜덤) 돌풍 응답, 날개 -- MSC Nastran HA146C, NASTRAN-95 D11-03-1A, pyNastran monpnt3 deck와 비교

## 무엇을 검증하는가
- 연속 돌풍(경험적 PSD, RANDPS/TABRND1): 돌풍 입력에서 날개 근원 반력(굽힘 모멘트 R3 등)과 변위의 주파수 응답, 그 RMS와 N0(양의 영점 통과 빈도).
- FLAAP 경로: `model gust`, `mode continuous`, `gust_psd deck`, `turbulence_method direct`(표로 준 GAF를 각 주파수에서 직접 풂), `reaction_dofs`(Nastran SPC 반력에 해당).
- 레벨: **다른 코드** (MSC Nastran 2023.1 예제 HA146C, NASTRAN-95 데모, MSC Nastran 7/3/15 f06). 실험 아님. 이 폴더는 같은 날개의 세 입력을 담는다: A) HA146C (가이드 인쇄값), B) D11-03-1A (NASA 공개 .out), C) pyNastran monpnt3 deck (f06). 세 번째는 f = 0 선만 유효하다 (아래).

## 출처 (자세히는 `input/INPUT_SOURCE.txt`)
- A) MSC Nastran 2023.1 Aeroelastic Analysis User's Guide, HA146C: Listing 9-7/9-8 입력(PDF pp.701-706), Listing 9-9 결과(pp.707-711: XY-OUTPUT SUMMARY p.708, p.711; SPC 복소 반력 pp.709-710), 본문 p.698, p.700. 기준값은 `input/reference_msc_nastran_ha146c.txt` (81행 표 포함).
- B) https://github.com/nasa/NASTRAN-95 commit 65e29e9 (`inp/d11031a.inp`, `demoout/d11031a.out` pp.114-116 줄 3679-3680, 3731-3732, 3783-3784; NASA Open Source Agreement 1.3). 입력 수정 내역: `input/ADAPTER_d11031a.txt`, SHA-256: `input/SOURCE_d11031a.md`.
- C) pyNastran `models/aero/monpnt3` commit a8c5ea6 (f06 줄 794/830/866 공력 블록, 578/614/650 관성). 기준값: `input/reference_nastran_sol146_f06_aerosg2d.txt`.

## 결과
### A) HA146C (돌풍 1 in/s당, 줄 81개 0.001 ~ 10 Hz) -- `compare_ha146c.py` -> `output/ha146c_compare.txt`
`config_ha146c_random_gust.txt` (입력의 k 4개 + 0, 3차 보간) 기본 결과:
| 양 | FLAAP | MSC Nastran | 차이 |
|---|---|---|---|
| 돌풍 입력 RMS (줄 위) | 0.995306 | 0.995306 | 0.00 % |
| R3 (날개 근원 굽힘) RMS | 20,384.0 in-lb | 20,501.94 | -0.58 % |
| R3 N0 | 1.5989 Hz | 1.620235 | -1.32 % |
| A = RMS / 입력 RMS | 20,480 lb-s | 20,598.6 (= 20,501.94 / 0.995306) | -0.58 % |
| R3 |H|, f <= 2 Hz 평균 절대 차이 | | | 0.33 % |
| R3 |H|, f = 0.001 / 0.125 / 1 / 2 Hz | | | +0.10 / +0.18 / -0.11 / -1.27 % |
| R3 |H|, f = 3 / 4 / 5 / 6 / 7 / 8 / 9 / 10 Hz | | | -3.1 / -5.9 / -11.4 / -15.3 / -14.1 / -11.8 / -4.5 / +1.3 % |
| R3 위상 (f <= 2 Hz) | | | -0.4 ~ 0 도 |

촘촘한 k (`config_ha146c_random_gust_dense_k.txt`, k 18개 0 ~ 0.5) 결과:
| 양 | FLAAP | MSC Nastran | 차이 |
|---|---|---|---|
| R3 RMS | 20,465.6 in-lb | 20,501.94 | -0.18 % |
| R3 N0 | 1.6159 Hz | 1.620235 | -0.27 % |
| R3 |H| f = 3 / 4 / 5 / 6 / 7 / 8 / 9 / 10 Hz | | | +0.9 / -0.35 / +0.36 / +0.24 / -1.1 / -5.9 / -4.3 / +1.8 % |
| R3 |H| f > 2 Hz 평균 (최대) | | | 2.0 % (7.4 %) |
| R1 |H| f > 2 Hz 평균 (최대) | | | 2.4 % (8.3 %) |
| R2 |H| f > 2 Hz 평균 (최대) | | | 2.5 % (9.2 %) |

교재(Bisplinghoff-Ashley-Halfman 1955, 스트립 이론) A = 16,035 lb-s 대비 FLAAP(촘촘한 k)의 RMS 20,465.6은 +27.6 %, MSC Nastran 자체(20,501.94)도 +27.9 %: DLM과 스트립 이론의 차이이며 FLAAP만의 격차가 아니다.

### B) NASTRAN-95 D11-03-1A -- `compare_d11031a.py` -> `output/d11031a_compare.txt`
| 양 | k = .02 .10 .50 (입력의 값) | k 18개 | NASTRAN-95 |
|---|---|---|---|
| 절점 11 uz RMS | -1.56 % | +0.55 % | 0.309918 in |
| 절점 11 uz N0 | +0.40 % | -0.06 % | 0.296193 Hz |
| 절점 9 uz RMS | -1.60 % | +0.56 % | 0.296111 in |
| 절점 9 uz N0 | +0.64 % | -0.08 % | 0.312019 Hz |
| 반력 11(6) RMS | +0.15 % | +0.25 % | 16,657 in-lb |
| 반력 11(6) N0 | +0.51 % | -0.03 % | 1.69227 Hz |

### C) pyNastran monpnt3 (SI, V 200 m/s, q 24,500 Pa) -- `compare_monpnt3_frf.py` -> `output/monpnt3_frf_compare.txt`
- 고유진동수 (2 강체 + 6 탄성): FLAAP 2.454 / 3.754 / 8.703 / 9.002 / 14.51 / 22.16 Hz = f06 2.454016 / 3.753996 / 8.702604 / 9.002153 / 14.50673 / 22.15914 Hz (0.00 % 수준).
- f = 0 선, 돌풍 열: CZ 759.69 N, CMX 3883.9 N m, CMY -492.30 N m = f06 값 (차이 -0.000 %). 돌풍 진폭은 alpha = WG (WG x V 아님)로 확인됨.
- f = 1 ... 10 Hz 선: 일치하지 **않는다** (GUST CZ: 1 Hz -60 %, 2 Hz -90 %, 3 Hz -97 %, 5 Hz -99.3 %, 10 Hz -99.9 %). 아래 "왜 안 맞는가" 1.
- MONPNT3 M3_B(GPFORCE형 모니터)는 FLAAP이 지원하지 않아 계산하지 않음 (아래 2).

## 가정
1. HA146C 입력은 가이드에 .bdf가 없어 HA146A 입력(`../20_gust_discrete_simple_ha146a/input/ha146a.bdf`) + Listing 9-8의 다른 카드로 구성. TABRND1 1032는 pyNastran deck의 같은 숫자.
2. 구조 감쇠: HA146C는 TABDMP1 g = 0.03 -> `structural_damping_g 0.03`. pyNastran deck은 케이스 제어에 SDAMP가 없어 감쇠 없음(deck의 TABDMP1 2001은 선택되지 않음).
3. DMIG STIFF / EPOINT 50은 Nastran에서 돌풍 PSD를 읽어내기 위한 장치 -> `unsupported_cards ignore`, 대신 입력 PSD 자체를 줄 위에서 계산해 Nastran 값(0.995306)과 비교.
4. 반력: `reaction_dofs 11 rx, 11 ry, 11 rz` = Nastran SPC 반력 R1, R2, R3 (격자 11). 숫자로 확인됨.
5. 입력의 k 목록을 그대로 쓰는 것이 기본(`config_*_random_gust.txt`), 보간 오차 분리용으로 k를 촘촘히 한 `*_dense_k` 설정을 추가.
6. pyNastran deck에는 모니터점(AECOMP / MONPNT1)을 `_flaap.bdf` 끝 블록에 추가했다 (원본 .bdf는 수정 안 함).

## 한계
- 가이드 HA146C 결과가 "각 주파수 줄"의 복소 반력과 RMS이므로 비교는 그 범위. 단면 하중은 인쇄되어 있지 않다.
- pyNastran deck: f06에서 f = 0 선만 의미 있는 비교(아래).
- FLAAP 입력 `k_list`는 표로 준 GAF를 보간하므로 k가 성기면 보간 오차가 생긴다 (이것이 A, B의 주된 격차).

## 왜 안 맞는가 (5 % 넘는 양과 못한 것)
1. **pyNastran monpnt3, f >= 1 Hz의 GUST/FLEX 공력 하중: -60 % ... -99.9 %**. 원인 후보(**확인 안 됨**): deck의 `AERO,2,1.,4.,1.225,1` 속도(VELOCITY)가 1.0이다. Nastran의 감소 진동수 k = omega b / V_aero 가 b = 2 m, V = 1 에서 1 Hz에 12.6, 10 Hz에 126이 되어 MKAERO1의 k 최대 10을 넘고 외삽한다고 보면 f06의 크기(|GUST CZ| 1,865 ... 293,000 N, 거의 f의 제곱으로 증가; DLM 표의 어떤 k (0 ~ 0.63)에서도 k = 0 최대값 759.7 N을 넘을 수 없음)와 GUST ~ -FLEX 상쇄 구조가 설명된다. 시험(하나씩): (a) 정확한 DLM을 V = 1로 다시 계산 -> 힘이 아주 작아 기각; (b) k <= 10 표를 선형 외삽 -> GUST ~ -FLEX 구조는 재현되나 크기가 작음(5 Hz CZ GUST -97.9 %); (c) 2차 외삽 -> 5 Hz CZ GUST -42.7 %, 10 Hz -31.7 %, 5 Hz CMX FLEX +0.18 %이나 위상이 약 -140도 어긋남; (d) 3차 외삽 -> 1e6로 발산. 즉 외삽 규칙에 따라 결과가 임의로 바뀐다. 결정하려면 AERO 속도를 200으로 바꾼 같은 Nastran 실행, 또는 Nastran의 범위 밖 k 처리 규칙 문서가 필요 (이 저장소에 없음). 유형: 입력 불일치(물리적이지 않은 deck 설정) 또는 이론 한계, FLAAP 결함으로는 확인되지 않음. 같은 격차가 다른 공개 코드에서 나오는지는 확인하지 못했다. 따라서 이 deck의 f >= 1 Hz 비교는 검증으로 제시하지 않는다.
2. **MONPNT3 M3_B**: f06의 0 Hz 값 CZ ~ -4e-8 N, 1 Hz -20.3 - 6.06i. FLAAP은 GPFORCE형 MONPNT3를 지원하지 않아 **계산하지 못함**. 또 f >= 1 Hz는 위 1과 같은 이유로 유효하지 않다.
3. **HA146C, f > 2 Hz의 |H| (기본 설정에서 R3 -3 ... -15 %, R2 최대 -36 %)**: 원인 **확인됨(주 원인)**: 입력 k 목록(0, .001, .02, .10, .50)이 성겨서 DLM 표의 3차 보간 오차. k를 18개로 촘촘히 하면(한 번의 변경) R3 3 ~ 6 Hz가 -3.1 / -5.9 / -11.4 / -15.3 %에서 +0.9 / -0.35 / +0.36 / +0.24 %로, RMS -0.58 -> -0.18 %, N0 -1.32 -> -0.27 %로 닫힌다. 다른 시험(하나씩, 기본 대비): k = 0 점 제외 RMS -0.67 %, N0 -1.46 %; 선형 k 보간 RMS +0.90 %, N0 +0.91 %; 구조 감쇠 g = 0 RMS +2.42 %, N0 +3.20 %. **잔여 격차 unknown**: 촘촘한 k에서도 R3 8 Hz -5.9 %, 9 Hz -4.3 %, R2 8 Hz -4.1 %, f > 2 Hz 평균 2.0 ~ 2.5 %, 최대 7.4 ~ 9.2 %. 8 ~ 9 Hz는 반력 크기가 골짜기에 가까워(3 Hz의 6 % 수준) 작은 절대 오차가 크게 보이며, Nastran 자체의 보간 규칙(MKAERO1 k 4개 사이를 어떻게 보간하는지 가이드에 없음)이 원인일 수 있으나 확인하지 못함. 결정하려면 Nastran에서 MKAERO1 k를 촘촘히 한 같은 실행이 필요. 다른 코드의 같은 격차: 확인 못함.
4. **HA146C R2, f = 0.001 Hz: +4.3 %** (위상 -17도): |H|가 34 in-lb/(in/s)로, 같은 열의 1.2 x 10^3 (0.125 Hz)에 비해 아주 작은 값이라 절대 차이는 1.5 in-lb/(in/s)이다. 원인 unknown (k = 0.001 부근 보간 또는 정적 극한 처리 후보), 촘촘한 k에서도 +4.7 %.
5. **D11-03-1A**: 기본(k 3개) 절점 uz RMS -1.56 %, -1.60 %는 5 % 미만이고 같은 보간 기전(촘촘한 k에서 +0.55 %, +0.56 %). 2026-12-16 실행은 +0.73 %였고 2026-12-23 현재 코드로 다시 돌리면 이전 연구(`validation/research/error_analysis_2026-12-15`, RMS +0.55 %)와 같은 값이다. 그 사이 코드 변경(강체 모드 처리 등)에서 온 0.18 % 차이로 보이나 어느 변경인지는 확인하지 않았다.
6. **교재 A 16,035 lb-s 대비 +27.6 %**: 스트립 이론 대 DLM. MSC Nastran도 같은 격차(+27.9 %). FLAAP 결함 아님.

## 코드 변경 (이 사례 때문에)
- `flaap/gust.py`: 구조 감쇠 g를 강성 행에서 복원한 탄성력에도 곱함 (`frequency_response_gust`: `L + (1 + 1j g) (stiffness @ e)`, `turbulence_frf` direct 분기와 rfa+g 분기). 이전에는 반력의 i g K u 항이 빠져 반력 위상이 0.001 ~ 2 Hz에서 일정하게 약 -1.9도 어긋났다. 이 한 번의 수정으로 -0.2 ~ 0도로 닫힘 (RMS +0.04 %): 결함 확인됨. 시험: `tests/test_gust_psd.py::test_structural_damping_in_recovered_elastic_force` (8개 통과).

## 실행 방법
```
python -X utf8 FLAAP_main.py --config validation/22_gust_continuous_simple_bah_monpnt3/input/config_ha146c_random_gust.txt
python -X utf8 FLAAP_main.py --config validation/22_gust_continuous_simple_bah_monpnt3/input/config_ha146c_random_gust_dense_k.txt
python -X utf8 FLAAP_main.py --config validation/22_gust_continuous_simple_bah_monpnt3/input/config_d11031a_random_gust.txt
python -X utf8 FLAAP_main.py --config validation/22_gust_continuous_simple_bah_monpnt3/input/config_d11031a_random_gust_dense_k.txt
python -X utf8 FLAAP_main.py --config validation/22_gust_continuous_simple_bah_monpnt3/input/config_bah_monpnt3_gust.txt
python validation/22_gust_continuous_simple_bah_monpnt3/input/compare_ha146c.py        (--variants: 보간 시험)
python validation/22_gust_continuous_simple_bah_monpnt3/input/compare_d11031a.py
python validation/22_gust_continuous_simple_bah_monpnt3/input/compare_monpnt3_frf.py
```
Studio: Gust(continuous)에서 같은 config를 연다. 결과는 `output/`.
