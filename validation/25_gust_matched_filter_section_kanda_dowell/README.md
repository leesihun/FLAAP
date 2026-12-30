# 25. 최악 돌풍 (매치드 필터), 플랩이 있는 2차원 단면 -- Kanda and Dowell (JAXA-RR-04-012)와 비교

## 무엇을 검증하는가
- 매치드 필터 이론(MFT)의 최악 돌풍: 터뷸런스 필터가 만들 수 있는 단위 에너지 돌풍 중 플런지를 가장 크게 만드는 돌풍과 그 최대 플런지. 같은 에너지의 1-cos 돌풍과 비교.
- FLAAP 경로: `model gust`, `mode matched_filter`, `matched_loads node2.uz`, `turbulence_method direct`(표로 준 GAF를 각 주파수 줄에서 직접 풂). 1-cos는 `mode discrete`, `gust_method direct`.
- 레벨: **다른 해석 코드** (Kanda and Dowell, JAXA-RR-04-012, 2004). 실험이 아니다. 기준은 보고서에 인쇄된 숫자와 그림을 눈으로 읽은 값이다.

## 기준과 입력
- 출처: `input/sources/JAXA-RR-04-012_Kanda_Dowell_2004.pdf` (PDF 쪽수 = 인쇄 쪽수 + 1). 입력과 기준 숫자는 쪽과 그림 번호와 함께 `input/reference_kanda_dowell_2004.csv`에 있다 (인쇄된 값 / 그림에서 읽은 값 구분).
- 모델: 보고서 4.1절의 3자유도 단면(플런지 h, 피치 alpha, 플랩 beta). b = 1.143 m, 탄성축 e = 0, 힌지 a = 0.5, 질량 35.21 kg/m, I_alpha = b^2 m / 3, I_beta = b^2 m / 48, S_beta = b m / 16, 진동수 29.09 / 80 / 60 rad/s, 밀도 1.2256, U = 28.6 m/s.
- FLAAP 모델: 2차원을 종횡비 100의 직사각형 반 날개로 흉내냈다 (코드 2.286 m, 반 스팬 114.3 m, DLM 12 x 50 박스, 마하 0). 플런지와 피치는 스팬 방향으로 균일한 모드(`input/section_modes_AR100.txt`, `make_section_inputs.py`가 만듦), 플랩은 스팬 전체에 `control1`과 `hinge_dof`(힌지 60 rad/s, 질량 m/4). 구조 감쇠 없음.
- 보고서가 주지 않아 가정한 것: (1) 질량 35.21은 단위 스팬당 값 (질량비 m / (pi rho b^2) = 7.000으로 확인), (2) 플랩은 코드 1/4, 질량 1/4인 균일 띠 (인쇄된 S_beta와 I_beta를 둘 다 재현), (3) 돌풍은 스팬 방향으로 균일, (4) 구조 감쇠 0.
- 이 입력이 정말 2차원에 가까운가: 영주파수 양력 기울기 CL_alpha = 6.085 = 2 pi x 0.9685 (종횡비 50 0.9441, 200 0.9825). 양력 hh는 k 3.3 이하에서 2차원 Theodorsen 값과 1 ~ 2.5 % 이내, 양력 ha는 k 1 이하에서 2.5 % 이내(k 1.6에서 4.7 %, k 2.8에서 13 %)이다. 모멘트 항 ah, aa는 k 0.5 이하에서 2 ~ 5 %이고 k 1.5를 넘으면 11 ~ 60 % 이상 벌어진다. 플랩 힌지 모멘트 bb는 5 ~ 13 %, 피치-플랩 항 ab는 14 ~ 23 % 차이이다. 이 문제의 주파수 범위(약 130 rad/s까지)는 k 5.2까지라서 높은 k의 차이가 결과에 들어간다. (`output/check_dlm_2d.txt`)

## 중요: 보고서 필터를 어떻게 읽었는가 (가정)
- 보고서의 입력(L = 762 m, 강도 1 m/s, U = 28.6 m/s)을 폰 카르만 필터에 그대로 넣으면 최대 플런지가 0.0079 m(자체 재계산 0.00785, FLAAP 0.00824)로 보고서의 0.0167 m의 절반 이하이다. 보고서가 계산에 쓴 필터는 인쇄된 식 37-38(s = b p / U, p = i kappa)을 **글자 그대로** 읽을 때에만 인쇄된 결과를 재현한다.
- 글자 그대로 읽은 필터는 척도 길이 L b^2 / U^2 = 1.21707 m, 강도 sqrt(U / (pi b)) = 2.82218 m/s인 폰 카르만 필터와 같다 (식에서 대수적으로 계산, 조정 없음). FLAAP 입력은 `turbulence_length 1.2170694630544279`, `turbulence_intensity 2.8221816584134385`.
- 이것은 인쇄된 숫자가 재현되기 때문에 **추정한 읽기**이다. 보고서가 실제로 그렇게 계산했는지는 확인하지 못했다. 자체 재계산 (`input/check_source_model.py`, 보고서의 식 그대로: Jones 근사, 인쇄된 T3 등)이 재현하는 인쇄 값:

| 양 | 자체 재계산 | 보고서 |
|---|---|---|
| MFT 최대 플런지 | 0.016891 m | 0.0167 m (+1.1 %) |
| 1-cos(n 1.1) 최대 플런지 | 0.012388 m | 0.0123 m (+0.7 %) |
| MFT / 1-cos | 1.363 | 약 1.36 |
| 임계 돌풍 최대 / 최소 | 1.547 / -0.756 m/s | 1.55 / -0.75 (그림 6a) |
| 1-cos 최대 속도 | 2.123 m/s | 2.1 (그림 6b) |
| 플런지 에너지 ω_beta 120 (MFT / 1-cos) | 4.94 / 2.41 N m | 4.9 / 2.4 (그림 7) |

## 결과 (`input/compare_section.py` -> `output/comparison.txt`, `output/comparison.png`)
FLAAP 설정: DLM 12 x 50, k 40개 (0 ~ 8), 주파수 줄 60,000개 (0.001 Hz 간격). 1-cos 돌풍은 FLAAP 최악 돌풍과 같은 에너지 (E = 0.26195 m^2/s)로 맞추었다.

| 양 | FLAAP | 기준 | 차이 |
|---|---|---|---|
| 최대 플런지, MFT | 0.01903 m | 0.0167 m (인쇄, 4.3절) | **+14.0 %** |
| 최대 플런지, 1-cos n = 1.1 | 0.01260 m | 0.0123 m (인쇄) | +2.4 % |
| MFT / 1-cos | 1.510 | 1.358 | **+11.2 %** |
| 임계 돌풍 최댓값 / 최솟값 | 1.485 / -0.717 m/s | 1.55 / -0.75 (그림 6a, 읽음) | -4.2 / +4.4 % |
| 1-cos 최대 속도 (n 1.1) | 1.993 m/s | 2.1 (그림 6b, 읽음 +-0.1) | -5.1 % |
| 최대 플런지가 되는 n | 1.046 | 1.1 (그림 5, 읽음 +-0.1) | -4.9 % |
| 그림 5 곡선, n = 2 / 3 / 4 / 5 | 0.01051 / 0.00795 / 0.00673 / 0.00634 | 0.0098 / 0.0084 / 0.0070 / 0.0062 (읽음 +-0.0003) | **+7.3** / **-5.4** / -3.9 / +2.2 % |

같은 모델의 다른 설정 (기준 값 없음):
- 주파수 줄 기본값 4000개 (0.0134 Hz): 0.019594 m (+17 %).
- 같은 최악 돌풍을 FLAAP의 Roger 상태공간으로 시간 적분: 0.016441 m (주파수 영역 값 0.019031의 -13.6 %, 기준 0.0167의 -1.6 %).
- 플랩을 고정한 2자유도: 0.019945 m (기본 줄).
- 보고서 인쇄 입력 L = 762 m, 강도 1 m/s: 0.008240 m (보고서에 값 없음).
- 모든 비교는 보고서 값이 다른 해석 코드의 결과일 뿐이라는 점에서 "일치"의 의미가 제한된다. 기준 쪽에도 인쇄 오타 의심이 있다 (아래).

## 등급: limited
MFT 값이 +14.0 %이고, 비교 자체가 보고서 필터를 추정해 읽은 위에서 이루어지며 (인쇄된 입력으로는 기준이 재현되지 않음), FLAAP 값이 격자와 주파수 줄에 따라 0.0175 ~ 0.040 m까지 움직인다. 1-cos 쪽은 +2.4 %이다. "일부만 비교 가능"으로 보아 limited.

## 왜 안 맞는가 (5 % 넘는 양)
1. **보고서 식의 해석: 기준 쪽 폭 −4 ~ +8 % (MFT +14.0 % 의 일부, 확인됨, 자체 재계산)**: 같은 2차원 이론도 인쇄된 식을 어떻게 읽느냐에 따라 0.0160 ~ 0.0180 m이다. Jones 근사 대신 정확한 Wagner/Kussner 함수 -3.8 % (0.016828 -> 0.016181), 플랩 부가 관성 T3의 첫 항 부호 -1.2 % (인쇄된 +로는 T3 = 0.769로 플랩 부가 관성이 0.512 크고, -로 바꾸면 -0.0532이며 독립적인 박익 포텐셜 유동 계산 0.0354 kg m^2/m = rho b^4 |T3| / pi와 일치), 돌풍 피칭 모멘트 식 31의 부호 +6.8 %. 식 31은 인쇄된 부호가 물리적으로 틀려 보이지만 인쇄된 0.0167에는 인쇄 부호가 더 잘 맞는다. 인쇄 오타인지는 **유력한 후보**이다.
2. **MFT +14.0 %, DLM 대 2차원 이론 (모름)**: 같은 식 (정확한 함수, 물리적 부호)으로 계산한 2차원은 0.017136 m, FLAAP DLM 표는 0.019036 m (+11.1 %). 돌풍 힘 열만 DLM으로 바꾸면 0.017974 (+4.9 %, 확인됨, DLM 열이 k -> 0에서 양력 243.8 대 251.7 = -3.2 %). 운동 블록(플런지-피치), 플랩 행과 열은 하나씩 DLM으로 바꾸면 거의 변하지 않고 (0.017082 / 0.017073), 모두 바꿀 때만 0.019036이 된다. 나머지 약 6 %의 원인은 **모른다**. 종횡비 100의 유한 스팬 효과(CL_alpha 0.9685 x 2 pi)가 한 요인일 수 있으나 확인하지 못했다.
3. **MFT가 격자에 의존함 (확인됨)**: DLM 모델에는 131.3 rad/s (k 약 5.2)에 좁고 거의 감쇠 없는 공진이 있다 (구조 감쇠 0, 플랩을 고정하면 사라진다). 이 공진이 MFT 분산의 12.3 %를 차지하며 (`output/resonance_check.txt`, 같은 식의 2차원 이론은 0.0 %) 값을 격자에 의존하게 한다: 주파수 줄 0.0134 Hz 간격 0.019594 m, 0.001 Hz 간격 0.019031 m; k 13개 표는 0.0175 ~ 0.040 m (`output/convergence.txt`). 시간 이력(`output/comparison.png` 아래 왼쪽)에서도 최악 돌풍에서 멀어진 곳에서 이 공진이 진폭 0.002 m로 남는다. 2차원 이론에는 이 공진이 없고 (플랩 고정 2자유도는 모든 격자에서 0.0194 ~ 0.0200 m로 안정), 왜 DLM 표에만 있는지는 **모른다**.
4. **MFT / 1-cos +11.2 %**: 위 1-3의 MFT +14.0 %에서 그대로 나온다 (1-cos는 +2.4 %).
5. **그림 5, n = 2 (+7.3 %), n = 3 (-5.4 %), 1-cos 최대 속도 (-5.1 %)**: 기준이 그림에서 눈으로 읽은 값이라 읽기 오차(+-0.0003, +-0.1)가 있으나 그것만으로 설명되지 않는다. 이유는 **모른다**. 같은 곡선의 다른 점은 5 % 이내.

## 일관성 점검 (검증 아님)
- 자체 재계산 `input/check_source_model.py` (`output/source_model_check.txt`): 보고서 식의 독립 구현. 위 표의 값과 민감도(인쇄된 T3 / 물리 부호 등)를 낸다.
- `input/check_hybrid.py` (`output/hybrid_decomposition.txt`): 2차원 이론과 DLM 조각을 섞어 MFT 값을 비교. FLAAP 파이프라인과 같은 H(w)를 쓰며, 같은 식으로 계산한 FLAAP 값 0.019036 / 0.019031 (주파수 줄 간격 차이)이다.
- `input/check_resonance.py` (`output/resonance_check.txt`): 131 rad/s 공진의 분산 비율.
- `input/check_convergence.py` (`output/convergence.txt`): 종횡비, 박스 수, k 개수에 따른 MFT 값.
- 2자유도 (플랩 고정): 격자에 무관하게 0.0194 ~ 0.0200 m, 2차원 이론 0.019007 m과 +2 ~ +5 %.

## 못한 것
- 보고서가 실제로 어떤 필터로 계산했는지의 확정. 인쇄된 입력대로는 재현되지 않아 읽기를 추정했다.
- 실험 기준: 없다. 다른 독립 코드의 같은 문제 결과도 찾지 못했다.
- 2차원 단면용 플랩 모델이 FLAAP에는 DLM뿐이다 (`aero_method strip`은 조종면이 없다). 종횡비 100의 3차원 날개로 흉내냈으므로 유한 스팬 효과가 남는다.

## Studio 따라하기 (덱 `25_gust_matched_filter_section_kanda_dowell.pptx`, 화면은 `output/gui_steps/`)
- 같은 설정을 Studio(포트 8799)에서 단계별로 입력해 실행했고 결과가 CLI와 같다 (최대 플런지 0.0190306 m, 248 s).
- Studio가 낸 경고: Aero panels 점검 2건(k = 8에서 패널 코드/파장 비 0.212 > 0.08, 가로세로비 12 > 3, Studio는 32 x 534 패널을 권함), Interpolation 점검 1건(진폭비 0.324, 기준 0.5 ~ 1.5), Summary의 RFA 오차 0.405 > 0.05, 돌풍 위상이 표의 k 사이에서 2.4 rad 돌아 돌풍 열이 k > 1.5에서 성김(k 간격 0.82 이하 권장), 줄이 k = 15까지 가지만 표는 k = 8까지. 모두 위 "왜 안 맞는가"의 격자 의존과 같은 방향의 경고이다. k 표를 80개로 늘린 확인(`input/config_section_mft_AR100_nk80.txt`, `output/mft_AR100_nk80`): 0.019183 m (40개 값 0.019031 m 대비 +0.8 %, 기준 대비 +14.9 %), 공진의 분산 비율 13.6 % (`output/resonance_check_nk80.txt`). 즉 이 입력에서 k 간격은 지배적이지 않다. 패널 수(코드 12 -> 20, 스팬 50 -> 100)를 바꾼 확인은 k 13개 표에서만 있고 (`output/convergence.txt`) 그 표에서는 결과가 0.0175 ~ 0.040 m로 크게 흔들려서, 40개 k에서의 패널 수 수렴은 확인하지 못했다 (Studio 권장 17,088 패널은 계산 시간이 너무 길다).
- 재생 도구가 폼에 넣지 못한 키로 보고한 것: `gaf_save`, `hinge_dof`, `matched_loads` (결과는 같음).

## 실행 방법
```
python -X utf8 input/make_section_inputs.py          # 모드 파일과 점검용 설정
python FLAAP_main.py --config input/config_section_mft_AR100.txt    # 약 5분 (DLM 40개 k) -> output/mft_AR100, output/gaf_AR100.txt
python FLAAP_main.py --config input/config_section_mft_AR100_defaultlines.txt   # 기본 줄 4000개
python FLAAP_main.py --config input/config_section_mft_AR100_noflap.txt         # 플랩 고정
python FLAAP_main.py --config input/config_section_mft_AR100_L762.txt           # 보고서 인쇄 입력
python FLAAP_main.py --config input/config_section_mft_AR100_nk80.txt           # k 80개 (약 8분)
python FLAAP_main.py --config input/config_section_1cos_AR100_sweep.txt         # 1-cos 기울기 훑기
python FLAAP_main.py --config input/config_section_1cos_AR100_n1p1.txt          # n = 1.1
python FLAAP_main.py --config input/config_section_1cos_AR100_Hopt.txt          # n = 1.05
python -X utf8 input/capture_worst_gust_energy.py    # 최악 돌풍 에너지와 시간 이력 (output/worst_gust_*.txt)
python -X utf8 input/compare_section.py              # output/comparison.txt, comparison.png
```
(`input/check_*.py`는 위 GAF 표를 읽는 일관성 점검, `gaf_check*` 설정은 `make_section_inputs.py`가 만든다.)
