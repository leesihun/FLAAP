# 추가 벤치마크 탐색 지시서 4차 (다른 AI용) — 2026-12-14

Written for: 공개 공탄성 벤치마크와 원문을 찾아 줄 다른 AI. 이 문서만 읽고 일할 수 있게 썼다. 사용 가능 기준 5개, 조사 방법, 산출물 형식, 하지 말 것은 `validation/BENCHMARK_SEARCH_BRIEF_2026-12-14.md` (1, 5, 6, 7절)를 그대로 따른다. 이 문서는 **3차 조사 결과를 FLAAP으로 돌려 본 뒤에도 아직 비어 있는 것만** 적는다. 작업은 조사와 입력 확보까지다. 솔버 실행, 코드 수정, PPT 제작은 하지 않는다.

## 1. 3차 조사 결과를 돌려 본 결과 (다시 찾지 말 것)

각 `validation/research/run_2026-12-14/bench_r3_<id>/FINDINGS.md`에 상세. 3차 폴더는 `validation/research/benchmark_search_R3/`.

| id | 사례 | FLAAP 결과 | 등급 |
|---|---|---|---|
| A5/B8 | Hollowell 흑연/에폭시 판 6종 (실험) | Turner 물성에서 플러터 -4 ~ -13 %, 발산 +7 ~ +14 %, 모드 -9 ~ +3 %. 양각 플러터 / 음각 발산 구분 4쌍 모두 맞음 | 사용 가능 (밀도 ±5 % 띠 필요) |
| A7 | 집중추 외팔 날개 (TN 1594 실험) | 출처 정적 강성으로 플러터 +7 ~ +12 %. 정적 EI/GJ와 측정 진동수가 6-16 % 어긋남 | 조건부 (회귀 기준) |
| A1 | AePW-2 BSCW Case 1 비정상 Cp (실험) | 60 % 스팬 ΔCp rms 17 % (DLM), 17-20 % (TSD), 위상 10-13° | 조건부 (충격파 제외) |
| A4 | Delft–Pazy 정적 공탄성 (실험) | 5° 팁 -4 ~ -8 %이나 양력 +14 %와 구조 22 % 단단함이 상쇄한 것 | 조건부 |
| A8 | Isogai Case A (64A010 좌표) | M 0.65-0.74 +13-16 %, dip 재현 못 함 | 조건부 |
| B1 | NACA 0012 PAPA (표 10행 전부 검산) | 아음속 -7 ~ +11 % (관성 읽기에 좌우), dip 재현 못 함 | 조건부 |
| D1 | Böhnisch 훨 플러터 (학위논문 입력) | 윈드밀링 -3.4 % (SDBox 대비), 날개 단독 -5.6 % | 조건부 (참조 입력 내부 불일치) |

FLAAP 쪽에서 바뀐 것: Nastran PBARL/PBEAML 전단계수 K1/K2 (ROD, 얇은 TUBE, BOX).

## 2. 아직 부족한 것

### P0. 풀리지 않은 원인을 가를 자료 (사례별, 우선순위 순)

| 사례 | 필요한 것 | 왜 필요한가 |
|---|---|---|
| **A7** | TN 1594 Table II p.13의 **정지공기 진동수 열** (fb1, fb2, ft, 시험 87-96, 전/후 두 값)을 CSV로 전사. TN 1594 Fig. 2 (단면), Fig. 3(g) (추 지지대, 추 CG 관성), Figs. 19-26 (진동수 비), 루트 지지 유연성. TN 1848 부록 B 풀이 예와 발산 계산 reference 11. 시험 93-95의 두 모드 기록 (Fig. 9/10) | 정적 EI/GJ가 측정 진동수와 어긋나는 원인. 지금 값은 표 이미지에서 사람이 읽은 것이라 전사 오류 가능성 |
| **A4** | Delft 덱 `FEM_model.dat`의 **선형 SOL 101 결과** (팁 변위) 또는 Mertens et al. AIAA 2022-1344 Fig. 17의 수치. 4TU 10.4121/17817476.v1 안 f06가 없음. OJF 시험의 **공기 밀도와 온도** (Mertens 2023, AIAA J. 10.2514/1.J062476 부록). 저울 CL-α 곡선(Fig. 10) 수치. 마커 영점과 좌표계 절차 (Mertens 2022 Sec. III.B). 표피 있음/없음 정적 하중-처짐 시험 | FLAAP 구조가 논문 선형 FEM보다 7.5 % 더 단단한 이유, 양력 +14 % |
| **A8** | Case A의 α=0 Mach별 **플러터 진동수** 표 (TM-84632, TM-83295 Table 6 외). Isogai TR-617T Fig. 16a/16b **수치표**. 2-D NACA 64A010 M 0.8 α 0° 정상 **Cp와 충격파 위치 표** (TR-617T Fig. 11d는 그림 전용). TM-87708 PDF 원본과 SHA-256, Table 1 M 0.77 행 스캔 | dip 가지 식별, 충격파 강도 |
| **B1** | PAPA **1992 시험의 피치 관성 측정값** (AIAA 92-2396 본문 표 또는 NASA TDT 교정 기록). TM-107581 Fig. 8 경계 수치. Table 4 점의 플런지 진동수와 감쇠. 점성 포함 해석 결과 (같은 NACA 0012 조건) | 피치 관성 읽기에 따라 결과가 4 %p 흔들림 (dip 원인은 분리 못 함) |
| **D1** | Böhnisch et al., J. Aircraft 61(4):1117-1130 (DOI 10.2514/1.C037542)의 **날개 표** (EI 2.09e6 vs 2.90e6 판정). 학위논문 Fig. 5.22 V-g, V-f 곡선 수치. 표 5.4/5.5의 g가 Rayleigh 구조감쇠를 포함하는지 본문 정의 | 학위논문 표 3.6의 EI와 표 3.7의 6.75 Hz가 서로 맞지 않음 (EI 2.76e6에 해당). 자리바꿈 오기 후보 |
| **A1** | AePW-2 BSCW **피치축 위치와 가진 장치** 문서, FRF **단위의 공식 정의**, 스플리터 판과 풍동 벽 조건 (경계층 두께, 판 높이). AePW-1 NSMB 결과의 CMY 기준점과 부호 | 피치축은 모멘트 기준점 0.3c로 읽었고, 정규화는 수치 일관성으로만 확인 |
| **A5** | Hollowell 각 풍동 시험의 **데이터 시트** (온도, 기압). 원 자료는 MIT TELAC 보관 기록으로 추정 | 풍동 밀도 불확실성(±5 %)을 없애야 절대오차 판정 가능 |
| **A2** | TN D-3171 원본 스캔 (NTRS 19660012982) p.4 기호표, MSC QRG CAERO5 remark 4 원문, 같은 판의 Nastran **모드 출력**(.f06 eigenvector 또는 .pch) | residual vector 효과 (-0.67 %) 확인 |
| **A6** | Murua et al. IFASD 2013 PDF 원본 + SHA-256, Prog. Aerosp. Sci. 71 (2014) 54-84 | 비행 Mach, 패널 수, 관성 분할, floor symmetry 정의 |

### P1. 새로 필요해진 입력

| 필요한 것 | 왜 |
|---|---|
| **표피 있는 Pazy FE 덱 또는 등가보**, 선형 SOL 144 결과 입력 덱 (UM Riso & Cesnik, AePW3 LDWG 저장소, 요청제), Ritter et al. SciTech 2024 (10.2514/6.2024-0419) 정적 표, 실험 받음각 기준과 영점 처리 (Avin 2022, Riso & Cesnik SciTech 2021) | 원 Pazy Technion 실험과 같은 구조로 비교 |
| 천음속 dip의 원인을 분리한 자료 (점성 해석 또는 충격파 위치가 표로 있는 비정상 결과) | B1과 A8 모두 FLAAP 비점성 TSD가 dip을 못 만듦 |
| **BAR, 두꺼운 TUBE (t/R > 0.03), 두 두께가 다른 BOX, I, T, CHAN 단면**의 Nastran f06 UIM 4379 echo ("REPLACED BY THE FOLLOWING PBEAM") + 같은 폴더의 bdf | 전단계수 K1/K2 근거가 ROD, 얇은 TUBE, BOX뿐 |
| PBEAM에 **NSI ≠ 0**인 덱과 SOL 103 f06. PBEAM에 **N1/N2 중립축 오프셋**이 있는 단순한 덱과 f06 | FLAAP이 NSI ≠ 0에서 멈추고, N1/N2는 읽지 못해 Delft 덱을 스크립트로 우회 |

### P2. 아직 공개 자료를 못 찾은 사례 (3차에서도 없음, 새 출처를 한 번 더 찾아볼 것)

A3 조종면 효율/역전, B2 복잡 아음속 플러터 (실험), B3 돌풍 (실험), B4 롤 하중, B5 ASE 폐루프 (플랜트와 제어기 행렬 공개), B6/D2 3-D freeplay, B7 훨 플러터 (강체 블레이드 실험), D4 반대칭 W2GJ 문서 근거, D7 휜 CQUAD4 자유-자유 덱과 f06, D8 CR-3472 (강성이 도표라 완전한 입력이 안 됨). P4 불일치 판별용 독립 쌍 (BWB, freedlm 횡방향, ZAERO GAFA/CROP).

## 3. 현재 FLAAP이 막히는 곳 (후보의 입력 판정에 쓴다)

- **구조**: PBEAM의 N1/N2 오프셋과 NSI ≠ 0 미지원. BAR, 두꺼운 TUBE, I/T/CHAN 단면 전단계수 없음 (강체 전단). 워핑 없음. `structure plate`에 적층 물성과 단순지지 경계 없음 (bdf로 우회).
- **공력**: TSD는 고AR에서 기본 원방 영역 때문에 k ≳ 0.2의 GAF가 틀리고 (가짜 hump), 저 k와 고 k를 동시에 맞추는 설정을 못 찾음. TSD γ 키, `speed_of_sound` 키 (풍동 공기) 없음. 지정한 스팬/코드 위치의 비정상 Cp 출력 없음 (상·하면 개별 Cp도 정규 경로로 불가). CAERO5/PAERO5 못 읽음. piston theory에 한쪽 면 흐름 선택 없음. z = 0 대칭면 키 없음. `tsd_thickness`는 64A010 이름 없음 (파일로 우회). 충격파 운동 없음.
- **출력**: 정적 공탄성 절점 변위 표 없음. 구조 단독 정적 해석 경로 (하중 SID → 변위)는 Python API에만 있음.
- **훨**: 강체 블레이드, 면내 굽힘 자유도 없음, 모드별 Rayleigh 구조감쇠 키 없음.
- **flutter 결과 판독**: 공력 없는 가지의 약한 교차를 임계점으로 보고하고, 교차점 12개 제한 때문에 진짜 플러터가 `results.txt`에서 빠질 수 있음. 추 14-17 in 사례에서 pk 교차표에 정적 발산이 안 나옴 (`trim divergence`는 정상).
- **비선형**: 기하 비선형 (큰 처짐), 비선형 양력 (실속), 탄성 블레이드 없음.

## 4. 이미 있는 자료 (다시 제안하지 말 것)

이전 지시서 4절의 목록과 `BENCHMARK_SEARCH_BRIEF_2026-12-14_R3.md`, 3차 조사 폴더 `validation/research/benchmark_search_R3/` (A1-A8, B1-B8, D1-D9, P2, P4와 각 `SOURCE.md`), 이번 결과 `validation/research/run_2026-12-14/bench_r3_*/FINDINGS.md`와 2차 결과 `bench_*/FINDINGS.md`.

## 5. 조사 방법과 산출물

이전 지시서 5, 6, 7절과 같다. 산출물은 `validation/research/benchmark_search_R4/REPORT.md` 하나와 항목별 폴더. 우선순위는 P0의 위에서부터 (A7, A4, A8, B1, D1, A1, A5, A2, A6), 그다음 P1, 마지막으로 P2. 못 찾으면 "공개 자료 없음"과 접근 방법 (구독, 저자 요청, 데이터 저장소 이름)을 적는다.
