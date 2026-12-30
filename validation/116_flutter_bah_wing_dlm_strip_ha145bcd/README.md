# 116 아음속 플러터 공력 방법 비교: DLM (PK, K) 과 스트립 이론, 플러터와 발산

## 무엇을 검증하는가

같은 구조 모델(BAH 날개, 고정단)에 공력 방법 두 가지를 쓸 때의 플러터 속도와 발산 속도가, 다른 해석 코드(MSC Nastran)의 인쇄된 결과와 맞는지 본다.

- DLM (이중격자법), PK법, 마하 0: MSC Nastran 예제 HA145B
- 스트립 이론, K법: MSC Nastran 예제 HA145C
- 스트립 이론 + 조종면: MSC Nastran 예제 HA145D (아래 "하지 못한 것" 참조)

기준 수준은 "다른 해석 코드"이다. 실험값은 없다.

## 모델

- 구조: Nastran 입력 덱 HA145B (가이드 Listing 8-6, PDF p.452를 옮겨 적음, `input/ha145b.bdf`). 고정단 날개, 단위 in-lbf-s, 탄성 모드 10개 (`structure nastran`).
- 공력: 덱의 CAERO1 한 면 (4 x 6 = 24 박스), 대칭 (SYMXZ), 스플라인도 덱에서 읽음. 감소 진동수 k = 0.001, 0.05, 0.1, 0.2, 0.5, 1.0 (덱의 FLFACT).
- 비행: 마하 0, 밀도 1.22557 kg/m3, 속도 121.92 ~ 640.08 m/s (400 ~ 2100 ft/s), 구조 감쇠 0.
- 스트립 이론 (2026-12-23부터 설정 파일): `input/config_ha145c_strip_k.txt` (`aero_method strip`, `aero_deck ha145c.bdf`). 덱 `input/ha145c.bdf`는 HA145B의 구조 카드에 HA145C의 공력 카드 (CAERO4 4000 + AEFACT 77, 띠 6개; PAERO4 4001 CLA 0 / CIRC 0 = 양력 기울기 2π, 정확한 Theodorsen C(k); SPLINE2 100, 띠 4001 ~ 4005)를 넣은 것이다 (`configs/flutter/ex43/ha145c.bdf`의 사본, 가이드 Listing 8-9, PDF p.467). k는 덱의 MKAERO1 11개 (0.0001 ~ 1.5), K법.
- 이전의 Python 호출 (`input/strip_theory_ha145c.py`, DLM 박스의 스팬 방향 줄을 띠로 씀)은 교차 확인으로만 남겼다. 2차, 3차 발산 속도는 이 호출에서만 나온다 (설정 경로는 가장 낮은 발산만 낸다).

## 기준과 방법

가이드(MSC Nastran 2023.1 Aeroelastic Analysis User's Guide)의 인쇄된 표에서 숫자를 옮겼다 (`input/reference_msc_nastran_ha145.txt`, 쪽 번호 포함, 내용은 PDF 쪽 번호이며 인쇄 쪽 = PDF 쪽 - 14). 입력은 가이드의 입력을 그대로 썼고 기준에 맞추려고 바꾼 값은 없다.

## 실행

```
python FLAAP_main.py --config validation/116_flutter_bah_wing_dlm_strip_ha145bcd/input/config_ha145b_dlm_pk.txt
python FLAAP_main.py --config validation/116_flutter_bah_wing_dlm_strip_ha145bcd/input/config_ha145c_strip_k.txt
python validation/116_flutter_bah_wing_dlm_strip_ha145bcd/input/strip_theory_ha145c.py      # 교차 확인 (2차, 3차 발산)
python -X utf8 validation/116_flutter_bah_wing_dlm_strip_ha145bcd/input/compare_ha145.py
```

다른 설정 파일: `config_ha145b_dlm_k.txt` (K법), `config_ha145b_dlm_g.txt` (g법), `config_ha145b_dlm_divergence.txt` (정적 발산), `config_ha145b_dlm_pk_densek.txt` (k 점을 촘촘하게, 민감도), `config_ha145c_strip_pk_jones.txt` (스트립 이론 + Jones 근사 C(k), PK법, 조종면 없음; 덱 `ha145c_jones.bdf`는 `ha145c.bdf`의 PAERO4를 CIRC 2 / LCIRC 2로 바꾸고 HA145D 입력의 AEFACT 2 (0.0 1.0 -0.165 0.041 -0.335 0.320, 가이드 PDF p.475)를 넣은 것). 결과는 `output/`, 비교는 `output/ha145_compare.txt`, `output/ha145_compare.png`. 실행 시간: DLM PK 약 30 s, 스트립 K 약 10 s.

## 결과

| 항목 | FLAAP | 기준 | 차이 |
|---|---|---|---|
| 고유 진동수 10개 | | | 0.0003 % 이내 |
| DLM PK 플러터 속도 | 1073.7 ft/s (327.26 m/s) | 1056 ft/s | +1.67 % |
| DLM PK 플러터 주파수 | 3.072 Hz | 3.089 Hz | -0.55 % |
| DLM K법 플러터 속도 | 1073.6 ft/s | 1056 ft/s | +1.66 % |
| DLM 정적 발산 속도 (`trim divergence`) | 1647.2 ft/s | 1651 ft/s | -0.23 % |
| DLM 정적 발산 속도 (PK 실행이 함께 냄, K 실행도 같음) | 1647.2 ft/s (502.05 m/s) | 1651 ft/s | -0.23 % |
| 스트립 K법 플러터 속도 (설정 파일) | 1153.3 ft/s (351.53 m/s) | 1152 ft/s | +0.11 % |
| 스트립 K법 플러터 주파수 (설정 파일) | 3.0186 Hz | 3.0189 Hz | -0.01 % |
| 스트립 발산 속도 (설정 파일) | 1419.4 ft/s (432.64 m/s) | 1419.8 ft/s | -0.03 % |
| 스트립 2차 / 3차 발산 속도 (Python 호출, 교차 확인) | 2871.86 / 4484.55 ft/s | 2873 / 4486 ft/s | -0.04 % / -0.03 % |

- 곡선: DLM PK의 두 모드(굽힘, 비틀림) V-g, V-f 곡선과 스트립 K법 곡선 (설정 파일 실행의 분기 1, 2)이 기준 점들과 겹친다 (`output/ha145_compare.png`). 비틀림 가지의 V-g 최대 차이 0.0038, 주파수 0.21 % 이내. 스트립 K법 근 24개 (k ≥ 0.001; 설정 실행의 분기 표가 k = 0.001에서 끝나서 k = 0.0001의 두 근은 뺌)의 속도 차이는 최대 0.052 %, 주파수 0.048 %.
- 설정 파일의 스트립 결과는 이전 Python 호출 값과 같다: 플러터 1153.3 대 1152.9 ft/s (0.04 %; 설정 실행의 `summary.flutter_k_boundary`는 351.38 m/s = 1152.8 ft/s), 발산 1419.4 대 1419.45 ft/s.
- 이제 PK와 K 실행이 정적 발산도 함께 낸다 (502.05 m/s, k = 0이 k_list에 없어 가장 낮은 k = 0.001에서 외삽, `summary.divergence_note`). `trim divergence` 502.08 m/s, g법 502.06 m/s와 0.01 % 안에서 같다. 임계 (`summary.flutter_pk`)는 여전히 플러터 327.26 m/s이다.
- 공력 방법을 DLM에서 스트립으로 바꿀 때의 변화: FLAAP 플러터 +7.4 %, 발산 -13.8 %. 가이드는 +9.1 %, -14.0 %로 같은 방향이다.
- 등급: 좋음 (대표 값이 모두 5 % 이내). 바뀌지 않았다.

### 교차 확인: Jones 근사 C(k) (HA145D의 순환 함수, 조종면 없음)

`config_ha145c_strip_pk_jones.txt`: 스트립 이론, Jones 근사, PK법 → 플러터 1143.2 ft/s (348.44 m/s), 3.025 Hz. HA145D (보조날개 포함)의 기준 1133 ft/s (가이드 PDF p.471)와 +0.90 %. 조종면이 없는 다른 모델이므로 비교표의 검증 값이 아니라 참고 값이다.

## 5 % 넘는 차이

없다. 가장 큰 차이인 DLM 플러터 속도 +1.67 %는 원인을 모른다.

- 감소 진동수 표를 촘촘하게 해도 플러터 속도는 327.26 m/s로 그대로이고, 표 사이를 3차식 대신 선형으로 보간해도 1073.1 대 1073.7 ft/s로 거의 같다. 따라서 표 간격과 보간은 원인이 아니다.
- 두 DLM 구현의 차이일 수 있으나 확인하지 못했다 (모름).
- Studio 점검이 "박스 chord가 마하 0, k = 1의 파장에 비해 길다(비 0.133, 기준 0.08)"는 경고를 낸다. Nastran도 같은 24박스를 쓰므로 이것이 차이를 설명하는지는 모른다.

## 하지 못한 것

- HA145D (스트립 이론 + 보조날개): 아직 할 수 없다. 스트립 이론 (`aero_method strip`)과 Jones 근사 (PAERO4 CIRC 2 / AEFACT, 또는 키 `strip_theodorsen jones`)는 이제 설정 파일로 되지만, HA145D의 보조날개는 PAERO4의 CAOC / GAPOC (띠마다 조종면 시위비와 간극)로 주어지고 FLAAP의 스트립 이론에는 경첩 플랩의 Theodorsen 항이 없다. CAOC가 0이 아닌 PAERO4는 FLAAP이 지원하지 않는다는 메시지로 멈춘다 (`flaap/io/nastran_aero.py`). 보조날개 자유도와 DMI 힌지 계수도 모델로 만들지 못한다. 조종면을 뺀 Jones 근사 값 (1143.2 ft/s, +0.90 %)은 같은 조건이 아니라 비교표에 넣지 않았다.
- (해결됨) 이전에는 PK 곡선에서 모드 1이 약 430 m/s 이상에서 실근이 되어 PK 교차 표가 발산을 보고하지 않았다. 2026-12-22 코드부터 PK / K 실행이 정적 발산을 따로 계산해 넣는다 (1647.2 ft/s).
- (해결됨) 발산 설정 파일의 `aero_deck` 키에 대한 잘못된 CFG-KEY-003 경고는 2026-12-22 코드에서 없어졌다 (`--check`: 0 errors, 0 warnings).

## FLAAP에서 찾은 문제 (2026-12-23)

- `aero_method strip`에서 덱의 PAERO4가 CIRC 2 (Jones 근사)를 줄 때 `results.txt`의 `summary.strip_theodorsen`이 `exact`로 적힌다 (`output/ha145c_strip_pk_jones/results.txt`). 실제 계산은 Jones 근사이다 (log.txt: "C(k) approximation of AEFACT 2 (CIRC 2)", 플러터 1143.2 대 정확한 C(k) 1152.9 ft/s). 원인: `flaap/launcher/runner.py` 999행이 그룹이 하나일 때 키 기본값 `kind`를 쓴다. 기대: 덱 CAERO4만 있을 때는 그 그룹의 순환 함수 (`aero_deck PAERO4` 또는 `jones (CIRC 2)`)를 적는다.
- 스플라인에 없는 띠에 대한 경고가 CAERO4 띠를 "CAERO1 4000"이라고 부른다 (`flaap/io/nastran_aero.py` 1211행, `config_ha145c_strip_k.txt`의 `summary.warnings`). 기대: 카드 이름 CAERO4.
