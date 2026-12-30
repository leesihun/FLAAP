# 11 선형 DLM 전기체 PK 플러터 (자유 비행, 강체 모드 포함), UMN mAEWing2 (MSC Nastran SOL 145), Mach 0

작성: 2026-12-16. 근거 수준: **다른 해석 프로그램** (MSC Nastran SOL 145 PK의 인쇄된 출력). 공개된 자료에 이 기체의 플러터 시험은 없다 (지상진동시험만 있음). 이 폴더의 숫자는 이 날짜의 코드로 다시 돌린 결과다.

이 케이스의 데이터는 미네소타 대학교의 공개 저장소 (jradium1/mAEWing2, MIT 라이선스, `input/nastran/LICENSE_mAEWing2_MIT.txt`)에서 온 것이다. 비공개 자료는 쓰지 않았다.

## 검증하는 능력

FLAAP `flutter` route `mode pk` (DLM 비정상 공력 + PK 방법)가 비행익 (flying wing) 형태의 전기체 (자유-자유, 강체 모드 6개 + 탄성 14개)에서 플러터 속도와 진동수를 MSC Nastran SOL 145 PK와 같게 주는지 비교한다. 구조 모드는 Nastran SOL 103의 출력 (모드 + 고유벡터), 공력 패널 2046개 (CAERO1 14개 면)와 스플라인 (SPLINE4 14개)은 SOL 145 실행 덱에서 FLAAP이 읽는다. Mach 0, 밀도 1.225 kg/m³ (Nastran FLFACT의 밀도비 1과 같음).

## 기준 자료

- 같은 모델의 SOL 145 실행 결과 `sol145_femv2p0.f06` (공개 저장소의 `src/FEM/FEM v2.0/mAEWing2_FEM_v2p0_Free_model/`, 로컬 사본 `C:\tmp\maewing2_repo\...`; 이 저장소 안에는 없다). FLUTTER SUMMARY, POINT 7, METHOD = PK, f06 5009 ~ 5052행.
- 이번에 f06을 다시 읽어 확인한 값: g가 0을 지나는 구간은 VELOCITY 76.673743 knot (g −3.8246E-02, f 3.6854012 Hz)과 80.018268 knot (g +3.4253E-02, f 3.5841136 Hz) 사이다. 선형 보간하면 78.438 knot, 3.632 Hz이고, PARAM VREF 20.254 (in/s per knot)로 78.438 × 20.254 × 0.0254 = 40.353 m/s이다. 기준 파일 `input/reference_msc_nastran_sol145.txt`의 값 (40.353 m/s, 3.632 Hz)과 같다.
- 입력 Nastran 파일은 `input/nastran/` (SOL 103 `.f06` 16 MB, `sol145_FEMv2p0.bdf`와 INCLUDE `.dat` 파일들)에 공개 저장소의 것 그대로 있다. 고치거나 옮겨 적은 값은 없다. `input/sol145_FEMv2p0.bdf`는 `input/nastran/` 안의 것과 같은 파일이다 (바이트 단위로 같음).

## 결과 (현재 코드, MSC Nastran 대비 %)

설정: `input/config_maewing2_flutter_pk.txt` (실행은 이 폴더 안의 파일만 읽는다). 값은 `output/nastran/results.txt`의 `summary.flutter_pk.velocity`, `summary.flutter_pk.freq_hz`이다. 차이 = 100 (FLAAP − Nastran) / |Nastran|.

| 항목 | FLAAP | MSC Nastran SOL 145 PK | 차이 |
|---|---:|---:|---:|
| 플러터 속도 | 40.54363 m/s | 40.353 m/s | +0.47 % |
| 플러터 진동수 | 3.603818 Hz | 3.632 Hz | −0.78 % |
| 플러터 모드 가지 | 7번 모드 (1차 탄성) | POINT 7 | 같은 가지 |
| 탄성 모드 진동수 (7개: 5.538, 8.106, 17.52, 19.46, 21.09, 25.08, 26.96 Hz) | SOL 103 출력 그대로 | SOL 145의 같은 7개 | 같음 (4자리 이상) |

- 두 값 모두 1 % 안이라서 "차이가 나는 이유" 슬라이드는 없다.
- 이전 결과 (2026-12-13)는 40.544 m/s, 3.604 Hz로 모든 자리에서 같다. 이 폴더에서 이 config를 이번에 다시 돌려 확인했다 (results.txt가 새로 생김, `output/nastran/`). 최근 코드 변경은 이 케이스의 숫자를 바꾸지 않았다.
- 실행 시간은 이번에 약 630 s (PC가 많이 부하된 상태에서 DLM GAF 표 541 s + PK 3.7 s)였다. 이전 덱의 "약 4분"은 PC 상태에 따른 값이다.

## 가정과 한계 (방법 차이, 숨기지 않음)

- **모드 수의 차이**: FLAAP이 읽는 SOL 103 출력의 탄성 모드는 14개 (5.538 ~ 70.607 Hz)이고, Nastran SOL 145의 in vacuo 모드 표에는 FLAAP의 7개 모드와 같은 진동수 외에 14.170 Hz 모드 (9번)가 더 있다 (5.538, 8.106, 14.170, 17.521, ... Hz). SOL 103 출력에는 이 모드가 없다 (SOL 103 덱과 SOL 145 덱의 모델이 같지 않다는 뜻일 수 있으나, 이유는 이번에 확인하지 않았다). 0.5 ~ 0.8 %의 차이에 이 모드 차이가 기여했을 가능성이 있다 (**유력한 후보**, 확인하지 않음). 1 % 안이므로 더 쫓지 않았다.
- Nastran의 기준 속도는 g가 0을 지나는 두 인쇄 점 (3.3 knot ≈ 1.7 m/s 간격) 사이를 선형 보간한 값이다. g가 속도에 대해 곡선이므로 보간 자체가 0.1 m/s 정도의 불확실성을 줄 수 있다. 이 크기는 계산하지 않았다.
- Nastran은 PK 방법으로 k 표 (MKAERO1)를 보간하고 FLAAP도 k 14점 (최대 1.0)의 GAF 표를 보간한다. k 점이 같은지는 확인하지 않았다.
- FLAAP의 속도 격자는 3.4 ~ 100 m/s의 100점이고, 플러터 점은 g = 0 교차의 보간값이다. `summary.flutter_pk_converged true`이다.
- 가속하지 않은 강체 모드 6개의 branch는 0 Hz에서 g = 0을 지난다 (Nastran POINT 1, 2도 같다). 플러터가 아니다.
- 실험 자료는 없다. 이 케이스는 다른 해석 프로그램과의 비교일 뿐이다.

### 이전 config 두 개 (참고, 이번 결과의 근거가 아님)

`input/config_maewing2_flutter_pk_aerodeck.txt`와 `input/config_maewing2_flutter_pk_coarse.txt`는 출처를 알 수 없는 `pseudo145.f06` (43개 모드)를 `studio_runs/uploads/`에서 읽는다. 이 파일들은 이 폴더에 없고 따라서 이 폴더만으로는 다시 돌릴 수 없다. 기록된 결과는 거친 격자 (320 패널) 37.860 m/s (−6.18 %), 덱 패널 (2046) 38.73 m/s (−4.02 %)로, 지금 기준 (위 config)으로 대체됐다. `output/aerodeck`, `output/coarse`는 그 이전 결과이며 이번에 다시 돌리지 않았다.

## 실행

```
python -X utf8 FLAAP_main.py --config validation/11_flutter_subsonic_mAEWing2_fullaircraft/input/config_maewing2_flutter_pk.txt   # 약 4 ~ 10 분
```

Studio: Job 페이지의 Flutter, PK method, Structure에서 Import file (Nastran) Model file `sol103_maewing2_fullmodel_free_model_femv2p0.f06`, Bulk data file `sol145_FEMv2p0.bdf` (INCLUDE `.dat` 파일을 함께 선택), Length scale 0.0254, Mass scale 175.127, Keep rigid modes Yes, Aero geometry / Aero panels / Interpolation은 덱에서 읽음 (패널 2046개, 면 14개, SPLINE4), Flight conditions에서 Mach 0, 속도 3.4 ~ 69.5 m/s (100점), 밀도 1.225 kg/m³, 기준 반코드 0.20282 m, k 최대 1.0 (14점).

## 덱

`11_flutter_subsonic_mAEWing2_fullaircraft.pptx`가 현재 덱이다. 이전 덱의 슬라이드 구성과 숫자는 그대로 두고 Studio 화면과 설명선을 현재 판으로 바꿨다. 갱신 전 덱은 `validation/research/run_2026-12-16/ppt/11/orig/`에 있다. 케이스 폴더와 `build/` 안의 `NVIDIA Corporation/umdlogs` 폴더는 그래픽 드라이버가 만든 것으로 이 케이스와 관계가 없다 (지우지 않았다).
