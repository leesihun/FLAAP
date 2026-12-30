# 01 구조 FE 고유진동 해석 (보, 봉, 셸, 강체 요소, 집중 질량) 과 MSC Nastran SOL 103 비교

작성: 2026-12-22, 갱신 2026-12-23 (2026-12-22 코드 수정 뒤 다시 계산: correlation route의 회전 성분 MAC과 겹친 모드 쌍, CBAR 9번 칸의 옛 표시; 2026-12-23 CBAR consistent 질량의 비틀림 관성 제거 뒤 `pt145` 다시 계산). 근거 수준: **다른 해석 프로그램** (MSC / Simcenter Nastran이 쓴 .f06). 실험 자료는 없다. 이 폴더의 숫자는 이 날짜의 코드로 다시 돌린 결과다.

## 검증하는 것

FLAAP `model modal` (`structure nastran`, 입력은 Nastran bulk 덱 `.bdf` / `.dat`)이 덱에서 직접 FE 모델을 만들고 푼 고유진동수, 전체 질량, 모드 형상이 Nastran의 .f06 값과 같은지 본다. 덱 9개:

| 덱 | 요소 | 경계 | Nastran 출력 | 출처 |
|---|---|---|---|---|
| `cofe_bar` | CBAR 5개 (PBAR), lumped 질량 | 외팔 | MSC Nastran 2019.0, SOL 103 | CoFE `003_svanberg_bar` (MIT) |
| `cofe_beam` | CBEAM 5개 (PBEAM), 비틀림 모드 있음 | 외팔 | 같음 | CoFE `002_svanberg_beam` (MIT) |
| `pyn_beam_modes` | CBAR 9 + CBEAM 1 (PBARL / PBEAML ROD), 끝 CONM2 | 외팔 | Simcenter Nastran 2019.2, SOL 103 | pyNastran `models/beam_modes` (BSD-3) |
| `bah_plane` | CBAR 5, RBE2 5, RBAR 4, CONM2 11 (오프셋, 관성) | 반 기체, 자유 (SPC1 1246) | MSC Nastran 6/17/05, SOL 145의 실고유치 표 | pyNastran `models/aero/bah_plane` |
| `fmondsp_glider` | CBEAM 51 (PBEAML TUBE / BOX), RBAR 32, CONM2 | 자유-자유 (SUPORT) | MSC Nastran 2005, SOL 146 | pyNastran `models/aero/fmondsp.dat` (MSC 데모 덱) |
| `plate_0012` | CQUAD4 84 (PSHELL), RBE2, CELAS2 | 스프링 지지 평판 | MSC Nastran, SOL SEFLUTTR | pyNastran `models/aero/2_mode_flutter` |
| `pazy_flex` | CQUAD4 6794 + CTRIA3 168 (표피, 리브), CBEAM 987 (PBEAM 24종), RBE2 135, CONM2 | 뿌리 고정 | MSC Nastran 2021.1, SOL 103, VECTOR = ALL | Riso, Nastran-Examples `01_Modal/01_FlexibleRod` (라이선스 파일 없음) |
| `pazy_rigid` | 위와 같고 팁 막대를 RBE2로 강체화 | 뿌리 고정 | 같음 | 같은 저장소 `02_RigidRod` |
| `pt145` (2026-12-23 추가) | CBAR 10개 (후퇴 축, CORD2R), 비틀림 CMASS2 10개, PARAM COUPMASS 1 | 뿌리 고정 (SPC1 345, GRID PS 126) | MSC Nastran (5/1/20), SOL 145의 실고유치 표 | pyNastran `models/aero/pt145` (BSD-3, `validation/research/benchmark_search_2026-12-14/A2/pyNastran_pt145/SOURCE.md`) |

출처 파일과 SHA-256은 `validation/research/benchmark_search_2026-12-14/D6/SOURCE.md`와 `.../A4/Pazy_wing/SOURCE.md`에 있다. 라이선스: CoFE는 MIT (Copyright 2013-2022 Anthony Ricciardi, `SOURCE.md`가 옮긴 문구; 이 폴더에는 라이선스 파일 사본이 없다), pyNastran은 BSD-3 (`input/sources/LICENSE_pyNastran_BSD3.md`). **Pazy 덱(Riso 저장소)에는 라이선스 파일이 없다.** README가 덱을 쓸 때 Avin 외 (AIAA J. 2022)와 Riso, Cesnik (J. Aircr. 2023)을 인용해 달라고 부탁한다. 그래서 이 덱은 이 저장소 안의 검증용으로만 두고 밖에 내보내지 않는다. `fmondsp.dat`는 MSC 데모 덱이라 재배포 조건이 적혀 있지 않다 (`input/fmondsp_glider/SOURCE.md`).

## 기준 값과 비교 방법

- 진동수: 각 .f06의 REAL EIGENVALUES 표 (CYCLES 열, Hz). 값은 파일에서 프로그램이 읽는다 (`input/compare_modal.py`). 쪽 번호는 결과 표에 같이 적힌다.
- 질량: GRID POINT WEIGHT GENERATOR의 총질량 (PARAM,GRDPNT가 있는 덱만).
- 모드 형상 (MAC): .f06이 고유벡터를 찍은 덱만 (CoFE 2개, pyNastran beam_modes, fmondsp, Pazy 2개). `bah_plane`과 `plate_0012`의 f06은 고유치 표만 있어서 진동수만 비교한다. 고유벡터는 `input/make_test_modes_from_f06.py`가 FLAAP의 `modes.txt` 형식으로 옮긴다 (값은 그대로, 변환 없음). 그 파일을 FLAAP의 `model modal`, `mode correlation` (`test_modes_file`)에 넣어 돌린 결과가 `output/*_corr/gvt.txt`이다 (대응 쌍과 MAC).
- 이 폴더의 비교표 (`output/comparison_modal.txt`)는 `compare_modal.py`가 만든다. 모드 대응은 MAC이 가장 큰 쪽으로 하고, 진동수가 같은 겹친 쌍 (보의 두 굽힘 방향)은 두 FLAAP 모드가 이루는 평면에 대한 MAC (subspace MAC)로 비교한다. 보의 축 위에만 절점이 있는 모델의 비틀림 모드는 변위가 0이라서 회전 성분으로 MAC을 잰다 (표의 `mac_basis`).
- FLAAP의 correlation route (`output/*_corr/gvt.txt`)도 2026-12-22 코드부터 같은 일을 한다: 시험 파일에 회전 성분이 있으면 회전도 MAC에 넣고 (`mac_dofs measured`, 기본값), 진동수가 같은 모드 무리는 부분 공간으로 짝짓는다 (`degenerate_tol 0.0001`, 기본값). 설정 파일은 바꾸지 않았다. 다시 돌린 결과 (2026-12-23): `cofe_beam` 10쌍 (이전 9쌍, 1507 Hz 비틀림 모드가 이제 짝을 찾음), `pyn_beam_modes` 10쌍 (이전 3쌍, 겹친 쌍 4개가 `subspace 1+2` 등으로 짝지어짐), `fmondsp_glider` 12쌍 (최소 MAC 0.9982, 회전 포함), `pazy_flex` 10쌍 (최소 MAC 0.947), `pazy_rigid` 7쌍 (8, 9, 10번은 `min_mac 0.9` 아래라 짝 없음). 모두 MAC 1.0000이거나 `compare_modal.py`의 짝과 같고, 진동수 차이도 같다. `fmondsp_glider`의 최소 MAC이 비교표 (0.9994)와 조금 다른 것은 route가 회전 성분도 넣기 때문이다.
- 단위: 결과 표의 `diff_percent` = 100 (FLAAP − Nastran) / Nastran. FLAAP 쪽 진동수는 results.txt의 6자리 숫자라서 0.0003 % 아래는 반올림이다.

## 결과 (이 날짜의 코드)

| 덱 | 비교한 모드 | 최대 진동수 차이 | MAC | 총질량 |
|---|---|---|---|---|
| `cofe_bar` | 10 | 0.0002 % (반올림) | 1.0000 (10개 모두) | 402809.1 = GPWG (0.00000 %) |
| `cofe_beam` | 10 (8번 = 1507.33 Hz 비틀림) | 0.0002 % | 1.0000 (비틀림은 회전 성분) | 같음 |
| `pyn_beam_modes` | 10 | 0.0001 % | 1.0000 (겹친 쌍은 subspace) | 0.02610514 = GPWG (−0.00002 %) |
| `bah_plane` | 6 탄성 모드 (2.454 ~ 22.16 Hz) | 0.0002 % | f06에 고유벡터 없음 | f06에 GPWG 없음 (FLAAP 18947.36) |
| `fmondsp_glider` | 12 탄성 모드 (5.39 ~ 56.83 Hz) | −1.05 % (2번, 6.216 대 6.283 Hz) | 0.9994 ~ 1.0000 (고유벡터 6점) | 330.4376 대 330.4377 (−0.00003 %) |
| `plate_0012` | 2 | 0.0000 % (2.66709, 10.6282 Hz) | f06에 고유벡터 없음 | f06에 GPWG 없음 (FLAAP 280.0) |
| `pazy_flex` | 10 (4.19 ~ 184 Hz) | +2.2 % (6번), +2.1 % (7번), −2.0 % (10번); 1 ~ 5번은 0.6 % 안 | 0.947 ~ 1.000 (6, 7번이 0.978, 0.947; 1 ~ 5번 0.9997 이상) | 0.3565955 = GPWG (+0.00001 %) |
| `pazy_rigid` | 10 | **+5.2 % (6번), +7.9 % (9번), 8번 (215.7 Hz)은 짝이 없음**; 1 ~ 5, 7번은 1.0 % 안 | 1 ~ 7번 0.99 이상; 8번 최대 0.29, 9번 0.70, 10번 0.42 | 0.3565955 = GPWG (+0.00001 %) |
| `pt145` | 6 (39.96 ~ 1153 Hz) | 6개 모두 0.0005 % 안 (비교표, 6자리 결과 파일 기준의 반올림 수준; f06은 7자리). 이전 비틀림 2, 5, 6번 −0.026, −0.025, −0.024 %는 해결됨 | f06에 고유벡터 없음 | f06에 GPWG 없음 |

그림: `output/comparison_modal.png` (모드마다 점 하나: 왼쪽 진동수 차이, 오른쪽 1 − MAC).

해석:
- 요소 종류별 (CBAR, CBEAM, ROD, 강체 RBE2 / RBAR, CONM2 오프셋과 관성, CQUAD4 평판) 작은 모델은 f06과 6자리까지 같다. CBAR 덱에 비틀림 모드가 없고 CBEAM 덱에는 1507.33 Hz 비틀림 모드가 있는 차이 (Nastran lumped 질량 규칙: CBAR는 축 회전 관성 0, CBEAM은 ρ(I1+I2) 사용)도 맞는다.
- `fmondsp_glider`는 **Nastran 모델과 같지 않다.** 덱의 DMIG 2개와 EPOINT 1개 (돌풍 응답용 보조 장치)는 FLAAP이 모델링하지 않아서 `unsupported_cards ignore`로 무시했다. 이 카드들이 구조 강성 · 질량에 영향을 주는지는 확인하지 않았다. 12개 모드가 모두 −1.05 ~ +0.36 % 안이고 MAC이 0.999 이상이다. Nastran 쪽은 6점 (SET 100)의 고유벡터만 찍혀 있어서 MAC도 그 6점 기준이다. SUPORT는 무시하고 전체 모델을 풀며 (Nastran은 SUPORT로 강체 모드를 분리한다), 강체 6개는 비교에서 뺐다.
- Pazy 덱 (셸 + 보 + 강체): 유연 팁 막대 덱은 1 ~ 5번 모드가 0.6 % 안, 6 ~ 10번이 2.2 % 안이다. 강체 팁 막대 덱은 아래 "5 % 넘는 차이"를 본다.
- `pt145` (CBAR, `PARAM COUPMASS 1` = consistent 질량): 6개 모드가 모두 f06과 7자리까지 같다 (2026-12-23 다시 계산, `modes.txt`: 39.96147, 236.41368, 250.44231, 701.40105, 703.41976, 1153.10531 Hz 대 f06 13쪽 39.96147, 236.4137, 250.4423, 701.4011, 703.4198, 1153.105 Hz; 차이 0.00003 % 안). 이전에는 비틀림 모드 (일반화 질량 1.4E-5, CMASS2만 움직이는 모드) 2, 5, 6번이 −0.026, −0.025, −0.024 % 낮았다 (2번 236.352 Hz, 6번 1152.83 Hz). 해결됨. 원인 (확인됨, 계산으로): FLAAP의 consistent 보 질량이 CBAR에도 비틀림 관성 ρ (I1 + I2)를 넣었고 MSC Nastran은 넣지 않는다. 그 값은 마디당 ρ I1 L = 2.61E-4 x 9.83E-6 x 0.572 = 1.47E-9로 CMASS2 2.8E-6의 0.052 %이고, 2번 모드의 (f_Nastran / f_FLAAP)² − 1도 0.052 %였다. `flaap/io/nastran_fe.py`가 CBAR에서 이 항을 빼도록 고쳐졌고 (`beam_matrices`, 1605 ~ 1612행 설명), 고친 코드로 `input/config_pt145.txt`를 다시 돌려 위 값을 얻었다.

## 이전 기록과 달라진 숫자

- 2026-12-23 (뒤): `pt145`의 비틀림 모드 2, 5, 6번이 f06 대비 −0.026, −0.025, −0.024 %에서 0.00003 % 안으로 바뀌었다 (위 `pt145` 해석). 다른 덱의 진동수는 같은 숫자 (`compare_modal.py` 다시 돌림).

- `validation/research/run_2026-12-14/bench_d6/d6_compare.txt`에는 pyNastran `beam_modes` 덱이 +1.4 % (1, 2번) ~ +29 % (10번) 어긋난 것으로 적혀 있었다 (당시 기록의 가설: ROD 단면의 전단 보정 K1 = K2 = 0.9를 쓰지 않아서). 지금 코드는 0.0001 % 안이다. 그 폴더의 스크립트를 다시 돌려서 같은 이름의 결과 파일 (`d6_compare.txt`)이 새 값으로 덮어써졌다. 이전 값은 위 설명과 `SOURCE.md`에만 남아 있다.
- `bench_a4/FINDINGS.md`는 같은 Pazy 유연 팁 막대 덱의 모드를 4.218 / 28.64 / 40.65 / 82.94 / 104.8 Hz (6 ~ 8번이 +2.7 ~ +3.4 %)로 적었다. 지금은 4.195 / 28.49 / 40.97 / 82.50 / 104.59 Hz이고 6번과 7번이 +2.2 %, 8번이 −0.1 %이다 (같은 f06 값 4.192 / 28.465 / 40.742 / 82.385 / 104.783 Hz).

- 2026-12-23: 진동수와 비교표의 MAC은 바뀌지 않았다 (`compare_modal.py` 재실행, 같은 숫자). 바뀐 것은 correlation route의 짝 수 (`cofe_beam` 9 -> 10, `pyn_beam_modes` 3 -> 10)와 `pt145` 덱이 새로 읽힌 것이다 (이전: `CBAR 1: OFFT 1 not understood`).

## 5 % 넘는 차이와 이유

`pazy_rigid` (강체 팁 막대 덱)의 국소 모드 (뒷전 근처 얇은 패널이 위아래로 움직이는 모드, y = 0.1 ~ 0.4 m, 150 ~ 300 Hz):

| 모드 | 차이 | 이유 | 확인 정도 |
|---|---|---|---|
| 6번 (Nastran 152.59, FLAAP 160.55 Hz) | +5.2 % (MAC 0.99) | 모름. 같은 종류의 국소 모드가 유연 팁 막대 덱에서는 2.2 % 안이다 | 모름 |
| 8번 (Nastran 215.71 Hz) | FLAAP 16개 모드 안에 짝이 없음 (가장 큰 MAC 0.29, FLAAP 6번) | 모름. 같은 영역의 국소 모드가 몰려 있고 (MAC이 서로 섞임) FLAAP은 이 모드를 따로 내지 않는다 | 모름 |
| 9, 10번 (Nastran 275.44, 277.98 Hz) | FLAAP 8, 9번 (277.76, 297.27 Hz)과 MAC 0.70, 0.52로 섞임. 짝 지으면 +7.9 %, −0.1 % | 위와 같은 국소 모드 무리의 섞임 | 모름 |

- `output/pazy_rigid_mac16.txt`: Nastran 모드 1 ~ 10과 FLAAP 모드 1 ~ 16 사이의 MAC 전체. 1 ~ 7번은 대각 0.99 이상으로 한 쌍씩 맞고, 8번은 어느 FLAAP 모드와도 0.29 아래이다.
- 두 덱 (유연 / 강체)의 차이는 팁 막대 구간의 RBE2 (`tip_rbe2.bdf`) 뿐이다. 이 RBE2가 팁 근처 리브 절점을 묶는 방식이 FLAAP과 Nastran에서 다를 가능성이 있으나 시험하지 않았다. 원인은 모른다.
- 전역 모드 (굽힘 1 ~ 3, 비틀림 1, 시위 방향)는 두 덱 모두 1.0 % 안이다.

## 하지 못한 것

- (해결됨, 2026-12-23) `pt145.bdf`는 CBAR 9번째 칸의 옛 표시 `1` 때문에 읽히지 않았으나 2026-12-22 코드부터 읽힌다. 위 결과 표에 넣었다.
- Hollowell 판 덱 (MAT8의 빈 G1Z / G2Z가 이제 읽힘)은 이 폴더의 덱이 아니다 (`validation/110_*`). 이 폴더에서는 다시 돌리지 않았다.
- 셸의 모드 형상 MAC은 Pazy 덱에서만 있다 (`plate_0012`의 f06에는 고유벡터가 없다).
- 큰 덱 (6991 절점)의 한 번 계산이 약 1분이다 (1 스레드).
- `mAEWing2` 덱 (`validation/11_*`)은 구조 FE 비교에 쓰지 않았다. SOL 103 f06이 SOL 145 덱의 모델과 같지 않을 수 있다는 기록이 있다 (`11/README.md`: 모드 하나 차이).

## 실행

```
set OMP_NUM_THREADS=1
python -X utf8 FLAAP_main.py --config validation/01_modal_fe_vs_nastran/input/config_<이름>.txt
python -X utf8 validation/01_modal_fe_vs_nastran/input/compare_modal.py      # output/comparison_modal.txt, .png
```

`<이름>`: cofe_bar, cofe_beam, pyn_beam_modes, plate_0012, bah_plane, fmondsp_glider, pazy_flex, pazy_rigid, pt145 (각각 1초 안 ~ 1분; pt145는 `units in_lbf_s`), 그리고 MAC용 `*_corr`와 진단용 `pazy_rigid_16`. Studio: Job에서 Modal, Modal analysis, Structure에서 Import file (Nastran) Model file에 덱을 올리고 Units를 m, kg, s (SI)로 고른다. 자유-자유 덱은 Keep rigid-body modes Yes, `fmondsp.dat`는 Unsupported bulk cards를 ignore로 둔다.

## 덱

`01_modal_fe_vs_nastran.pptx`는 Studio 화면 (fmondsp 글라이더)과 8개 덱의 비교 결과를 보여준다. 화면 사진은 `output/gui_steps/`.
