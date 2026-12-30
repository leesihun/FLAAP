# ZAERO 기능과 FLAAP의 대응

공개된 ZAERO 자료(이론·개발 보고서, 응용 매뉴얼 1권, 사용자 매뉴얼의 공개된 부분)에 나오는 모듈을 FLAAP의 경로(`model` / `mode`)와 맞춘 표이다. 사용자 매뉴얼 전체를 본 것은 아니므로 빠진 기능이 있을 수 있다. 번호(#)는 `validation/` 폴더의 사례 번호이고, 결과와 차이는 [validation/REPORT.md](../validation/REPORT.md)에 있다. ZAERO를 직접 실행해 비교한 것은 아니며, 이름이 "ZAERO와 비교"인 사례는 공개되었거나 보관된 ZAERO 출력을 쓴다.

상태의 뜻:

- **있음**: 같은 목적의 해석을 할 수 있고 외부 기준과 비교했다.
- **있음, 외부 기준 부족**: 해석은 되지만 비교할 시험이나 다른 코드 결과가 없거나 결론을 내기에 모자란다.
- **일부**: ZAERO보다 적용 범위가 좁다.
- **없음**: 만들지 않았다.

## 비정상 공력

| ZAERO | FLAAP | 상태 | 비교와 한계 |
|---|---|---|---|
| ZONA6 (아음속, 날개 + 동체) | `aero_method dlm`, `zona6` | 있음 | 날개 #10, #110, #114, #118; 날개 + 동체 #17. 동체에는 소스만 있다. 뭉툭한 밑면 뒤의 후류는 `body_wake tube`로 넣는다(예제 `configs/trim/ex12`; 가는 물체 이론과 맞춘 일관성 시험만 있고 외부 기준은 없다). 흡입구 유량과 밑면 압력은 `body_flowN`(예제 `configs/trim/ex22`)으로 준다. 흡입구는 덕트 안 공기의 운동량이 만드는 힘만 넣고, 흘러넘침이 바깥 흐름을 바꾸는 것과 배기 제트는 없다. 밑면 압력은 비행 경로 방향 힘 평형을 푸는 트림의 항력에만 들어간다. 둘 다 손계산과 맞춘 일관성 시험만 있다 |
| ZONA7 (초음속, 날개 + 동체) | `aero_method zona7` | 있음 | 날개 #13, #115; 날개 + 정지 동체 #17 모형 (마하 1.05 ~ 1.2, ZAERO와 비교). 원형이 아닌 단면(타원, 점으로 준 임의 단면 `body_sectionsN`)은 단면의 겉보기 질량으로 넣는다(예제 `configs/flutter/ex45`의 타원 탱크). 타원뿔 단독의 양력 기울기를 풍동 시험(NACA TN 4045 그림 14, 축비 1 ~ 6, 긴 축이 옆으로)과 비교하면 마하 1.97에서 0 ~ −11 %, 마하 2.94에서 −10 ~ −14 %이다. 원뿔도 0 %와 −10 %이므로 대부분은 선형 이론의 오차다. 긴 축을 흐름면에 세우면 마하 1.97에서 +3 ~ −5 %, 마하 2.94에서 −12 ~ −31 %이다. 움직이는 동체의 비정상 공력은 외부 기준이 없다. 밑면 압력 예측, 흡입구 유량 경계조건, 초음속 동체 표면 패널법은 없다 |
| ZSAP (마하 1) | `aero_method sonic` | 있음, 외부 기준 부족 | 정확히 마하 1인 기준이 없어 해석해와 마하 1.001 결과로만 확인했다 |
| ZONA7U (고초음속, 두께) | `aero_method piston`; `zona7`에 `thickness_section` | 일부, 외부 기준 부족 | 두께는 날개에만 넣는다. 고초음속 동체의 비정상 공력은 없다. 공력 가열은 정상 유동에서 따로 계산한다(`model aero`, `mode heating`, 예제 `configs/aero/ex11`). ZAERO 파일의 PAFOIL7 두께는 `thickness_section deck`(천음속은 `tsd_sections deck`)로 쓴다(예제 `configs/flutter/ex52`). 피스톤 이론은 패널 플러터 #113과 후퇴 평판 #115에서 비교했다. 고초음속 날개 시험과는 비교하지 않았다 |
| ZTAIC / ZTAW (정상 압력으로 AIC 보정) | `aic_correction` | 일부, 외부 기준 부족 | 압력이나 단면 하중에 맞추는 AIC 보정이다. 정상 압력에서 비정상 천음속 공력을 다시 만드는 ZTAIC의 등가 스트립 방법은 만들지 않았고, 그 자리는 `model tsd`가 맡는다. #61에서 시험 압력으로 보정해 썼지만, 보정 방법 자체를 따로 비교한 사례는 없다. 동체(`bodyN`)가 있으면 목표 파일만 받고, 날개 패널만 보정한다 |
| ZTRAN (천음속, 충격파) | `model tsd` | 있음, 외부 기준 부족 | 날개 하나는 #12, #19, #47, #83에서 비교했다. CFD로 구한 정상 유동을 배경으로 쓸 수 있고(`tsd_mean_file`, 텍스트 또는 PLOT3D 격자와 해 파일, 축과 단위 변환 가능, 예제 `configs/tsd/ex12`), 여러 날개와 동체는 `tsd_increment`와 `tsd_interaction`으로 잇는다(예제 `configs/flutter/ex47`). 보정하는 면은 상반각이 있는 날개, 수직 꼬리날개, 왼쪽 날개, 전기체 모델도 된다(예제 `configs/flutter/ex48`, T형 꼬리날개). 정상 유동에 받음각(`tsd_alpha`)과 옆미끄럼각(`tsd_beta`)을 줄 수 있다. 이 기능들은 자체 일관성만 확인했다. 붙은 흐름과 작은 운동만 다룬다 |

## 해석

| ZAERO | FLAAP | 상태 | 비교와 한계 |
|---|---|---|---|
| FLUTTER (K, g, PK) | `flutter` / `k`, `g`, `pk`, `p`, `all` | 있음 | #10 ~ #18, #110 ~ #119 |
| FLUTTER 민감도, 불확실성 | `flutter`의 `sensitivity`, `flutter` / `uq`, `margin` API | 있음, 외부 기준 부족 | 자체 일관성만 확인 |
| FLTPRAM (변수를 바꿔 가며 플러터) | 모든 경로의 `study_key`, `study_values` | 있음 | 같은 해석을 반복 실행한다. 한쪽에만 달린 장착물은 `asym_massN` 으로 반쪽 모델에서 바로 푼다(대칭·반대칭 모드를 함께 쓴다). 덱에 CONM2 를 넣은 전체 스팬 모델과 비교하는 내부 점검만 있고 외부 기준은 없다 |
| ASE (개루프, 폐루프, 여유) | `ase` / `flutter_suppression`, `margins`, `mimo_margins`, `flutter_freq`, `statespace`, `response` | 있음 | #60 ~ #63. 폐루프 플러터 경계의 실험값은 없다. 제어 이득은 속도, 동압, 공기 밀도에 따라 바꿀 수 있다(`scheduleN`). 여유는 유리함수 근사(상태공간)로도, 근사 없이 표로 만든 공력으로도 구한다 (`margins_method direct`). 조종면 대신 힘(제트, 가진기, 압전 패치의 모멘트 쌍)도 제어 입력으로 쓴다(`effectorN`, ZAERO의 JETFRC; 예제 `configs/ase/ex15`). 정적 해, 감쇠기, 외력 응답과 맞는지 보는 내부 점검만 했고 외부 기준은 없다. 압전 재료의 전압과 힘 사이 관계는 계산하지 않으므로 전압당 모멘트를 넣어야 한다 |
| TRIM (정적 공탄성, 트림) | `trim` / `static`, `derivatives`, `divergence`, `control`, `loads`, `survey` | 있음 | #40 ~ #46, #50 ~ #52. 식보다 변수가 많은 트림(TRIMOBJ, TRIMFNC, TRIMCON)은 `trim_objective`, `trim_load_weights`, `trim_constraints`, `control_limits`로 항력과 요소 응력을 줄이며 푼다. ZAERO 9.2 Applications Manual 4장 Case 3과 비교: 받음각 13.93° / 14.17°, 카나드 19.37° / 17.03°, 플랩 15° / 15° (한계), 목적함수 1.391 / 1.355 (예제 `configs/trim/ex22/config_fsw_min_drag.txt`). 풍동시험 등에서 얻은 안정미계수(TRIMVAR의 DCY ~ DCN)는 `aero_derivativeN`으로 넣어 계산값을 대신한다 (예제 `configs/trim/ex23`; 외부 결과와 비교한 것은 아니다). 비행 경로 방향 힘 평형(추력, 항력, NX)은 `rigid_body_axes`에 `surge`를 넣고 `nx`, `trim_drag`, `drag=`, `applied_forceN`(추력)으로 푼다 (예제 `configs/trim/ex22/config_fsw_thrust_level.txt`, `config_fsw_thrust_nx.txt`; 손계산으로만 확인) |
| ATMOS (사용자 대기표) | `atmosphere_file` (고도를 쓰는 모든 route) | 있음, 외부 기준 부족 | 고도, 음속, 밀도, 온도 표 또는 ATMOS 카드가 하나 있는 ZAERO 덱을 읽는다. 표 밖으로 외삽하지 않는다. 표준대기를 표로 넣으면 표준대기 결과가 나오는 것만 확인 (예제 `configs/flutter/ex19/config_goland_cold_day.txt`) |
| MLOADS (기동 하중) | `maneuver`; 제어기 포함은 `ase` / `response` | 있음 | #30, #31 (다른 코드). 조종면 여러 개에 각각 시간에 따른 명령을 준다(`commandN`). 옆 방향 기동은 뱅크각, 요각, 옆미끄럼각, 각속도와 옆하중배수를 함께 낸다(예제 `configs/maneuver/ex8`). 명령 여러 개를 준 결과는 `transient`와의 일관성만 확인했고 외부 기준은 없다. 카나드를 위아래로 움직인 기동은 ZAERO 응용 매뉴얼 6장의 인쇄된 날개 뿌리 굽힘모멘트와 비교했다(예제 `configs/maneuver/ex9`: 1 g를 더한 최대값이 ZAERO의 두 해법보다 +0.1 %, +2.0 %). 시간 영역(유리함수 근사)이 기본이고, 조종면을 주는 두 방식(abrupt, command)은 `maneuver_method direct`로 유리함수 근사 없이 주파수 영역에서도 푼다(예제 `configs/maneuver/ex3`, ZAERO와의 비교는 ex9: 최대값 -0.4 %, +1.5 %). 하중은 트림 상태에서의 증분이고, `initial_trim`에 그 트림 설정 파일을 주면 총하중(트림 + 증분)도 쓴다 (기동은 ex9에서 비교했고, 돌풍과 과도 응답은 외부 기준이 없다) |
| ELOADS (장착물 분리) | `transient` / `eject`, `force`; 제어기 포함은 `ase` / `force` | 있음 | 장착물 두 개를 차례로 떨어뜨린 자유 비행기의 응답을 ZAERO 응용 매뉴얼 7장과 비교했다(예제 `configs/transient/ex9`: 날개 뿌리 굽힘모멘트 최대값 -0.8 ~ -0.2 %, 수직 가속도 -3 %, 봉 요소 응력 -1 %와 +0.2 %, 높이 변화 -6 %). 분리 중에 조종 명령(`commandN`)을 함께 줄 수 있다(예제 `configs/transient/ex8`). 외력 응답은 #32 (제한적). 제어기를 켠 응답은 외부 기준이 없다(매뉴얼에 제어기 행렬이 인쇄되어 있지 않다) |
| GLOADS (돌풍 하중) | `gust` / `discrete`, `continuous`, `matched_filter`; 제어기 포함은 `ase` / `gla`, `turbulence`, `matched_filter` | 있음 | #20 ~ #25. 제어기를 켠 최악 돌풍은 외부 기준이 없다 |
| NLFLTR (비선형 플러터, 유격, 비선형 공탄성 제어 응답) | `freeplay` / `describing_function`, `time`, `bifurcation`; `nonlinearN` 행은 `gust` / `discrete`, `transient` / `force`, `eject`, `ase` / `gla`, `response`, `force`, `matched_filter`에도 쓴다 | 일부, 외부 기준 부족 | 유격, 건마찰, 구간별 직선 강성, 댐퍼(속도에 비례하는 힘 `c`, 속도 제곱에 비례하는 유압식 힘 `c2`)를 힌지, 절점, CELAS에 둔다(댐퍼 예제 `configs/freeplay/ex12`). 돌풍, 외력, 분리, 폐루프 응답(작동기 변위·속도 한계 포함)을 시간으로 적분하고 선형 결과를 함께 준다(예제 `configs/gust/ex8`, `configs/transient/ex7`, `configs/ase/ex14`). 이 응답은 외부 기준이 없다. 댐퍼도 외부 기준이 없고, 별도 적분 및 조화 균형법과 맞는 것만 확인했다. 가속도에 따라 바뀌는 항이나 사용자가 식으로 쓰는 비선형 항은 없다. 플러터 비교: 2차원 #70, #73. 3차원 #71, #72는 기준 자료에 입력이 빠져 결론을 낼 수 없다. 천음속 TSD 공력(정상 충격파 주위의 작은 운동)과 유격을 함께 풀 수 있다 (예제 `configs/freeplay/ex11`). 이 조합은 외부 기준이 없고, 시간 적분과 기술함수법이 서로 맞는 것만 확인했다 |
| 로터 휘돌이 플러터 (whirl flutter) | `whirl` / `forward`, `upward`, `airframe` | 있음 | #80, #81, #82, #84 |

## 모델과 자료 교환

| ZAERO | FLAAP | 상태 |
|---|---|---|
| ZAERO 입력덱 | `aero_deck`이 AEROZ, CAERO7, BODY7, SPLINE0 ~ 3, ATTACH, AESURFZ, AESLINK, PAFOIL7(날개 두께), TRIM, TRIMLNK를 바로 읽는다 (예제 `configs/flutter/ex46`). `aero_deck_ase`(model ase)는 ASE 카드와 그 FLUTTER 카드의 비행점, ASECONT 제어계(SURFSET·AESURFZ의 ACTU 작동기, SENSET·ASESNSR 센서, TFSET의 SISOTF·CJUNCT, CNCTSET·CONCT 연결, GAINSET·ASEGAIN 이득과 밀도에 대한 TABLED1 일정)를 `actuatorN`, `sensorN`(`node=` 격자), `elementN`, `scheduleN`으로 옮긴다. `aero_deck_gloads`(model gust, mode continuous)는 GLOADS 카드의 비행점 하나와 CGUST DRY(Dryden 스펙트럼: 척도 길이, RMS 돌풍 속도)를 옮긴다. 같은 경우를 키로 쓴 실행과 같은 결과를 내는지만 확인했다 (`tests/test_zaero_deck_ase.py`) | 일부. 결과가 달라지는 보정 카드(CPFACT, WT로 시작하는 카드, PAFOIL8)가 있으면 멈추고 대신 쓸 키를 알린다. ACOORD의 DELTA와 ZTAIC 자료는 쓰지 않는다(DELTA의 부호를 적은 공개 자료를 찾지 못했다. 정적 트림에서는 멈추고, 같은 붙임각을 PAFOIL7의 곧은 캠버선으로 넣는 방법을 알린다). TRIM은 받음각·옆미끄럼각·조종면 각도(도), 무차원 각속도 PRATE·QRATE·RRATE, 하중배수, 각가속도, THKCAM(캠버 배율)의 값을 옮긴다. TRIMVAR의 DCY, DCL, DCR, DCM, DCN은 `aero_derivativeN`으로 옮긴다. DCD는 `rigid_body_axes`에 `surge`가 있을 때 `aero_derivativeN`의 `drag=`로, NX는 `nx`로 옮긴다 (`surge`가 없으면 쓰지 않고 로그에 알린다). 사용자가 만든 변수(추력 등)의 하중은 `applied_forceN`으로 넣으라고 알린다. TRIMLNK는 `trim_links`(다른 트림 변수를 따라 움직이는 조종면)로 옮긴다. 각속도를 따르는 연결과 각속도의 한계(TRIMVAR LOWER, UPPER)는 매뉴얼 표 4.3의 단위(p b/2V, q c/2V, 조종면은 도)에서 도/초로 바꾼다. 받음각을 따르는 플랩의 1 g 수평비행(`configs/trim/ex22/config_fsw_flap_linked.txt`)은 매뉴얼 표 4.7의 받음각 13.8°, 카나드 17.78°에 대해 13.53°, 20.17°이다. 카나드 각은 큰 피칭모멘트 두 개의 작은 차이여서, 두 코드의 플랩 효과 차이(약 9 %)가 크게 나타난다. 부호와 단위는 ZAERO 9.2 Applications Manual 4장의 예제(전진익기 비대칭 트림)로 맞췄다. 그 예제에서 각가속도는 0뿐이라 부호는 같은 축의 각속도를 따랐고 로그에 알린다. 반쪽 모델에서는 그 대칭성에 속하는 변수만 풀고 나머지는 로그와 `trim_card_not_solved`에 적는다. 카드 형식은 공개된 pyNastran 판독기를 따랐다. ASE·GLOADS 카드의 형식과 뜻은 pyNastran의 ZAERO 카드 코드와 같은 저장소에 공개된 ZAERO 예제 입력·출력(gafa, gbj_cgust, cgust_sof, m144clos)에서만 가져왔다(출처는 `flaap/io/deck_ase.py` 머리말). 그 자료가 뜻을 밝히지 않은 ASESNS1, MIMOSS, VEL·Q·H에 대한 ASEGAIN 표, 한 입력에 들어가는 여러 연결, EXTINP·EXTOUT, DGUST, CGUST VK2, 제어계가 있는 GLOADS는 멈추고 대신 쓸 키를 알린다. MINSTAT, CMARGIN, MLDSTAT, RBRED는 로그에 알리고 FLAAP 키(`rfa`, `required_gm_db` 등)를 쓴다. MLOADS는 읽지 않는다(MLDSTAT·MLDTRIM 기체 상태 필드의 뜻이 공개 자료에 없다). ELOADS, EJTLOAD, NLFLTR도 읽지 않는다(공개된 판독기나 카드 설명이 없다) |
| 비대칭 비행 상태의 좌우 하중 (반쪽 모델의 대칭 + 반대칭 중첩) | `trim_other_half` (trim static): 다른 쪽 트림도 풀어 합과 차로 좌우 조종면 각도, 힌지모멘트, 단면 하중, 스팬 하중, 절점 하중, 요소 응력을 준다 (`trim_sides.txt`, `nodal_loads_sides.txt`, `element_stress_right.txt` / `_left.txt`, 예제 `configs/trim/ex22`) | 됨. 날개 보 응력은 전기체 Nastran 해(HA144E)와 비교했다 (`tests/test_trim_other_half.py`) |
| 구조 모드 읽기 (Nastran 등) | Nastran `.f06` / 입력덱, ANSYS, CalculiX, OpenRadioss, STL / STEP | 있음 |
| 스플라인 (IPS, TPS, 보, 강체 부착) | Nastran SPLINE1 ~ SPLINE7, 보, 표면, 강체 부착 | 있음. 힌지 선에서 떨어진 플랩은 스플라인을 따로 만든다 (`spline_parts`). 유한 평판 스플라인(`spline fps`, METH FPS의 NELEM / MELEM, SPLINE6의 FPS3 / FPS6)은 유한요소 평판을 풀어 구하고, FPS6은 절점 회전도 따른다. SPLINE7은 SPLINE2 보로 푼다. SPLINE6 / SPLINE7의 RBE3 평균 연결과 가상 표면은 넣지 않으며, 실행이 이를 알린다. 표면 스플라인의 완화 계수 DZ와 SPLINE4의 METH RIS도 읽는다(외부 비교 자료는 없음) |
| 유리함수 근사 (Roger, 최소 상태) | `rfa roger`, `minstate` | 있음 |
| 공력 행렬과 상태공간 내보내기 | `gaf_save` / `gaf_file`, `ase` / `statespace` (`.txt`, `.npz`) | 있음 |
| 하중을 구조 절점으로 | `nodal_loads` (Nastran `FORCE` / `MOMENT`, CalculiX `*CLOAD`) | 있음 | |
| 요소 응력 (ZAERO는 하중을 Nastran에 넘겨 구한다) | `element_stress` (trim, gust, maneuver, transient, `ase` / `force`): 유한요소 모델을 직접 풀어 요소마다 응답 전체에서 가장 큰 응력과 그 시각을 준다. 연속 난류는 U_σ × RMS. `initial_trim`이 있으면 정상 비행을 더한 전체 응력 | 있음 | 정적 응력은 MSC .f06와 비교했다. 시간 응답의 응력은 장착물 분리에서 ZAERO와 비교했고(예제 `configs/transient/ex9`, 봉 요소 하나, 1 % 이내), 돌풍, 난류, 판 요소는 내부 대조만 있다(40개 모드 해, 정적 해) |

## 만들지 않은 것

- 천음속 유동에서 여러 면과 동체를 한 격자로 함께 푸는 해석. FLAAP은 면마다 자기 평면에서 TSD를 풀고, 면 사이의 간섭은 선형 패널법으로 잇는다. 동체는 선형 공력으로만 다룬다.
- 보정하는 면들 사이의 정상 간섭: 받음각과 옆미끄럼이 만드는 정상 유동은 면마다 따로 푼다. 옆미끄럼을 받은 수직 꼬리날개가 수평 꼬리날개에 만드는 정상 하중과, 그 하중이 T형 꼬리날개 플러터에 주는 영향은 빠진다.
- 떨어진 흐름, 큰 충격파 운동의 시간 적분.
- SOL 200 방식의 최적화(Nastran 기능). 설계 반복에는 여유 계산 함수 `flaap.margin`, 매개변수 스터디, 시험 모드 맞춤(`modal` / `update`)을 쓸 수 있다.
- CAERO3 / CAERO4 / CAERO5 카드와 그 조종면은 읽는다: CAERO3은 `aero_method machbox` / `zona7` / `sonic` (PAERO3 NCTRL, LISTC1 / LISTC2), CAERO4는 `strip`, CAERO5는 `piston` (PAERO4 / PAERO5 CAOC, SPLINE3 COMP 6). 예제 `configs/flutter/ex50`, `ex43`, `ex51`, `ex49`. CAERO3 점의 SPLINE3 (COMP 3)과 옆변이 흐름과 어긋난 PAERO3 조종면도 읽는다 (외부 비교는 없고 일관성 시험만 있다). 동체(CAERO2)의 SPLINE3은 실행이 멈추고 알린다. CAERO3과 CAERO5 조종면은 외부 비교 자료가 없다(CAERO4는 MSC HA145D와 비교).
- QSET (구성 모드 합성): 카드가 있어도 전체 모델을 푼다. ASET / OMIT의 정적 축소는 `nastran_reduction guyan`으로 할 수 있고, 기본값은 전체 모델이다.
- KE 플러터 방법: 고유벡터 없이 K 방법을 빠르게 푸는 형태이고, 감쇠가 0인 점은 `k`와 같다. 따로 만들지 않았다.

ZAERO 자료에서 찾지 못했지만 FLAAP에 있는 것: 비선형 UVLM(`uvlm`), 제어기 설계(`ase` / `synthesis`; #64는 LQR, LQG와 H∞는 외부 기준이 없다. ZAERO는 플랜트를 내보내고 만든 제어기를 읽는다), 구조와 공력의 주파수 응답(`transient` / `frequency`, #33), 지상 진동 시험과의 비교·모델 보정(`modal` / `correlation`, `update`), 셸 요소 응력(`element_stress`), 브라우저 화면(Studio).

ZAERO 쪽 기능 이름의 출처: [이론·개발 보고서 1](https://apps.dtic.mil/sti/pdfs/ADA370435.pdf), [2](https://apps.dtic.mil/sti/tr/pdf/ADA370436.pdf). 그 밖에 ZAERO 안내 문서와 사용자 매뉴얼 9.2의 기능 이름을 참고했으며, 공식 공개본이 아니어서 링크는 달지 않는다.
