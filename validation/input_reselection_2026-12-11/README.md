# FLAAP 입력 파일 기반 검증 현황

2026-12-11 갱신. **실제 입력이 확보되고 읽히는 모델만 실행한다.** 실험 비교를 우선하고, 없으면 독립 수치해석과 비교한다. 입력이 없는 문헌 후보를 실행 사례로 세거나 다른 데모로 대체하지 않는다.

- [GUI 스크린샷·결과·PPT 갤러리](index.html)
- [새 입력 모델별 PPT](presentations/decks/) · [기존 입력 및 외부 비교가 있는 4개 PPT](accepted_existing/)
- [원본 파일 및 다운로드 출처·해시](download_manifest.json) · [입력 적합성 검사](input_probe.json)
- [Playwright 실행 기록](gui_manifest.json) · [수치 비교 원자료](modal_comparisons.json)

## 이전 목록 정정

이전 PPT 40개에는 입력 없는 후보 18개, 입력 불완전 1개, 외부 비교 기준 없는 데모 17개가 섞였다. 해당 묶음을 검증 사례 선정 결과에서 제외했다. [상세 재분류](existing_case_audit.json).

기존 계산에서 입력과 외부 수치 비교가 함께 있는 것은 AGARD 445.6 세 Mach 조건과 HA144A trim, **4개 비교 사례**다. 모두 통과했다는 뜻은 아니다. AGARD 입력에 측정 모드 주파수와 밀도 보정이 들어간 점, 초음속 조건에서 flutter 수치 차이가 남는 점을 기존 PPT에 명시했다. [재분류한 4개 PPT ZIP](accepted_existing/FLAAP_existing_4_input_backed_comparisons.zip).

## 새로 확보한 실제 입력

공개 저장소의 특정 커밋에서 166개 파일을 내려받아 Git blob SHA-1, 파일 크기, SHA-256을 기록했다. 원본 BDF/INCLUDE, JCL, F06/OP2/HDF5 기준 자료와 라이선스를 함께 보관한다. [공개 입력 ZIP](FLAAP_public_inputs_20261211.zip).

| 모델 | 실제 입력과 기준 자료 | 현재 확인 범위 |
|---|---|---|
| DC3 M3 | LoadsKernel SOL103 BDF, 모든 INCLUDE, flutter/gust/trim/maneuver JCL, Nastran HDF5 | GUI 모드 실행 및 KGG/MGG/GM 행렬 비교 |
| BAH wing-tail | pyNastran BDF·INCLUDE와 F06 | GUI 모드 실행, F06의 탄성 모드 6개 비교 |
| NACA0012 2-mode | pyNastran BDF·INCLUDE와 F06 | GUI 모드 실행, 탄성 모드 2개 비교 |
| BAH continuous gust | monpnt3 BDF·DAT 및 F06/OP2 | 파일 확보. 회전 공력 좌표계 처리가 막혀 하중 해석 보류 |
| HA145Z / PT145 | 공개 BDF와 F06 | 원본/공력 카드 일치, OFFT 지원 문제 검토 중. 실행 검증으로 미집계 |

원본: [DLR LoadsKernel](https://github.com/DLR-AE/LoadsKernel/tree/f7d90f147bce2492683b00fdadc3c007f15f09bd/doc/tutorials/DC3_model), [pyNastran](https://github.com/SteveDoyle2/pyNastran/tree/a8c5ea6971c71582a69c02099d9aec104844d0d8/models/aero).

## 이번 Playwright GUI 검증

창 제어를 중단했다. 격리된 headless Chromium에서 설정 적용 → Structure → Check config → Run → Results → Modes 3D를 실제 클릭했다. 새 입력 3개에서 각각 8장, 공통 라이브러리 1장을 저장했다. JS page error는 없었다. [실행 스크립트](run_input_gui.py), [탄성 모드 및 라이브러리 캡처](register_and_capture.py).

모드 전용 해석도 공력 패널/스플라인 생성을 요구하던 GUI 오류를 수정했다. 파일 기반 모드 해석은 자동 공력 형상 추정을 생략하고, 미리보기와 실제 실행의 공력 생성 조건을 일치시켰다. 실제 공개 입력 3개, 기존 Goland modal 및 flutter 미리보기 회귀 확인을 통과했다. [회귀 결과](modal_preview_regression.json).

검증은 수정 코드를 올린 8766 서버에서 실시했다. 기존 8765 서버에 실행 중인 job이 없음을 확인하고 같은 코드로 재시작했다. GUI의 Open case에서 `public_input`을 검색하면 새 입력 3개가 나온다. [등록된 설정](../../configs/modal/public_input/).

| 비교 | 결과 | 한계 |
|---|---|---|
| BAH F06 고유진동수 | 탄성 6개, 최대 절대 상대차 0.0000234314% | 강체 2개는 상대오차 계산 제외. 추가 FLAAP 모드 9·10은 이 F06 표에 기준값 없음 |
| NACA0012 F06 고유진동수 | 탄성 2개, 최대 절대 상대차 0.0000244858% | 모드 MAC 및 flutter 비교 미완료 |
| DC3 공개 HDF5 행렬 | MGG 1.087e-16, KGG 3.141e-16, GM 0 상대 Frobenius 차이 | GRID/성분 정렬 가정. GM 분할에 FLAAP 독립 자유도 사용, USET 별도 해독 미완료 |

DC3의 278개 원본 GRID 중 모드 화면에는 사용되는 267개 구조 노드가 표시된다. 구조를 축소한 별도 모델을 만든 것이 아니다. DC3 adapter는 `HDF5OUT` 출력 지시문 1개 제거 및 INCLUDE 경로 변환뿐이며 물성·질량·강성·구속을 바꾸지 않았다. [변환 이력](derived/DC3_M3_adapter.json), [행렬 비교 코드](probe_dc3_matrices.py).

이 세 자료는 **구조 입력/수치 확인 단계**다. 사용자가 요청한 22개 flutter·하중·ASE·whirl·LCO 검증을 완료했다고 집계하지 않는다.

## 다음 해석으로 진행하기 위한 조건

| 요청 범주 | 확보한 입력을 활용할 경로 | 아직 필요한 확인 |
|---|---|---|
| 단순 sub/trans/supersonic flutter | 기존 AGARD 세 Mach 입력과 비교 자료 | 허용 오차 및 TSD 수렴/주파수 차이 판단 |
| 복잡 subsonic flutter | DC3 전체 기체 공개 모델과 flutter JCL | 21개 탄성 모드, Mach 0.5, 감쇠 0.02, 원본 보간/공력 조건 일치 |
| discrete gust / trim / maneuver 복잡 모델 | DC3 실제 JCL 및 모델 | 제어면 연결, trim 상태, 하중 지점/좌표와 기준 결과 일치 |
| continuous gust | 공개 BAH monpnt3 입력·결과 | ACSID 회전 좌표 지원, 원본 PSD·주파수·RMS 정의 일치 |
| 단순 flutter 추가 수치 비교 | NACA0012 공개 2-mode deck | 원본 PKNL의 밀도·Mach·속도 쌍을 동일하게 재현 |
| 복잡 trans/supersonic, ASE, forward/VTOL whirl, freeplay LCO | 현재 입수 파일만으로 채우지 않음 | 해당 물리와 독립 기준 결과를 함께 가진 실제 모델 확보 |

Freeplay LCO는 프로그램 기능과 특정 실험의 검증을 구별해야 한다. 간극, 힌지 강성, 감쇠, 제어면 관성, 비선형 법칙과 공력 모델이 있는 실제 입력 없이는 다른 선형 wing deck으로 대체할 수 없다.

Control reversal과 divergence는 trim 자체의 해가 아니라 정적 공력탄성 문제다. 정적 평형의 유효 강성 및 제어효과도 계산을 공유해 현재 Trim 메뉴에 묶여 있다. 이 분류가 동일한 검증 문제라는 의미는 아니다. 기존 관련 코드 확인은 [control reversal 확인](../check_reversal.py)을 참고한다.

## 재현

`python validation/input_reselection_2026-12-11/run_input_gui.py`는 기본적으로 8765 서버에서 실제 GUI Run을 누른다. `FLAAP_GUI_URL`로 다른 시험 서버 주소를 지정할 수 있다. 입력 파일이 없거나 preflight 오류가 있으면 실행 전에 멈춘다. 새 실행은 고유 이름과 별도 스크린샷 폴더를 사용한다.

과거 40개 PPT는 기록 보존용이며 현재 선정 목록으로 사용하지 않는다. [이전 산출물](../ppt_2026-12-10/index.html).
