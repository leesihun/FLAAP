# FLAAP 외부 검증 우선순위

2026-12-06 기준. 우선순위의 **단계 순서**는 사용자가 지정한 ① 복잡 형상 선형 공력탄성, ② aeroservoelasticity(ASE), ③ 비선형 공력탄성이다. 각 단계 안에서는 공개 입력과 독립 기준 결과를 함께 쓸 수 있는 사례를 앞에 놓았다. 각 PPT의 그림은 원본 논문 그림 또는 공개 deck을 FLAAP 입력 리더로 열어 만든 구조·공력 가시화다. 별도 표시가 없으면 FLAAP solver 계산 결과가 아니다.

| 단계 | PPT | 검증 중심 |
|---|---|---|
| 1순위 | [복잡 형상 선형 공력탄성 PPT](FLAAP_priority1_linear_aeroelastic_2026-12-06.pptx) | 구조 모드, 정적/동적 공력 하중, 선형 flutter, Locked gust |
| 2순위 | [ASE PPT](FLAAP_priority2_ASE_2026-12-06.pptx) | 다중 조종면, actuator·제어기, flutter suppression, GLA·MLA |
| 3순위 | [비선형 공력탄성 PPT](FLAAP_priority3_nonlinear_2026-12-06.pptx) | 대변형, 힌지 전환, stall flutter, LCO |

## A3TB-WT, BWB, flaperon의 관계

[원 논문](https://www.mdpi.com/2226-4310/13/12/1101)은 A3TB-WT를 **blended-wing-body half-model**이라고 부른다. 풍동용 A3TB-WT는 A3TB 계열 비행익의 반쪽 형상이며, 반경간 1.5 m의 후퇴익 뒷전에 flaperon 4개가 있다. [원 논문 Figure 12](https://mdpi-res.com/aerospace/aerospace-13-01101/article_deploy/html/images/aerospace-13-01101-g012.png)는 중앙 body panel에서 wing panel로 이어지는 DLM 형상과 네 flaperon 구역을 보여 준다. [Technion의 완전 비행체 A3TB](https://aerospace.technion.ac.il/lab/aeroelasticity/research/the-active-aeroelastic-aircraft-testbed-a3tb/)에는 좌우 합계 8개 뒷전 조종면이 있다.

논문은 완전 비행체 설계 FEM을 풍동형에 수정·적용했다고 설명한다. 따라서 A3TB-WT를 완전 비행체와 동일한 FEM·경계조건으로 취급하지 않는다. 공개 SOL145 deck은 벽 대칭조건의 **선형 DLM/p-k flutter** 입력이다. 네 flaperon의 형상과 공개 step·sweep·impulse 풍동 기록은 이후 plant 동특성 확인에 유용하지만, 해당 flutter deck에 actuator·controller가 포함된 폐루프 ASE 결과는 아니다. [원 논문 §2·§5·§7](https://www.mdpi.com/2226-4310/13/12/1101), [A3TB 자료 안내](../validation/external_benchmarks/other/README.md).

## 1순위: 복잡 형상 선형 공력탄성

| 세부 순서 | 사례 | 구조·공력 모델 / 기준 결과 | 착수할 FLAAP 비교와 주의점 |
|---|---|---|---|
| 1-1 | **A3TB-WT** | BWB형 half-model, 4 flaperon, 약 1.4만 절점 FEM, 6개 CAERO1 DLM, SOL145 F06와 풍동 원본. 계산 flutter 40.3 m/s·8.0 Hz, 실험은 안정 영역 외삽 39.5–42.1 m/s. | [실제 연결 감사](../validation/external_benchmarks/presentation/flaap_open/a3tb/A3TB_CONNECTION_AUDIT.md): 각 flap에 구조 shell 1,476개·CBUSH 힌지 14개·SPLINE4/SET1 구조 GRID 12개·DLM box 32개. FLAAP flutter는 `aero_deck`을 무시하고 구조 입력은 `PBEAM N1(A)`에서 멈춘다. `SPLINE4` 연성 매핑도 미지원이다. wind-off GVT F06를 wind-on 구조 모드로 쓰지 말 것. [원문](https://www.mdpi.com/2226-4310/13/12/1101). |
| 1-2 | **FLEXOP SHARPy** | 전기체 등가 beam·UVLM 모델, 8 aileron+4 V-tail elevator, 공개 1g/5g 및 1-cos gust 계산 입력·결과. | 구조·공력 격자와 하중 분포를 계산 대 계산으로 검증. 공력 제어면은 beam에 매핑되지만 별도 조종면 구조·힌지 DOF는 없다. P-FLEX -1 비행기의 동일 FEM도 아니다. [안내](../validation/external_benchmarks/flexop/README.md). |
| 1-3 | **NASA CRM wingbox** | 복잡한 wingbox FEM과 V14/V15 SOL144·145/CAERO deck, 공개 flutter 그림. | 기하·모드·DLM·분기 추적 보조. FLAP_MASS는 CONM2/RBE3 질량 등가물이며 움직이는 조종면 힌지가 없다. 그림과 deck 조건을 재매칭해야 정량 비교할 수 있다. V12 refined 원본 ZIP 일부 CRC 결함. [안내](../validation/external_benchmarks/other/CRM_WINGBOX/README.md). |
| 1-4 | **FFWT E001/M001 Locked** | 같은 물리 날개 5종의 GVT와 SOL103/144 모델, 1-cos gust 321 실험 run. | CBUSH/PBUSH로 연결된 접이식 wingtip 하나의 모드·Locked root bending moment를 검증. 여러 뒷전 조종면 모델은 아니다. FLAAP 구조 기하는 열리지만 `PBEAM 8`의 CW/N1/N2 필드에서 FE 입력이 중단된다. [직접 입력 기록](../validation/external_benchmarks/presentation/flaap_open/native_probe/NATIVE_IMPORT_PROBE.md). |

보조 사례: **SUGAR TBW**는 복잡한 truss 구조와 두 active surface의 문헌 GVT·flutter 결과가 있으나 일치 원시 FEM·시계열을 확보하지 못했다. **NASA AePW-2 BSCW**는 단순한 pitch/plunge 지지 구조지만 직접 측정한 천음속 flutter·압력 FRF와 구조 BDF/F06·CFD 격자가 있어 공력 solver 교차검증에 좋다. **JAXA CRM TC3**는 복잡한 구조와 천음속 압력 자료가 있으나 공개 축약 BDF와 고밀도 F06가 짝이 아니고 flutter 결과가 없다. [전체 자료 인계](../validation/external_benchmarks/AGENT_HANDOFF.md).

## 2순위: ASE

| 세부 순서 | 사례 | 공개 기준 결과 | 모델 공백과 실제 검증 범위 |
|---|---|---|---|
| 2-1 | **P-FLEX** | 12개 조종면 비행 자료 30개. FT32는 54 m/s까지 안정 모드 추적, FT37은 open-loop 54–59 m/s 뒤 제어기 활성화로 61 m/s까지 비행. | 동일 P-FLEX -1 FEM·제어기 구현이 필요하다. FLEXOP SHARPy 등가 모델을 같은 비행 FEM으로 사용하지 않는다. [안내](../validation/external_benchmarks/pflex/README.md). |
| 2-2 | **IAWTM CRM13** | 10개 조종면 풍동 GLA·MLA. gust 0.5–3 Hz, root strain 및 tip 응답, MLA root strain 7.0%/13.2% 저감 보고. | 공개 자료는 논문 그림·표 중심. 원시 동기화 시계열·일치 FEM·공력 격자·controller law 미확보. shim/ballast 구성별로 구분한다. [인계](../validation/external_benchmarks/AGENT_HANDOFF.md). |
| 2-3 | **SmartX-Alpha** | 6 morphing module·12 servo, 9개 90 s/1 kHz MLA MAT에 명령·servo·root Fy/Mx가 동기화됨. | 공개된 전체 날개 FEM·공력 격자·controller 코드는 없다. 먼저 폐루프 입출력 시계열을 비교한다. [안내](../validation/external_benchmarks/smartx_mla/README.md). |
| 2-4 | **NASA AFW** | 앞전/뒷전 8개 조종면의 roll 기동하중 제어, 동일 roll 성능에서 비틀림 모멘트 최대 61.6% 감소 보고. | 문헌 기준 후보. 원시 시계열·일치 FEM·제어 law 미확보. [NASA 보고서](https://ntrs.nasa.gov/api/citations/19950010982/downloads/19950010982.pdf). |

A3TB-WT의 flaperon 개별·결합 step, sine sweep, impulse 기록은 **ASE 이전의 plant 동특성** 확인 자료로 활용한다. 폐루프 flutter suppression 검증과 혼동하지 않는다. [원 논문 §2·§6](https://www.mdpi.com/2226-4310/13/12/1101).

## 3순위: 비선형 공력탄성

| 세부 순서 | 사례 | 검증 기준과 범위 |
|---|---|---|
| 3-1 | **Pazy S10** | 공개 구조 CBEAM/CAERO1, LE/TE GVT, post-flutter 응답·LCO run. FLAAP 구조·공력 기하는 열었으나 `PBEAM 1 N2(A/B)`에서 FE 입력이 중단되어 모드·질량과 LCO는 미재현. 조종면 없는 유연익 사례다. [직접 입력 기록](../validation/external_benchmarks/presentation/flaap_open/native_probe/NATIVE_IMPORT_PROBE.md). |
| 3-2 | **Pazy S20** | 20° sweep, GVT, 차원 있는 flutter onset 12개 동압–tip 처짐 쌍과 LCO. S10 CAERO1을 전용하지 않는다. [안내](../validation/external_benchmarks/pazy_s20/README.md). |
| 3-3 | **FFWT Free/release** | 자유 힌지의 직접 flutter 속도와 gust root moment. Locked 선형 사례를 맞춘 뒤 힌지 운동/해제 시점을 추가한다. [안내](../validation/external_benchmarks/other/four_tu/README.md). |
| 3-4 | **Delft-Pazy static / PFM** | 정적 대변형·실측 유동장은 FSI 보조 검증. PFM은 FRF와 flutter/LCO 경계가 있으나 일치 공력 격자·직접 LCO 원시 시계열 미확인. 두 시험의 구조 구성이 같다고 가정하지 않는다. [안내](../validation/external_benchmarks/other/four_tu/README.md). |
| 3-5 | **AGREE / Kaunas** | AGREE는 gust 유발 stall flutter·Cm hysteresis, Kaunas는 받음각별 flutter 경계. 둘 다 조종면 없는 비선형 유동·구조 응답 보조 사례. [인계](../validation/external_benchmarks/AGENT_HANDOFF.md). |
| 3-6 | **SUGAR TBW LCO** | truss-braced wing의 flutter/LCO·gust 문헌 결과. 일치 원시 FEM·동기화 시계열 없이 정량 재현을 주장하지 않는다. [NASA 보고서](https://ntrs.nasa.gov/api/citations/20150006021/downloads/20150006021.pdf). |

## 다음 에이전트의 실행 순서

1. [자료 상태 스크립트](../validation/external_benchmarks/status.py)와 각 dataset의 `manifest.json`을 확인한다. 다운로드 수집과 **FLAAP 해석 성공**은 별개다.
2. A3TB-WT의 **wind-on** 구조 deck, SOL145 공력 deck, 제공 F06를 같은 시험 구성으로 묶는다. [연결 감사](../validation/external_benchmarks/presentation/flaap_open/a3tb/A3TB_CONNECTION_AUDIT.md)의 CBUSH·SPLINE4 대응을 유지하며 `PBEAM N1(A)` 물성, `SPLINE4` 연성 매핑, `flutter/pk`의 `aero_deck` 입력을 해결한다. wind-off F06 모드 입력·가시화와 wind-on solver 재현을 구별한다.
3. FLAAP에서 형상·구조 모드·공력 패널을 실제로 열어 화면을 저장한다. 이어서 정적 공력, V-g/V-f, flutter 속도/주파수와 원문 기준값을 별도 표로 비교한다. 화면 표시만 성공했다면 계산 검증으로 표기하지 않는다.
4. 1순위 핵심 사례의 선형 비교가 끝나면 2순위 제어 입출력, 그 다음 3순위 비선형 응답으로 확장한다. 구성·단위·경계조건이 다른 시험끼리는 합치지 않는다.

[슬라이드별 그림·수치 근거](../validation/external_benchmarks/presentation/output/)는 각 PPT의 대응 `*_sources.md` 및 1순위 `priority1/SOURCES_AND_SCOPE.md`에 있다.

## 본체와 조종면 구조 연결 선별

공력 그림에 조종면이 보이는 것과 조종면 구조가 본체에 연결된 것은 다르다. 아래 상태를 기준으로 FLAAP의 연결 구조 검증 대상을 고른다.

| 후보 | 공개 입력에서 확인한 연결 | 사용 범위 |
|---|---|---|
| **A3TB-WT** | 네 flaperon마다 PSHELL 50 shell 1,476개, CBUSH/PBUSH 300 힌지 14개, SPLINE4/SET1 구조 GRID 12개 및 DLM box 32개가 대응한다. 각 shell GRID는 본체 장착부에 이어진다. | **여러 조종면 구조가 연결된 1순위 후보**. [카드·절점 감사](../validation/external_benchmarks/presentation/flaap_open/a3tb/A3TB_CONNECTION_AUDIT.md). |
| **FFWT M001/E001** | Updated Wing A 구조 deck에 Hinge_RBE2, CBUSH 2개, PBUSH 1개가 있어 주익과 접이식 wingtip의 연결이 명시된다. | **연결된 접이식 wingtip 하나**의 모드·gust·release 검증. 여러 trailing-edge 조종면 사례는 아니다. [4TU 자료](../validation/external_benchmarks/other/four_tu/README.md). |
| **FLEXOP SHARPy** | aero.py가 8 aileron·4 tail elevator를 주익/꼬리 beam 절점의 공력 제어면으로 지정한다. structure.py에는 별도 조종면 구조 mesh나 힌지 자유도가 없다. | 공력 조종면과 연속 beam의 계산 기준. 독립 조종면 구조·힌지 검증으로 세지 않는다. [모델 코드](../validation/external_benchmarks/flexop/README.md). |
| **NASA CRM wingbox V14/V15** | V15 BDF에는 FLAP_MASS의 CONM2 20개와 RBE3 20개가 있으나 CBUSH/PBUSH/AESURF는 없다. | 복잡 wingbox 선형 해석 기준. 플랩은 질량 등가물로, 움직이는 조종면 힌지 모델이 아니다. [NASA 모델](../validation/external_benchmarks/other/CRM_WINGBOX/README.md). |
| **P-FLEX / SmartX-Alpha** | 공개 데이터에 같은 시험체의 구조 FEM 및 공력 매핑이 없다. | 별도 연결 plant 모델 확보 후 응답 검증에 사용. [P-FLEX](../validation/external_benchmarks/pflex/README.md), [SmartX](../validation/external_benchmarks/smartx_mla/README.md). |

A3TB의 FLAAP flutter/p-k 설정은 aero_deck 키를 무시한다. wind-on 구조 실행은 PBEAM 1의 N1(A)에서 중단되고, 공력 deck의 SPLINE4 5개는 현재 연성 매핑에서 지원되지 않는다. 따라서 구조·공력 입력 그림과 제공 Nastran 결과는 FLAAP의 연성 flutter 재계산이 아니다. [실행 가능성 점검](../validation/external_benchmarks/presentation/flaap_open/a3tb/FLAAP_COUPLED_FEASIBILITY.md).
