# 40 선형 정적 공탄성 자유비행 트림 (받음각 · 승강타), 전진익 + 카나드 비행기 (MSC Nastran HA144A), Mach 0.9

작성: 2026-12-16. 근거 수준: **다른 해석 프로그램** (MSC Nastran SOL 144의 인쇄된 출력). 실험 자료는 없다. 이 폴더의 숫자는 이 날짜의 코드로 다시 돌린 결과다.

## 검증하는 능력

FLAAP `trim` route `mode static` (DLM 정상 공력 + 구조 FE + 스플라인, 자유비행 1 g 수평 트림)이 받음각과 승강타 각을 MSC Nastran SOL 144와 같게 주는지 비교한다. 구조는 Nastran 덱 `input/ha144a.bdf`의 보 모델 (FLAAP이 bulk 카드에서 직접 FE를 만든다), 강체 운동은 plunge + pitch이고, 공력은 같은 덱의 CAERO1 두 면 (카나드 4×2, 날개 4×8, 패널 40개)과 AESURF ELEV이다. 트림 조건은 하중배수 1 g, 피치 가속도 0, 자유 변수는 ANGLEA와 ELEV (Nastran TRIM 카드와 같음).

## 기준 자료

- MSC Nastran 2023.1 Aeroelastic Analysis User's Guide, Listing 7-2 "Output for FSW Airplane in Level Flight" (`validation/gui_2026-12-10/sources/msc_aeroelastic_2023_1.pdf`).
  - TRIM 1 (q 40 psf): PDF 235쪽, AEROELASTIC TRIM VARIABLES. ANGLEA 1.691910E-01 rad, ELEV 4.924567E-01 rad. ELEV 힌지 모멘트 2.544685E+03.
  - TRIM 2 (q 1200 psf): PDF 243쪽. ANGLEA 1.373015E-03 rad, ELEV 1.932495E-02 rad.
  - 이번에 새로 확인한 표: PDF 233 ~ 234쪽 (q 40 psf의 안정 · 조종 미계수 표, 강체 / restrained / unrestrained). 값은 PDF 본문 텍스트에서 읽었다.
- 기준값은 `input/reference_msc_nastran_ha144a.txt`에 인쇄된 숫자 그대로 (라디안) 적혀 있고, 도 환산은 deg = rad × 180/π이다.
- **주의**: `input/ha144a.bdf`는 MSC의 원본 덱 파일이 아니다. 가이드의 Listing 7-1을 보고 (지금은 저장소에 없는) 스크립트가 쓴 덱이다. 옮겨 적는 중의 오류를 배제할 수 없고, 트림 값이 맞는 것이 그 확인이다.

## 결과 (현재 코드, MSC Nastran 대비 %)

설정: `input/config_ha144a_trim1_q40.txt`, `input/config_ha144a_trim2_q1200.txt`, `input/config_ha144a_derivatives_q40.txt`. 값은 각 `output/<run>/results.txt`의 `summary.alpha_deg`, `summary.elev_deg`, `summary.hinge_moments_Nm.elev`와 `output/derivs_q40/derivatives.txt`이다. 차이 = 100 (FLAAP − Nastran) / |Nastran|.

| 항목 | FLAAP | MSC Nastran | 차이 |
|---|---:|---:|---:|
| TRIM 1 (q 40 psf, V 55.91846 m/s) 받음각 | 9.695502° | 9.693930° | +0.016 % (+0.0016°) |
| TRIM 1 승강타 | 28.20912° | 28.215691° | −0.023 % (−0.0066°) |
| TRIM 2 (q 1200 psf, V 306.28 m/s) 받음각 | 0.0800863° | 0.078668° | +1.80 % (+0.0014°) |
| TRIM 2 승강타 | 1.100406° | 1.107238° | −0.62 % (−0.0068°) |
| TRIM 1 승강타 힌지 모멘트 | 3449.582 N m = 2544.28 lbf ft | 2544.685 | −0.016 % |
| CL_alpha (restrained, q 40) | 5.102470 | 5.103213 | −0.015 % |
| Cm_alpha (restrained) | −2.888286 | −2.889137 | +0.029 % |
| CL_elev (restrained) | 0.2535719 | 0.2537563 | −0.073 % |
| Cm_elev (restrained) | 0.5668018 | 0.5666561 | +0.026 % |
| CL_q (restrained) | 12.08561 | 12.08659 | −0.008 % |
| 강체 CL_alpha / Cm_alpha / CL_elev / Cm_elev | 5.070975 / −2.870931 / 0.2461394 / 0.5715301 | 같음 (5.070975 / −2.870931 / 0.2461394 / 0.5715301) | 0.00 % |

- 힌지 모멘트는 FLAAP 쪽 N m를 lbf ft로 바꿔 (1 lbf ft = 1.3558179 N m, 가정) 비교했다. Nastran 표의 단위 표기는 이번에 따로 확인하지 않았다.
- 미계수는 Nastran 표의 CZ를 −CL로 읽었다 (표의 기준 좌표계 변환이 z를 뒤집는다). Cm은 부호 변환 없이 CMY와 비교했다 (두 값의 부호와 크기가 강체 값에서 일치하므로 이 읽기가 맞는 것으로 본다).
- unrestrained 값도 같은 크기로 맞는다 (CL_alpha 5.126666 대 5.127250, −0.011 %; Cm_alpha −2.905798 대 −2.906502, +0.024 %; CL_elev 0.2517908 대 0.2519653, −0.069 %; Cm_elev 0.5679273 대 0.5677910, +0.024 %). 상수항 (restrained CL0 0.008462781 대 0.008463757, Cm0 −0.006030165 대 −0.006031396)도 0.02 % 안이다.
- **비교하지 않은 것**: Nastran 표의 inertial 열 (URDD3, URDD5 미계수)은 정규화가 확인되지 않아 비교하지 않았다. M 1.3 (TRIM 3)도 이 폴더에 없다.
- 이전 README의 "restrained 미계수 0.35 % (q 40), 2 ~ 5 % (q 1200), inertial 4 ~ 7 % / 20 ~ 24 % 낮음" 서술은 이 폴더에서 재현할 수 없다 (그 README는 저장소에 없다). 위 q 40 표는 0.1 % 안으로 맞는다. q 1200의 미계수는 이번에 비교하지 않았다.

### 코드 변경 영향

세 config를 오늘 코드로 다시 돌려 이전 출력 (2026-12-10 ~ 13)과 비교했다. 받음각, 승강타, 미계수는 모든 자리에서 같다. results.txt에는 새 키가 늘었다 (`summary.hinge_moments_Nm.elev` 3449.582 (TRIM 1), 3122.511 (TRIM 2), `summary.hinge_moment_basis`, MONDSP1 RWTAD에 대한 `summary.warnings`, `restrained_valid`, `summary.laminate_shear` 등). 최근 코드 변경은 이 케이스의 숫자를 바꾸지 않았다.

### 5 %를 넘는 차이

없다. 가장 큰 상대 차이는 TRIM 2 받음각의 +1.80 %인데, 기준값이 0.0787°로 작아서 절대 차이 0.0014°가 크게 보이는 것이다 (같은 조건의 승강타는 −0.62 %). 그래서 "차이가 나는 이유" 슬라이드는 없다.

## 가정과 한계 (방법 차이, 숨기지 않음)

- Nastran은 이 덱을 SOL 144로 푼 값이고, FLAAP은 자체 보 FE, DLM (k = 0), 스플라인으로 푼다. 같은 덱 구성이지만 풀이기가 다르다. 트림 값이 0.02 %로 맞는 것은 덱 옮겨 적기, 구조 강성, 공력, 스플라인이 함께 일관됨을 뜻하지만 개별 오류가 서로 상쇄했을 가능성까지는 배제하지 못한다 (미계수 표가 맞는 것이 이 가능성을 크게 줄인다).
- 덱은 원본이 아니라 가이드 목록에서 옮긴 것이다 (위 주의).
- 덱의 MONPNT, MONDSP1, AECOMP 등 모니터 카드는 FLAAP이 지원하지 않거나 일부만 지원해서 건너뛴다. 로그와 Studio 경고에 "aero_deck skipped_cards", "monitor points ... not computed"로 나온다. 트림 값에는 영향이 없다.
- Studio의 Interpolation 페이지는 카나드 패널이 가장 가까운 보 절점에서 1.42 m (패널 크기의 1.31배) 떨어졌다고 경고한다. 구조가 보 모델이라 생기는 것이고 덱의 SPLINE2 연결 그대로다. 트림이 맞는 것으로 보아 이 경고가 숫자에 미치는 영향은 작다.
- 풀이 시간은 약 4 s이다 (3개 config 각 2 ~ 2.5 s, Studio에서는 약 8 s).

## 실행

```
python -X utf8 FLAAP_main.py --config validation/40_trim_static_ha144a_sol144/input/config_ha144a_trim1_q40.txt     # TRIM 1, 약 2 s
python -X utf8 FLAAP_main.py --config validation/40_trim_static_ha144a_sol144/input/config_ha144a_trim2_q1200.txt   # TRIM 2
python -X utf8 FLAAP_main.py --config validation/40_trim_static_ha144a_sol144/input/config_ha144a_derivatives_q40.txt   # 미계수
```

Studio: Job 페이지의 Trim / static aeroelastic, Structure에서 Import file (Nastran) `ha144a.bdf`, Units `ft, slug, s`, 강체 운동 plunge, pitch, Keep rigid-body modes Yes, Aero geometry / Aero panels는 덱에서 읽음 (패널 40개), Trim conditions에서 속도 55.91846 m/s (q = 40 psf), Mach 0.9, 밀도 1.225 kg/m³, TRIM card id 1. TRIM 2는 속도만 306.28 m/s로 바꾼다.

## 덱

`40_trim_static_ha144a_sol144.pptx` (14장)이 현재 덱이다. `build/build_tutorial.js` 가 2026-12-30 에 다시 찍은 Studio 화면(`output/gui_steps/`)으로 전체를 만든다. 비교 수치는 바뀌지 않았다.
