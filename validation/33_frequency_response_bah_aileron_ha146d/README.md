# 33 조종면 가진 주파수 응답 (공력 포함): BAH 날개, MSC Nastran HA146D

작성: 2026-12-23. 근거 수준: **다른 해석 코드** (MSC Nastran SOL 146, 같은 모델). 실험 자료는 없다. 판정: 차이 큼 또는 일부만 비교 (0 Hz 줄이 맞지 않음. 나머지 50줄은 진폭 3.4 % 이내).

## 검증하는 능력

FLAAP `transient` route, mode `frequency`: 조종면 회전·절점 힘·구조 자유도의 지정 운동으로 가진할 때 정상 상태 조화 응답의 진폭과 위상. 모드 좌표 식 `[-w²M + iwC + (1+ig)K − qQ(k)] η = P + qQc(k)δ + w²Mc δ − Bᵀλ`, `Bη = X` (λ: 지정 운동의 라그랑주 승수). 공력 Q(k)는 표의 GAF를 k마다 보간한다 (3차, 선택 선형). 상태 공간 근사 (RFA)를 쓰지 않는다.

## 모델 (가이드 입력 그대로)

- 덱 `input/ha146d.bdf`: 가이드 Listing 9-11 (PDF 718~719쪽 정렬 벌크 데이터)에서 옮긴 것이고 HA146B 덱 (`ha146b.bdf`)과 카드별로 비교했다: 100장 중 94장 같고 6장 다르다 (AERO REFC 131.25, FREQ1 40 0. .1 50, PARAM M 0.0, RLOAD1, TABDMP1 종류 G, TABLED1 1003).
- BAH 날개, 역대칭, 모드 12개 (강체 롤 + 탄성 11. 모드 12는 에일러론 R2 자유도 59.99 Hz). 마하 0, 속도 8360 in/s = 212.344 m/s, 밀도 1.1468e-7 lbf s²/in⁴ = 1.22557 kg/m³, k 목록 0.001, 0.02, 0.10, 0.50 (MKAERO1).
- 구조 감쇠 TABDMP1 G 0.03 → `structural_damping_g 0.03` (복소 강성).
- 가진: GRID 12 R2를 지정 운동으로 강제 (EPOINT 115 + DMIG ENFORCE): 값 −1.0 (DAREA 1001) × TABLED1 1003 (5 Hz까지 1, 그 위 0) × DELAY 0.2 s. → `load1 node=12 motion=ry amp=-1.0 shape=table points=0,1,5,1,5,0,10,0 t0=0.2`. 주파수 FREQ1 0, 0.1, ... 5 Hz (51줄).
- 출력: GRID 11 SPCF (T3 전단력, R2 비틀림, R3 굽힘). `reaction_dofs 11, fz, 11, my, 11, mz`.

## 에일러론 관성 결합 방식 (가이드 지시 사항)

지정 운동은 **모드 공간에서 라그랑주 승수**로 푼다 (Nastran EPOINT + DMIG ENFORCE와 같은 방식. 큰 질량 방법이나 분할은 쓰지 않았다). FLAAP 모델에서 R2(GRID 12)를 갖는 모드는 모드 12 하나라서 구속은 모드 12 좌표를 지정하는 것과 같다. 승수 `−λ`가 에일러론 힌지를 통해 구조에 주는 힘으로 `force:n12.ry`에 나온다.

## 가정 (하지 않은 것과 구분)

- 가이드 HA146D 덱 목록에는 AELIST/AESURF가 없어 에일러론 상자에 어느 스플라인이 닿는지 정해지지 않는다. 그대로 돌리면 에일러론 상자가 스플라인 102로 움직이고 진폭이 3.6배 작게 나왔다. HA144B / 케이스 30 덱의 `AELIST 2005`, `AESURF 503`, `CORD2R 10`을 덱 끝 "ADDED FOR FLAAP" 블록에 넣었다. 확인되지 않은 가정이다.
- Nastran 표의 5.0 Hz 줄은 TABLED1이 1에서 0으로 뛰는 점이다. 출력표 값은 점프 값의 평균 (0.5배)에 맞는다 (단위 계수로 계산하면 Nastran/FLAAP 0.4941 / 0.4879 / 0.4933). FLAAP은 점프 주파수에서 양쪽 값의 평균을 쓴다. 이 규칙은 이 줄의 출력표를 보고 정했으므로 5 Hz 줄은 독립 비교가 아니다.
- AERO REFC 131.25 in → 기준 반시위 bref = REFC/2. 덱의 DMIG 3개, EPOINT는 FLAAP이 모델링하지 않는다 (preflight 경고 CFG-NASTRAN-001).
- 덱 → 공력 좌표는 y축 180° 회전. FLAAP `ry`는 덱의 R2와 같은 방향이다. 위상이 일치해서 확인했다 (진폭 −1 rad).

## 기준 자료

MSC Nastran Aeroelastic Analysis User's Guide 2023.1, 예제 HA146D (`validation/gui_2026-12-10/sources/msc_aeroelastic_2023_1.pdf`). Listing 9-12 (PDF 720~721쪽) "COMPLEX FORCES OF SINGLE POINT CONSTRAINT (MAGNITUDE/PHASE)", GRID 11, 51줄의 출력표 값을 PDF 글자 층에서 `input/extract_reference.py`로 옮겼다 (`input/reference_msc_nastran_ha146d.txt`). 그림에서 읽은 값은 없다. 그림 9-10 (R3 위 / 위상 아래), 그림 9-11 (R2) (PDF 713, 714쪽)은 출력표와 모양이 같은지 눈으로 확인했다 (R3 봉우리 4.5 Hz, R2 봉우리 3.4 Hz, 위상 점프 위치). 재시작 실행 HA146DR의 Listing 9-15 (PDF 726쪽 이후)는 같은 표이고 0 Hz T3만 4째 자리가 다르다 (2.885140E+05 / 2.885785E+05).
단위: lbf = 4.4482216152605 N, lbf in = 0.112984829 N m.

## 실행

```
python FLAAP_main.py --config validation/33_frequency_response_bah_aileron_ha146d/input/config_ha146d_freqresp.txt    (약 10 s)
python -X utf8 validation/33_frequency_response_bah_aileron_ha146d/build/compare_ha146d.py   → output/comparison.txt, comparison.png
```

## 결과 (`output/comparison.txt`, 0.1 ~ 5.0 Hz 50줄)

| 량 | 진폭 최대 차이 | 중앙값 | rms | 위상 최대 차이 | 봉우리 (FLAAP / Nastran, 차이) |
|---|---:|---:|---:|---:|---|
| 루트 전단력 T3 | −2.6 % (4.4 Hz) | −0.14 % | 0.88 % | 2.8° | 2.588e6 / 2.639e6 N, 4.5 Hz (−1.9 %) |
| 루트 비틀림 R2 | +2.9 % (4.8 Hz) | −0.18 % | 1.07 % | 3.0° | 6.918e6 / 7.109e6 N m, 3.4 Hz (−2.7 %) |
| 루트 굽힘 R3 | +3.4 % (3.3 Hz) | −0.16 % | 1.02 % | 2.8° | 5.794e6 / 5.899e6 N m, 4.5 Hz (−1.8 %) |

5 Hz 줄 (점프 평균): +1.2 / +2.5 / +1.4 %. 5 %를 넘는 줄은 0 Hz뿐이다.

## 차이와 원인

| 항목 | 차이 | 원인 | 확인 정도 |
|---|---|---|---|
| 0 Hz 줄 (T3 / R2 / R3) | −86 % / +120 % / −58 % | 자유 롤 모델은 0 Hz에서 정적 해가 없다 (롤 강성 0). FLAAP은 이 줄을 풀지만 값이 k→0 공력 외삽에 따라 바뀐다: 표에 k = 0을 넣으면 롤 좌표가 3.8e4에서 3.9e14로 바뀐다. FLAAP 경로는 이 줄에 경고를 낸다. FLAAP의 주파수→0 극한 (0.001 Hz)은 T3 3.36e4 lbf로 Nastran 0 Hz 값 2.89e5 lbf와도 FLAAP 0 Hz 줄 4.14e4 lbf와도 다르다. Nastran이 0 Hz 줄을 어떻게 만드는지는 가이드에 없다 (위상이 정확히 0° / 180°인 실수 값이다). | FLAAP 쪽 정의 불안정은 확인됨, Nastran 값의 출처는 모름 |
| 공진 부근 진폭 (−2.6 ~ +3.4 %), 위상 최대 2.8 ~ 3.0° | 5 % 아래 | 공력 보간은 원인이 아니다: k 점 14개 (0 ~ 0.5)로 촘촘히 하면 최대 차이 2.3 / 3.5 / 3.0 %, 선형 보간이면 3.2 / 4.5 / 6.4 %, 둘 다면 2.1 / 3.0 / 3.0 %로 움직이고 위상 차이는 그대로 2.3 ~ 3.0°이다 (`output/sens_*`). 덱의 DMIG 3개 (FLAAP은 모델링하지 않음)와 Nastran의 k 0.5 밖 외삽이 후보다. | 모름 |

## 하지 못한 것

- Nastran이 0 Hz 줄을 만드는 방식을 알 수 없어 그 줄은 비교하지 못했다.
- 덱의 DMIG (3개), EPOINT는 모델링하지 않았다. FLAAP의 구속 힘 행은 점성 감쇠기 힘 (덱 감쇠기)을 넣지 않는다 (이 비교에서는 DMIG를 모델링하지 않아 해당 없음).
- AELIST/AESURF 가정을 덱에서 확인하지 못했다 (가이드 덱 목록에 없음).
- 에일러론 관성 결합을 큰 질량·분할 방법과 비교하지 않았다.
- 응답 절점 변위는 Nastran 출력표에 없어서 비교하지 못했다 (가이드는 SPCF만 출력).

## 일관성 (검증 아님)

- 조종면 회전 경로 (`control=` 줄): Goland 날개의 플랩 회전을 같은 GAF와 RFA 상태 공간 시간 적분에 정현파로 넣은 정상 진폭과 비교했다. 루트 굽힘 모멘트 0.2 % 이내 (`tests/test_freqresp.py`).
- 해석 해: 1자유도·2자유도 점성·복소 강성, 라그랑주 지정 운동 (`tests/test_freqresp.py`).

## Studio

`output/gui_steps/`에 Studio 재현 화면이 있다 (port 8796).
