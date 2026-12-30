# SOURCE — NASTRAN-95 데모 D11-03-1A (BAH 제트수송기 날개, 연속(random) gust)

- 원 저장소: https://github.com/nasa/NASTRAN-95 (commit 65e29e9db7b21a02bb42e723afa74fa7635ed765)
  - 입력: `inp/d11031a.inp`, 설명: `inp/d11031a.txt`, 출력: `demoout/d11031a.out`
  - raw URL 예: https://raw.githubusercontent.com/nasa/NASTRAN-95/master/inp/d11031a.inp
- 받은 방법: `git clone --filter=blob:none` 후 sparse checkout (github.com, 2026-12-13)
- 라이선스: NASA Open Source Agreement 1.3 (저장소 README.md에 명시)

| 파일 | 크기(byte) | SHA-256 |
|---|---|---|
| d11031a.inp | 15088 | 3deb3101ea62ea2e575f59a2931380dac362b64e3043134e7dace162cc3dd5d1 |
| d11031a.txt | 2861 | a233998f7f9eecd004c5bddc633d4bfc9f6f6505c92efe51661550de0e6d70e9 |
| d11031a.out | 375093 | b5f37330afa0433b72f2b70cb4fe2ded145a0e003d43a50c9da3108fa25a6f3c |

## 모델 요약 (입력 파일에서 직접 확인)
- 구조: GENEL(유연도 행렬 Z + 자유체 행렬 S), CMASS2, CONM1(동체 강체점 11), CELAS2, MPC(에일러론). 반날개(SYM), 면외 자유도만.
- 공력: DLM, CAERO1 3개(42 box), SPLINE2 3개 + SPLINE1 1개, `AERO 1 8360. 131.232 1.1468-7 1 SYM` (ACSID=1, CORD2R 1은 회전 좌표계), MKAERO1 M=0.62, k=0.02/0.10/0.50
- gust: `GUST 3002 3002 1.1962-4 0.0 8360.`, `RANDPS 1031 1 1 1. 1032`, `TABRND1 1032`(0~9.75 Hz 표), `FREQ1 40 0.0 .25 39`, `TABDMP1 2000` g=0.06
- 단위: in, lb, s (PARAM WTMASS .0025907)
- 메모: d11031a.txt는 "V = 5183.2"라고 적었지만 AERO/GUST 카드는 8360.이고 PARAM Q 4.00747과 RHO 1.1468E-7로 계산해도 8360이 맞다(본 조사자 계산). 설명문 쪽 오기로 보이나 확인하지 못함.

## 참조 수치 위치 (d11031a.out, NASTRAN-95 "95 SUN SOLARIS", 다른 코드 수준)
- PAGE 15: R E A L  E I G E N V A L U E S 12개 모드 (예: 모드 2 2.436702E+00 Hz, 모드 3 3.566442E+00 Hz)
- PAGE 114: DISPLACEMENT 11(3) (동체 plunge PSDF) — RMS 3.099176E-01, N ZERO 2.961935E-01
- PAGE 115: DISPLACEMENT 9(3) (날개 끝 변위 PSDF) — RMS 2.961114E-01, N ZERO 3.120188E-01
- PAGE 116: SPCF 11(6) (날개 뿌리 굽힘모멘트 PSDF) — RMS 1.665699E+04, N ZERO 1.692268E+00
- 그 밖에 주파수응답(복소) 표가 SUBCASE 1 출력(SPCF/DISP/SDISP IMAG)에 페이지별로 있음.
