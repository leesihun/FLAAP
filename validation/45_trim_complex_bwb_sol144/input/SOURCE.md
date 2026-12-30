# N2A BWB SOL144 trim (pyNastran 저장소 models/bwb)
Written for: Lee (FLAAP 검증 4X trim 복잡 슬롯), 2026-12-13

- 원 저장소: https://github.com/SteveDoyle2/pyNastran (main, commit d33a27404d3510381c5e52f3e2f8af7dcf3d03c4, 2026-12-12)
- 원 경로: models/bwb/ ; 받은 방법: curl raw.githubusercontent.com (2026-12-13)
- 라이선스: pyNastran 저장소 BSD-3-Clause(LICENSE_pyNastran.md, "Copyright (c) 2011-2026 Steven Doyle"). 모델 파일 자체에는 출처/저작권 주석 없음(제목 "N2A STATIC AEROELASTIC AND FLUTTER MODEL"만 있음). 원 모델 작성자 미상.

| 파일 | 크기(byte) | SHA-256 |
|---|---|---|
| bwb_saero_trim.bdf | 775 | cfd1c45ecaa7e92664c38cdbc93f8ea8a4228c1db78858d91fc00ef77d1fc72a |
| bwb_saero_trim.f06 | 151867 | fe6f711f5229edad88d7755f01a73e46df3fdd62c2f73fb7a8c1726ee08a2c1e |
| bwb_geom.blk | 1108741 | a5198574bb00694c928e772793e5453d0ea11b65c41be1bce01889d441799640 |
| bwb_saero.bdf | 874 | 035662030fd6143e5b55fc3753ccf0222c8b419e77b24d8cd9d6630bb4e2f6c3 |
| bwb_freq.bdf | 5591 | e3c57ae1a5e695e27bc8c3bcf9de5ec68198b35bd0a6bb1cb0d959a6fcf2b06b |
| LICENSE_pyNastran.md | 1523 | ed3f3f031a9d1da6802011e40ba0b5582dbcca19b902e259ea197cfca7f9e153 |

## 내용
- bwb_saero_trim.bdf: SOL 144, TRIM 1 = Mach 0.789, q = 1.5, PITCH 0, URDD3 2.5, URDD5 0 (2.5 g 대칭 pull-up). AEROS refc 131.1, refb 2556.4, refs 734000, symxz=1 (반모델). INCLUDE 'bwb_geom.blk'.
- bwb_geom.blk 카드 집계: GRID 10135, CQUAD4 9236, CTRIA3 136, PCOMP 63, CBAR 52, RBE2 153, CONM2 4, MAT1 4, MAT8 3, MPC 2, SPC1 12, CAERO1 11, SPLINE1 11, AESURF 1 (TFLAP), AELIST 1, SUPORT1 1 (grid 2357, DOF 35), MONPNT1 1, DESVAR/DVPREL1 일부.
- f06: Simcenter Nastran 2306.5000(VERSION 23065.5029) 결과, FATAL 없음, END OF JOB 있음.

## 참조 수치 (bwb_saero_trim.f06, 표 형식 출력)
- PAGE 23 "AEROELASTIC TRIM VARIABLES": ANGLEA 1.047265E-01 rad (FREE), TFLAP -4.541439E-01 rad (FREE), URDD3 2.5 (FIXED).
- PAGE 23 "CONTROL SURFACE POSITION AND HINGE MOMENT RESULTS": TFLAP hinge moment 1.672770E+06.
- PAGE 24 "STRUCTURAL MONITOR POINT TOTAL VEHICLE COEFFICIENTS": BODY CZ rigid 1.507286E-01, restrained incr. 1.046102E-01, inertial 2.553388E-01; WIND CL balance 등.
- PAGE 17~18 "NON-DIMENSIONAL STABILITY AND CONTROL DERIVATIVE COEFFICIENTS": ANGLEA CZ rigid(splined) 3.732117E+00, elastic unrestrained 3.960996E+00; TFLAP CZ rigid(splined) 5.287380E-01, elastic restrained 3.273239E-01, unrestrained 3.566317E-01.
- PAGE 19 hinge moment 미분 표.
- 참조 수준: 다른 코드(Simcenter Nastran SOL144). 실험 아님.

## 주의
- f06 p.~16 근처 USER WARNING 3035: SUPORT 점 2의 strain energy 3.4015024E-01 (epsilon 4.44E-08). SUPORT가 강체운동을 완전히 지지하지 못한다는 경고. ANGLEA CZ의 "ELASTIC RESTRAINED" 값이 -1.957005E-01로 rigid와 부호가 다름 → 참조로 쓸 때는 unrestrained/trim 결과 위주로.
- 반모델(symxz=1). PCOMP 복합재 셸, RBE2, MPC 포함.
