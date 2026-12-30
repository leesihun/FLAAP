# SOURCE — MSC Nastran 모니터포인트 데모 "Gust Response of a Glider" (fmondsp.dat)

- 원 저장소: https://github.com/SteveDoyle2/pyNastran (commit d33a27404d3510381c5e52f3e2f8af7dcf3d03c4, 2026-12-12)
  - 경로: `models/aero/fmondsp.dat`, `models/aero/fmondsp.f06`, `models/aero/fmondsp.op2`
  - 같은 글라이더 공력 모델이 https://github.com/setvisible/nastran-find (`deployment/model_aeroelastic.dat`)에도 있음(사본, 받지 않음).
- 받은 방법: git sparse checkout (github.com, 2026-12-13)
- 라이선스: pyNastran 저장소는 BSD-3 계열(LICENSE.md, "Copyright (c) 2011-2026 Steven Doyle"). deck 자체는 `id msc, fmondsp.dat $ v2005 ehj 9-Feb-2005` — MSC 데모 문제로 보이며 deck 자체의 재배포 조건은 따로 적혀 있지 않음(미확인).

| 파일 | 크기(byte) | SHA-256 |
|---|---|---|
| fmondsp.dat | 27546 | 734e9ff7decf615ecd07772504c3d9fa65d41672fbdae8e8c2fdf6dfdc1d9246 |
| fmondsp.f06 | 881824 | 3588b30a1178bc69f6ffde6f9f723a67b678e996a9112642d461c7c69d395892 |
| fmondsp.op2 | 462616 | f2d2277edd3e65cd792a5e9f81c926740f694ced2fd359414b5ba87f0b85ce65 |

## 모델 요약 (fmondsp.dat에서 직접 확인)
- 전기체 글라이더: 동체(Cabin, PBEAML TUBE), 좌우 주익(PBEAML BOX), 수직꼬리(Rudder), 수평꼬리(Elevator), CONM2. MAT1 E=7.+10, 자유-자유(SUPORT 1 123456, PARAM RESVEC YES, EIGRL 60 Hz까지)
- 공력: CAERO1 5개(fin, 좌/우 elevator, 좌/우 wing), SPLINE5(빔 스플라인), `AERO 0 30. 1. 1.21`(ACSID=0), MKAERO1 M=0.
- gust: 덱 주석 "The gust is a (1-cos) gust. It has a length of 6m ... 0.2s ... 5Hz. The gust amplitude is 2m/s. Thus the gust scale factor WG is 2/30 = 0.0667." `GUST 1000 1100 0.0667 0. 30.`, DLOAD 1100 = TLOAD2 조합(0~0.2 s 1-cos, 5~5.2 s 반대부호 1-cos로 평균 0), EPOINT 1000 + DMIG STIFF 트릭, `FREQ1 40 0.1 0.1 199`, `TSTEP 50 150 0.01`, TABDMP1 CRIT 0.02
- 모니터 포인트: MONPNT1 + AECOMP (R_ROOTS, G38, G42, G46, R_ROOTA 등), 좌표계 CP/CD 기본(0). MONPNT3 없음.
- 단위: SI (m, kg, N)

## 참조 수치 위치 (fmondsp.f06, MSC.NASTRAN 2005.1 실행 결과, 다른 코드 수준)
- PAGE 23: 고유치표 (AFTER AUGMENTATION OF RESIDUAL VECTORS) — 모드 1~6 강체 0 Hz, 모드 7 5.391272E+00 Hz, 모드 8 6.282554E+00 Hz, 모드 9 1.248913E+01 Hz …
- PAGE 106: 구조 MP G42, CMX — t=0.18 s TOTAL 7.763625E+02 (f06 3818행)
- PAGE 156: 공력 MP AEROSG2D(전기체), CZ — t=0.14 s TOTAL AERO 3.487194E+03 (f06 5854행)
- PAGE 201: 공력 MP R_ROOTA(우익 뿌리), CMX — t=0.13 s TOTAL AERO -1.583507E+02 (f06 7653행)
- PAGE 213~: SUBCASE 20 변위 시간이력(점 101 등). 주의: FFT 역변환 결과라 t=0에서도 강체 변위 오프셋이 보임(점 101 T3 -1.868258E-01 m).
- 고유벡터는 SET 100(점 101,108,109,116,117,132) 6점만 출력됨(f06 1057~1062행 등) → FLAAP의 .f06 모드 경로로는 스플라인 점 모드가 모자람.
