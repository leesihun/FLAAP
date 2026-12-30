# SOURCE — pyNastran aerobeam (HA200AD형 30° 전진익 + 카나드 + 수직미익, 반폭 bar 모델)

받은 날: 2026-12-13 (curl, raw.githubusercontent.com). 브랜치 main. 커밋 해시는 확인 못 함(api.github.com이 이 세션에서 저장소 접근 거부).
라이선스: pyNastran 저장소 LICENSE.md (BSD 3-clause형, "Copyright (c) 2011-2026 Steven Doyle"). 덱 머리말에 "HANDBOOK FOR AEROELASTIC ANALYSIS EXAMPLE HA200AD"(MSC/NX 예제 계열)라고 적혀 있어, 원 예제의 재배포 조건은 따로 확인 안 함.

| 파일 | 원 URL | 크기(byte) | SHA-256 |
|---|---|---|---|
| aerobeam.bdf | https://raw.githubusercontent.com/SteveDoyle2/pyNastran/main/models/aero/aerobeam.bdf | 42566 | 40785684a7b1c72c63629d1770428eed356902330960aabd3a5147e763a9c90b |
| aerobeam.f06 | https://raw.githubusercontent.com/SteveDoyle2/pyNastran/main/models/aero/aerobeam.f06 | 282700 | bec4000046a3195eaecedb23e5fbe048c0a3c0c967f481e634625c7867c1c236 |
| aerobeam.op2 | https://raw.githubusercontent.com/SteveDoyle2/pyNastran/main/models/aero/aerobeam.op2 | 39368 | 0df56f0009b5d61c97796d34975636fec39887ed2c83baa3b6212c96ee47ac7b |
| cpmopt.bdf | https://raw.githubusercontent.com/SteveDoyle2/pyNastran/main/models/aero/cpmopt.bdf | 45664 | 39f88394ca26bbf1e63092573701b7972ef4084b2565eb7d0c041fc4f2e4d5f9 |

- aerobeam.bdf: 자체 완결(INCLUDE 없음). SOL 200, 해석 subcase 2개(SUBCASE 1 "SUBSONIC SYMMETRIC PULLOUT" TRIM 1, SUBCASE 3 "subsonic roll" TRIM 3), M0.9, Q=1200.0, AEROS 1 100 10.0 40.0 400.0, AERO 1 100.0 10.0 0.002378. CBAR/CBEAM(PBEAML), RBAR, CONM2, CAERO1 3개(날개·카나드·핀), SPLINE2, AESURF AILERON/RUDDER/ELEV, DMI WKK/W2GJ/FA2J, PARAM WTMASS .031081.
- aerobeam.f06: NX NASTRAN 8.5 MP1 실행 결과(머리말 "JULY 14, 2016 NX NASTRAN 1/24/13"). 설계 주기 1(초기 설계) 결과가 쪽 41(SUBCASE 1 trim 변수), 쪽 45~48(SUBCASE 3 무차원 안정·조종 미계수, hinge moment 미계수), 쪽 52(SUBCASE 3 trim 변수)에 있다. 이후 설계 주기 2 결과도 들어 있음(비교에는 주기 1만 쓸 것).
- f06 안 "FATAL" 문자열 1건은 설명 문장("IF THE FLAG IS FATAL ...")이며 오류가 아님(193행 근처에서 확인).
- cpmopt.bdf: 같은 모델, 초음속 공력을 CPM으로 바꾼 판. f06 없음(models/aero/cpmopt.f06 은 404). 참조 수치 없음, 입력 참고용.
