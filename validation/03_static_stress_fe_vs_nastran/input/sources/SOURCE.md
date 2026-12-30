# 출처 (case 03)

## CoFE (MSC Nastran SOL 101 덱과 결과)
- 저장소: https://github.com/vtpasquale/NASTRAN_CoFE , 커밋 `be24b924aabdeefb477d11300786c37700eeb09b`,
  경로 `testing/system_verification/<case>/nastran_runs/*` (raw.githubusercontent.com). 받은 날 2026-12-23
  (`validation/research/benchmark_search_2026-12-22/7_static_stress/` 에서 복사, 내용 그대로).
- 라이선스: MIT, "Copyright (c) 2013-2022 Anthony Ricciardi" — 전문은 `LICENSE_CoFE_MIT.txt`
  (같은 커밋의 `LICENSE.txt`, 2026-12-23 curl, SHA-256 772f3bfc55e197a4ba0115c816f0688edc429deae10959317f9faef64571b27e).
  저작자는 결과를 발표할 때 Ricciardi, Canfield, Patil, Lindsley, J. Aircraft 53(1) 2016, doi:10.2514/1.C033171 인용을 부탁한다.
- `.f06` 머리글: `MSC Nastran 12/18/18` (MSC Nastran 2019). 004 덱은 Femap 이 "Simcenter Nastran" 용으로 썼지만 `.f06` 은 MSC 가 냈다.

| 파일 (input/) | 바이트 | SHA-256 |
|---|---|---|
| cofe_001_ten_bar_truss/static.dat | 936 | bd01e3dceb38fc25fe2fd6b00d11a0d1631f0f480bb065b6afd99ea052559579 |
| cofe_001_ten_bar_truss/tenBar.bdf | 1245 | 14fb1a9f9ce311394ea6ab179eae1d31fb71c10dccf5550708bf7893f0b048f2 |
| cofe_001_ten_bar_truss/static.f06 | 43704 | 0407f320384d90110379d6a94208a6a621f0be54183ec4eca2643a13ebcb7f99 |
| cofe_001_ten_bar_truss/static.h5 | 844688 | 6525c9b3d6f44dae8a927ed2075acdf6d02211b1a6e17ea750e3283a5acbad6b |
| cofe_002_svanberg_beam/static.dat | 893 | 0d8b88d4bea2c2d16f938f3b49a6c5cdad7ff539586d124cf3fac7db2acd5d14 |
| cofe_002_svanberg_beam/svanberg.bdf | 1529 | 5bc7b4efed7534a501b741b7320c7970862e67665e7119ea858fcbae1fbdc31a |
| cofe_002_svanberg_beam/static.f06 | 52631 | 32e4562b1070b58259b28cf833fe4119e60dd524033483421d4ecdb4937a7531 |
| cofe_003_svanberg_bar/static.dat | 857 | 78398edff97136bff18a4280c28ee22b3de1831eb9fe9bf7b98bb23e48565d72 |
| cofe_003_svanberg_bar/svanberg.bdf | 1460 | d3d93db9ab473102e11cc13db0608e2fffd95d95f0a7501277c9299efdc3138c |
| cofe_003_svanberg_bar/static.f06 | 48139 | b8f74410f09e354702294fadec9d9346650152269ae1ce2d6e847cc4fd320447 |
| cofe_004_72_bar_truss/static.dat | 7748 | 2c506b2be65e32cbeb5d0d40883aa2deaf1378cbb9870076832c629ea2d3026a |
| cofe_004_72_bar_truss/static.f06 | 38086 | 7413faaef50a4fd71cfe1b68ac49fc3cc409337cca3bdc7d1caa83923946fedd |
| cofe_004_72_bar_truss/static.h5 | 845672 | 53d006ee5fd2516e6d7769260ab1951b20805895682b39d319e2280d707686dc |

## HA144C (MSC Nastran Aeroelastic Analysis User's Guide 2023.1)
- 파일: `validation/gui_2026-12-10/sources/msc_aeroelastic_2023_1.pdf` (이 저장소, 14610204 바이트,
  SHA-256 ce2987a9bee0644ec6899a79b80d33b7c5d58ab3ab7080c3e2a2a4137cb50ef0). MSC / Hexagon 문서, 권리 유보: 외부 배포하지 않는다.
- PDF 쪽 = 파일 안 순번 (인쇄 쪽 = PDF 쪽 − 14). 덱: Listing 7-10 p.280-281, 7-11 p.282-283, 7-13 p.291-292.
  기준 출력: Listing 7-12 p.286 (자중 계수, q, 면적), p.289 (변위), p.290 (QUAD4 응력). p.279: SOL 101 과 같다는 문장.
- `ha144c_plate/ha144c_static.bdf` (SHA-256 f321389b12a25429f4f5501442cca7364d8e1f92c07abc388ec0b9f90a40e68a) 는 위 카드를 옮겨 쓴 것,
  `ha144c_plate/reference_ha144c.txt` 는 `extract_ha144c_reference.py` 가 PDF 글자에서 옮긴 값이다.
