# FLAAP validation

사례마다 폴더 하나이다. 폴더에는 입력 파일(`input/`), 결과(`output/`), 설명(`README.md`), 비교표(`case.txt`), 사용 예제 PPT가 있다. 수치와 차이의 이유는 [REPORT.md](REPORT.md)에 있다.

사례 59건: 실험 비교 28건, 다른 해석 코드 비교 30건, 해석해 비교 1건. 판정: 일치 11건, 대체로 일치 23건, 차이 큼 또는 일부만 비교 23건, 비교 불가 2건.

판정 기준: 일치 = 대표값이 모두 5 % 안, 대체로 일치 = 15 % 안이고 경향이 같음, 그 밖은 차이 큼 또는 일부만 비교.

## 사례

| # | 검증 기능 | 기준 | 판정 | 설명 | PPT |
|---|---|---|---|---|---|
| 1 | 구조 FE 고유진동 해석 (보, 봉, 셸, 강체 요소, 집중 질량) 을 MSC Nastran SOL 103 과 비교 | 2순위 타 해석 | 대체로 일치 | [README](01_modal_fe_vs_nastran/README.md) | [PPT](01_modal_fe_vs_nastran/01_modal_fe_vs_nastran.pptx) |
| 2 | 셸과 보 FE 모델의 고유진동수를 지상 진동 시험 (GVT) 과 비교 | 1순위 실험 | 대체로 일치 | [README](02_modal_pazy_gvt/README.md) | [PPT](02_modal_pazy_gvt/02_modal_pazy_gvt.pptx) |
| 3 | 구조 정적 해석과 요소 응력 (FE, Nastran 덱 입력) | 2순위 타 해석 | 대체로 일치 | [README](03_static_stress_fe_vs_nastran/README.md) | [PPT](03_static_stress_fe_vs_nastran/03_static_stress_fe_vs_nastran.pptx) |
| 10 | 선형 DLM 플러터: 아음속 후퇴익 | 1순위 실험 | 대체로 일치 | [README](10_flutter_subsonic_agard445_M0499/README.md) | [PPT](10_flutter_subsonic_agard445_M0499/10_flutter_subsonic_agard445_M0499.pptx) |
| 11 | 선형 DLM 플러터: 자유 비행 전기체 (강체 모드 포함) | 2순위 타 해석 | 일치 | [README](11_flutter_subsonic_mAEWing2_fullaircraft/README.md) | [PPT](11_flutter_subsonic_mAEWing2_fullaircraft/11_flutter_subsonic_mAEWing2_fullaircraft.pptx) |
| 14 | 선형 DLM 플러터: 프로펠러 수송기 전기체 | 2순위 타 해석 | 대체로 일치 | [README](14_flutter_subsonic_dc3_fullaircraft/README.md) | [PPT](14_flutter_subsonic_dc3_fullaircraft/14_flutter_subsonic_dc3_fullaircraft.pptx) |
| 15 | 선형 DLM 플러터: 자유 비행 전기체의 몸체 자유도 플러터 | 1순위 실험 | 차이 큼 또는 일부만 비교 | [README](15_flutter_subsonic_body_freedom_tn3311/README.md) | [PPT](15_flutter_subsonic_body_freedom_tn3311/15_flutter_subsonic_body_freedom_tn3311.pptx) |
| 18 | 선형 DLM 플러터: 나셀이 달린 삼각날개 (마하 0.907까지) | 1순위 실험 | 대체로 일치 | [README](18_flutter_transonic_complex_experiment/README.md) | [PPT](18_flutter_transonic_complex_experiment/18_flutter_transonic_complex_experiment.pptx) |
| 110 | 복합재 적층 평판 날개의 플러터와 발산 (굽힘-비틀림 결합), 같은 시편의 셸 FE 고유진동수 | 1순위 실험 | 차이 큼 또는 일부만 비교 | [README](110_flutter_composite_plate_hollowell/README.md) | [PPT](110_flutter_composite_plate_hollowell/110_flutter_composite_plate_hollowell.pptx) |
| 111 | 집중 질량을 단 외팔 날개의 플러터와 발산 (질량 위치에 따른 변화) | 1순위 실험 | 차이 큼 또는 일부만 비교 | [README](111_flutter_concentrated_mass_wing_tn1594/README.md) | [PPT](111_flutter_concentrated_mass_wing_tn1594/111_flutter_concentrated_mass_wing_tn1594.pptx) |
| 112 | T 꼬리날개 플러터 (수직, 수평 꼬리 결합, 바닥 대칭 유무) | 2순위 타 해석 | 대체로 일치 | [README](112_flutter_ttail_ifasd2013/README.md) | [PPT](112_flutter_ttail_ifasd2013/112_flutter_ttail_ifasd2013.pptx) |
| 114 | DLM 플러터 (K / PK): 아음속 후퇴각 판 날개 | 1순위 실험 | 대체로 일치 | [README](114_flutter_swept_plate_subsonic_ha145e/README.md) | [PPT](114_flutter_swept_plate_subsonic_ha145e/114_flutter_swept_plate_subsonic_ha145e.pptx) |
| 116 | 아음속 플러터 공력 방법 비교: DLM (PK, K) 과 스트립 이론, 플러터와 발산 | 2순위 타 해석 | 일치 | [README](116_flutter_bah_wing_dlm_strip_ha145bcd/README.md) | [PPT](116_flutter_bah_wing_dlm_strip_ha145bcd/116_flutter_bah_wing_dlm_strip_ha145bcd.pptx) |
| 117 | 2차원 날개 단면과 동체 상하 운동의 PK 플러터 (강체 모드 포함) | 2순위 타 해석 | 대체로 일치 | [README](117_flutter_3dof_airfoil_fuselage_ha145a/README.md) | [PPT](117_flutter_3dof_airfoil_fuselage_ha145a/117_flutter_3dof_airfoil_fuselage_ha145a.pptx) |
| 119 | UVLM 플러터 (시간 영역 와류 격자) | 2순위 타 해석 | 대체로 일치 | [README](119_flutter_uvlm_goland/README.md) | [PPT](119_flutter_uvlm_goland/119_flutter_uvlm_goland.pptx) |
| 12 | TSD 플러터: 천음속 후퇴익 | 1순위 실험 | 일치 | [README](12_flutter_transonic_agard445_M0954_tsd/README.md) | [PPT](12_flutter_transonic_agard445_M0954_tsd/12_flutter_transonic_agard445_M0954_tsd.pptx) |
| 16 | ZONA6 플러터: 외장물을 단 전투기 전기체 (마하 0.9) | 2순위 타 해석 | 대체로 일치 | [README](16_flutter_transonic_complex_f16/README.md) | [PPT](16_flutter_transonic_complex_f16/16_flutter_transonic_complex_f16.pptx) |
| 19 | TSD 플러터: 천음속 날개와 2차원 단면 | 1순위 실험 | 대체로 일치 | [README](19_flutter_transonic_section_papa/README.md) | [PPT](19_flutter_transonic_section_papa/19_flutter_transonic_section_papa.pptx) |
| 13 | ZONA7 플러터: 초음속 후퇴익 | 1순위 실험 | 대체로 일치 | [README](13_flutter_supersonic_agard445_M1141/README.md) | [PPT](13_flutter_supersonic_agard445_M1141/13_flutter_supersonic_agard445_M1141.pptx) |
| 17 | ZONA6, ZONA7 플러터: 날개와 동체 (마하 0.7 ~ 1.2) | 2순위 타 해석 | 차이 큼 또는 일부만 비교 | [README](17_flutter_supersonic_complex_crop/README.md) | [PPT](17_flutter_supersonic_complex_crop/17_flutter_supersonic_complex_crop.pptx) |
| 113 | 피스톤 이론 판 플러터 (PK): 사방 단순지지 정사각형 판, 초음속 | 2순위 타 해석 | 대체로 일치 | [README](113_flutter_panel_piston_tnd3171/README.md) | [PPT](113_flutter_panel_piston_tnd3171/113_flutter_panel_piston_tnd3171.pptx) |
| 115 | 초음속 플러터: Mach box / ZONA51 패널 (M 1.3)과 피스톤 이론 (M 3.0), 후퇴각 판 날개 | 1순위 실험 | 차이 큼 또는 일부만 비교 | [README](115_flutter_swept_plate_supersonic_machbox_piston/README.md) | [PPT](115_flutter_swept_plate_supersonic_machbox_piston/115_flutter_swept_plate_supersonic_machbox_piston.pptx) |
| 83 | TSD 비정상 압력: 초임계 익형 | 1순위 실험 | 차이 큼 또는 일부만 비교 | [README](83_unsteady_pressure_bscw/README.md) | [PPT](83_unsteady_pressure_bscw/83_unsteady_pressure_bscw.pptx) |
| 118 | DLM 일반화 공력 행렬 Q(k) (비정상 공력) | 2순위 타 해석 | 대체로 일치 | [README](118_unsteady_aero_gaf_bah_dlm/README.md) | [PPT](118_unsteady_aero_gaf_bah_dlm/118_unsteady_aero_gaf_bah_dlm.pptx) |
| 120 | UVLM 비정상 공력 (급출발 양력 증가, 유한 날개) | 3순위 해석해 | 대체로 일치 | [README](120_unsteady_aero_uvlm_indicial/README.md) | [PPT](120_unsteady_aero_uvlm_indicial/120_unsteady_aero_uvlm_indicial.pptx) |
| 47 | TSD 정상 공력 압력 (3차원 천음속 날개) | 1순위 실험 | 차이 큼 또는 일부만 비교 | [README](47_steady_pressure_tsd_wing_tm4227/README.md) | [PPT](47_steady_pressure_tsd_wing_tm4227/47_steady_pressure_tsd_wing_tm4227.pptx) |
| 20 | 이산 돌풍 하중: 시간 영역 해석 | 2순위 타 해석 | 일치 | [README](20_gust_discrete_simple_ha146a/README.md) | [PPT](20_gust_discrete_simple_ha146a/20_gust_discrete_simple_ha146a.pptx) |
| 21 | 이산 돌풍 하중: 유연 수송기 전기체 | 2순위 타 해석 | 대체로 일치 | [README](21_gust_discrete_complex_dc3_h23/README.md) | [PPT](21_gust_discrete_complex_dc3_h23/21_gust_discrete_complex_dc3_h23.pptx) |
| 22 | 연속 돌풍 응답: 응답 크기, RMS, 영점 통과 빈도 | 2순위 타 해석 | 일치 | [README](22_gust_continuous_simple_bah_monpnt3/README.md) | [PPT](22_gust_continuous_simple_bah_monpnt3/22_gust_continuous_simple_bah_monpnt3.pptx) |
| 23 | 연속 돌풍 하중: 유연 수송기 전기체 | 2순위 타 해석 | 대체로 일치 | [README](23_gust_continuous_complex_dc3/README.md) | [PPT](23_gust_continuous_complex_dc3/23_gust_continuous_complex_dc3.pptx) |
| 24 | 이산 돌풍: 강체 모형의 최대 가속도 | 1순위 실험 | 차이 큼 또는 일부만 비교 | [README](24_gust_discrete_experiment/README.md) | [PPT](24_gust_discrete_experiment/24_gust_discrete_experiment.pptx) |
| 25 | 최악 돌풍 (매치드 필터, 2차원 단면) | 2순위 타 해석 | 차이 큼 또는 일부만 비교 | [README](25_gust_matched_filter_section_kanda_dowell/README.md) | [PPT](25_gust_matched_filter_section_kanda_dowell/25_gust_matched_filter_section_kanda_dowell.pptx) |
| 30 | 보조익 롤 기동: 롤률, 조종 효율, 시간 응답 | 2순위 타 해석 | 일치 | [README](30_maneuver_simple_ha146b/README.md) | [PPT](30_maneuver_simple_ha146b/30_maneuver_simple_ha146b.pptx) |
| 31 | 기동 하중: 유연 수송기 전기체의 단면 하중 | 2순위 타 해석 | 대체로 일치 | [README](31_maneuver_complex_dc3/README.md) | [PPT](31_maneuver_complex_dc3/31_maneuver_complex_dc3.pptx) |
| 32 | 충격 하중 과도 응답 (공력 포함, 시간 영역) | 2순위 타 해석 | 차이 큼 또는 일부만 비교 | [README](32_transient_tip_impulse_ha146e/README.md) | [PPT](32_transient_tip_impulse_ha146e/32_transient_tip_impulse_ha146e.pptx) |
| 33 | 조종면 가진 주파수 응답 (공력 포함) | 2순위 타 해석 | 차이 큼 또는 일부만 비교 | [README](33_frequency_response_bah_aileron_ha146d/README.md) | [PPT](33_frequency_response_bah_aileron_ha146d/33_frequency_response_bah_aileron_ha146d.pptx) |
| 40 | 정적 트림: 1 g 수평 비행의 받음각과 승강타 | 2순위 타 해석 | 일치 | [README](40_trim_static_ha144a_sol144/README.md) | [PPT](40_trim_static_ha144a_sol144/40_trim_static_ha144a_sol144.pptx) |
| 41 | 정적 트림: 정상 롤 | 2순위 타 해석 | 일치 | [README](41_trim_steady_roll_ha144d_sol144/README.md) | [PPT](41_trim_steady_roll_ha144d_sol144/41_trim_steady_roll_ha144d_sol144.pptx) |
| 42 | 정적 트림: 유연 수송기의 하중배수별 받음각 | 2순위 타 해석 | 일치 | [README](42_trim_complex_dc3_sol144/README.md) | [PPT](42_trim_complex_dc3_sol144/42_trim_complex_dc3_sol144.pptx) |
| 43 | 정적 트림과 안정 미계수: 펄업과 롤 | 2순위 타 해석 | 일치 | [README](43_trim_ha200ad_aerobeam_nx/README.md) | [PPT](43_trim_ha200ad_aerobeam_nx/43_trim_ha200ad_aerobeam_nx.pptx) |
| 44 | 강체 전기체의 양력, 피칭 모멘트와 꼬리 기여 | 1순위 실험 | 차이 큼 또는 일부만 비교 | [README](44_trim_experiment_full_aircraft/README.md) | [PPT](44_trim_experiment_full_aircraft/44_trim_experiment_full_aircraft.pptx) |
| 45 | 정적 트림: 셸 FE 구조의 전익기 | 2순위 타 해석 | 차이 큼 또는 일부만 비교 | [README](45_trim_complex_bwb_sol144/README.md) | [PPT](45_trim_complex_bwb_sol144/45_trim_complex_bwb_sol144.pptx) |
| 46 | 정적 공탄성 응답: 유연 날개의 양력과 끝 처짐 | 1순위 실험 | 차이 큼 또는 일부만 비교 | [README](46_static_aeroelastic_wing_experiment/README.md) | [PPT](46_static_aeroelastic_wing_experiment/46_static_aeroelastic_wing_experiment.pptx) |
| 50 | 정적 발산: 전진익 평판 (고정 장치의 유연성 포함) | 1순위 실험 | 대체로 일치 | [README](50_divergence_static_nasa_tp1685/README.md) | [PPT](50_divergence_static_nasa_tp1685/50_divergence_static_nasa_tp1685.pptx) |
| 52 | 정적 발산: 전진익의 전진각별 동압 | 1순위 실험 | 차이 큼 또는 일부만 비교 | [README](52_divergence_static_tn1680/README.md) | [PPT](52_divergence_static_tn1680/52_divergence_static_tn1680.pptx) |
| 51 | 조종면 효율과 역전: 보조익 롤 모멘트 | 1순위 실험 | 차이 큼 또는 일부만 비교 | [README](51_control_reversal_tn2563/README.md) | [PPT](51_control_reversal_tn2563/51_control_reversal_tn2563.pptx) |
| 60 | ASE 개루프 플러터: 2차원 단면 | 1순위 실험 | 대체로 일치 | [README](60_ase_icas_pitch_plunge_open_loop/README.md) | [PPT](60_ase_icas_pitch_plunge_open_loop/60_ase_icas_pitch_plunge_open_loop.pptx) |
| 61 | ASE 폐루프: 플러터 억제 제어의 안정 여유 | 1순위 실험 | 차이 큼 또는 일부만 비교 | [README](61_ase_closed_loop_bact/README.md) | [PPT](61_ase_closed_loop_bact/61_ase_closed_loop_bact.pptx) |
| 62 | ASE 폐루프: 상태공간 제어기의 플러터 억제 | 2순위 타 해석 | 일치 | [README](62_ase_closed_loop_goland_flutterwing/README.md) | [PPT](62_ase_closed_loop_goland_flutterwing/62_ase_closed_loop_goland_flutterwing.pptx) |
| 63 | 서보 공탄성 안정성 (조종 루프 포함, 미사일) | 2순위 타 해석 | 차이 큼 또는 일부만 비교 | [README](63_ase_missile_servoelastic_ha110a_ha145j/README.md) | [PPT](63_ase_missile_servoelastic_ha110a_ha145j/63_ase_missile_servoelastic_ha110a_ha145j.pptx) |
| 64 | 제어기 설계 (LQR, 플러터 억제) | 2순위 타 해석 | 대체로 일치 | [README](64_ase_control_synthesis_edwards1977/README.md) | [PPT](64_ase_control_synthesis_edwards1977/64_ase_control_synthesis_edwards1977.pptx) |
| 70 | 유격 LCO: 2차원 단면의 플러터 속도와 LCO | 1순위 실험 | 차이 큼 또는 일부만 비교 | [README](70_freeplay_section_vasconcellos2016/README.md) | [PPT](70_freeplay_section_vasconcellos2016/70_freeplay_section_vasconcellos2016.pptx) |
| 71 | 유격 LCO: 3차원 전가동 꼬리날개 | 1순위 실험 | 비교 불가 | [README](71_freeplay_3d_allmovable_tail/README.md) | [PPT](71_freeplay_3d_allmovable_tail/71_freeplay_3d_allmovable_tail.pptx) |
| 72 | 유격 LCO: 뿌리에 힌지가 있는 3차원 후퇴익 | 2순위 타 해석 | 비교 불가 | [README](72_freeplay_3d_root_pivot_wing_vs_zaero/README.md) | [PPT](72_freeplay_3d_root_pivot_wing_vs_zaero/72_freeplay_3d_root_pivot_wing_vs_zaero.pptx) |
| 73 | 유격 LCO: 2차원 단면의 진폭, 주파수, 시작 속도 | 1순위 실험 | 차이 큼 또는 일부만 비교 | [README](73_freeplay_section_lco_experiment/README.md) | [PPT](73_freeplay_section_lco_experiment/73_freeplay_section_lco_experiment.pptx) |
| 80 | whirl 플러터: 프로펠러 | 1순위 실험 | 차이 큼 또는 일부만 비교 | [README](80_whirl_forward_prop_tnd1807/README.md) | [PPT](80_whirl_forward_prop_tnd1807/80_whirl_forward_prop_tnd1807.pptx) |
| 81 | whirl 플러터: 플랩 힌지가 있는 프로프로터 | 1순위 실험 | 차이 큼 또는 일부만 비교 | [README](81_whirl_proprotor_tp1047/README.md) | [PPT](81_whirl_proprotor_tp1047/81_whirl_proprotor_tp1047.pptx) |
| 82 | whirl 플러터: 날개 모드 위 틸트로터 프로프로터 (블레이드 lag, 회전수 자유도, 날개 공력) | 1순위 실험 | 차이 큼 또는 일부만 비교 | [README](82_whirl_tiltrotor_wing_tnd7677/README.md) | [PPT](82_whirl_tiltrotor_wing_tnd7677/82_whirl_tiltrotor_wing_tnd7677.pptx) |
| 84 | 지상 공진 (블레이드 리드래그 + 기체 지지, 진공) | 1순위 실험 | 대체로 일치 | [README](84_ground_resonance_lag_bousman_vacuum/README.md) | [PPT](84_ground_resonance_lag_bousman_vacuum/84_ground_resonance_lag_bousman_vacuum.pptx) |

## 외부 기준이 없거나 부족한 기능

| 기능 | 현재 상태 | 이유 | 필요한 자료 |
|---|---|---|---|
| 천음속 전기체 플러터 (충격파와 감쇠 저하 포함) | 부분 비교. 엔진 나셀이 달린 날개의 풍동 실험을 마하 0.907까지 선형 DLM으로 비교했다 (#18). 전투기 전기체는 다른 코드와 비교했다 (#16). | 공개된 전기체 천음속 플러터 실험 가운데 구조 모드와 시험점을 함께 주는 자료를 찾지 못했다. 천음속에서 플러터 속도가 떨어지는 구간은 선형 DLM으로 계산되지 않고, FLAAP의 TSD 해석은 날개 하나만 다룬다. | 동체와 꼬리날개가 있는 모형의 모드 형상, 일반화 질량, 마하별 플러터 동압 (표) |
| 천음속 비정상 압력과 충격파 (점성 포함) | 부분 비교. 플러터 경계는 실험과 8 % 안에서 맞는다 (#12, #19). 초임계 익형의 비정상 압력은 경계층 결합을 넣으면 상대 RMS 17.3 %에서 12.9 %, 위상 12도에서 8도로 줄지만 뒤쪽 시위 x/c 0.5 ~ 0.9는 21 ~ 69 % 다르다 (#83). 정상 압력은 TM-4227 날개와 비교했고 바깥 단면에서 -30 ~ -50 % 다르다 (#47). | #83의 경계층 입력 (Re 3.418e6, 천이 0.075c)은 이 저장소에 원문이 없어 대조하지 못했고, 뒤쪽 시위의 남은 차이는 원인을 모른다. #47 바깥 단면의 차이는 앞전 와류로 보인다 (유력한 후보). | Re와 천이 위치의 원문 (NTRS 20150006027 표 4, BSCW 개요 문서). 같은 조건을 계산한 Euler와 Navier-Stokes 결과 |
| 초음속 전기체 플러터 | 다른 코드와만 비교 (#17). 날개와 동체 모형의 마하 0.7 ~ 1.2 감쇠와 진동수를 ZAERO 출력과 비교했다 (맞춤 마하수 +1.9 %, 감쇠 부호 35 / 35). 후퇴 평판 날개의 초음속 플러터는 풍동 시험과 비교했다 (#115, 마하 1.3은 +23 %로 Nastran도 같은 정도로 벗어남). 패널 플러터는 다른 코드와 해석해와 비교했다 (#113). | 전기체 실험이 없다. 비교한 형상은 날개와 원통 동체뿐이고, 꼬리와 외장물이 있는 전기체의 초음속 자료는 찾지 못했다. 모드 1, 2의 감쇠 크기 차이의 원인은 모른다. | 초음속 전기체 또는 날개-동체 모형의 플러터 풍동 실험 (구조 모드 포함) |
| 날개에 달린 틸트로터의 whirl flutter | 일부. 고정 파일론 위의 프로프로터는 실험과 비교했다 (#81). FLAAP 로터에 리드래그와 회전수 자유도를 넣었고, 진공 지상 공진(재생 lag와 몸체의 합체)은 실험과 비교했다 (#84, 시작 회전수 +2.9 %). | 찾은 날개-로터 실험 (NASA TN D-7677)은 안정한 구간의 감쇠만 작은 그림으로 주고 플러터 경계에 이르지 않았다 (#82). 공기 중 지상 · 공중 공진 실험과의 비교는 하지 않았다. 블레이드는 강체 (힌지)이다. | 플러터 경계를 숫자로 준 날개와 로터 결합 실험. 공기 중 공중 공진 실험. 탄성 블레이드 모델 |
| 3차원 유격 LCO | 비교했으나 결론을 낼 수 없음 (#71, #72). 2차원 유격은 실험과 비교했다 (#73). | 두 자료 모두 결과를 좌우하는 입력이 빠져 있다. #71은 꼬리날개의 무게중심과 관성, #72는 힌지 위치이다. 빠진 값을 읽기 오차 안에서 바꾸면 LCO가 생기기도 하고 없어지기도 한다. 2026-12-22에 다시 찾은 공개 3차원 시험 (Ai 외, Aerospace 2023, 10(5), 434 전가동 꼬리날개; Fichera와 Ricci, J. Aircraft 2015 T-tail; Fonzi와 Ricci, AIAA J. 2025와 학위논문; Sun 외, Int. J. Aerospace Eng. 2022 보조익 유격 날개)도 열어 본 범위에서는 움직이는 면의 무게중심, 관성, 모드 형상 가운데 일부가 없거나 원문을 열 수 없었다. | 질량, 무게중심, 관성, 힌지 위치를 모두 적은 3차원 유격 실험 (후보: Fonzi 학위논문, Fichera와 Ricci 2015 원문) |
| 전기체 플러터, 돌풍, 트림 실험 (유연 비행기) | 부분 비교. 무미익기의 자유비행 플러터 (#15), 풍동 돌풍 모형 (#24), 강체 모형의 공력 (#44)을 비교했다. 유연 비행기의 하중은 다른 코드와 비교했다 (#21, #23, #31). | 유연 비행기의 구조 모델과 비행 시험 하중을 함께 공개한 자료가 없다. | 구조 모델, 질량 분포, 비행 조건, 측정 하중이 모두 있는 비행 또는 풍동 시험 |
| 플러터 억제 제어 (폐루프 경계) | 부분 비교 (#61). 개루프 플러터와 이득 한계를 실험과 비교했다. | 풍동 시험은 시설 한계에서 멈춰 폐루프 플러터 동압의 아래 한계만 알 수 있다. 폐루프 값의 비교는 다른 코드와만 했다 (#62, #63). | 폐루프 플러터에 실제로 도달한 시험과 그 제어기의 수식 |
| 비선형 UVLM (자유 후류, 큰 움직임) | 선형 범위만 외부와 비교. UVLM 플러터는 다른 해석 (#119), 유한 날개의 급출발 · 돌풍 양력 증가는 해석해 (#120)와 비교했다. | 자유 후류와 큰 움직임은 입력 파일과 기준 수치를 함께 공개한 자료를 정하지 못했다. 유한 날개 비정상 공력의 실험 기준도 없다 (#118, #120은 다른 코드와 해석해). | 큰 받음각 또는 큰 진폭 날개의 비정상 하중 실험과 형상 |
| 과도 응답 (외력, 장착물 분리) | 부분. 날개 끝 충격 하중의 과도 응답은 MSC Nastran과 비교했다 (#32, limited). 주파수 응답은 MSC Nastran과 비교했다 (#33, 0 Hz 줄 제외 3.4 % 이내). | 실험이 없다. 입력이 공개된 장착물 분리 응답 자료를 찾지 못했다. #33의 0 Hz 줄 (자유 롤 모델)은 Nastran이 어떻게 만드는지 몰라 맞추지 못했다. | 분리 전후의 질량, 분리력, 응답 기록. 주파수 응답 실험 (가진기 시험) |
| 제어기 합성 (LQR, LQG, H-infinity)과 불확실성 전파 | LQR 설계는 원 논문의 해석과 비교했다 (#64, Edwards 1977). 최악 돌풍(매치드 필터)은 2차원 단면에서 다른 해석과 비교했다 (#25, limited). 불확실성 전파는 자체 일관성만 확인했다 (91_uq). | 불확실성 분포의 결과 숫자를 공개한 같은 조건의 자료를 찾지 못했다. #25의 기준 보고서는 돌풍 필터 식이 모호해 추정 입력으로 비교했다. 3차원 날개의 매치드 필터 기준은 없다. | 공개된 공탄성 모델의 플러터 속도 분포. 3차원 날개의 최악 돌풍 하중 결과 |
| 날개-몸체 공력 간섭 | 다른 코드와 비교 (#63). 몸체는 원천 패널 또는 가는 몸체 이론 (body_method slender). | FLAAP에는 Nastran의 간섭 요소 (몸체와 날개의 상호 유도)가 없다. 미사일 짧은 주기 근 주파수가 +8 ~ +30 % 다르고, 같은 몸체에서 간섭 처리만 바꿔도 -57 ~ +18 %로 변한다 (#63). | 몸체-날개 간섭 이론 (Nastran 간섭 요소에 해당) 구현과 날개-몸체 모형의 압력 실험 |
| 쉘 요소 응력과 전단력 | 부분 (#03). 변위, von Mises 최대, 굽힘 모멘트는 Nastran과 3 ~ 13 % 안. | 요소별 횡전단력 QX, QY는 Nastran과 +9 ~ +228 % 다르다 (유력한 후보: 요소 내 분포 계산 방식). CTRIA3의 Qx, Qy와 질량 보간, 복합재 THETA / MCID 축과 Nastran 요소 축의 차이는 비교하지 않았다. | 쉘 횡전단 회복 방식 정리 후 같은 덱으로 다시 비교 |
| Nastran 입력 가운데 FLAAP이 읽지 않는 것 | 해당 없음 (기능 없음). | CAERO3 / CAERO5 패널, ASET1 (Guyan 축소), HA145D의 조종면 strip (CAOC / GAPOC), KE 플러터 방법은 FLAAP에 없다. 해당 MSC 예제 (HA145D 등)는 비교하지 못했다 (#116). | 필요하면 해당 카드와 방법 구현 |

## 다시 만들기

```
python FLAAP_main.py --config validation/<사례>/input/<설정>.txt   # 사례 실행
python -X utf8 validation/report.py                                # 이 표와 REPORT.md
```

번호 앞자리: 1 플러터와 비정상 공력, 2 돌풍, 3 기동, 4 트림과 정적 응답, 5 발산과 역전, 6 ASE, 7 유격, 8 whirl, 9 기능 예제(비교 기준 없음).
`research/`에는 기준 자료 조사와 작업 기록이 있다. 날짜가 붙은 폴더는 이전 작업의 기록이며 현재 검증 목록이 아니다.
