"""Write the Isogai Case A configs (true 2-D TSD section, tsd_section2d) for M 0.65 ... 0.80.
modes_2D.txt: the two coupled modes of the case (rigid pitch-plunge, a = -2, mu = 60), normalised for a strip of unit width.
usage: python make_configs.py"""
from pathlib import Path
here = Path(__file__).resolve().parent
KS = "0.001, 0.02, 0.04, 0.06, 0.08, 0.1, 0.13, 0.16, 0.2, 0.25, 0.3, 0.4, 0.55, 0.7, 0.9, 1.2, 1.6"
VARIANTS = {   # name -> (file tag, section file, coefficient line, comment)
    "std": ("", "sections/naca64a010_std_report903.dat", "", "NACA 64A010 section (Report 903 Table III)"),
    "ames": ("ames_", "sections/naca64a010A_ames_measured_tm81221.dat", "",
             "NACA 64A010A section thickness as measured at Ames (TM-81221; thickness only, the measured camber is not used)"),
    "ames_nlr": ("ames_nlr_", "sections/naca64a010A_ames_measured_tm81221.dat", "tsd_coefficients nlr\n",
                 "NACA 64A010A section thickness as measured at Ames (TM-81221; thickness only, the measured camber is not used) and NLR coefficients"),
}
for var, (tag, sect, coef, what) in VARIANTS.items():
  odir = "isogai" if var == "std" else "isogai_" + var
  for m in ("0.65", "0.68", "0.71", "0.74", "0.77", "0.80"):
    (here / f"config_isogai2d_{tag}M{m}.txt").write_text(f"""% Isogai Case A, flutter speed index with a TRUE 2-D TSD section (NASA TM-87708 p.6): a -2, x_alpha 1.8, r_alpha 1.865,
% mu 60, omega_h = omega_alpha = 100 rad/s; chord 1 m, density 1 kg/m^3, b = 0.5; {what},
% mean incidence 1 deg (Fig. 5a).  tsd_section2d: a strip closed by symmetry walls at both span ends (no tip, no aspect ratio).
% Reference: reference_tm87708_table1.txt (another code, 2-D).  Compare with: python ../../compare_isogai.py ../../output/{odir}
% Vf = U / 387.298 (b omega_alpha sqrt(mu)); the hard crossing of mode 1 in flutter_pk.txt.
model          tsd
mode           flutter
title          isogai2d_{tag}M{m}
structure      modal_txt
structure_file modes_2D.txt
nmodes         2
surface1       wing, 0.0, 0.0, 0.0, 1.0, 0.0, 1.0, 0.0, 1.0, 10, 4
symmetry       symmetric
bref           0.5
mach           {m}
k_list         {KS}
density        1.0
velocities     150, 900, 301
damping        0.0
plots          false
tsd_thickness  {sect}
tsd_alpha      1.0
tsd_section2d  true
tsd_ny         2
tsd_nx         60
tsd_nz         30
tsd_z_top      40
tsd_x_up       12
tsd_x_down     20
tsd_n_up       30
tsd_n_down     30
tsd_conservative_thickness true
tsd_flux_scheme eo
{coef}output_dir     ../../output/{odir}/M{m}
""")
