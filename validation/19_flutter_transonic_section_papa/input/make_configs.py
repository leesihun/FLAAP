"""Write the PAPA flutter configs (one per test Mach) from reference_tm107581_table3.txt.
The tunnel speed V and sound speed a of the experiment are kept; the density is swept (60 ... 230 psf) so the neutral
dynamic pressure is a result, never an input.  usage: python make_configs.py [--coefficients classic|ames|nlr]"""
import sys
from pathlib import Path
here = Path(__file__).resolve().parent
ft, psf = 0.3048, 47.88025898
coef = "classic"
if "--coefficients" in sys.argv:
    coef = sys.argv[sys.argv.index("--coefficients") + 1]
text = (here / "reference_tm107581_table3.txt").read_text().split("table flutter_boundary")[1].split("end")[0].split("\n")[2:]
for ln in text:
    p = ln.split()
    if len(p) < 7:
        continue
    mach, a, v = p[0], float(p[2]) * ft, float(p[3]) * ft
    pairs = ", ".join(f"{v:.9f}, {2 * q * psf / v ** 2:.12g}" for q in range(60, 231, 2))
    (here / f"config_papa_M{mach}.txt").write_text(f"""% NACA 0012 pitch-plunge flutter, NASA TM-107581 Table 3 point M {mach} (TSD GAFs, PK method).
% Fixed tunnel speed and sound speed, density swept: the flutter dynamic pressure is the PK crossing (compare with the table).
% TSD: finite-volume thickness (tsd_conservative_thickness) + Engquist-Osher flux, classic coefficients, 24 x 10 x 22 grid.
% Compare with:  python ../compare_papa.py ../output
model flutter
mode pk
title PAPA TM-107581 M {mach} TSD
structure modal_txt
structure_file papa_modes.txt
nmodes 2
symmetry symmetric
surface1 wing, 0, 0, 0, .4064, 0, .8128, 0, .4064, 10, 12
spline ips
bref .2032
mach {mach}
speed_of_sound {a:.10g}
sweep pairs
pair_type density
sweep_pairs {pairs}
aero_method tsd
tsd_thickness naca0012
tsd_conservative_thickness true
tsd_flux_scheme eo
tsd_edge_quadrature true
tsd_coefficients {coef}
k_list 0.005,0.012,0.016,0.019,0.022,0.025,0.03,0.04,0.05,0.06,0.075,0.1
damping_type g
mode_damping 0.0024,0.0024
plots false
verbose false
output_dir ../output/papa_M{mach}_{coef}
""")
print("written")
