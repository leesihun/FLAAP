"""Write the inputs of case 47 from the transcribed source tables (no number is typed here by hand).

  input/naca64a105_tm4227_table1.dat   NACA 64A-105 section, TM-4227 Table I (pdf p. 8-9), two blocks
                                        (upper LE -> TE, lower LE -> TE), read by tsd_sections
  input/reference_tm4227_cp_M09_Re3.76e6.csv   TM-4227 Fig. 10(c), (d), (e) Cp tables (pdf p. 84, 86, 88), copied
  input/tm4227_table1_naca64a105_theoretical_coords.csv   Table I, copied
  input/onera_m6/...                   ONERA M6 test 2308 (NPARC archive) section and Cp, copied

Run:  python -X utf8 validation/47_steady_pressure_tsd_wing_tm4227/make_inputs.py
"""
import csv
import shutil
from pathlib import Path

HERE = Path(__file__).resolve().parent
SRC = HERE.parent / "research" / "benchmark_search_2026-12-22" / "1_tsd_steady_cp"
INP = HERE / "input"


def main():
    INP.mkdir(exist_ok=True)
    rows = list(csv.DictReader(open(SRC / "tm4227_table1_naca64a105_theoretical_coords.csv", encoding="utf-8")))
    up = [(r["x_over_c"], r["z_over_c"]) for r in rows if r["surface"] == "upper"]
    lo = [(r["x_over_c"], r["z_over_c"]) for r in rows if r["surface"] == "lower"]
    with open(INP / "naca64a105_tm4227_table1.dat", "w", encoding="utf-8", newline="\n") as f:
        f.write("NACA 64A-105 TM-4227 Table I theoretical coordinates\n")
        f.write("# NASA TM-4227 (Chu, Lawing 1990), Table I, pdf pages 8-9 (printed 6-7); transcribed in\n")
        f.write("# validation/research/benchmark_search_2026-12-22/1_tsd_steady_cp/"
                "tm4227_table1_naca64a105_theoretical_coords.csv\n")
        f.write(f"# two blocks: upper surface LE -> TE ({len(up)} points), lower surface LE -> TE ({len(lo)} points)\n")
        f.write("# columns x/c z/c\n")
        for x, z in up:
            f.write(f"{x} {z}\n")
        f.write("\n")
        for x, z in lo:
            f.write(f"{x} {z}\n")
    for name in ("reference_tm4227_cp_M09_Re3.76e6.csv", "tm4227_table1_naca64a105_theoretical_coords.csv",
                 "reference_inputs_topic1.csv"):
        shutil.copy2(SRC / name, INP / name)
    m6 = INP / "onera_m6"
    m6.mkdir(exist_ok=True)
    shutil.copy2(SRC / "reference_onera_m6_test2308_cp.csv", m6 / "reference_onera_m6_test2308_cp.csv")
    for name in ("ONERAb114.tec", "airfoil.txt", "foilmod.txt", "page01.pdf", "page07.pdf", "page20.pdf",
                 "page38.pdf"):
        shutil.copy2(SRC / "onera_m6_nparc" / name, m6 / name)
    # ONERA D (symmetric): airfoil.txt is the half-thickness z(x) of AR-138 Table B1-1 (NPARC ASCII copy); the
    # section file gets the upper block z and the lower block -z.  Streamwise: the tap ordinates Z/L of
    # ONERAb114.tec (station 1, x/L 0.3658: -0.04889) equal these half-thicknesses (0.04893 at x 0.376).
    pts = [ln.split() for ln in (m6 / "airfoil.txt").read_text(encoding="utf-8").splitlines() if ln.strip()]
    with open(m6 / "onera_d_airfoil.dat", "w", encoding="utf-8", newline="\n") as f:
        f.write("ONERA D symmetric section, ONERA M6 wing (AR-138 Table B1-1 via NPARC airfoil.txt)\n")
        f.write("# upper block z = +half thickness, lower block z = -half thickness, x/c leading edge -> trailing edge\n")
        for x, z in pts:
            f.write(f"{x} {z}\n")
        f.write("\n")
        for x, z in pts:
            f.write(f"{x} {-float(z):.7f}\n")
    print("upper", len(up), "lower", len(lo), "onera_d", len(pts))


if __name__ == "__main__":
    main()
