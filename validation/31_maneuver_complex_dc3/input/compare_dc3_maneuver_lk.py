"""DC-3 maneuver loads: FLAAP against the LoadsKernel numeric station loads (ref_maneuver_loadskernel.csv: own run of the
public model, nearest-neighbour spline as published; ..._rbf_spline.csv: the same run with the RBF spline).
Rows 1..5 of the csv = trim cases of jcl_dc3_maneuvers.py: level, pushdown, pullup, roll right, roll left.
The mean of the left and right wing is compared where the case is symmetric; LoadsKernel's own spline is not symmetric."""
import csv
import pathlib
import sys
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from flaap.io.results_txt import read_result  # noqa: E402

CASES = ["level", "pushdown", "pullup", "roll_right", "roll_left"]


def load(name):
    R = {}
    for r in csv.DictReader(open(HERE / name)):
        R[(int(r["row"]), r["station"])] = {c: float(r[c]) for c in ("Fz", "Mx", "My")}
    i0 = min(k[0] for k in R)
    return {(k[0] - i0, k[1]): v for k, v in R.items()}


def main():
    nn, rbf = load("ref_maneuver_loadskernel.csv"), load("ref_maneuver_loadskernel_rbf_spline.csv")
    out = ["case        comp  root FLAAP    root LK     diff %   all 32 stations, % of the largest value: FLAAP-LK rms / worst   LK(RBF)-LK(NN) rms / worst"]
    for i, c in enumerate(CASES):
        F = {(x["monitor"], x["component"]): x["total"] for x in read_result(str(HERE.parent / f"output/run_dc3_{c}/monitors_trim.txt"))["values"]}
        for comp in ("Mx", "Fz", "My"):
            st = sorted({k[1] for k in nn})
            sg = np.array([-1.0 if (comp == "Mx" and s[1] == "L") else 1.0 for s in st])
            a, b, r = (np.array(x) * sg for x in ([F[(s, comp)] for s in st], [nn[(i, s)][comp] for s in st], [rbf[(i, s)][comp] for s in st]))
            m = np.abs(b).max()
            rt = [st.index("WR01"), st.index("WL01")]
            e, f = 100 * (a - b) / m, 100 * (r - b) / m
            j, k = np.abs(e).argmax(), np.abs(f).argmax()
            out.append(f"{c:11s} {comp}  {a[rt].mean():11.5g} {b[rt].mean():11.5g}  {100 * (a[rt].mean() / b[rt].mean() - 1):+7.2f}    "
                       f"{np.sqrt((e ** 2).mean()):5.2f} / {e[j]:+6.2f} ({st[j]})      {np.sqrt((f ** 2).mean()):5.2f} / {f[k]:+6.2f} ({st[k]})")
    print("\n".join(out))
    (HERE.parent / "output/comparison_dc3_maneuver_loadskernel.txt").write_text("\n".join(out) + "\n", encoding="utf-8")


main()
