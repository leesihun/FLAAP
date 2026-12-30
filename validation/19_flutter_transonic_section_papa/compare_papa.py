"""Compare the PAPA runs in output/ with the TM-107581 Table 3 flutter dynamic pressure.
usage: python compare_papa.py [output_dir] [coefficients]    (default: ./output, classic)"""
import sys
from pathlib import Path
import numpy as np
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[1]))
from flaap.io.results_txt import read_result
PSF = 47.88025898
out = Path(sys.argv[1]) if len(sys.argv) > 1 else here / "output"
coef = sys.argv[2] if len(sys.argv) > 2 else "classic"
ref = {}
for ln in (here / "input/reference_tm107581_table3.txt").read_text().split("table flutter_boundary")[1].split("end")[0].split("\n")[2:]:
    p = ln.split()
    if len(p) >= 7:
        ref[p[0]] = (float(p[1]), float(p[6]))
errs = []
print(f"{'Mach':>5} {'q exp [psf]':>12} {'q FLAAP [psf]':>14} {'diff %':>8} {'f exp':>7} {'f FLAAP':>8} {'diff %':>8}")
for m, (q_exp, f_exp) in ref.items():
    d = out / f"papa_M{m}_{coef}"
    if not (d / "results.txt").exists():
        print(m, "no result"); continue
    r = read_result(d / "results.txt")
    s = r["summary"]["flutter_pk_boundary"] if "flutter_pk_boundary" in r.get("summary", {}) else None
    if s is None:
        print(m, "no crossing"); continue
    q, f = s["q"] / PSF, s["f_hz"]
    errs.append(100 * (q / q_exp - 1))
    print(f"{m:>5} {q_exp:12.1f} {q:14.2f} {errs[-1]:+8.2f} {f_exp:7.2f} {f:8.3f} {100*(f/f_exp-1):+8.2f}")
if errs:
    print(f"mean absolute percentage error of q: {np.mean(np.abs(errs)):.2f} %")
