"""DC-3 von Karman limit turbulence: FLAAP design increment A_bar U_sigma against the LoadsKernel limit-turbulence
run (ref_turbulence_loadskernel.csv) at the 32 monitoring stations.  usage: python compare_turbulence.py [RUN ...]"""
import csv, os, sys
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, *[".."] * 3))
from flaap.io.results_txt import read_result  # noqa: E402

ref = {r["station"]: {c: float(r[c]) for c in ("Fz", "Mx", "My")} for r in csv.DictReader(open(os.path.join(HERE, "ref_turbulence_loadskernel.csv")))}
runs = sys.argv[1:] or ["run_dc3_turbulence", "run_dc3_turbulence_rfa"]
lines = []
for run in runs:
    m = read_result(os.path.join(HERE, "..", "output", run, "monitors_turbulence.txt"))
    st = {(r["monitor"], r["component"]): r for r in m["statistics"]}
    lines.append(f"## {run}: design increment A_bar U_sigma, FLAAP / LoadsKernel (difference)")
    for c in ("Mx", "Fz", "My"):
        d = {}
        for s, v in ref.items():
            f = float(st[(s, c)]["design_increment"])
            d[s] = 100 * (f / v[c] - 1)
            lines.append(f"{s} {c}  {f:12.5g} {v[c]:12.5g}  {d[s]:+7.2f} %   N0 {float(st[(s, c)]['N0']):.3g}")
        i = [x for s, x in d.items() if int(s[2:]) <= 27]
        full = 100 * np.sqrt(np.mean([(d[s] / 100 * ref[s][c]) ** 2 for s in ref])) / max(v[c] for v in ref.values())
        lines.append(f"{c}: mean {np.mean(i):+.2f} %, rms {np.sqrt(np.mean(np.square(i))):.2f} % over stations 01-27; "
                     f"rms of all 32 = {full:.2f} % of the largest value")
open(os.path.join(HERE, "..", "output", "comparison_turbulence.txt"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
print("\n".join(lines))
