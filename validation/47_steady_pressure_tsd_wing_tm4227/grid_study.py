"""Consistency check (not validation): TSD grid convergence of the alpha 5.30 deg case.

Runs input/config_tm4227_M0896_a530.txt with tsd_nx x tsd_ny = 24 x 8, 72 x 16 (chordwise), 48 x 24 (spanwise) and 96 x 24 (both)
(the main run 48 x 16 is output/tm4227_M0896_a530) and writes output/grid_study.txt: CL, upper shock x/c at 2y/b
0.28 / 0.62, section cn at the three stations (FLAAP sampled at the experiment's taps, as in compare_tm4227.py) and
the largest Cp difference of each grid from the main 48 x 16 grid at the stations (x/c 0.05 - 0.95).
The 96 x 24 grid (rerun 2026-12-23, lifting TSD solver with grid sequencing): Newton first stalls at |R|/|R0| 1.6e-2
(7 iterations), the solver restarts from the 48 x 12 coarse-grid solution (10 iterations), interpolates it and converges on
96 x 24 in 5 more iterations (12 iterations counted in the log, CL 0.2578, 1400 s with other jobs running).

Run:  python -X utf8 validation/47_steady_pressure_tsd_wing_tm4227/grid_study.py      (about 25 min with the 96 x 24 grid, 1 thread; existing run folders are reused)
"""
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
sys.path.insert(0, str(HERE))
from compare_tm4227 import ETAS, flaap_station, load_reference, shock  # noqa: E402
from flaap.io.results_txt import read_result  # noqa: E402

CFG = HERE / "input" / "config_tm4227_M0896_a530.txt"
GRIDS = [(24, 8, HERE / "output" / "grid" / "tm4227_M0896_a530_nx24_ny8"),
         (48, 16, HERE / "output" / "tm4227_M0896_a530"),
         (72, 16, HERE / "output" / "grid" / "tm4227_M0896_a530_nx72_ny16"),
         (48, 24, HERE / "output" / "grid" / "tm4227_M0896_a530_nx48_ny24"),
         (96, 24, HERE / "output" / "grid" / "tm4227_M0896_a530_nx96_ny24")]


def main():
    from flaap.launcher import run_config
    for nx, ny, out in GRIDS:
        if not (out / "tsd_steady.txt").is_file():
            run_config(CFG, output_dir=out, verbose=False, overrides={"tsd_nx": nx, "tsd_ny": ny, "plots": False})
    ref = load_reference()
    rows, curves = [], []
    for nx, ny, out in GRIDS:
        d = read_result(out / "tsd_steady.txt")
        res = read_result(out / "results.txt")
        cl = res.get("summary", {}).get("CL", d["CL"]) if isinstance(res, dict) else d["CL"]
        sts = {eta: flaap_station(d, eta) for eta in ETAS}
        cn = []
        for eta in ETAS:
            st = sts[eta]
            v = []
            for surf in ("upper", "lower"):
                pts = [p for p in ref[("10(e)", surf, eta)] if p[2] != "abnormal"]
                xe = np.array([p[0] for p in pts])
                ok = (xe >= st["xi"][0]) & (xe <= st["xi"][-1])
                v.append(np.trapezoid(np.interp(xe[ok], st["xi"], st[surf]), xe[ok]))
            cn.append(v[1] - v[0])
        xs = [shock(sts[e]["xi"][sts[e]["xi"] > 0.15], sts[e]["upper"][sts[e]["xi"] > 0.15], float(d["cp_star"]))[0]
              for e in (0.28, 0.62)]
        rows.append([nx, ny, float(d["CL"]), xs[0], xs[1]] + cn)
        curves.append(sts)
    fine = curves[1]                       # the main grid 48 x 16
    for r, sts in zip(rows, curves):
        dm = 0.0
        for eta in ETAS:
            g = np.linspace(0.05, 0.95, 181)
            for surf in ("upper", "lower"):
                a = np.interp(g, sts[eta]["xi"], sts[eta][surf])
                b = np.interp(g, fine[eta]["xi"], fine[eta][surf])
                dm = max(dm, float(np.max(np.abs(a - b))))
        r.append(dm)
    lines = ["kind          grid_study",
             "title         \"TSD grid convergence, TM-4227 wing, M 0.896, alpha 5.30 deg (consistency, not validation)\"",
             "note          \"cn_eta = integral (Cp_lower - Cp_upper) d(x/c) over the experiment's taps; "
             "max_dcp_vs_main (48 x 16) over x/c 0.05 - 0.95 at the three stations\"",
             "", "table grids",
             "  tsd_nx  tsd_ny  CL  shock_eta028  shock_eta062  cn_eta028  cn_eta062  cn_eta091  max_dcp_vs_main"]
    for r in rows:
        lines.append("  " + "  ".join([str(r[0]), str(r[1])] + [f"{v:.4f}" for v in r[2:]]))
    lines.append("end")
    (HERE / "output" / "grid_study.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
