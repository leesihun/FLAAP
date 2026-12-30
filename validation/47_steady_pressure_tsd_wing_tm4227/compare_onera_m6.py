"""Second sub-item: FLAAP TSD steady Cp of the ONERA M6 wing, test 2308 (M 0.8395, alpha 3.06 deg) vs experiment.

Reads   output/onera_m6_M08395_a306/tsd_steady.txt  (run of input/onera_m6/config_onera_m6_M08395_a306.txt)
        input/onera_m6/reference_onera_m6_test2308_cp.csv  (ONERAb114.tec line by line = AR-138 Table B1-14;
        Cp, not the -Cp of the .ex files; upper surface z/L > 0)
Writes  output/compare_onera_m6.txt, output/fig_onera_m6_cp.png

Stations y/b as written in ONERAb114.tec; a station outboard of FLAAP's last wing strip (y/b 0.99) is not compared.
Shock: same rules as compare_tm4227.py.

Run:  python -X utf8 validation/47_steady_pressure_tsd_wing_tm4227/compare_onera_m6.py
"""
import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
sys.path.insert(0, str(HERE))
from compare_tm4227 import cp_star_exact, shock, shock_taps  # noqa: E402
from flaap.io.results_txt import read_result  # noqa: E402

C_ROOT, C_TIP, X_TIP_LE, SEMI = 0.8059, 0.45292, 0.69068, 1.1963
MACH, ALPHA = 0.8395, 3.06
RUN = HERE / "output" / "onera_m6_M08395_a306"


def main():
    rows = list(csv.DictReader(open(HERE / "input" / "onera_m6" / "reference_onera_m6_test2308_cp.csv",
                                    encoding="utf-8")))
    ref = {}
    for r in rows:
        surf = "upper" if float(r["z_over_L"]) > 0 else "lower"
        ref.setdefault((float(r["y_over_b"]), surf), []).append((float(r["x_over_L"]), float(r["Cp"])))
    ref = {k: sorted(v) for k, v in ref.items()}
    d = read_result(RUN / "tsd_steady.txt")
    x, y = np.asarray(d["x"], float), np.asarray(d["y"], float)
    xi_all = (x - (X_TIP_LE * y / SEMI)[:, None]) / (C_ROOT + (C_TIP - C_ROOT) * y / SEMI)[:, None]
    cps_t, cps_e = float(d["cp_star"]), cp_star_exact(MACH)
    etas = sorted({k[0] for k in ref})
    lines = ["kind          compare_onera_m6",
             "title         \"TSD steady Cp, ONERA M6 test 2308, FLAAP vs experiment\"",
             "reference     \"AGARD-AR-138 Table B1-14 (page20.pdf) via NPARC ONERAb114.tec\"",
             f"mach          {MACH}", f"alpha_deg     {ALPHA}", f"CL_flaap      {float(d['CL']):.4f}",
             "", "table stations",
             "  y_b  surface  n_taps  rms_dcp  mean_dcp  max_dcp  x_c_at_max  cn_flaap  cn_exp  shock_flaap  shock_exp  "
             "exp_x0  exp_x1"]
    curves = {}
    for eta in etas:
        ys = eta * SEMI
        if ys > y[-1]:
            lines.append(f"  {eta:.2f}  -  0  -  -  -  -  -  -  -  -  -  -")
            continue
        j = min(np.searchsorted(y, ys) - 1, y.size - 2)
        w = (ys - y[j]) / (y[j + 1] - y[j])
        xi = (1 - w) * xi_all[j] + w * xi_all[j + 1]
        st = {"upper": (1 - w) * np.asarray(d["cp"], float)[j] + w * np.asarray(d["cp"], float)[j + 1],
              "lower": (1 - w) * np.asarray(d["cp_lower"], float)[j] + w * np.asarray(d["cp_lower"], float)[j + 1]}
        curves[eta] = (xi, st)
        part = {}
        for surf in ("upper", "lower"):
            xe = np.array([p[0] for p in ref[(eta, surf)]])
            ce = np.array([p[1] for p in ref[(eta, surf)]])
            ok = (xe >= xi[0]) & (xe <= xi[-1])
            cf = np.interp(xe[ok], xi, st[surf])
            part[surf] = (xe[ok], ce[ok], cf)
        cn_e = np.trapezoid(part["lower"][1], part["lower"][0]) - np.trapezoid(part["upper"][1], part["upper"][0])
        cn_f = np.trapezoid(part["lower"][2], part["lower"][0]) - np.trapezoid(part["upper"][2], part["upper"][0])
        xe_u = np.array([p[0] for p in ref[(eta, "upper")]])
        ce_u = np.array([p[1] for p in ref[(eta, "upper")]])
        m = xe_u > 0.1
        xs_e, _, b0, b1 = shock_taps(xe_u[m], ce_u[m], cps_e)
        xs_f, _ = shock(xi[xi > 0.1], st["upper"][xi > 0.1], cps_t)
        for surf in ("upper", "lower"):
            xe, ce, cf = part[surf]
            dcp = cf - ce
            k = int(np.argmax(np.abs(dcp)))
            lines.append(f"  {eta:.2f}  {surf}  {xe.size}  {np.sqrt(np.mean(dcp ** 2)):.4f}  {np.mean(dcp):.4f}  "
                         f"{dcp[k]:.4f}  {xe[k]:.4f}  {cn_f:.4f}  {cn_e:.4f}  {xs_f:.4f}  {xs_e:.4f}  {b0:.4f}  "
                         f"{b1:.4f}")
    lines.append("end")
    out = HERE / "output" / "compare_onera_m6.txt"
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print("\n".join(lines))
    figure(curves, ref)


def figure(curves, ref):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    GREEN, GREY = "#0F5C4D", "#8A94A0"
    etas = sorted(curves)
    fig, axs = plt.subplots(2, 3, figsize=(13, 7.6), sharex=True)
    for ax, eta in zip(axs.ravel(), etas):
        xi, st = curves[eta]
        ax.plot(xi, st["upper"], color=GREEN, lw=1.8, label="FLAAP TSD, upper")
        ax.plot(xi, st["lower"], color=GREEN, lw=1.4, ls="--", label="FLAAP TSD, lower")
        up, lo = ref[(eta, "upper")], ref[(eta, "lower")]
        ax.plot([p[0] for p in up], [p[1] for p in up], "o", color=GREY, ms=5, label="experiment, upper")
        ax.plot([p[0] for p in lo], [p[1] for p in lo], "s", mfc="white", mec=GREY, mew=1.3, ms=5,
                label="experiment, lower")
        ax.invert_yaxis()
        ax.grid(alpha=0.3)
        ax.set_xlim(0, 1)
        ax.set_title(f"y/b = {eta:.2f}", fontsize=10)
    for ax in axs[:, 0]:
        ax.set_ylabel("Cp")
    for ax in axs[1]:
        ax.set_xlabel("x/c")
    h, lab = axs[0, 0].get_legend_handles_labels()
    fig.legend(h, lab, loc="lower center", ncol=4, fontsize=9, frameon=False)
    fig.suptitle("ONERA M6 test 2308, M 0.8395, alpha 3.06 deg, Re 11.7e6: FLAAP TSD steady Cp vs wind-tunnel "
                 "experiment\n(AGARD-AR-138 Table B1-14; station y/b 0.99 is outboard of FLAAP's last wing strip)",
                 fontsize=11)
    fig.tight_layout(rect=(0, 0.05, 1, 0.94))
    p = HERE / "output" / "fig_onera_m6_cp.png"
    fig.savefig(p, dpi=130)
    print(p)


if __name__ == "__main__":
    main()
