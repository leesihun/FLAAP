"""Compare the FLAAP TSD steady Cp of the TM-4227 wing with the experiment (TM-4227 Fig. 10(c), (d), (e)).

Reads   output/tm4227_<case>/tsd_steady.txt  (FLAAP runs of input/config_tm4227_*.txt)
        input/reference_tm4227_cp_M09_Re3.76e6.csv  (experiment, pdf p. 84 / 86 / 88)
Writes  output/compare_tm4227.txt  (config grammar: per tap, per station, shock positions)
        output/fig_tm4227_cp.png   (Cp vs x/c, 3 alphas x 3 stations)

FLAAP Cp at a station: the solver's wing strips are linearly interpolated in span at the station's span position
y = eta * 2.76 in (TM-4227: 2y/b based on a semispan of 2.76 in, pdf p. 4), then in x/c at each tap.  Taps ahead
of the first or behind the last FLAAP wing node are not compared (listed with flaap = nan).  The lower-surface tap
at eta 0.28, x/c 0.2753 is flagged "abnormal pressure level" in TM-4227 and is left out of the statistics.

Shock position: the same rule as FLAAP's solver (flaap.aero.tsd_lifting.shock_positions): a recompression through
the sonic Cp, placed at the midpoint of the steepest interval.  Experiment: exact isentropic Cp* at the test Mach and
the tap intervals; FLAAP: the TSD sonic Cp of the run and the interpolated station curve.

Run:  python -X utf8 validation/47_steady_pressure_tsd_wing_tm4227/compare_tm4227.py [run suffix]
"""
import csv
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1]))
from flaap.io.results_txt import read_result  # noqa: E402
from flaap.aero.tsd_lifting import shock_positions  # noqa: E402

IN2M = 0.0254
C_ROOT, C_TIP = 5.697 * IN2M, 1.814 * IN2M            # TM-4227 Fig. 2 (pdf p. 34)
X_TIP_LE, SEMI = 2.482 * IN2M, 2.754 * IN2M            # tip LE relative to root LE; fairing to tip
SEMI_STATIONS = 2.76 * IN2M                            # 2y/b based on 2.76 in (pdf p. 4)
CASES = [("10(c)", "tm4227_M0892_a020", 0.892, 0.20, "pdf p. 84"),
         ("10(d)", "tm4227_M0907_a204", 0.907, 2.04, "pdf p. 86"),
         ("10(e)", "tm4227_M0896_a530", 0.896, 5.30, "pdf p. 88")]
ETAS = (0.28, 0.62, 0.91)
GAMMA = 1.4


def cp_star_exact(m, g=GAMMA):
    return 2.0 / (g * m * m) * (((2.0 + (g - 1.0) * m * m) / (g + 1.0)) ** (g / (g - 1.0)) - 1.0)


def load_reference():
    rows = list(csv.DictReader(open(HERE / "input" / "reference_tm4227_cp_M09_Re3.76e6.csv", encoding="utf-8")))
    ref = {}
    for r in rows:
        key = (r["figure"], r["surface"], float(r["eta_2y_over_b"]))
        ref.setdefault(key, []).append((float(r["x_over_c_local"]), float(r["Cp"]), r["flag"]))
    return {k: sorted(v) for k, v in ref.items()}


def flaap_station(d, eta):
    """Upper / lower Cp of the FLAAP run at the span station eta (2y/b), on FLAAP's chord fractions."""
    x, y = np.asarray(d["x"], float), np.asarray(d["y"], float)
    xle = X_TIP_LE * y / SEMI
    c = C_ROOT + (C_TIP - C_ROOT) * y / SEMI
    xi = (x - xle[:, None]) / c[:, None]
    ys = eta * SEMI_STATIONS
    j = min(np.searchsorted(y, ys) - 1, y.size - 2)
    w = (ys - y[j]) / (y[j + 1] - y[j])
    out = {}
    for s, key in (("upper", "cp"), ("lower", "cp_lower")):
        cp = np.asarray(d[key], float)
        out[s] = (1 - w) * cp[j] + w * cp[j + 1]
    out["xi"] = (1 - w) * xi[j] + w * xi[j + 1]
    out["spread_xi"] = float(np.max(np.abs(xi[j] - xi[j + 1])))
    return out


def shock(xi, cp, cps):
    xs, jump = shock_positions(np.asarray(xi, float)[None, :], np.asarray(cp, float)[None, :], cps)
    return float(xs[0]), float(jump[0])


def shock_taps(xi, cp, cps):
    """Experiment: recompression through Cp* between two taps; the shock is the tap interval with the steepest
    Cp gradient among the interval of the crossing, the one before and the one after (taps are not uniform, so
    the gradient and not the Cp step decides).  -> (x mid, Cp rise over the interval, x0, x1)."""
    xi, cp = np.asarray(xi, float), np.asarray(cp, float)
    best = (0.0, np.nan, 0.0, np.nan, np.nan)
    for i in np.nonzero((cp[:-1] < cps) & (cp[1:] >= cps))[0]:
        for k in range(max(i - 1, 0), min(i + 2, xi.size - 1)):
            g = (cp[k + 1] - cp[k]) / (xi[k + 1] - xi[k])
            if g > best[0]:
                best = (g, 0.5 * (xi[k] + xi[k + 1]), cp[k + 1] - cp[k], xi[k], xi[k + 1])
    return best[1:]


def main(suffix=""):
    ref = load_reference()
    lines = ["kind          compare_tm4227",
             "title         \"TSD steady Cp, TM-4227 wing, FLAAP vs experiment\"",
             "reference     \"NASA TM-4227 (Chu, Lawing 1990) Fig. 10(c) pdf p. 84, 10(d) p. 86, 10(e) p. 88; "
             "Table VI pdf p. 32\"",
             "note          \"dcp = FLAAP - experiment; taps outside FLAAP's wing nodes and the abnormal tap "
             "(eta 0.28 lower x/c 0.2753) are not in rms / max; cn_taps = integral (Cp_lower - Cp_upper) d(x/c) over "
             "the tap range (both from the same taps)\""]
    taps, stats, shocks, curves = [], [], [], {}
    for fig, run, mach, alpha, page in CASES:
        d = read_result(HERE / "output" / (run + suffix) / "tsd_steady.txt")
        cps_t = float(d["cp_star"])
        cps_e = cp_star_exact(mach)
        for eta in ETAS:
            st = flaap_station(d, eta)
            xi = st["xi"]
            lo_ok, hi_ok = xi[0], xi[-1]
            curves[(fig, eta)] = (st, ref[(fig, "upper", eta)], ref[(fig, "lower", eta)])
            part = {}
            for surf in ("upper", "lower"):
                pts = ref[(fig, surf, eta)]
                xe = np.array([p[0] for p in pts])
                ce = np.array([p[1] for p in pts])
                ok = (xe >= lo_ok) & (xe <= hi_ok)
                cf = np.where(ok, np.interp(xe, xi, st[surf]), np.nan)
                use = ok & np.array([p[2] != "abnormal" for p in pts])
                for (xx, cc, fl), f_, u in zip(pts, cf, use):
                    taps.append((fig, alpha, eta, surf, xx, cc, f_, f_ - cc if np.isfinite(f_) else np.nan,
                                 "abnormal" if fl == "abnormal" else ("" if u else "outside")))
                dcp = (cf - ce)[use]
                k = int(np.argmax(np.abs(dcp))) if dcp.size else 0
                part[surf] = (xe[use], ce[use], cf[use])
                stats.append([fig, alpha, eta, surf, int(use.sum()), float(np.sqrt(np.mean(dcp ** 2))),
                              float(np.mean(dcp)), float(dcp[k]), float(xe[use][k])])
            # tap-range normal force, both from the same taps
            (xu, cu, fu), (xl, cl, fl) = part["upper"], part["lower"]
            cn_e = np.trapezoid(cl, xl) - np.trapezoid(cu, xu)
            cn_f = np.trapezoid(fl, xl) - np.trapezoid(fu, xu)
            stats[-1] += [cn_f, cn_e]
            stats[-2] += [cn_f, cn_e]
            # shock positions (upper surface)
            xe_u = np.array([p[0] for p in ref[(fig, "upper", eta)]])
            ce_u = np.array([p[1] for p in ref[(fig, "upper", eta)]])
            m = xe_u > 0.15
            xs_e, j_e, b0, b1 = shock_taps(xe_u[m], ce_u[m], cps_e)
            mf = xi > 0.15
            xs_f, j_f = shock(xi[mf], st["upper"][mf], cps_t)
            shocks.append((fig, alpha, eta, xs_f, j_f, xs_e, j_e, b0, b1, cps_t, cps_e))
    lines += ["", "% Cp at every tap (x/c local, TM-4227 tables)", "table taps",
              "  figure  alpha_deg  eta  surface  x_c  cp_exp  cp_flaap  dcp  flag"]
    for t in taps:
        lines.append(f"  {t[0]}  {t[1]:.2f}  {t[2]:.2f}  {t[3]}  {t[4]:.4f}  {t[5]:.4f}  {t[6]:.4f}  {t[7]:.4f}  "
                     f"{t[8] or '-'}")
    lines += ["end", "", "% per station and surface: rms / mean / largest dCp (FLAAP - experiment), cn over the taps",
              "table stations",
              "  figure  alpha_deg  eta  surface  n_taps  rms_dcp  mean_dcp  max_dcp  x_c_at_max  cn_taps_flaap  "
              "cn_taps_exp"]
    for s in stats:
        lines.append(f"  {s[0]}  {s[1]:.2f}  {s[2]:.2f}  {s[3]}  {s[4]}  {s[5]:.4f}  {s[6]:.4f}  {s[7]:.4f}  "
                     f"{s[8]:.4f}  {s[9]:.4f}  {s[10]:.4f}")
    lines += ["end", "", "% upper-surface shock (recompression through Cp*, midpoint of the steepest interval); "
              "experiment: tap bracket x0 - x1", "table shocks",
              "  figure  alpha_deg  eta  xs_flaap  jump_flaap  xs_exp  jump_exp  exp_x0  exp_x1  cp_star_tsd  "
              "cp_star_exact"]
    for s in shocks:
        lines.append("  " + "  ".join([s[0], f"{s[1]:.2f}", f"{s[2]:.2f}"] + [f"{v:.4f}" for v in s[3:]]))
    lines.append("end")
    out = HERE / "output" / f"compare_tm4227{suffix}.txt"
    out.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(out)
    for s in stats:
        print("{} a={:.2f} eta={:.2f} {:5s} n={:2d} rms={:.3f} mean={:+.3f} max={:+.3f}@{:.3f} cn F/E={:.4f}/{:.4f}"
              .format(*s))
    for s in shocks:
        print("shock {} a={:.2f} eta={:.2f} FLAAP {:.3f} (jump {:.3f})  exp {:.3f} (jump {:.3f}) [{:.3f}-{:.3f}]"
              .format(*s[:9]))
    if not suffix:
        figure(curves)


def figure(curves):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    GREEN, GREY, INK = "#0F5C4D", "#8A94A0", "#1F2933"
    fig, axs = plt.subplots(3, 3, figsize=(13, 10.5), sharex=True)
    for i, (fig_id, run, mach, alpha, page) in enumerate(CASES):
        for j, eta in enumerate(ETAS):
            ax = axs[i, j]
            st, up, lo = curves[(fig_id, eta)]
            ax.plot(st["xi"], st["upper"], color=GREEN, lw=1.8, label="FLAAP TSD, upper")
            ax.plot(st["xi"], st["lower"], color=GREEN, lw=1.4, ls="--", label="FLAAP TSD, lower")
            ax.plot([p[0] for p in up], [p[1] for p in up], "o", color=GREY, ms=5, label="experiment, upper")
            ax.plot([p[0] for p in lo if p[2] != "abnormal"], [p[1] for p in lo if p[2] != "abnormal"], "s",
                    mfc="white", mec=GREY, mew=1.3, ms=5, label="experiment, lower")
            ab = [p for p in lo if p[2] == "abnormal"]
            if ab:
                ax.plot([p[0] for p in ab], [p[1] for p in ab], "x", color="#B45309", ms=6,
                        label="tap flagged abnormal")
            ax.invert_yaxis()
            ax.grid(alpha=0.3)
            ax.set_xlim(0, 1)
            ax.set_title(f"M {mach:.3f}, alpha {alpha:.2f} deg, 2y/b = {eta:.2f}", fontsize=10, color=INK)
            if j == 0:
                ax.set_ylabel("Cp")
            if i == 2:
                ax.set_xlabel("x/c")
    h, lab = axs[2, 0].get_legend_handles_labels()
    fig.legend(h, lab, loc="lower center", ncol=5, fontsize=9, frameon=False)
    fig.suptitle("TM-4227 thin wing (NACA 64A-105), Re 3.76e6: FLAAP TSD steady Cp vs wind-tunnel experiment\n"
                 "(experiment: NASA TM-4227 Fig. 10(c), (d), (e), pdf p. 84, 86, 88)", fontsize=11)
    fig.tight_layout(rect=(0, 0.04, 1, 0.95))
    p = HERE / "output" / "fig_tm4227_cp.png"
    fig.savefig(p, dpi=130)
    print(p)


if __name__ == "__main__":
    main(sys.argv[1] if len(sys.argv) > 1 else "")
