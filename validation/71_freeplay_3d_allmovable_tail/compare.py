"""FLAAP versus Tang & Dowell (2016) Fig. 8 and Table 6 for the models A, B, C.  Reads output/runs_<M>/{fig8,table6}_runs.json
(tail_run.py) and input/reference_tang2016_fig8_digitized.csv; writes output/compare.txt and output/figures/*.png."""
import csv
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "output")
MODELS = ("A", "B", "C")
NAMES = {"A": "A_measured", "B": "B_theoryfreq", "C": "C_flutterfit"}
GAPS = (0.1, 0.25, 0.5, 1.0)

ref = list(csv.DictReader(open(os.path.join(HERE, "input", "reference_tang2016_fig8_digitized.csv"))))


def series(panel, kind, gap):
    a = sorted((float(r["U_m_s"]), float(r["value"])) for r in ref
               if r["panel"] == panel and r["kind"] == kind and abs(float(r["delta_deg"]) - gap) < 1e-9)
    return np.array([x for x, _ in a]), np.array([y for _, y in a])


def interp(panel, kind, gap, U):
    x, y = series(panel, kind, gap)
    if U < x.min() - 1e-9 or U > x.max() + 1e-9:
        return float("nan")
    return float(np.interp(U, x, y))


def pct(a, b):
    return float("nan") if not (np.isfinite(a) and np.isfinite(b)) or b == 0 else 100.0 * (a / b - 1.0)


# Table 6 of the paper: theory, test (None = no disappearance; 0 = "0")
T6 = {(1, 0.1): (17, 15.7), (1, 0.25): (None, None), (1, 0.5): (None, None), (1, 1.0): (None, None),
      (2, 0.1): (12, 13.5), (2, 0.25): (16, 14.6), (2, 0.5): (None, None), (2, 1.0): (None, None),
      (4, 0.1): (8, 0), (4, 0.25): (13, 11), (4, 0.5): (16, 14.1), (4, 1.0): (None, None),
      (6, 0.1): (0, 0), (6, 0.25): (10, 0), (6, 0.5): (15, 13), (6, 1.0): (17, 14.7),
      (8, 0.1): (0, 0), (8, 0.25): (0, 0), (8, 0.5): (13.5, 0), (8, 1.0): (15.5, 12)}

lines = ["% FLAAP vs Tang & Dowell 2016 (Aerospace 3(2) 12): Fig. 8 (rms amplitudes) and Table 6.  Percent = FLAAP / reference - 1.",
         "% Fig. 8 reference values come from the vector drawing (reading uncertainty about 1 % of the axis range).",
         "% 'no LCO' = the time marching decays from every start of the list in tail_run.INITS (the paper's LCO exists at all U > 0).", ""]
try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except Exception:                                    # noqa: BLE001
    plt = None
os.makedirs(os.path.join(OUT, "figures"), exist_ok=True)

summary = {}
stats = {}
for M in MODELS:
    f8 = os.path.join(OUT, f"runs_{M}", "fig8_runs.json")
    if not os.path.exists(f8):
        continue
    runs = json.load(open(f8))
    lines.append(f"== model {NAMES[M]}: Fig. 8, alpha0 = 0 and 2 deg, rms root rotation [deg] and rms tip velocity [m/s]")
    lines.append("alpha0 gap   U   | root rms: FLAAP  theory  test(nearest)  %theory | tip vel: FLAAP  theory  %theory | state")
    nlive = 0
    for a0, panel_r, panel_v in ((0.0, "b_root_rotation_alpha0_0", "a_tip_velocity_alpha0_0"),
                                 (2.0, "d_root_rotation_alpha0_2", "c_tip_velocity_alpha0_2")):
        for g in GAPS:
            for r in [x for x in runs if x["alpha0"] == a0 and abs(x["gap"] - g) < 1e-9]:
                U = r["V"]
                th_r, th_v = interp(panel_r, "theory", g, U), interp(panel_v, "theory", g, U)
                xt, yt = series(panel_r, "test", g)
                te = float(yt[np.argmin(abs(xt - U))]) if xt.size and abs(xt[np.argmin(abs(xt - U))] - U) < 1.5 else float("nan")
                rr, vv = r["rms_root_deg"], r.get("rms_tip_vel", float("nan"))
                bounded = r["kind"] in ("lco", "irregular")
                if r["kind"] == "growing":                 # above the linear flutter speed: no limit cycle of this element
                    rr = vv = float("nan")
                nlive += int(bounded)
                lines.append(f"{a0:4.1f} {g:5.2f} {U:5.1f} | {rr:9.4f} {th_r:7.3f} {te:7.3f} {pct(rr, th_r):8.1f} | {vv:8.4f} {th_v:7.4f} "
                             f"{pct(vv, th_v):8.1f} | {r['kind']}")
                if bounded and np.isfinite(pct(rr, th_r)):
                    stats.setdefault(M, []).append((a0, g, U, pct(rr, th_r), pct(vv, th_v)))
    summary[M] = nlive
    lines.append(f"points with a bounded limit cycle: {nlive} of {len(runs)} ('growing' = above the linear flutter speed, not compared)")
    st = stats.get(M, [])
    if st:
        for a0 in (0.0, 2.0):
            sel = [x for x in st if x[0] == a0]
            if sel:
                e = np.array([x[3] for x in sel]); w = np.array([x[4] for x in sel])
                lines.append(f"alpha0 {a0:g}: {len(sel)} compared points, root rms error vs theory: mean {e.mean():.0f} %, median {np.median(e):.0f} %, "
                             f"min {e.min():.0f} %, max {e.max():.0f} %;  tip velocity: median {np.median(w):.0f} %")
    lines.append("")
    if plt is not None:
        fig, ax = plt.subplots(2, 2, figsize=(11, 7.5))
        for j, (a0, panel_r, panel_v) in enumerate(((0.0, "b_root_rotation_alpha0_0", "a_tip_velocity_alpha0_0"),
                                                    (2.0, "d_root_rotation_alpha0_2", "c_tip_velocity_alpha0_2"))):
            for k, (panel, key, lab) in enumerate(((panel_r, "rms_root_deg", "rms root rotation [deg]"),
                                                   (panel_v, "rms_tip_vel", "rms tip velocity [m/s]"))):
                a = ax[j, k]
                for gi, g in enumerate(GAPS):
                    c = f"C{gi}"
                    x, y = series(panel, "theory", g)
                    a.plot(x, y, "-", color=c, lw=1, label=f"theory {g}")
                    x, y = series(panel, "test", g)
                    a.plot(x, y, "o", color=c, ms=3.5, label=f"test {g}")
                    pts = sorted((r["V"], r.get(key, np.nan) if r["kind"] != "growing" else np.nan) for r in runs
                                 if r["alpha0"] == a0 and abs(r["gap"] - g) < 1e-9)
                    a.plot([p[0] for p in pts], [p[1] for p in pts], "s--", color=c, ms=4, mfc="none", lw=0.8,
                           label=f"FLAAP {g}")
                a.set_ylim(0, 1.4 * max(series(panel, "theory", 1.0)[1].max(), series(panel, "test", 1.0)[1].max()))
                a.set_xlabel("flow velocity [m/s]")
                a.set_ylabel(lab)
                a.set_title(f"alpha0 = {a0:g} deg", fontsize=9)
                a.grid(alpha=0.3)
        ax[0, 0].legend(fontsize=6, ncol=3)
        fig.suptitle(f"Tang & Dowell 2016 Fig. 8 vs FLAAP, model {NAMES[M]} (reference read from the vector drawing; flutter points above V_f not drawn)", fontsize=9)
        fig.tight_layout()
        fig.savefig(os.path.join(OUT, "figures", f"fig8_compare_{M}.png"), dpi=130)
        plt.close(fig)

for M in MODELS:
    t6 = os.path.join(OUT, f"runs_{M}", "table6_runs.json")
    if not os.path.exists(t6):
        continue
    runs = json.load(open(t6))["runs"]
    lines.append(f"== model {NAMES[M]}: Table 6 (speed above which the LCO has gone) vs the LCO speed band of FLAAP, m/s")
    lines.append("FLAAP band = speeds 2..22 step 1 where a bounded LCO exists (kind lco/irregular), 'none' = no limit cycle; flutter (growing) speeds are cut off.")
    lines.append("paper: None = LCO up to the highest tested speed, 0 = no LCO at any speed.  A model has the paper's disappearance only if its band ends below V_f.")
    for (a0, g), (th, te) in T6.items():
        sp = sorted(r["V"] for r in runs if r["alpha0"] == a0 and abs(r["gap"] - g) < 1e-9 and r["kind"] in ("lco", "irregular"))
        band = "none" if not sp else f"{sp[0]:g}..{sp[-1]:g}"
        fmt = lambda x: "None" if x is None else f"{x:g}"
        lines.append(f"alpha0 {a0} gap {g:5.2f}: FLAAP band {band:>8s} | paper theory {fmt(th):>5s}  test {fmt(te):>5s}")
    lines.append("")
open(os.path.join(OUT, "compare.txt"), "w", encoding="utf8").write("\n".join(lines) + "\n")
print("\n".join(lines))
