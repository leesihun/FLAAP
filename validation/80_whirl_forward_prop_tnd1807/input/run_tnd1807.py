"""Forward propeller whirl flutter vs experiment: NASA TN D-1807 Table II (55 measured points).

Every point goes through the whirl route's own model builder (flaap.launcher.whirl_routes.build_model, i.e. the
resolved keys of a `model whirl` / `mode forward` config) and flaap.whirl.whirl_sweep (the route's eigenvalue sweep
and g = 0 identification).  Rig data and the measured points are read from reference_tnd1807.txt.

Variants
  A  route      collective = zero-lift angle at 0.75 R (beta + 4.7 deg, Fig. 4), zero-lift twist -45 deg,
                rpm held at the measured n over the speed sweep -- exactly what a config / Studio run does
                (config_tnd1807_a1_beta35.txt is point 1 of this variant)
  B  windmill   collective trimmed to zero shaft torque at the measured (V_f, n) (windmilling, as in the test),
                speed sweep at the measured advance ratio J (rpm = 60 V / (J 2R), fixed-point on V) -- script only:
                the route has no constant-J sweep and no torque trim
  C  measured   B with the quasi-steady aerodynamic stiffness K_a replaced by the measured Fig. 11 derivatives
                (diagonal -qSD C*m_theta, cross terms qSD |C*n_theta| with FLAAP's sign); aerodynamic damping C_a
                stays FLAAP strip theory (the report has no measured damping derivatives)
  D  lag+AR     A with rotor_aero theodorsen_lag and rotor_lift_slope_correction aspect_ratio (config-level options;
                re-check of the -3.6 % claim in whirl_routes.ASSUMPTIONS)

The flutter point compared is the lowest g = 0 crossing of a backward-whirl branch (the test's instability); where
the route's own critical point differs (a weak low-speed forward-whirl hump of the constant-rpm sweep) both are listed.

Writes ../output/tnd1807_comparison.txt and ../output/tnd1807_vf.png; also runs config_tnd1807_a1_beta35.txt
through launcher.run_config (output ../output/a1_beta35).

    python -X utf8 validation/80_whirl_forward_prop_tnd1807/input/run_tnd1807.py [--jobs N] [--ids 1,2,..]
"""
from __future__ import annotations

import argparse
import math
import sys
import time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))

from flaap import whirl as W  # noqa: E402
from flaap.io.results_txt import parse_txt  # noqa: E402
from flaap.launcher.whirl_routes import build_model  # noqa: E402
from flaap.launcher.whirl_spec import WHIRL_DEFAULTS  # noqa: E402

OUT = HERE.parent / "output"
REF = HERE / "reference_tnd1807.txt"
CONFIG = HERE / "config_tnd1807_a1_beta35.txt"
ZERO_LIFT_OFFSET = 4.7      # deg, beta_0 - beta at 0.75 R (Fig. 4)
TWIST = -45.0               # deg per unit r/R, linear fit of the Fig. 4 zero-lift angle
VARIANTS = ("A", "B", "C", "D")
NAMES = {"A": "route (beta+4.7, const rpm)", "B": "windmill (zero torque, const J)",
         "C": "B + measured K_a (Fig. 11)", "D": "A + theodorsen_lag + aspect_ratio"}


def load_reference():
    p = parse_txt(REF.read_text(encoding="utf-8"))
    v, t = p["values"], p["tables"]
    fp = t["flutter_points"]
    pts = [dict(zip(fp["columns"], r)) for r in fp["rows"]]
    fd = t["measured_derivatives_fig11"]
    der = {c: np.array([r[i] for r in fd["rows"]], float) for i, c in enumerate(fd["columns"])}
    return v, pts, der


RIG, POINTS, FIG11 = load_reference()
R = float(RIG["radius_m"])
D = 2.0 * R


def fig11(beta, lr):
    tag = "0346" if lr < 0.5 else "0691"
    b = FIG11["beta_deg"]
    return (float(np.interp(beta, b, FIG11[f"Cm_theta_star_l0R_{tag}"])),
            float(np.interp(beta, b, FIG11[f"minus_Cn_theta_star_l0R_{tag}"])))


def values(p, collective, rpm, extra=None):
    """Resolved whirl-route values of one Table II point (SI)."""
    lr = float(p["l0_over_R"])
    tag = "0346" if lr < 0.5 else "0691"
    inertia = float(RIG[f"pitch_yaw_inertia_l0R_{tag}_kgm2"])
    v = dict(WHIRL_DEFAULTS)
    v.update(mode="forward", rotor_blades=int(RIG["blades"]), rotor_radius=R, rotor_chord=float(RIG["chord_m"]),
             rotor_root_cutout=0.25, rotor_lift_slope=2 * math.pi, rotor_twist_deg=TWIST, rotor_rpm=rpm,
             rotor_polar_inertia=float(RIG["polar_inertia_kgm2"]), rotor_mass=0.0, collective_deg=collective,
             pivot_distance=float(RIG[f"pivot_distance_l0R_{tag}_m"]),
             pylon_pitch_stiffness=inertia * (2 * math.pi * float(p["f_theta_cps"])) ** 2,
             pylon_yaw_stiffness=inertia * (2 * math.pi * float(p["f_psi_cps"])) ** 2,
             pylon_pitch_inertia=inertia, pylon_yaw_inertia=inertia,
             pylon_damping=(float(p["two_zeta_theta"]) + float(p["two_zeta_psi"])) / 4.0,
             density=float(p["rho_kgm3"]))
    v.update(extra or {})
    return v


class MeasuredKa(W.WhirlModel):
    """K_a from the measured total derivatives (Fig. 11), C_a and Q0 from FLAAP strip theory."""
    cm_theta = 0.0
    cn_theta = 0.0

    def derivatives(self, op, *a, **k):
        Ka, Ca, Q0 = super().derivatives(op, *a, **k)
        qSD = 0.5 * self.rho * op.velocity ** 2 * math.pi * R ** 2 * D
        K = Ka.copy()
        K[0, 0] = K[1, 1] = -qSD * self.cm_theta
        K[0, 1] = math.copysign(qSD * self.cn_theta, Ka[0, 1])
        K[1, 0] = math.copysign(qSD * self.cn_theta, Ka[1, 0])
        return K, Ca, Q0


def model_of(p, collective, rpm, extra=None, measured=False):
    m, _, coll, _ = build_model(values(p, collective, rpm, extra))
    if measured:
        m.__class__ = MeasuredKa
        m.cm_theta, m.cn_theta = fig11(float(p["beta_deg"]), float(p["l0_over_R"]))
    return m, coll


def crit(res):
    """Lowest g = 0 crossing ('flutter') of a backward-whirl branch -- the instability the test measured.  The
    route's own critical() also takes 'unstable-at-start' points and forward-whirl humps (see route_crit)."""
    pts = [c for c in res.flutter.points if c.kind == "flutter" and np.isfinite(c.velocity)
           and res.direction(c.branch, c.velocity) == "backward"]
    if not pts:
        return math.nan, math.nan
    c = min(pts, key=lambda c: c.velocity)
    return c.velocity, c.freq_hz


def route_crit(res):
    c = res.critical()
    return (c.velocity, c.freq_hz, c.kind) if c is not None else (math.nan, math.nan, "none")


def sweep_const_rpm(p, collective, extra=None):
    """(backward-whirl flutter V, f), (route critical V, f, kind)."""
    Vm = float(p["Vf_ms"])
    m, coll = model_of(p, collective, float(p["rpm"]), extra)
    res = W.whirl_sweep(m, np.linspace(0.3 * Vm, 3.0 * Vm, 136), collective_deg=coll)
    return crit(res), route_crit(res)


def sweep_const_J(p, collective, measured=False, extra=None):
    """Fixed point V = V_crit(rpm(V)), rpm = 60 V / (J 2R): flutter of the windmilling rotor at constant J."""
    Vm, J = float(p["Vf_ms"]), float(p["J"])
    Vg, out = Vm, (math.nan, math.nan)
    for _ in range(20):
        m, coll = model_of(p, collective, 60.0 * Vg / (J * D), extra, measured)
        out = crit(W.whirl_sweep(m, np.linspace(0.4 * Vg, 2.5 * Vg, 85), collective_deg=coll))
        if not np.isfinite(out[0]):
            return out
        if abs(out[0] - Vg) < 1e-4 * Vg:
            return out
        Vg = out[0]
    return out


def zero_torque_collective(p):
    """Collective [deg] at which the shaft torque vanishes at the measured V_f, n (windmilling)."""
    from scipy.optimize import brentq
    Vm, b = float(p["Vf_ms"]), float(p["beta_deg"])

    def q(c):
        m, _ = model_of(p, c, float(p["rpm"]))
        return m.operating_point(Vm, c).torque

    grid = np.arange(b - 10.0, b + 20.01, 2.0)
    f = [q(c) for c in grid]
    for i in range(len(grid) - 1):
        if f[i] * f[i + 1] < 0:
            return brentq(q, grid[i], grid[i + 1], xtol=1e-6)
    return math.nan


def derivs(p, collective, extra=None):
    """FLAAP total derivatives C*m_theta, |C*n_theta| at the measured V_f, n."""
    Vm = float(p["Vf_ms"])
    m, _ = model_of(p, collective, float(p["rpm"]), extra)
    op = m.operating_point(Vm, collective)
    Ka, _, _ = m.derivatives(op)
    qSD = 0.5 * m.rho * Vm ** 2 * math.pi * R ** 2 * D
    return -0.5 * (Ka[0, 0] + Ka[1, 1]) / qSD, 0.5 * (abs(Ka[0, 1]) + abs(Ka[1, 0])) / qSD, op.torque


LAG_AR = {"rotor_aero": "theodorsen_lag", "rotor_lift_slope_correction": "aspect_ratio"}


def run_point(p):
    t0 = time.time()
    b = float(p["beta_deg"])
    cA = b + ZERO_LIFT_OFFSET
    cB = zero_torque_collective(p)
    r = {"id": int(p["id"]), "collective_A": cA, "collective_B": cB}
    r["A"], r["A_route"] = sweep_const_rpm(p, cA)
    r["B"] = sweep_const_J(p, cB) if np.isfinite(cB) else (math.nan, math.nan)
    r["C"] = sweep_const_J(p, cB, measured=True) if np.isfinite(cB) else (math.nan, math.nan)
    r["D"], r["D_route"] = sweep_const_rpm(p, cA, LAG_AR)
    r["der_A"] = derivs(p, cA)
    r["der_B"] = derivs(p, cB) if np.isfinite(cB) else (math.nan,) * 3
    r["der_D"] = derivs(p, cA, LAG_AR)
    r["fig11"] = fig11(b, float(p["l0_over_R"]))
    r["seconds"] = time.time() - t0
    return r


def pct(a, ref):
    return 100.0 * (a - ref) / ref


def stats(errs):
    e = np.asarray([x for x in errs if np.isfinite(x)])
    if e.size == 0:
        return (math.nan,) * 3 + (0,)
    return float(e.mean()), float(e.min()), float(e.max()), int(e.size)


def write_outputs(results, rep):
    pts = {int(p["id"]): p for p in POINTS}
    OUT.mkdir(parents=True, exist_ok=True)
    L = ["% Forward propeller whirl flutter: FLAAP whirl route vs NASA TN D-1807 Table II (55 measured points)\n",
         "% written by input/run_tnd1807.py; measured values from input/reference_tnd1807.txt\n",
         "% err_* = 100 (FLAAP - test) / test.  Variants:\n"]
    L += [f"%   {k}: {NAMES[k]}\n" for k in VARIANTS]
    L += ["% Statistics: isolated = the 46 sting-mounted points (groups a, b); all = the 55 points incl. the 9\n",
          "% wing-mounted points (group c), which the rigid-pivot model treats as isolated.\n",
          "case_id    80_whirl_forward_prop_tnd1807\n", "level      experiment\n",
          f"zero_lift_offset_deg  {ZERO_LIFT_OFFSET}\n", f"rotor_twist_deg  {TWIST}\n"]
    for k in VARIANTS:
        for sel, ids in (("isolated", [i for i in results if pts[i]["mount"] == "sting"]), ("all", list(results))):
            eV = [pct(results[i][k][0], float(pts[i]["Vf_ms"])) for i in ids]
            ef = [pct(results[i][k][1], float(pts[i]["ff_cps"])) for i in ids]
            sV, sf = stats(eV), stats(ef)
            L.append(f"stats.{k}.{sel}.n_found  {sV[3]}\n")
            L.append(f"stats.{k}.{sel}.err_Vf_pct  mean {sV[0]:+.1f}  min {sV[1]:+.1f}  max {sV[2]:+.1f}\n")
            L.append(f"stats.{k}.{sel}.err_ff_pct  mean {sf[0]:+.1f}  min {sf[1]:+.1f}  max {sf[2]:+.1f}\n")
    L.append("% Points where the route's critical point (results.txt summary.flutter_whirl, i.e. what a config / Studio run\n"
             "% reports) is not the backward-whirl flutter crossing used above: a weak forward-whirl hump at low speed\n"
             "% (|g| < 0.003) of the constant-rpm sweep, where the rotor runs far from its windmilling state.\n")
    L.append("table route_critical_differs\n  id  variant  kind  V_route  f_route  V_backward  f_backward\n")
    for k in ("A", "D"):
        for i in sorted(results):
            rv = results[i][f"{k}_route"]
            bv = results[i][k]
            if not (np.isfinite(rv[0]) and np.isfinite(bv[0]) and abs(rv[0] - bv[0]) < 1e-6 * bv[0]):
                L.append(f"  {i}  {k}  {rv[2]}  {rv[0]:.3f}  {rv[1]:.3f}  {bv[0]:.3f}  {bv[1]:.3f}\n")
    L.append("end\n")
    if rep:
        L.append(f"representative.config  {CONFIG.name}\n")
        for key, val in rep.items():
            L.append(f"representative.{key}  {val}\n")
    cols = ["id", "group", "mount", "beta_deg", "J", "Vf_test_ms", "ff_test_hz", "coll_A_deg", "coll_B_deg"]
    for k in VARIANTS:
        cols += [f"Vf_{k}", f"ff_{k}", f"errV_{k}", f"errf_{k}"]
    L.append("table comparison\n  " + "  ".join(cols) + "\n")
    for i in sorted(results):
        p, r = pts[i], results[i]
        Vt, ft = float(p["Vf_ms"]), float(p["ff_cps"])
        row = [str(i), p["group"], p["mount"], f"{float(p['beta_deg']):g}", f"{float(p['J']):.4f}", f"{Vt:.3f}",
               f"{ft:.2f}", f"{r['collective_A']:.2f}", f"{r['collective_B']:.2f}"]
        for k in VARIANTS:
            V, f = r[k]
            row += [f"{V:.3f}", f"{f:.3f}", f"{pct(V, Vt):+.1f}", f"{pct(f, ft):+.1f}"]
        L.append("  " + "  ".join(row) + "\n")
    L.append("end\n")
    L.append("% Total static-stability derivatives at the measured V_f, n (C* = moment / (q pi R^2 2R)); test = Fig. 11\n"
             "% faired curves.  *_A: collective beta+4.7, *_B: zero-torque collective, *_D: A + theodorsen_lag +\n"
             "% aspect_ratio.  torque_A: FLAAP shaft torque [N m] at collective A (0 = windmilling).\n")
    dc = ["id", "beta_deg", "l0_over_R", "Cmt_test", "Cnt_test", "Cmt_A", "Cnt_A", "Cmt_B", "Cnt_B", "Cmt_D", "Cnt_D",
          "torque_A"]
    L.append("table derivatives\n  " + "  ".join(dc) + "\n")
    for i in sorted(results):
        p, r = pts[i], results[i]
        a, bb, d, t = r["der_A"], r["der_B"], r["der_D"], r["fig11"]
        L.append(f"  {i}  {float(p['beta_deg']):g}  {float(p['l0_over_R']):.3f}  {t[0]:.4f}  {t[1]:.4f}  "
                 f"{a[0]:.4f}  {a[1]:.4f}  {bb[0]:.4f}  {bb[1]:.4f}  {d[0]:.4f}  {d[1]:.4f}  {a[2]:+.3f}\n")
    L.append("end\n")
    (OUT / "tnd1807_comparison.txt").write_text("".join(L), encoding="utf-8")
    return "".join(L)


def plot(results):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    pts = {int(p["id"]): p for p in POINTS}
    fig, ax = plt.subplots(1, 2, figsize=(11, 5))
    mk = {"A": ("o", "C0"), "B": ("s", "C1"), "C": ("^", "C2"), "D": ("D", "C3")}
    for k in VARIANTS:
        for mount, fill in (("sting", True), ("wing", False)):
            ids = [i for i in sorted(results) if pts[i]["mount"] == mount]
            x = [float(pts[i]["Vf_ms"]) for i in ids]
            xf = [float(pts[i]["ff_cps"]) for i in ids]
            y = [results[i][k][0] for i in ids]
            yf = [results[i][k][1] for i in ids]
            m, c = mk[k]
            kw = dict(marker=m, ls="none", ms=5, mec=c, mfc=c if fill else "none",
                      label=f"{k}: {NAMES[k]}" if mount == "sting" else None)
            ax[0].plot(x, y, **kw)
            ax[1].plot(xf, yf, **kw)
    for a, lo, hi, lab in ((ax[0], 0, 90, "flutter speed V_f [m/s]"), (ax[1], 4, 10.5, "flutter frequency f_f [Hz]")):
        a.plot([lo, hi], [lo, hi], "k-", lw=0.8)
        for s in (0.8, 1.2):
            a.plot([lo, hi], [lo * s, hi * s], "k:", lw=0.6)
        a.set_xlim(lo, hi), a.set_ylim(lo, hi)
        a.set_xlabel("test (NASA TN D-1807 Table II) " + lab)
        a.set_ylabel("FLAAP " + lab)
        a.grid(alpha=0.3)
    ax[0].legend(fontsize=7, loc="upper left")
    ax[0].set_title("V_f (filled: sting-mounted, open: wing-mounted; dotted +-20 %)", fontsize=9)
    ax[1].set_title("flutter frequency", fontsize=9)
    fig.tight_layout()
    fig.savefig(OUT / "tnd1807_vf.png", dpi=130)
    plt.close(fig)


def run_representative():
    """The Studio config (point 1, variant A) through the launcher."""
    from flaap.launcher import run_config
    run_config(str(CONFIG))
    res = parse_txt((OUT / "a1_beta35" / "results.txt").read_text(encoding="utf-8"))["values"]
    fw = res.get("summary", {}).get("flutter_whirl") or res.get("flutter_whirl") or {}
    p = POINTS[0]
    V, f = float(fw.get("velocity", math.nan)), float(fw.get("freq_hz", math.nan))
    return {"Vf_test_ms": f"{float(p['Vf_ms']):.3f}", "ff_test_hz": f"{float(p['ff_cps']):.2f}",
            "Vf_flaap_ms": f"{V:.3f}", "ff_flaap_hz": f"{f:.3f}",
            "err_Vf_pct": f"{pct(V, float(p['Vf_ms'])):+.1f}", "err_ff_pct": f"{pct(f, float(p['ff_cps'])):+.1f}"}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--ids", default="")
    ap.add_argument("--no-config", action="store_true")
    a = ap.parse_args()
    sel = [p for p in POINTS if not a.ids or int(p["id"]) in {int(x) for x in a.ids.split(",")}]
    t0 = time.time()
    results = {}
    with ProcessPoolExecutor(max_workers=max(1, a.jobs)) as ex:
        for r in ex.map(run_point, sel):
            results[r["id"]] = r
            p = POINTS[r["id"] - 1]
            print(f"{r['id']:3d} {p['group']} beta {float(p['beta_deg']):4g}: test V {float(p['Vf_ms']):6.2f} "
                  f"f {float(p['ff_cps']):5.2f} | " + " | ".join(f"{k} {r[k][0]:6.2f} {r[k][1]:5.2f}" for k in VARIANTS)
                  + f" | coll B {r['collective_B']:.2f} ({r['seconds']:.0f} s)", flush=True)
    rep = {} if a.no_config else run_representative()
    text = write_outputs(results, rep)
    plot(results)
    print("".join(l for l in text.splitlines(True) if l.startswith(("stats", "representative"))))
    print(f"done in {time.time() - t0:.0f} s -> {OUT / 'tnd1807_comparison.txt'}")


if __name__ == "__main__":
    main()
