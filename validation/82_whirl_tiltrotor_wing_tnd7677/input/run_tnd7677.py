"""Tiltrotor wing-mode stability (whirl flutter in airplane mode) vs full-scale test: NASA TN D-7677 (Johnson 1974),
Bell 25-ft gimballed stiff-inplane proprotor windmilling on a cantilever wing in the Ames 40x80 ft tunnel.

Every point goes through the whirl route's own model builder (flaap.launcher.whirl_routes.build_model) with the
resolved keys of config_tnd7677_bell_full_458rpm.txt; the variants change keys only.  At each speed the collective is
trimmed to zero shaft torque (windmilling, rotor_torque 0) and the coupled model (wing modes q1, q2, p; gimbal flap;
blade lag at an equivalent hinge; free rotor speed) gives the roots.  The roots of the wing modes are picked by
their kinetic-energy share (a one-to-one assignment of the oscillatory roots to q1, q2, p and the two cyclic lag
modes maximising the share), the frequency is |Im lambda| / Omega [per rev] and the damping ratio -Re / |lambda|.

Comparisons (reference: digitized_tnd7677.txt; the test is the primary reference, Johnson's theory the secondary):
  fig28   velocity sweep, full-stiffness wing, 458 rpm: q1 / q2 / p frequency and damping
  fig29   rpm sweeps at 185 / 162 / 150 kn, full stiffness: q1 damping
  fig30   velocity sweep, quarter-stiffness wing, 229 rpm up to 155 kn, above it V / Omega R = 0.840 (test schedule):
          q1 / p frequency and damping (also with 229 rpm held, Johnson's second curve)
  fig31   rpm sweeps at 150 / 170 kn, quarter stiffness: q1 and p damping
  fig33   q1 damping vs V / Omega R full / quarter / no cyclic lag; zeta - 1 lag mode frequency
Variants (fig28): baseline; nolag (rotor_lag none); fixedrpm (rotor_speed_dof fixed); cla2pi (wing lift slope 2 pi);
nowingaero (wing_span 0); cut10 (rotor root cutout 0.10); frozen (rotor_inflow frozen: trim induced
velocity kept, no perturbation, as the report's theory); nu_m003 (sensitivity: rotating
lag frequency 0.03 /rev below Fig. 16(b), about twice the digitising uncertainty; also run for Fig. 29).

The lag frequency at another rotor speed interpolates the four Fig. 16(b) curves (229, 350, 458, 550 rpm) at the
same V / Omega R linearly in nu^2 against 1 / Omega^2 (the Southwell form; extrapolated outside 229 .. 550 rpm).

    python -X utf8 validation/82_whirl_tiltrotor_wing_tnd7677/input/run_tnd7677.py [--only fig28,fig29,...] [--quick]
"""
from __future__ import annotations

import argparse
import math
import sys
import time
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))

from scipy.optimize import linear_sum_assignment  # noqa: E402

from flaap.io.results_txt import parse_txt  # noqa: E402
from flaap.launcher import parse_config, resolve  # noqa: E402
from flaap.launcher.transient_spec import parse_fields  # noqa: E402
from flaap.launcher.whirl_routes import build_model  # noqa: E402

OUT = HERE.parent / "output"
CFG = HERE / "config_tnd7677_bell_full_458rpm.txt"
KN = 0.514444                      # m/s per knot
TWOPI = 2.0 * math.pi


def _read(path):
    return parse_txt(Path(path).read_text(encoding="utf-8"))


REF = _read(HERE / "reference_tnd7677.txt")["values"]
DIG = _read(HERE / "digitized_tnd7677.txt")["tables"]


def table(name):
    t = DIG[name]
    a = np.array([[np.nan if x is None else float(x) for x in r] for r in t["rows"]], float)
    return t["columns"], a


def base_values():
    pc = parse_config(CFG)
    vals, rep = resolve(pc)
    if rep.has_errors():
        raise SystemExit(f"config errors in {CFG}")
    return vals


BASE = base_values()
R = float(BASE["rotor_radius"])


# ------------------------------------------------------------------ inputs that vary
def lag_table(rpm):
    """((V / Omega R, nu_zeta), ...) at ``rpm`` from the four Fig. 16(b) curves (nu^2 linear in 1 / Omega^2)."""
    cols, a = table("fig16b_lag_frequency")
    # Fig. 16(b) starts at V / Omega R = 0.3; below it each curve is extended linearly with its first-segment slope
    # to 0.1 (Johnson's own zeta - 1 frequency of Fig. 33(b), 0.77 /rev at 0.1, implies nu = 1.77 at 458 rpm; the
    # extension gives 1.75)
    ext = [a[0] + (a[0] - a[1]) * (a[0, 0] - mu) / (a[1, 0] - a[0, 0]) for mu in (0.1, 0.2)]
    for e, mu in zip(ext, (0.1, 0.2)):
        e[0] = mu
    a = np.vstack(ext + [a])
    rpms = np.array([229.0, 350.0, 458.0, 550.0])
    out = []
    for row in a:
        ok = np.isfinite(row[1:])
        if ok.sum() < 2:
            continue
        x = 1.0 / rpms[ok] ** 2
        y = row[1:][ok] ** 2
        xi = 1.0 / rpm ** 2
        o = np.argsort(x)
        x, y = x[o], y[o]
        if xi <= x[0]:
            j = 0
        elif xi >= x[-1]:
            j = len(x) - 2
        else:
            j = int(np.searchsorted(x, xi)) - 1
        nu2 = y[j] + (y[j + 1] - y[j]) * (xi - x[j]) / (x[j + 1] - x[j])
        out.append((float(row[0]), math.sqrt(nu2)))
    return out


def wing_modes(stiff="full"):
    """wing_modeN values with the stiffness / damping of Table 3 (full p.141 or quarter p.142)."""
    out = {}
    for j, nm in enumerate(("q1", "q2", "p"), start=1):
        f = parse_fields(BASE[f"wing_mode{j}"])
        if stiff == "quarter":
            f["stiffness"] = [repr(float(REF[f"K_{nm}_quarter"]))]
            f["damping"] = [repr(float(REF[f"C_{nm}_quarter"]))]
        out[f"wing_mode{j}"] = " ".join(f"{k}={','.join(v)}" for k, v in f.items())
    return out


def values(rpm=458.0, stiff="full", variant="baseline"):
    v = dict(BASE)
    v["rotor_rpm"] = float(rpm)
    v["rotor_lag_frequency_table"] = [x for p in lag_table(rpm) for x in p]
    v.update(wing_modes(stiff))
    if variant == "nolag":
        v["rotor_lag"] = "none"
    elif variant == "fixedrpm":
        v["rotor_speed_dof"] = "fixed"
    elif variant == "cla2pi":
        v["wing_lift_slope"] = TWOPI
    elif variant == "nowingaero":
        v["wing_span"] = 0.0
    elif variant == "cut10":
        v["rotor_root_cutout"] = 0.10
    elif variant == "frozen":                           # no induced-velocity perturbation (Johnson p.13-14, 57-60)
        v["rotor_inflow"] = "frozen"
    elif variant == "nu_m003":                          # sensitivity: lag frequency 0.03 /rev lower everywhere
        v["rotor_lag_frequency_table"] = [x for a, b in lag_table(rpm) for x in (a, b - 0.03)]
    elif variant != "baseline":
        raise ValueError(variant)
    return v


def model(rpm=458.0, stiff="full", variant="baseline"):
    m, _, _, _ = build_model(values(rpm, stiff, variant))
    return m


# ------------------------------------------------------------------ roots
WING = ("q1", "q2", "p")


def roots_at(m, V, guess=None):
    """{'q1': (freq/rev, zeta), ..., 'lag-1': ...}, operating point.  One-to-one assignment of the oscillatory roots
    to q1, q2, p and the two cyclic lag modes by kinetic-energy share; 'lag-1' is the lower of the two lag roots."""
    op = m.operating_point(V, None, None, guess=guess, torque=0.0)
    M, C, K, _ = m.matrices(op, True)
    lam, vec = m.eigen(M, C, K)
    Om = abs(m.rotor.omega)
    osc = [i for i in range(lam.size) if lam[i].imag > 1e-6 * Om]
    P = np.array([m.participation(M, vec[:, i]) for i in osc])
    lab = m.dof_labels
    cols = [P[:, lab.index(w)] for w in WING]
    has_lag = "lag_a" in lab
    if has_lag:
        lc = P[:, lab.index("lag_a")] + P[:, lab.index("lag_b")]
        cols += [lc, lc]
    S = np.column_stack(cols)
    r, c = linear_sum_assignment(-S)
    out = {}
    pick = {cc: osc[rr] for rr, cc in zip(r, c)}
    for j, w in enumerate(WING):
        l = lam[pick[j]]
        out[w] = (abs(l.imag) / Om, -l.real / abs(l))
    if has_lag:
        l1, l2 = lam[pick[3]], lam[pick[4]]
        lo = l1 if abs(l1.imag) < abs(l2.imag) else l2
        out["lag-1"] = (abs(lo.imag) / Om, -lo.real / abs(lo))
    out["max_real_per_rev"] = float(np.max(lam.real)) / Om
    return out, op


def vsweep(m, V_kn, rpm_of=None, stiff="full", variant="baseline"):
    """Velocity sweep; ``rpm_of(V_kn)`` gives the rotor speed (None: the model's).  Returns list of dicts."""
    res, guess, cur = [], None, None
    for vk in V_kn:
        if rpm_of is not None:
            rpm = rpm_of(vk)
            if cur is None or abs(rpm - cur) > 1e-9:
                m = model(rpm, stiff, variant)
                cur, guess = rpm, None
        r, op = roots_at(m, vk * KN, guess)
        guess = op
        r.update(V_kn=float(vk), rpm=float(m.rotor.rpm), mu=vk * KN / m.rotor.tip_speed, coll=op.collective_deg)
        res.append(r)
    return res


def rsweep(V_kn, rpms, stiff="full", variant="baseline"):
    res = []
    for n in rpms:
        m = model(n, stiff, variant)
        r, op = roots_at(m, V_kn * KN)
        r.update(V_kn=float(V_kn), rpm=float(n), mu=V_kn * KN / m.rotor.tip_speed, coll=op.collective_deg)
        res.append(r)
    return res


# ------------------------------------------------------------------ comparison helpers
def interp(xs, ys, x):
    xs, ys = np.asarray(xs, float), np.asarray(ys, float)
    ok = np.isfinite(xs) & np.isfinite(ys)
    xs, ys = xs[ok], ys[ok]
    o = np.argsort(xs)
    xs, ys = xs[o], ys[o]
    if x < xs[0] - 1e-9 or x > xs[-1] + 1e-9:
        return float("nan")
    return float(np.interp(x, xs, ys))


def series(res, key, idx, xkey):
    return [r[xkey] for r in res], [r[key][idx] for r in res]


class Report:
    def __init__(self):
        self.lines = []
        self.compare = []          # (group, quantity, x, flaap, test/theory, ref)

    def p(self, s=""):
        print(s)
        self.lines.append(s)

    def stats(self, tag, d):
        d = np.asarray([x for x in d if np.isfinite(x)], float)
        if d.size == 0:
            self.p(f"  {tag:58s} n=0")
            return None
        self.p(f"  {tag:58s} n={d.size:2d}  mean {d.mean():+.4f}  mean|d| {np.abs(d).mean():.4f}  max|d| "
               f"{np.abs(d).max():.4f}")
        return d


def compare_points(rep, title, res, xkey, mode, idx, ref_name, xcol=0, ycol=1, unit="zeta"):
    """FLAAP at the reference x (linear interpolation along the sweep) minus the reference; prints the rows."""
    _, a = table(ref_name)
    xs, ys = series(res, mode, idx, xkey)
    rows = []
    for row in a:
        x, y = row[xcol], row[ycol]
        f = interp(xs, ys, x)
        rows.append((x, y, f, f - y))
    rep.p(f"  {title}: {ref_name}")
    for x, y, f, d in rows:
        rep.p(f"    x {x:8.3f}   ref {y:7.4f}   FLAAP {f:7.4f}   diff {d:+.4f}" + (
            f"  ({100 * d / y:+.1f} %)" if unit == "freq" and y else ""))
    return [r[3] for r in rows], rows


def theory_minus_test(test_name, theory_name):
    """Johnson's curve at the test points minus the test (the reference theory's own error)."""
    _, te = table(test_name)
    _, th = table(theory_name)
    return [interp(th[:, 0], th[:, 1], row[0]) - row[1] for row in te]


def curve_diff(res, xkey, mode, idx, ref_name, xcol=0, ycol=1):
    _, a = table(ref_name)
    xs, ys = series(res, mode, idx, xkey)
    return [interp(xs, ys, row[xcol]) - row[ycol] for row in a]


# ------------------------------------------------------------------ figures
def plot(name, panels, title):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    n = len(panels)
    fig, axs = plt.subplots(1, n, figsize=(5.2 * n, 4.2), squeeze=False)
    for ax, pan in zip(axs[0], panels):
        for kind, x, y, lab, sty in pan["series"]:
            if kind == "line":
                ax.plot(x, y, sty, label=lab, lw=1.6)
            else:
                ax.plot(x, y, sty, label=lab, ms=6, mfc="none" if "o" in sty else None)
        ax.set_xlabel(pan["xlabel"])
        ax.set_ylabel(pan["ylabel"])
        ax.set_title(pan["title"], fontsize=10)
        ax.grid(alpha=0.3)
        if pan.get("ylim"):
            ax.set_ylim(*pan["ylim"])
        ax.legend(fontsize=7)
    fig.suptitle(title, fontsize=11)
    fig.tight_layout()
    OUT.mkdir(parents=True, exist_ok=True)
    fig.savefig(OUT / name, dpi=110)
    plt.close(fig)


# ------------------------------------------------------------------ cases
def run_fig28(rep, quick):
    V = np.arange(30.0, 215.01, 10.0 if quick else 5.0)
    variants = ("baseline",) if quick else ("baseline", "nolag", "fixedrpm", "cla2pi", "nowingaero", "cut10",
                                            "frozen", "nu_m003")
    sw = {}
    for var in variants:
        t = time.time()
        sw[var] = vsweep(model(458.0, "full", var), V, variant=var)
        print(f"fig28 {var}: {time.time() - t:.1f} s", flush=True)
    rep.p("=" * 100)
    rep.p("Fig. 28 - velocity sweep, full-stiffness wing, 458 rpm (test: open circles; Johnson theory: solid line)")
    rep.p("diff = FLAAP - reference.  damping ratio zeta (absolute), frequency per rev")
    b = sw["baseline"]
    rep.p("  FLAAP baseline sweep:")
    rep.p("    V_kn  V/OmR  coll_deg | q1 f/rev  zeta | q2 f/rev  zeta |  p f/rev  zeta | lag-1 f/rev zeta")
    for r in b:
        rep.p(f"    {r['V_kn']:5.0f} {r['mu']:6.3f} {r['coll']:8.2f} | {r['q1'][0]:7.4f} {r['q1'][1]:6.4f} | "
              f"{r['q2'][0]:7.4f} {r['q2'][1]:6.4f} | {r['p'][0]:7.4f} {r['p'][1]:6.4f} | "
              f"{r['lag-1'][0]:7.4f} {r['lag-1'][1]:6.4f}")
    summ = {}
    for mode in WING:
        d, rows = compare_points(rep, f"{mode} damping vs test", b, "V_kn", mode, 1, f"fig28_test_{mode}")
        summ[f"test_zeta_{mode}"] = rep.stats(f"{mode} damping, FLAAP - test", d)
        rep.stats(f"{mode} damping, Johnson theory - test (for comparison)",
                  theory_minus_test(f"fig28_test_{mode}", f"fig28_theory_{mode}"))
        d, _ = compare_points(rep, f"{mode} frequency vs test", b, "V_kn", mode, 0, f"fig28a_test_{mode}", unit="freq")
        summ[f"test_freq_{mode}"] = rep.stats(f"{mode} frequency [/rev], FLAAP - test", d)
        summ[f"theory_zeta_{mode}"] = rep.stats(f"{mode} damping, FLAAP - Johnson theory (curve)",
                                                curve_diff(b, "V_kn", mode, 1, f"fig28_theory_{mode}"))
        summ[f"theory_freq_{mode}"] = rep.stats(f"{mode} frequency [/rev], FLAAP - Johnson theory (30-70 kn)",
                                                curve_diff(b, "V_kn", mode, 0, f"fig28a_theory_{mode}"))
    rep.p("  variants: q1 / q2 / p damping, mean (FLAAP - test) and mean (FLAAP - theory); q1 peak")
    for var, res in sw.items():
        parts = []
        for mode in WING:
            dt = np.nanmean(curve_diff(res, "V_kn", mode, 1, f"fig28_test_{mode}"))
            dj = np.nanmean(curve_diff(res, "V_kn", mode, 1, f"fig28_theory_{mode}"))
            parts.append(f"{mode} {dt:+.4f}/{dj:+.4f}")
        z = [r["q1"][1] for r in res]
        k = int(np.argmax(z))
        rep.p(f"    {var:11s} " + "  ".join(parts) + f"   q1 peak {z[k]:.4f} at {res[k]['V_kn']:.0f} kn")
    # plot
    panels = []
    for mode, ylim in (("q1", (0, 0.08)), ("q2", (0, 0.08)), ("p", (0, 0.1))):
        _, te = table(f"fig28_test_{mode}")
        _, th = table(f"fig28_theory_{mode}")
        ser = [("pts", te[:, 0], te[:, 1], "test (Fig. 28)", "ko"),
               ("line", th[:, 0], th[:, 1], "Johnson theory", "k-")]
        for var, sty in (("baseline", "r-"), ("nolag", "b--"), ("fixedrpm", "g:"), ("nu_m003", "m-.")):
            if var in sw:
                x, y = series(sw[var], mode, 1, "V_kn")
                ser.append(("line", x, y, f"FLAAP {var}", sty))
        panels.append(dict(series=ser, xlabel="V [kn]", ylabel="damping ratio", title=f"{mode} damping", ylim=ylim))
    ser = []
    for mode, c in (("q1", "r"), ("q2", "b"), ("p", "g")):
        _, te = table(f"fig28a_test_{mode}")
        ser.append(("pts", te[:, 0], te[:, 1], f"test {mode}", c + "o"))
        x, y = series(b, mode, 0, "V_kn")
        ser.append(("line", x, y, f"FLAAP {mode}", c + "-"))
    x, y = series(b, "lag-1", 0, "V_kn")
    ser.append(("line", x, y, "FLAAP lag zeta-1", "m--"))
    panels.append(dict(series=ser, xlabel="V [kn]", ylabel="frequency [/rev]", title="frequencies", ylim=(0, 1.6)))
    plot("tnd7677_fig28.png", panels, "TN D-7677 Fig. 28: Bell rotor, full-stiffness wing, 458 rpm")
    return sw, summ


def run_fig29(rep, quick):
    rpms = np.arange(415.0, 600.01, 30.0 if quick else 10.0)
    rep.p("=" * 100)
    rep.p("Fig. 29 - rpm sweeps, full-stiffness wing, q1 damping")
    out, allt, allj = {}, [], []
    for sub, vk in (("a", 185.0), ("b", 162.0), ("c", 150.0)):
        res = rsweep(vk, rpms)
        out[sub] = res
        if not quick:
            out[sub + "_nu"] = rsweep(vk, rpms, variant="nu_m003")
        rep.p(f"  V = {vk:.0f} kn:  rpm " + " ".join(f"{r['rpm']:.0f}" for r in res))
        rep.p("            q1 zeta " + " ".join(f"{r['q1'][1]:.4f}" for r in res))
        d, _ = compare_points(rep, "q1 damping vs test", res, "rpm", "q1", 1, f"fig29{sub}_test_q1")
        allt += d
        tt = theory_minus_test(f"fig29{sub}_test_q1", f"fig29{sub}_theory_q1")
        rep.stats(f"q1 damping {vk:.0f} kn, Johnson theory - test", tt)
        dj = curve_diff(res, "rpm", "q1", 1, f"fig29{sub}_theory_q1")
        rep.stats(f"q1 damping {vk:.0f} kn, FLAAP - Johnson theory", dj)
        allj += dj
    out["stat_test"] = rep.stats("Fig. 29 q1 damping, FLAAP - test (all)", allt)
    out["stat_theory"] = rep.stats("Fig. 29 q1 damping, FLAAP - theory (all)", allj)
    if not quick:
        dt, dj = [], []
        for sub in "abc":
            dt += curve_diff(out[sub + "_nu"], "rpm", "q1", 1, f"fig29{sub}_test_q1")
            dj += curve_diff(out[sub + "_nu"], "rpm", "q1", 1, f"fig29{sub}_theory_q1")
            rep.p(f"  nu_m003 {sub}: q1 zeta " + " ".join(f"{r['q1'][1]:.4f}" for r in out[sub + "_nu"]))
        out["stat_test_nu"] = rep.stats("Fig. 29 q1 damping, FLAAP nu_m003 - test (all)", dt)
        out["stat_theory_nu"] = rep.stats("Fig. 29 q1 damping, FLAAP nu_m003 - theory (all)", dj)
    panels = []
    for sub, vk in (("a", 185.0), ("b", 162.0), ("c", 150.0)):
        _, te = table(f"fig29{sub}_test_q1")
        _, th = table(f"fig29{sub}_theory_q1")
        x, y = series(out[sub], "q1", 1, "rpm")
        ser = [("pts", te[:, 0], te[:, 1], "test", "ko"), ("line", th[:, 0], th[:, 1], "Johnson theory", "k-"),
               ("line", x, y, "FLAAP", "r-")]
        if sub + "_nu" in out:
            x, y = series(out[sub + "_nu"], "q1", 1, "rpm")
            ser.append(("line", x, y, "FLAAP nu - 0.03", "m-."))
        panels.append(dict(series=ser,
                           xlabel="rotor speed [rpm]", ylabel="q1 damping ratio", title=f"V = {vk:.0f} kn",
                           ylim=(0, 0.1)))
    plot("tnd7677_fig29.png", panels, "TN D-7677 Fig. 29: rpm sweeps, full-stiffness wing")
    return out


def quarter_rpm(vk, mu_hi=0.840):
    """Test schedule of Fig. 30 (p.150): 229 rpm up to 155 kn, above it V / Omega R = 0.840."""
    if vk <= 155.0 + 1e-9:
        return 229.0
    return vk * KN / (mu_hi * R) * 60.0 / TWOPI


def run_fig30(rep, quick):
    V = np.arange(40.0, 210.01, 10.0 if quick else 5.0)
    rep.p("=" * 100)
    rep.p("Fig. 30 - velocity sweep, quarter-stiffness wing; 229 rpm to 155 kn, above it V / Omega R = 0.840 "
          "(test schedule, p.150); '229 held' keeps the rotor speed")
    act = vsweep(None, V, rpm_of=quarter_rpm, stiff="quarter")
    hold = vsweep(model(229.0, "quarter"), V, stiff="quarter")
    rep.p("    V_kn   rpm  V/OmR | q1 f/rev  zeta |  p f/rev  zeta | (229 held) q1 zeta  p zeta")
    for r, h in zip(act, hold):
        rep.p(f"    {r['V_kn']:5.0f} {r['rpm']:5.0f} {r['mu']:6.3f} | {r['q1'][0]:7.4f} {r['q1'][1]:6.4f} | "
              f"{r['p'][0]:7.4f} {r['p'][1]:6.4f} | {h['q1'][1]:6.4f} {h['p'][1]:6.4f}")
    out = {"act": act, "hold": hold}
    # test points: FLAAP at the point's own rotor speed (printed V / Omega R above 155 kn)
    for mode in ("q1", "p"):
        _, te = table(f"fig30_test_{mode}")
        _, tf = table(f"fig30a_test_{mode}")
        dz, df = [], []
        rep.p(f"  {mode} vs test (each point at its own rotor speed):")
        for row in te:
            vk, z, mu = row[0], row[1], row[2]
            rpm = 229.0 if not np.isfinite(mu) else vk * KN / (mu * R) * 60.0 / TWOPI
            r, _ = roots_at(model(rpm, "quarter"), vk * KN)
            dz.append(r[mode][1] - z)
            rep.p(f"    V {vk:6.1f} kn  rpm {rpm:5.1f}  test zeta {z:.4f}  FLAAP {r[mode][1]:.4f}  diff {dz[-1]:+.4f}")
        for row in tf:
            vk, f, mu = row[0], row[1], row[2]
            rpm = 229.0 if not np.isfinite(mu) else vk * KN / (mu * R) * 60.0 / TWOPI
            r, _ = roots_at(model(rpm, "quarter"), vk * KN)
            df.append(r[mode][0] - f)
            rep.p(f"    V {vk:6.1f} kn  rpm {rpm:5.1f}  test f {f:.4f}/rev  FLAAP {r[mode][0]:.4f}  diff {df[-1]:+.4f}")
        out[f"test_zeta_{mode}"] = rep.stats(f"{mode} damping, FLAAP - test", dz)
        rep.stats(f"{mode} damping, Johnson theory (actual rpm) - test",
                  theory_minus_test(f"fig30_test_{mode}", f"fig30_theory_{mode}"))
        out[f"test_freq_{mode}"] = rep.stats(f"{mode} frequency [/rev], FLAAP - test", df)
        out[f"theory_zeta_{mode}"] = rep.stats(f"{mode} damping, FLAAP (test schedule) - Johnson theory (actual rpm)",
                                               curve_diff(act, "V_kn", mode, 1, f"fig30_theory_{mode}"))
    panels = []
    for mode in ("q1", "p"):
        _, te = table(f"fig30_test_{mode}")
        _, th = table(f"fig30_theory_{mode}")
        x, y = series(act, mode, 1, "V_kn")
        x2, y2 = series(hold, mode, 1, "V_kn")
        panels.append(dict(series=[("pts", te[:, 0], te[:, 1], "test", "ko"),
                                   ("line", th[:, 0], th[:, 1], "Johnson theory (actual rpm)", "k-"),
                                   ("line", x, y, "FLAAP test schedule", "r-"), ("line", x2, y2, "FLAAP 229 rpm held",
                                                                                 "r--")],
                           xlabel="V [kn]", ylabel="damping ratio", title=f"{mode} damping", ylim=(0, 0.1)))
    ser = []
    for mode, c in (("q1", "r"), ("p", "g")):
        _, te = table(f"fig30a_test_{mode}")
        ser.append(("pts", te[:, 0], te[:, 1], f"test {mode}", c + "o"))
        x, y = series(act, mode, 0, "V_kn")
        ser.append(("line", x, y, f"FLAAP {mode}", c + "-"))
    panels.append(dict(series=ser, xlabel="V [kn]", ylabel="frequency [/rev]", title="frequencies", ylim=(0, 1.8)))
    plot("tnd7677_fig30.png", panels, "TN D-7677 Fig. 30: quarter-stiffness wing, 229 rpm (test schedule above 155 kn)")
    return out


def run_fig31(rep, quick):
    rpms = np.arange(225.0, 600.01, 50.0 if quick else 15.0)
    rep.p("=" * 100)
    rep.p("Fig. 31 - rpm sweeps, quarter-stiffness wing, q1 and p damping")
    out, allt, allj = {}, {"q1": [], "p": []}, {"q1": [], "p": []}
    for vk in (150.0, 170.0):
        res = rsweep(vk, rpms, stiff="quarter")
        out[vk] = res
        rep.p(f"  V = {vk:.0f} kn:  rpm " + " ".join(f"{r['rpm']:.0f}" for r in res))
        for mode in ("q1", "p"):
            rep.p(f"          {mode} zeta " + " ".join(f"{r[mode][1]:.4f}" for r in res))
            d, _ = compare_points(rep, f"{mode} damping vs test", res, "rpm", mode, 1,
                                  f"fig31_test_{mode}_{vk:.0f}kn")
            allt[mode] += d
            rep.stats(f"{mode} damping {vk:.0f} kn, Johnson theory - test",
                      theory_minus_test(f"fig31_test_{mode}_{vk:.0f}kn", f"fig31_theory_{mode}_{vk:.0f}kn"))
            dj = curve_diff(res, "rpm", mode, 1, f"fig31_theory_{mode}_{vk:.0f}kn")
            rep.stats(f"{mode} damping {vk:.0f} kn, FLAAP - Johnson theory", dj)
            allj[mode] += dj
    for mode in ("q1", "p"):
        out[f"stat_test_{mode}"] = rep.stats(f"Fig. 31 {mode} damping, FLAAP - test (all)", allt[mode])
        out[f"stat_theory_{mode}"] = rep.stats(f"Fig. 31 {mode} damping, FLAAP - theory (all)", allj[mode])
    panels = []
    for vk in (150.0, 170.0):
        for mode in ("q1", "p"):
            _, te = table(f"fig31_test_{mode}_{vk:.0f}kn")
            _, th = table(f"fig31_theory_{mode}_{vk:.0f}kn")
            x, y = series(out[vk], mode, 1, "rpm")
            panels.append(dict(series=[("pts", te[:, 0], te[:, 1], "test", "ko"),
                                       ("line", th[:, 0], th[:, 1], "Johnson theory", "k-"),
                                       ("line", x, y, "FLAAP", "r-")],
                               xlabel="rotor speed [rpm]", ylabel="damping ratio", title=f"{mode}, V = {vk:.0f} kn",
                               ylim=(0, 0.1)))
    plot("tnd7677_fig31.png", panels, "TN D-7677 Fig. 31: rpm sweeps, quarter-stiffness wing")
    return out


def run_fig33(rep, sw28, f30):
    rep.p("=" * 100)
    rep.p("Fig. 33 - q1 damping vs V / Omega R: full stiffness (458 rpm), quarter stiffness (229 rpm schedule), "
          "full stiffness without cyclic lag; zeta - 1 lag mode frequency")
    out = {}
    b = sw28["baseline"]
    d, _ = compare_points(rep, "full-stiffness q1 vs test", b, "mu", "q1", 1, "fig33a_full_test_q1")
    out["full_test"] = rep.stats("q1 full, FLAAP - test", d)
    quarter = [r for r in f30["act"] if r["V_kn"] <= 155.0 + 1e-9]       # 229 rpm part (V / Omega R increasing)
    d, _ = compare_points(rep, "quarter-stiffness q1 vs test", quarter, "mu", "q1", 1, "fig33a_quarter_test_q1")
    out["quarter_test"] = rep.stats("q1 quarter, FLAAP - test", d)
    out["full_theory"] = rep.stats("q1 full, FLAAP - Johnson theory",
                                   curve_diff(b, "mu", "q1", 1, "fig33a_theory_q1_full"))
    if "nolag" in sw28:
        out["nolag_theory"] = rep.stats("q1 without cyclic lag, FLAAP nolag - Johnson theory without zeta_1C, zeta_1S",
                                        curve_diff(sw28["nolag"], "mu", "q1", 1, "fig33a_theory_q1_nolag"))
    d, _ = compare_points(rep, "zeta - 1 frequency vs Johnson theory", b, "mu", "lag-1", 0,
                          "fig33b_theory_lag_regressive", unit="freq")
    out["lag_theory"] = rep.stats("zeta - 1 frequency [/rev], FLAAP - Johnson theory", d)
    _, ft = table("fig33a_full_test_q1")
    _, qt = table("fig33a_quarter_test_q1")
    _, th = table("fig33a_theory_q1_full")
    _, nl = table("fig33a_theory_q1_nolag")
    ser = [("pts", ft[:, 0], ft[:, 1], "test full", "ko"), ("pts", qt[:, 0], qt[:, 1], "test quarter", "ks"),
           ("line", th[:, 0], th[:, 1], "Johnson full", "k-"), ("line", nl[:, 0], nl[:, 1], "Johnson no cyclic lag",
                                                                 "k--")]
    x, y = series(b, "q1", 1, "mu")
    ser.append(("line", x, y, "FLAAP full", "r-"))
    x, y = series(quarter, "q1", 1, "mu")
    ser.append(("line", x, y, "FLAAP quarter (229 rpm)", "m-"))
    if "nolag" in sw28:
        x, y = series(sw28["nolag"], "q1", 1, "mu")
        ser.append(("line", x, y, "FLAAP full, no lag", "r--"))
    _, lg = table("fig33b_theory_lag_regressive")
    x, y = series(b, "lag-1", 0, "mu")
    x2, y2 = series(b, "q1", 0, "mu")
    panels = [dict(series=ser, xlabel="V / Omega R", ylabel="q1 damping ratio", title="q1 damping", ylim=(0, 0.08)),
              dict(series=[("line", lg[:, 0], lg[:, 1], "Johnson zeta-1", "k-"), ("line", x, y, "FLAAP zeta-1", "r-"),
                           ("line", x2, y2, "FLAAP q1", "b-")],
                   xlabel="V / Omega R", ylabel="frequency [/rev]", title="zeta - 1 and q1 frequency (full)",
                   ylim=(0, 1.0))]
    plot("tnd7677_fig33.png", panels, "TN D-7677 Fig. 33: influence of the rotor lag motion on q1 damping")
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--only", default="fig28,fig29,fig30,fig31,fig33")
    ap.add_argument("--quick", action="store_true", help="coarse grids, baseline only (smoke test)")
    a = ap.parse_args()
    only = set(a.only.split(","))
    rep = Report()
    rep.p("NASA TN D-7677 Bell proprotor on a cantilever wing: FLAAP (whirl route, coupled model) vs full-scale test "
          "and Johnson's theory (digitised, digitized_tnd7677.txt)")
    rep.p(f"config: {CFG.name}; damping ratio zeta = -Re / |lambda|; frequency |Im lambda| / Omega")
    rep.p("No test point reached a flutter boundary (tunnel limit about 200 kn); the comparison is of the damping "
          "and frequency of the stable wing modes.")
    t0 = time.time()
    sw28 = f30 = None
    if "fig28" in only or "fig33" in only:
        sw28, s28 = run_fig28(rep, a.quick)
    if "fig29" in only:
        run_fig29(rep, a.quick)
    if "fig30" in only or "fig33" in only:
        f30 = run_fig30(rep, a.quick)
    if "fig31" in only:
        run_fig31(rep, a.quick)
    if "fig33" in only and sw28 is not None and f30 is not None:
        run_fig33(rep, sw28, f30)
    rep.p(f"run time {time.time() - t0:.0f} s")
    OUT.mkdir(parents=True, exist_ok=True)
    name = "tnd7677_comparison" + ("_quick" if a.quick else "") + ".txt"
    (OUT / name).write_text("\n".join(rep.lines) + "\n", encoding="utf-8")
    print(f"wrote {OUT / name}")


if __name__ == "__main__":
    main()
