"""Proprotor whirl flutter vs experiment: NASA TP-1047 Table II (76 measured points) and the two published theories
of Table III, with the whirl route's flapping-blade model (rotor_flap hinged).

Every point goes through the route's own model builder (flaap.launcher.whirl_routes.build_model, i.e. the resolved
keys of a `model whirl` / `mode forward` config).  Rig data and the measured / theory points are read from
reference_tp1047.txt.

Procedure (the test's): rotor speed n of the point is held, the speed V is increased, the collective is re-trimmed
to zero shaft torque (windmilling, rotor_torque 0) at every V, and the first speed at which a root of the 10x10
(5 DOF) system crosses into the right half plane is the flutter speed; its frequency and whirl sense (forward /
backward, from the sense of rotation of the pylon tilt orbit) are compared with Table II.  Two crossings are kept:
the first of any whirl sense (the onset a test would find) and the first of the sense that the test measured.

Variants (--variant)
  tp     inputs of the published theories (report p.12-13): section lift slope 5.73, no profile drag, no induced flow,
         lifting blade 0.16 R (0.24 R) .. 0.94 R, twist -23 deg, density 1.23 kg/m^3         [default, the shipped config]
  flaap  FLAAP default blade-element aerodynamics on the same rig: lift slope 2 pi, c_d0 0.01, momentum inflow
  lag    tp + Theodorsen lift lag of the 1/rev harmonics (rotor_unsteady theodorsen)

    python -X utf8 validation/81_whirl_proprotor_tp1047/input/run_tp1047.py [--variant tp] [--jobs 4] [--ids 40:26,...]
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
REF = HERE / "reference_tp1047.txt"
TWOPI = 2.0 * math.pi


def load_reference():
    p = parse_txt(REF.read_text(encoding="utf-8"))
    v, t = p["values"], p["tables"]
    pts = [dict(zip(t["flutter_points"]["columns"], r)) for r in t["flutter_points"]["rows"]]
    th = [dict(zip(t["theory_points"]["columns"], r)) for r in t["theory_points"]["rows"]]
    return v, pts, th


RIG, POINTS, THEORY = load_reference()


def rig(p):
    """Rig numbers of a Table II point: dict of SI values."""
    t = "eR005" if abs(p["e_over_R"] - 0.05) < 1e-9 else "eR013"
    late = t == "eR005" and 62 <= p["run"] <= 68          # pitch spring mechanism of runs 62-68 (Table I parentheses)
    sfx = "_runs62_68" if late else ""
    h1, h2 = float(RIG["hub_to_pitch_axis_m"]), float(RIG["hub_to_yaw_axis_m"])
    Ip = float(RIG[f"pylon_pitch_inertia_cg_{t}{sfx}_kgm2"]) + float(RIG[f"pylon_mass_pitch_{t}{sfx}_kg"]) \
        * float(RIG[f"pylon_cg_to_pitch_axis_{t}{sfx}_m"]) ** 2
    Iy = float(RIG[f"pylon_yaw_inertia_cg_{t}_kgm2"]) + float(RIG[f"pylon_mass_yaw_{t}_kg"]) \
        * float(RIG[f"pylon_cg_to_yaw_axis_{t}_m"]) ** 2
    return dict(R=float(RIG[f"radius_{t}_m"]), mb=float(RIG[f"blade_mass_{t}_kg"]),
                Sb=float(RIG[f"blade_static_moment_{t}_kgm"]), Ib=float(RIG[f"blade_inertia_{t}_kgm2"]),
                h1=h1, h2=h2, Ip=Ip, Iy=Iy, cut=float(RIG[f"root_cutout_{t}"]))


def values(p, variant="tp", extra=None):
    """Resolved whirl-route values of one Table II point (SI); the pylon stiffnesses are set by :func:`model_of`."""
    g = rig(p)
    v = dict(WHIRL_DEFAULTS)
    v.update(model="whirl", mode="forward", rotor_blades=int(RIG["blades"]), rotor_radius=g["R"],
             rotor_chord=float(RIG["blade_chord_m"]), rotor_root_cutout=g["cut"], rotor_tip_end=float(RIG["tip_end"]),
             rotor_lift_slope=float(RIG["theory_lift_slope"]), rotor_cd0=0.0, rotor_cl_max=50.0,
             rotor_twist_deg=float(RIG["blade_twist_deg"]), rotor_rpm=60.0 * p["n_hz"], rotor_polar_inertia=0.0,
             rotor_mass=0.0, rotor_torque=0.0, rotor_inflow="none", rotor_flap="hinged",
             rotor_flap_offset=p["e_over_R"], rotor_blade_mass=g["mb"], rotor_blade_static_moment=g["Sb"],
             rotor_blade_inertia=g["Ib"], rotor_flap_spring=0.0, rotor_flap_damping=0.0, rotor_delta3_deg=p["delta3_deg"],
             pivot_distance=g["h1"], pivot_distance_yaw=g["h2"], pylon_pitch_inertia=g["Ip"], pylon_yaw_inertia=g["Iy"],
             pylon_pitch_stiffness=1.0, pylon_yaw_stiffness=1.0, pylon_damping=p["two_zeta_p"] / 2.0,
             pylon_yaw_damping=p["two_zeta_y"] / 2.0, density=float(RIG["theory_density_kgm3"]))
    if variant == "flaap":
        v.update(rotor_lift_slope=2.0 * math.pi, rotor_cd0=0.01, rotor_inflow="momentum")
    elif variant == "lag":
        v.update(rotor_aero="theodorsen_lag")
    elif variant != "tp":
        raise ValueError(variant)
    for k, x in (extra or {}).items():                  # --set key=value / --set key=*factor (sensitivity runs)
        if isinstance(x, str) and x.startswith("*"):
            v[k] = float(v[k]) * float(x[1:])
        else:
            v[k] = x
    return v


def model_of(p, variant="tp", extra=None):
    """WhirlModel of a point.  The pylon spring of each axis gives the measured (zero-coning corrected) frequency
    ratio w/Omega of Table II with the total inertia of the pylon and the locked blades, as the report does."""
    m, _, _, _ = build_model(values(p, variant, extra))
    Om = m.rotor.omega
    Mt = m.pylon.total_inertia(m.rotor)
    m.pylon.stiffness = ((float(p["used_wp"]) * Om) ** 2 * Mt[0], (float(p["used_wy"]) * Om) ** 2 * Mt[1])
    return m


def whirl_dir(index, tol=1e-4):
    """Sense of the pylon tilt orbit: sign of the whirl index (+1 circular forward ... -1 circular backward, 0 planar);
    a nearly planar mode of a very unsymmetric pylon keeps the sign of its thin ellipse (as the report's phase angle)."""
    return 1 if index > tol else (-1 if index < -tol else 0)


def sweep(m, p, n_pts=None):
    """Roots of the system over V = 0.1 .. 2.0 Omega R at constant rotor speed (zero-torque collective at every V)."""
    OR = m.rotor.tip_speed
    V = np.linspace(0.1 * OR, 2.0 * OR, n_pts or 96)
    nd = m.ndof
    rows, ops, ok = [], [], []
    for v in V:
        try:
            op = m.operating_point(v, None, None, guess=ops[-1] if ops else None, torque=0.0)
        except ValueError:
            break                                       # collective range exhausted: stop the sweep here
        ops.append(op)
        M, C, K, _ = m.matrices(op, True)
        Mi = np.linalg.inv(M)
        A = np.block([[np.zeros((nd, nd)), np.eye(nd)], [-Mi @ K, -Mi @ C]])
        lam, X = np.linalg.eig(A)
        sel = np.where(lam.imag > 1e-9)[0]
        roots = []
        for i in sel:
            q = X[:2, i]
            q = q / (np.max(np.abs(q)) if np.max(np.abs(q)) > 0 else 1.0)
            roots.append((lam[i], whirl_dir(m.whirl_index(q)) if np.max(np.abs(X[:2, i])) > 1e-6 * np.max(np.abs(X[:, i])) else 0))
        rows.append(roots)
        ok.append(v)
    return np.array(ok), rows, ops


def crossings(Vs, rows):
    """First speed at which an unstable root of each whirl sense appears: {sense: (V, f_Hz)} (linear interpolation of
    the real part between the grid speeds; 'start' if unstable at the first speed)."""
    out = {}
    for d in (1, -1):
        for i in range(len(Vs)):
            un = [(lam, s) for lam, s in rows[i] if s == d and lam.real > 0.0]
            if not un:
                continue
            lam1 = max(un, key=lambda t: t[0].real)[0]
            if i == 0:
                out[d] = (Vs[0], lam1.imag / TWOPI, "start")
                break
            prev = min(rows[i - 1], key=lambda t: abs(t[0] - lam1))[0]
            r0, r1 = prev.real, lam1.real
            x = 0.0 if r1 == r0 else min(max(-r0 / (r1 - r0), 0.0), 1.0)
            out[d] = (Vs[i - 1] + x * (Vs[i] - Vs[i - 1]), (prev.imag + x * (lam1.imag - prev.imag)) / TWOPI, "ok")
            break
    return out


def run_point(args):
    p, variant, extra = args
    m = model_of(p, variant, extra)
    OR = m.rotor.tip_speed
    Vs, rows, ops = sweep(m, p)
    cr = crossings(Vs, rows)
    res = {"run": p["run"], "point": p["point"], "OR": OR, "n_hz": p["n_hz"], "swept_to": float(Vs[-1] / OR) if len(Vs) else 0.0}
    onset = min(cr.items(), key=lambda kv: kv[1][0]) if cr else None
    res["onset"] = None if onset is None else (onset[0], onset[1][0] / OR, onset[1][1] / p["n_hz"], onset[1][2])
    d = int(p["whirl"])
    res["same"] = None if d not in cr else (cr[d][0] / OR, cr[d][1] / p["n_hz"], cr[d][2])
    # collective at the test point, for the record
    i = int(np.argmin(np.abs(Vs - p["VF_over_OmegaR"] * OR))) if len(Vs) else 0
    res["collective_deg"] = float(ops[i].collective_deg) if ops else float("nan")
    return res


def theory_for(p, which):
    """Table III boundary of the test's whirl sense: (VF/OmegaR, wF/Omega) (None if the theory has none)."""
    rows = [t for t in THEORY if t["run"] == p["run"] and t["point"] == p["point"] and t["theory"] == which
            and int(t["whirl"]) == int(p["whirl"])]
    if rows:
        return rows[0]["VF_over_OmegaR"], rows[0]["wF_over_Omega"]
    return None


def pct(a, b):
    return 100.0 * (a - b) / b


def stats(x):
    x = np.asarray([v for v in x if v is not None and np.isfinite(v)], float)
    if x.size == 0:
        return "n=0"
    return (f"n={x.size:3d} mean {x.mean():+6.1f} %  mean|e| {np.abs(x).mean():5.1f} %  rms {np.sqrt((x ** 2).mean()):5.1f} %  "
            f"min {x.min():+6.1f}  max {x.max():+6.1f}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--variant", default="tp", choices=("tp", "flaap", "lag"))
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--ids", default="")
    ap.add_argument("--tag", default="")
    ap.add_argument("--set", nargs="*", default=[], help="route-key overrides, key=value or key=*factor (sensitivity)")
    a = ap.parse_args()
    pts = POINTS
    if a.ids:
        want = {tuple(int(x) for x in s.split(":")) for s in a.ids.split(",")}
        pts = [p for p in POINTS if (p["run"], p["point"]) in want]
    extra = {}
    for kv in a.set:
        k, x = kv.split("=", 1)
        try:
            extra[k] = float(x)
        except ValueError:
            extra[k] = x
    t0 = time.time()
    with ProcessPoolExecutor(max_workers=a.jobs) as ex:
        res = list(ex.map(run_point, [(p, a.variant, extra) for p in pts]))
    print(f"{len(pts)} points, {time.time() - t0:.0f} s")
    OUT.mkdir(exist_ok=True)
    tag = a.tag or a.variant
    L = [f"NASA TP-1047 proprotor whirl flutter: FLAAP variant '{tag}'" + (f" with {extra}" if extra else "")
         + " vs test (Table II) and the Table III theories",
         "error = (FLAAP - test) / test.  V_F/OmegaR, w_F/Omega as in the report.  Whirl: + forward, - backward.",
         "FLAAP columns: 'onset' = first speed at which any root becomes unstable (what a test sees first); 'same' = first "
         "unstable root of the whirl sense the test measured (- : none up to 2 Omega R).",
         "th15 / th1 = Table III theory (ref 15 gimbal + equivalent hub spring, ref 1 hinged blades) boundary of the "
         "test's whirl sense.", "flag: points whose printed Table II inputs are inconsistent (README).", ""]
    hdr = (f"{'run':>3} {'pt':>3} {'e/R':>4} {'d3':>4} {'w':>2} | {'VF test':>7} {'wF test':>7} | {'VF onset':>8} {'dir':>3} "
           f"{'err%':>6} {'wF':>5} {'err%':>6} | {'VF same':>7} {'err%':>6} {'wF':>5} {'err%':>6} | {'th15 VF':>7} {'err%':>6} "
           f"{'wF':>5} {'err%':>6} | {'th1 VF':>6} {'err%':>6} {'wF':>5} {'err%':>6}  flag")
    L.append(hdr)
    E = {k: [] for k in ("on_v", "on_w", "sm_v", "sm_w", "t15_v", "t15_w", "t1_v", "t1_w")}
    sub = []
    dir_ok = dir_n = same_n = 0
    for p, r in zip(pts, res):
        d = int(p["whirl"])
        vt, wt = p["VF_over_OmegaR"], p["wF_over_Omega"]
        on, sm = r["onset"], r["same"]
        t15, t1 = theory_for(p, "ref15"), theory_for(p, "ref1")
        cells = [f"{p['run']:3d} {p['point']:3d} {p['e_over_R']:4.2f} {p['delta3_deg']:4.1f} {'+' if d > 0 else '-':>2} | {vt:7.2f} {wt:7.2f} |"]
        if on is None:
            cells.append(f" {'none':>8} {'':>3} {'':>6} {'':>5} {'':>6} |")
        else:
            ev, ew = pct(on[1], vt), pct(on[2], wt)
            cells.append(f" {on[1]:8.3f} {'+' if on[0] > 0 else '-' if on[0] < 0 else '0':>3} {ev:+6.1f} {on[2]:5.2f} {ew:+6.1f} |")
            dir_n += 1
            dir_ok += int(on[0] == d)
            E["on_v"].append(ev)
            E["on_w"].append(ew)
        if sm is None:
            cells.append(f" {'-':>7} {'':>6} {'':>5} {'':>6} |")
        else:
            ev, ew = pct(sm[0], vt), pct(sm[1], wt)
            cells.append(f" {sm[0]:7.3f} {ev:+6.1f} {sm[1]:5.2f} {ew:+6.1f} |")
            E["sm_v"].append(ev)
            E["sm_w"].append(ew)
            same_n += 1
        for t, k in ((t15, "t15"), (t1, "t1")):
            if t is None:
                cells.append(f" {'-':>7} {'':>6} {'':>5} {'':>6} |")
            else:
                ev, ew = pct(t[0], vt), pct(t[1], wt)
                cells.append(f" {t[0]:7.2f} {ev:+6.1f} {t[1]:5.2f} {ew:+6.1f} |")
                E[k + "_v"].append(ev)
                E[k + "_w"].append(ew)
        flag = "" if p["flag"] == "-" else p["flag"][:40]
        L.append("".join(cells) + " " + flag)
        sub.append((p, r))
    L += ["", "Statistics (all points of the run; error in %)", f"  whirl sense of the first FLAAP instability = test: {dir_ok} / {dir_n}",
          f"  test sense reached by a FLAAP instability below 2 Omega R: {same_n} / {len(pts)}"]
    for key, title in (("on_v", "FLAAP onset      V_F/OmegaR"), ("on_w", "FLAAP onset      w_F/Omega"),
                       ("sm_v", "FLAAP same sense  V_F/OmegaR"), ("sm_w", "FLAAP same sense  w_F/Omega"),
                       ("t15_v", "theory ref 15    V_F/OmegaR"), ("t15_w", "theory ref 15    w_F/Omega"),
                       ("t1_v", "theory ref 1     V_F/OmegaR"), ("t1_w", "theory ref 1     w_F/Omega")):
        L.append(f"  {title:32s} {stats(E[key])}")
    dv1, dw1, dv15 = [], [], []
    for p, r in sub:
        t1, t15 = theory_for(p, "ref1"), theory_for(p, "ref15")
        if r["same"] and t1:
            dv1.append(pct(r["same"][0], t1[0]))
            dw1.append(pct(r["same"][1], t1[1]))
        if r["same"] and t15:
            dv15.append(pct(r["same"][0], t15[0]))
    L += ["", "FLAAP (same sense) minus the Table III theory, in % of the theory:",
          f"  vs theory ref 1  V_F/OmegaR {stats(dv1)}", f"  vs theory ref 1  w_F/Omega  {stats(dw1)}",
          f"  vs theory ref 15 V_F/OmegaR {stats(dv15)}"]
    # subsets (FLAAP same-sense V_F error)
    L += ["", "Subsets: FLAAP onset error of V_F/OmegaR | same-sense error of V_F/OmegaR | theory ref 1 | theory ref 15"]
    for name, sel in (("forward whirl (test)", lambda p: p["whirl"] > 0), ("backward whirl (test)", lambda p: p["whirl"] < 0),
                      ("e/R 0.05", lambda p: p["e_over_R"] < 0.1), ("e/R 0.13", lambda p: p["e_over_R"] > 0.1),
                      ("delta3 20 deg", lambda p: p["delta3_deg"] == 20), ("delta3 30 deg", lambda p: p["delta3_deg"] == 30),
                      ("delta3 6.75 / 10.5 deg", lambda p: p["delta3_deg"] < 15)):
        ss = [(p, r) for p, r in sub if sel(p)]
        on = [pct(r["onset"][1], p["VF_over_OmegaR"]) for p, r in ss if r["onset"]]
        sm = [pct(r["same"][0], p["VF_over_OmegaR"]) for p, r in ss if r["same"]]
        t1 = [pct(theory_for(p, "ref1")[0], p["VF_over_OmegaR"]) for p, r in ss if theory_for(p, "ref1")]
        t15 = [pct(theory_for(p, "ref15")[0], p["VF_over_OmegaR"]) for p, r in ss if theory_for(p, "ref15")]
        L.append(f"  {name:24s} on {stats(on)}")
        L.append(f"  {'':24s} sm {stats(sm)}")
        L.append(f"  {'':24s} t1 {stats(t1)}")
        L.append(f"  {'':24s} t15 {stats(t15)}")
    (OUT / f"tp1047_comparison_{tag}.txt").write_text("\n".join(L) + "\n", encoding="utf-8")
    print("\n".join(L[-40:]))
    try:
        figure(sub, E, tag)
    except Exception as exc:                                       # noqa: BLE001
        print("figure failed:", exc)


def figure(sub, E, tag):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(1, 2, figsize=(10.5, 4.8))
    for k, (name, idx) in enumerate((("V_F / (Omega R)", 0), ("omega_F / Omega", 1))):
        a = ax[k]
        for p, r in sub:
            vt = p["VF_over_OmegaR"] if idx == 0 else p["wF_over_Omega"]
            mk = "o" if p["whirl"] > 0 else "s"
            if r["same"] is not None:
                a.plot(vt, r["same"][0] if idx == 0 else r["same"][1], mk, color="C0", mfc="none", ms=5)
            t1 = theory_for(p, "ref1")
            if t1:
                a.plot(vt, t1[idx], mk, color="C3", ms=3)
        lim = [0, 1.5 if idx == 0 else 0.9]
        a.plot(lim, lim, "k-", lw=0.8)
        a.plot(lim, [0.8 * x for x in lim], "k:", lw=0.6)
        a.plot(lim, [1.2 * x for x in lim], "k:", lw=0.6)
        a.set_xlim(lim)
        a.set_ylim(lim)
        a.set_xlabel(f"test {name}")
        a.set_ylabel(f"calculated {name}")
        a.grid(alpha=0.3)
    ax[0].plot([], [], "o", color="C0", mfc="none", label="FLAAP (same whirl sense)")
    ax[0].plot([], [], "o", color="C3", ms=3, label="Table III theory ref 1")
    ax[0].plot([], [], "ko", label="circle: forward, square: backward", mfc="none", ms=0)
    ax[0].legend(fontsize=8, loc="upper left")
    fig.suptitle(f"TP-1047 proprotor whirl flutter, variant {tag}: dotted lines +-20 %", fontsize=10)
    fig.tight_layout()
    fig.savefig(OUT / f"tp1047_vf_{tag}.png", dpi=130)


if __name__ == "__main__":
    main()
