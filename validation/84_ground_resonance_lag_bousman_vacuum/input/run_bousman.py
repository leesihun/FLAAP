"""Ground resonance in vacuo vs experiment: NASA CP-10007 (Bousman 1988), hingeless model rotor with tantalum rods
(Lock number 0.0182) on a gimbal with body pitch and roll springs.

Every point goes through the whirl route's own model builder (flaap.launcher.whirl_routes.build_model) with the
resolved keys of config_bousman_case2_875rpm.txt; the rotor-speed sweep changes rotor_rpm and, with it, the lag
damping ratio (the report gives 0.185 % critical at the nonrotating lag frequency; it is held as a constant viscous
damper c = 2 zeta0 I omega0, i.e. rotor_lag_damping = zeta0 omega0 / (nu Omega) at each speed).  Model: mode upward
(rotor plane 0.241 m above the gimbal), hinged flap and hinged lag at the flexure centreline (equivalent hinges),
3 blades (multiblade coordinates: constant coefficients), body pitch + roll about the gimbal, hover (V = 0).

Cases (reference_bousman_cp10007.txt):
  case 2  body pitch and roll free (Table 10 springs and inertias): Table 12 (p.38), ground resonance near 875 rpm
  case 1  pitch locked out: Table 2 gives a 27.0 Hz pitch mode; the pitch spring is set to give 27.0 Hz with the
          total pitch inertia (body + blades); roll as Case 2 (only Case-2 body data are printed): Table 11 (p.37)
Variants:
  vacuum   main result: in_vacuo true (no air loads; before the key existed density 1e-9 kg/m^3 stood for it)
  drag     sensitivity with the report's rod aerodynamics (Table 3: a = 0, cd0 = 1.0) at the density implied by the
           Lock number 0.0182 with I = 59.87 lbm in^2: rho = gamma I / (cd0 c R^4) = 1.212 kg/m^3
  calc     Table 8 "calculated" mass column (1.574 lbm, 8.580 in, 61.99 lbm in^2) instead of "adjusted"
  gravity  blade weight above the gimbal: both body springs reduced by N m_b g h (FLAAP has no gravity)
  i543     rotor inertia about the gimbal as Table 10 assumes (543 lbm in^2) instead of FLAAP's own blade point
           masses (623 lbm in^2): body inertias reduced by the difference
Modes are picked by kinetic-energy share and frequency: collective lag / flap = largest lag_0 / flap_0 share;
regressing lag = largest cyclic-lag share among the roots below 1/rev (the progressing lag is above); regressing flap
= lowest remaining oscillatory root; body pitch / roll = largest pitch / roll share of the rest (Case 1: the locked
27 Hz pitch mode).  sigma = Re(lambda) [1/s], frequency = Im(lambda) / 2 pi [Hz].

    python -X utf8 validation/84_ground_resonance_lag_bousman_vacuum/input/run_bousman.py
"""
from __future__ import annotations

import csv
import math
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
sys.path.insert(0, str(ROOT))

from scipy.optimize import linear_sum_assignment  # noqa: E402

from flaap.io.results_txt import parse_txt  # noqa: E402
from flaap.launcher import parse_config, resolve  # noqa: E402
from flaap.launcher.whirl_routes import build_model  # noqa: E402

OUT = HERE.parent / "output"
CFG = HERE / "config_bousman_case2_875rpm.txt"
LBM, IN = 0.45359237, 0.0254
LBMIN2, INLB = LBM * IN * IN, 0.112984829
G = 9.80665
TWOPI = 2.0 * math.pi
ZETA0, F_LAG0, F_FLAP0 = 0.00185, 6.39, 3.01           # p.31, Table 9
MODES = ("regr_lag", "regr_flap", "body_pitch", "body_roll")


# ---------------------------------------------------------------- inputs from the report (reference file)
def source_inputs(mass="adjusted"):
    """FLAAP keys derived from the report's numbers (reference_bousman_cp10007.txt)."""
    m_lbm, xcg, I_lb = {"adjusted": (1.570, 8.594, 59.87), "calc": (1.574, 8.580, 61.99)}[mass]
    R, e_in = 0.3801, 3.35
    m, S, I = m_lbm * LBM, m_lbm * (xcg - e_in) * LBM * IN, I_lb * LBMIN2
    return {"rotor_radius": R, "rotor_chord": 0.0126,
            "rotor_flap_offset": e_in * IN / R, "rotor_lag_offset": e_in * IN / R,
            "rotor_blade_mass": m, "rotor_blade_static_moment": S, "rotor_blade_inertia": I,
            "rotor_flap_spring": I * (TWOPI * F_FLAP0) ** 2, "rotor_lag_spring": I * (TWOPI * F_LAG0) ** 2,
            "pivot_distance": 0.241, "pylon_pitch_stiffness": 1480 * INLB, "pylon_roll_stiffness": 849 * INLB,
            "pylon_pitch_inertia": 1710 * LBMIN2, "pylon_roll_inertia": 603 * LBMIN2, "pylon_damping": 0.03}


def base_values():
    vals, rep = resolve(parse_config(CFG))
    if rep.has_errors():
        raise SystemExit("config has errors")
    bad = [k for k, x in source_inputs().items() if abs(float(vals[k]) - x) > 2e-4 * abs(x)]
    if bad:
        raise SystemExit(f"config differs from the report inputs: {bad}")
    return vals


BASE = None


def values(rpm, case=2, variant="vacuum"):
    v = dict(BASE)
    v["rotor_rpm"] = float(rpm)
    if variant == "calc":
        v.update(source_inputs("calc"))
    if variant == "drag":
        I = 59.87 * LBMIN2
        v["density"] = 0.0182 * I / (1.0 * 0.0126 * 0.3801 ** 4)
        # the config is in_vacuo (no air-load keys): the rod aerodynamics are added here (Table 3: a = 0, cd0 = 1.0;
        # the rod starts at B.S. 5.423 in, Table 7 p.35)
        v.update(in_vacuo=False, rotor_lift_slope=1e-6, rotor_cd0=1.0, rotor_root_cutout=5.423 / 14.963,
                 rotor_twist_deg=0.0, collective_deg=0.0, rotor_inflow="none")
    m0 = build_model(v)[0]
    I_bl = m0.pylon.total_inertia(m0.rotor) - np.asarray(m0.pylon.inertia, float)   # blades about the gimbal
    if variant == "gravity":
        dk = 3 * v["rotor_blade_mass"] * G * v["pivot_distance"]
        v["pylon_pitch_stiffness"] -= dk
        v["pylon_roll_stiffness"] -= dk
    if variant == "i543":
        d = I_bl - 543 * LBMIN2
        v["pylon_pitch_inertia"] -= d[0]
        v["pylon_roll_inertia"] -= d[1]
    if case == 1:                                   # pitch locked: 27.0 Hz with the total pitch inertia (Table 2)
        Ip = v["pylon_pitch_inertia"] + I_bl[0]
        v["pylon_pitch_stiffness"] = Ip * (TWOPI * 27.0) ** 2
    m = build_model(v)[0]
    e, S, I = m.lag_section()
    Om = abs(m.rotor.omega)
    nu = math.sqrt(e * S / I + m.lag.spring / (I * Om * Om))
    v["rotor_lag_damping"] = ZETA0 * math.sqrt(m.lag.spring / I) / (nu * Om)
    return v, nu


def roots(rpm, case=2, variant="vacuum"):
    """{mode: (f Hz, sigma 1/s)} of the four low fixed-frame modes, plus all roots and nu."""
    v, nu = values(rpm, case, variant)
    m, thrust, coll, _ = build_model(v)
    vac = bool(v.get("in_vacuo", False))             # as the route: no operating point and no air loads in vacuo
    op = None if vac else m.operating_point(0.0, coll, thrust)
    M, C, K, _ = m.matrices(op, not vac)
    lam, vec = m.eigen(M, C, K)
    osc = list(range(len(lam)))                      # roots with Im >= 0 (an overdamped pair counts as f = 0)
    sh = np.array([m.participation(M, vec[:, i]) for i in osc])
    grp = {"lagc": sh[:, 5] + sh[:, 6], "flapc": sh[:, 2] + sh[:, 3], "pitch": sh[:, 0], "roll": sh[:, 1],
           "lag0": sh[:, 7], "flap0": sh[:, 4]}
    Om = abs(m.rotor.omega)
    free = set(osc)

    def take(score, ok=lambda j: True):
        j = max((j for j in free if ok(j)), key=lambda j: score[j])
        free.discard(j)
        return j
    take(grp["lag0"])                                # collective lag
    take(grp["flap0"])                               # collective flap
    sel = {"regr_lag": take(grp["lagc"], lambda j: lam[j].imag < Om)}           # below 1/rev: not progressing
    sel["regr_flap"] = min(free, key=lambda j: lam[j].imag if lam[j].imag > 1e-6 else 1e9)
    free.discard(sel["regr_flap"])
    sel["body_pitch"] = take(grp["pitch"])
    sel["body_roll"] = take(grp["roll"])
    res = {k: (lam[j].imag / TWOPI, lam[j].real) for k, j in sel.items()}
    smax = max(z.real for z in lam)                  # in vacuo the collective flap root is undamped (Re = 0 +- 1e-14)
    res["max_sigma"] = smax if smax > 1e-9 else min(smax, 0.0)
    res["nu"] = nu
    res["lag_damping_ratio"] = v["rotor_lag_damping"]
    return res


def onset(lo, hi, case=2, variant="vacuum"):
    """Rotor speed where the largest Re(lambda) crosses 0 between lo (stable) and hi (unstable), bisection."""
    if roots(lo, case, variant)["max_sigma"] > 0 or roots(hi, case, variant)["max_sigma"] <= 0:
        return float("nan")
    for _ in range(30):
        mid = 0.5 * (lo + hi)
        if roots(mid, case, variant)["max_sigma"] > 0:
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


# ---------------------------------------------------------------- test data
def _num(s):
    try:
        return float(s)
    except (TypeError, ValueError):
        return None


def test_table(case):
    f = HERE / ("data_bousman_cp10007_vacuum_case1_table11.csv" if case == 1 else
                "data_bousman_cp10007_vacuum_case2_table12.csv")
    rows = list(csv.DictReader(open(f, encoding="utf-8")))
    cols = {"regr_lag": "regr_lag_freq_Hz", "regr_flap": "regr_flap_freq_Hz", "body_roll": "body_roll_freq_Hz",
            "body_pitch": "body_pitch_freq_Hz",
            "sigma": "regr_lag_damping_per_s" if case == 1 else "regr_lag_damping_as_printed"}
    pts = {k: [] for k in cols}
    for r in rows:
        for k, c in cols.items():
            x = _num(r.get(c))
            if x is not None:
                pts[k].append((float(r["rpm"]), x))
    return pts


def mean_at(pts):
    d = {}
    for rpm, x in pts:
        d.setdefault(rpm, []).append(x)
    return {k: float(np.mean(v)) for k, v in sorted(d.items())}


def digitized():
    d = parse_txt((HERE / "digitized_cp10007_figs.txt").read_text(encoding="utf-8"))
    for t in d["tables"].values():                      # 'nan' cells are read as None
        t["rows"] = [[float("nan") if x is None else float(x) for x in r] for r in t["rows"]]
    return d


# ---------------------------------------------------------------- sweeps and output
def sweep(rpms, case=2, variant="vacuum"):
    return [(r, roots(r, case, variant)) for r in rpms]


def write_sweep(name, sw, title):
    lines = [f"% {title}", "% FLAAP whirl (mode upward, hinged flap + lag), run_bousman.py; sigma = Re(lambda) [1/s]",
             f"title  \"{title}\"", "", "table sweep",
             "  rpm  nu_lag_per_rev  lag_damping_ratio  " + "  ".join(f"f_{m}_Hz  sigma_{m}" for m in MODES)
             + "  max_sigma"]
    for r, d in sw:
        lines.append(f"  {r:g}  {d['nu']:.5f}  {d['lag_damping_ratio']:.6f}  "
                     + "  ".join(f"{d[m][0]:.4f}  {d[m][1]:.5f}" for m in MODES) + f"  {d['max_sigma']:.5f}")
    lines.append("end")
    (OUT / name).write_text("\n".join(lines) + "\n", encoding="utf-8")


def pct(a, b):
    return 100.0 * (a - b) / abs(b)


def compare_case(rep, case, sw):
    pts = test_table(case)
    rep.append(f"\ntable compare_case{case}")
    rep.append("  rpm  quantity  test_mean  flaap  diff  diff_pct")
    table = []
    for q in ("regr_lag", "body_pitch", "body_roll", "regr_flap", "sigma"):
        for rpm, ref in mean_at(pts[q]).items():
            d = dict(sw)[rpm]
            fl = d["regr_lag"][1] if q == "sigma" else d[q][0]
            table.append((rpm, q, ref, fl))
            rep.append(f"  {rpm:g}  {q}  {ref:.4f}  {fl:.4f}  {fl - ref:+.4f}  "
                       + (f"{pct(fl, ref):+.1f}" if q != "sigma" else "nan"))
    rep.append("end")
    return table


def isolated_lag_fit(rep):
    """Diagnostic: nu^2 = A + B / Omega^2 fitted to the test regressing-lag frequencies of Case 1 away from the body
    roll mode (no body coupling assumed: f = |1 - nu| Omega / 2 pi); A = e S / I, sqrt(B) = nonrotating lag freq."""
    pts = mean_at(test_table(1)["regr_lag"])
    X, Y = [], []
    for rpm, f in pts.items():
        Om = rpm * TWOPI / 60.0
        nu = 1.0 + TWOPI * f / Om if rpm < 500 else 1.0 - TWOPI * f / Om
        X.append([1.0, 1.0 / Om ** 2])
        Y.append(nu * nu)
    (A, B), *_ = np.linalg.lstsq(np.array(X), np.array(Y), rcond=None)
    s = source_inputs()
    e = s["rotor_flap_offset"] * s["rotor_radius"]
    A0 = e * s["rotor_blade_static_moment"] / s["rotor_blade_inertia"]
    rep.append("\n% Diagnostic (not a result): isolated-blade lag law nu^2 = A + B / Omega^2 fitted to the Case 1 "
               "test frequencies (f = |1 - nu| Omega)")
    rep.append(f"lagfit_A_test   {A:.4f}   % e S / I implied by the test; FLAAP input (Table 8 adjusted): {A0:.4f}")
    rep.append(f"lagfit_f0_test  {math.sqrt(B) / TWOPI:.3f}   % Hz, nonrotating lag frequency implied; Table 9: 6.39")
    rep.append(f"lagfit_zero_rpm_test  {60 / TWOPI * math.sqrt(B / (1 - A)):.1f}   % rpm where nu = 1; FLAAP inputs: "
               f"{60 / TWOPI * TWOPI * F_LAG0 / math.sqrt(1 - A0):.1f}")


def plot_case(case, sw, swd, dig, path):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    pts = test_table(case)
    rr = np.array([r for r, _ in sw])
    fig, ax = plt.subplots(1, 2, figsize=(12.5, 5.0))
    colors = {"regr_lag": "#1b7a3a", "body_pitch": "#2f6db3", "body_roll": "#8a4fb0", "regr_flap": "#c07a1a"}
    names = {"regr_lag": "regressing lag", "body_pitch": "body pitch", "body_roll": "body roll",
             "regr_flap": "regressing flap"}
    marks = {"regr_lag": "o", "body_pitch": "s", "body_roll": "D", "regr_flap": "^"}
    for mname in MODES:
        if case == 1 and mname == "body_pitch":
            continue
        ax[0].plot(rr, [d[mname][0] for _, d in sw], color=colors[mname], lw=1.8, label=f"FLAAP {names[mname]}")
        p = np.array(pts[mname]) if pts[mname] else None
        if p is not None:
            ax[0].plot(p[:, 0], p[:, 1], marks[mname], mfc="none", mec="0.45", ms=6,
                       label=f"test {names[mname]}")
    if case == 2:
        t = dig["tables"]["flair_case2_frequency"]
        cols = t["columns"]
        arr = np.array(t["rows"], float)
        for j, mname in ((1, "regr_lag"), (2, "body_pitch"), (3, "body_roll")):
            ok = np.isfinite(arr[:, j])
            ax[0].plot(arr[ok, 0], arr[ok, j], "x", color="k", ms=7,
                       label="FLAIR (figure reading)" if j == 1 else None)
    ax[0].set_xlabel("rotor speed [rpm]")
    ax[0].set_ylabel("fixed-system frequency [Hz]")
    ax[0].set_xlim(200, 1000)
    ax[0].set_ylim(0, 7)
    ax[0].grid(alpha=0.3)
    ax[0].legend(fontsize=7, ncol=2, loc="upper left")
    ax[0].set_title(f"Case {case}: modal frequencies")
    # damping
    p = np.array(pts["sigma"])
    ax[1].plot(p[:, 0], p[:, 1], "o", mfc="none", mec="0.45", ms=6, label="test (Table %d)" % (11 if case == 1 else 12))
    ax[1].plot(rr, [d["regr_lag"][1] for _, d in sw], color="#1b7a3a", lw=2.0, label="FLAAP vacuum")
    if swd is not None:
        ax[1].plot([r for r, _ in swd], [d["regr_lag"][1] for _, d in swd], color="#1b7a3a", lw=1.3, ls="--",
                   label="FLAAP with rod drag (cd0 1.0)")
    if case == 2:
        t = np.array(dig["tables"]["codes_case2_damping"]["rows"], float)
        for j, lab, mk in ((1, "E927-1", "+"), (2, "FLAIR", "x"), (3, "DART", "1")):
            ok = np.isfinite(t[:, j])
            ax[1].plot(t[ok, 0], t[ok, j], mk, color="k", ms=8, label=f"{lab} (figure reading)")
        b = float(dig["values"]["codes_case2_boundary_rpm"])
        ax[1].errorbar([b], [0.0], xerr=[float(dig["values"]["codes_case2_boundary_uncertainty_rpm"])], fmt="s", color="k",
                       ms=5, capsize=4, label="codes: sigma = 0 (Fig. 12)")
    ax[1].axhline(0, color="0.3", lw=0.8)
    ax[1].set_xlabel("rotor speed [rpm]")
    ax[1].set_ylabel("regressing lag decay rate sigma = Re(lambda) [1/s]")
    ax[1].set_xlim(200, 1000)
    ax[1].set_ylim(-0.4, 0.7 if case == 2 else 0.1)
    ax[1].grid(alpha=0.3)
    ax[1].legend(fontsize=7, loc="upper left")
    ax[1].set_title(f"Case {case}: regressing lag damping (+ = unstable)")
    fig.suptitle("NASA CP-10007 tantalum-rod rotor on a pitch / roll gimbal (simulated vacuum): FLAAP vs test",
                 fontsize=10)
    fig.tight_layout()
    fig.savefig(path, dpi=150)
    plt.close(fig)


def main():
    global BASE
    BASE = base_values()
    OUT.mkdir(exist_ok=True)
    dig = digitized()
    grid = sorted(set(list(range(200, 1001, 10)) + [250, 350, 450, 550, 650, 670, 675, 705, 810, 850, 860, 870, 880]))
    rep = ["% FLAAP vs NASA CP-10007 (Bousman 1988) simulated-vacuum rotor-body stability; run_bousman.py",
           "% test: Tables 11 / 12 (means of the repeat points); codes: digitized_cp10007_figs.txt (figure readings)"]
    sw2 = sweep(grid, 2, "vacuum")
    write_sweep("sweep_case2_vacuum.txt", sw2, "Case 2 (pitch + roll), vacuum")
    sw2d = sweep(grid, 2, "drag")
    write_sweep("sweep_case2_drag.txt", sw2d, "Case 2 (pitch + roll), rod profile drag cd0 1.0, rho 1.212")
    sw1 = sweep(grid, 1, "vacuum")
    write_sweep("sweep_case1_vacuum.txt", sw1, "Case 1 (roll only), vacuum")
    sw1d = sweep(grid, 1, "drag")
    write_sweep("sweep_case1_drag.txt", sw1d, "Case 1 (roll only), rod profile drag")
    fine1 = sweep(np.arange(600.0, 722.0, 2.0), 1, "vacuum")
    write_sweep("sweep_case1_vacuum_fine.txt", fine1, "Case 1 (roll only), vacuum, 600-720 rpm")

    # headline: Case 2 onset
    rep.append("\n% Case 2 ground resonance onset (largest Re(lambda) = 0)")
    rep.append("test_onset_rpm  875   % text p.29 'about 875'; Table 12: stable at 870, unstable at 880")
    rep.append(f"codes_onset_rpm  {dig['values']['codes_case2_boundary_rpm']}   % Fig. 12 reading +-10 (E927-1, FLAIR, DART)")
    ons = {}
    for var in ("vacuum", "drag", "calc", "gravity", "i543"):
        ons[var] = onset(850.0, 1000.0, 2, var)
        rep.append(f"flaap_onset_rpm_{var}  {ons[var]:.1f}   % {pct(ons[var], 875):+.1f} % vs 875")
    d870 = roots(870.0, 2, "vacuum")
    rep.append(f"flaap_regr_lag_Hz_at_870  {d870['regr_lag'][0]:.3f}   % test 3.257 (mean of 3.25, 3.27, 3.25)")
    do = roots(ons["vacuum"] - 0.05, 2, "vacuum")
    rep.append(f"flaap_regr_lag_Hz_at_onset  {do['regr_lag'][0]:.3f}  flaap_body_pitch_Hz_at_onset  "
               f"{do['body_pitch'][0]:.3f}   % test at 880: lag 3.35 (unstable); pitch 3.38 at 870")
    for var in ("calc", "gravity", "i543"):
        d = roots(870.0, 2, var)
        rep.append(f"sens_{var}_870: regr_lag {d['regr_lag'][0]:.3f} Hz, pitch {d['body_pitch'][0]:.3f} Hz, "
                   f"roll {d['body_roll'][0]:.3f} Hz")
    # Case 1 weak instability
    pos = [(r, d) for r, d in fine1 if d["max_sigma"] > 0]
    rep.append("\n% Case 1 weak instability (test: +0.010 / +0.005 / +0.003 1/s at 670 rpm, -0.013..-0.015 at 675)")
    if pos:
        rep.append(f"flaap_case1_unstable_rpm  {pos[0][0]:g} .. {pos[-1][0]:g}   max sigma "
                   f"{max(d['max_sigma'] for _, d in pos):.4f}")
    else:
        mn = min(fine1, key=lambda t: abs(t[1]["regr_lag"][1]))
        rep.append(f"flaap_case1_unstable_rpm  none   % least stable regressing lag: sigma {mn[1]['regr_lag'][1]:.4f}"
                   f" at {mn[0]:g} rpm")
    cross = [r for (r, d), (r2, d2) in zip(fine1[:-1], fine1[1:])
             if (d["regr_lag"][0] - d["regr_flap"][0]) * (d2["regr_lag"][0] - d2["regr_flap"][0]) <= 0]
    rep.append(f"flaap_case1_lag_flap_crossing_rpm  {cross[0] if cross else 'nan'}   % test: about 670-675 rpm")
    # FLAIR frequency comparisons (Case 2)
    rep.append("\ntable compare_flair_case2_frequency")
    rep.append("  rpm  mode  flair  flaap  diff_pct")
    t = dig["tables"]["flair_case2_frequency"]
    for row in t["rows"]:
        rpm = float(row[0])
        d = roots(rpm, 2, "vacuum")
        for j, mname in ((1, "regr_lag"), (2, "body_pitch"), (3, "body_roll"), (4, "regr_flap")):
            ref = float(row[j])
            if np.isfinite(ref):
                rep.append(f"  {rpm:g}  {mname}  {ref:.2f}  {d[mname][0]:.3f}  {pct(d[mname][0], ref):+.1f}")
    rep.append("end")
    rep.append("\ntable compare_codes_case2_damping")
    rep.append("  rpm  e927  flair  dart  flaap_vacuum  flaap_drag")
    for row in dig["tables"]["codes_case2_damping"]["rows"]:
        rpm = float(row[0])
        rep.append(f"  {rpm:g}  {row[1]:g}  {row[2]:g}  {row[3]:g}  {roots(rpm, 2, 'vacuum')['regr_lag'][1]:.4f}  "
                   f"{roots(rpm, 2, 'drag')['regr_lag'][1]:.4f}")
    rep.append("end")
    t2 = compare_case(rep, 2, sw2)
    t1 = compare_case(rep, 1, sw1)
    # summary statistics
    rep.append("\n% Summary statistics (test means vs FLAAP vacuum; damping also with rod drag)")
    for case, tab, swd in ((2, t2, sw2d), (1, t1, sw1d)):
        for q in ("regr_lag", "body_pitch", "body_roll", "regr_flap"):
            dd = [pct(fl, ref) for rpm, qq, ref, fl in tab if qq == q and ref > 0.6]
            ad = [fl - ref for rpm, qq, ref, fl in tab if qq == q]
            if dd:
                rep.append(f"case{case}_{q}_mean_abs_pct  {np.mean(np.abs(dd)):.1f}   % points with f > 0.6 Hz; "
                           f"mean diff {np.mean(ad):+.3f} Hz, max |diff| {np.max(np.abs(ad)):.3f} Hz")
        sg = [(rpm, ref, fl) for rpm, qq, ref, fl in tab if qq == "sigma" and rpm < 860]
        sdd = dict(swd)
        rep.append(f"case{case}_sigma_mean_test  {np.mean([s[1] for s in sg]):.4f}  flaap_vacuum  "
                   f"{np.mean([s[2] for s in sg]):.4f}  flaap_drag  "
                   f"{np.mean([sdd[s[0]]['regr_lag'][1] for s in sg]):.4f}   % 250-850 rpm test speeds")
    isolated_lag_fit(rep)
    (OUT / "comparison_bousman.txt").write_text("\n".join(rep) + "\n", encoding="utf-8")
    plot_case(2, sw2, sw2d, dig, OUT / "bousman_case2_comparison.png")
    plot_case(1, sw1, sw1d, dig, OUT / "bousman_case1_comparison.png")
    print("\n".join(rep))


if __name__ == "__main__":
    main()
