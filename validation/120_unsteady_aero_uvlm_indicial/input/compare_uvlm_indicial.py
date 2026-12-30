"""Validation 120 - FLAAP UVLM indicial lift build-up of finite wings against the published indicial functions.

Reads the FLAAP run folders in ../output and reference_indicial.csv, writes ../output/compare_uvlm_indicial.txt
(config grammar) and ../output/compare_uvlm_indicial.png.  Computes nothing new except the normalisations:
  s     = 2 U t / c_root                      distance in half root chords (the sources' unit)
  k1(s) = CL(s) / CL_steady_VLM               angle step: lift build-up normalised by the steady VLM lift of the same mesh
  k2(s) = CL(s) / (CL_alpha_VLM w0 / U)       sharp-edged gust: same
Run from the repo root:   python -X utf8 validation/120_unsteady_aero_uvlm_indicial/input/compare_uvlm_indicial.py
"""
import csv
import math
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "output")
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "..")))
from flaap.io.results_txt import read_result  # noqa: E402

C0 = 1.0            # root chord of every wing [m] (make_configs.py)
W0 = 0.1            # gust velocity of the gust runs [m/s]
S_LIST = [0.5, 1.0, 2.0, 3.0, 5.0, 8.0, 12.0, 20.0]
WINGS = {"rect4": "직사각형 A = 4", "rect6": "직사각형 A = 6", "ell3": "타원 A = 3", "ell6": "타원 A = 6"}
EN = {"rect4": "rectangular A = 4", "rect6": "rectangular A = 6", "ell3": "elliptic A = 3", "ell6": "elliptic A = 6"}


def ref_table():
    rows = [ln for ln in open(os.path.join(HERE, "reference_indicial.csv"), encoding="utf-8") if not ln.startswith("%")]
    return {r["id"]: r for r in csv.DictReader(rows)}


R = ref_table()


def refcoef(key):
    """[(a_i, b_i)] of  1 - sum a_i exp(-b_i s)  from the csv (coefficients column 'a1;b1;a2;b2')."""
    v = [float(x) for x in R[key]["coef"].split(";")]
    return list(zip(v[0::2], v[1::2]))


def ref_curve(key, s):
    s = np.asarray(s, float)
    y = np.ones_like(s)
    for a, b in refcoef(key):
        y = y - a * np.exp(-b * s)
    return y


def run_dir(name):
    return os.path.join(OUT, name)


def timehist(name):
    p = os.path.join(run_dir(name), "timehist_uvlm.txt")
    if not os.path.exists(p):
        return None
    r = read_result(p)
    return np.asarray(r["t"], float), np.asarray(r["series"]["CL"], float), r["meta"]


def summary(name):
    p = os.path.join(run_dir(name), "results.txt")
    return read_result(p)["summary"] if os.path.exists(p) else None


def steady_cla(key, suffix="steady"):
    s = summary(f"{key}_{suffix}")
    return None if s is None else float(s["CL_alpha_per_rad"]), float(s["aspect_ratio"])


def k_curve(name, kind, key=None):
    """(s, k) of one run; kind impulsive or gust."""
    th = timehist(name)
    if th is None:
        return None
    t, cl, meta = th
    U = float(meta["velocity"])
    s = 2 * U * t / C0
    if kind == "impulsive":
        ref = float(summary(name)["CL_steady_vlm"])
    else:
        ref = steady_cla(key if key else name.split("_")[0])[0] * W0 / U
    return s, cl / ref


def at(s, k, s0):
    return float(np.interp(s0, s, k))


def pct(a, b):
    return 100.0 * (a - b) / abs(b)


def main():
    rows = []      # kind, wing, s, flaap, ref, source
    curves = {}
    for key in WINGS:
        for kind in ("impulsive", "gust"):
            c = k_curve(f"{key}_{kind}", kind, key)
            if c is not None:
                curves[(key, kind)] = c
    # --- comparison rows
    refkey = {("ell3", "impulsive"): "jones_k1_a3", ("ell6", "impulsive"): "jones_k1_a6",
              ("ell3", "gust"): "jones_k2_a3", ("ell6", "gust"): "jones_k2_a6",
              ("rect4", "gust"): "drischler_k2_a4", ("rect6", "gust"): "drischler_k2_a6"}
    for (key, kind), (s, k) in curves.items():
        rk = refkey.get((key, kind))
        if rk is None:
            continue
        for s0 in S_LIST:
            f = at(s, k, s0)
            r = float(ref_curve(rk, [s0])[0])
            rows.append((kind, key, s0, f, r, rk))
    # --- steady slope
    slope = []
    for key, rk in (("ell3", "jones_cla_a3"), ("ell6", "jones_cla_a6")):
        st = steady_cla(key)
        if st:
            slope.append((key, st[0], st[1], float(R[rk]["value"]), rk))
    # --- statistics over s >= 1
    stats = []
    for (key, kind), (s, k) in curves.items():
        rk = refkey.get((key, kind))
        if rk is None:
            continue
        m = (s >= 1.0) & (s <= 20.0)
        d = k[m] - ref_curve(rk, s[m])
        stats.append((kind, key, float(np.max(np.abs(d))), float(np.sqrt(np.mean(d ** 2))), float(d.mean())))
    # --- consistency (sensitivity of FLAAP k1)
    sens = []
    for key in ("rect4", "ell3"):
        names = [(f"{key}_impulsive", "base: nchord 8, step 0.25, wake full")]
        extra = {"ds0125": "step 0.125", "ds05": "step 0.5", "nc4": "nchord 4", "nc12": "nchord 12",
                 "wake5": "wake truncated at 5 chords"}
        for suf, lab in extra.items():
            names.append((f"sens_{key}_{suf}", lab))
        for nm in sorted(os.listdir(OUT)) if os.path.isdir(OUT) else []:
            if nm.startswith(f"sens_{key}_span"):
                names.append((nm, "nspan " + nm.split("span")[1] + (" per segment" if key.startswith("ell") else "")))
        for nm, lab in names:
            c = k_curve(nm, "impulsive", key)
            if c is None:
                continue
            s, k = c
            sens.append((key, lab, [at(s, k, x) for x in (1.0, 3.0, 8.0, 20.0)], float(k[-1])))
    # gust sensitivity (rect4): chordwise grid with its matching time step
    gsens = []
    for nm, lab in (("rect4_gust", "base: nchord 8, step 0.25"), ("sens_rect4_gust_nc4", "nchord 4, step 0.5"),
                    ("sens_rect4_gust_nc16", "nchord 16, step 0.125")):
        c = k_curve(nm, "gust", "rect4")
        if c is not None:
            gsens.append((lab, [at(c[0], c[1], x) for x in (1.0, 1.75, 2.0, 2.5, 3.0, 5.0, 8.0, 12.0)]))
    # steady slope grid check
    grid = []
    for key in WINGS:
        a, b = steady_cla(key), steady_cla(f"sens_{key}", "steady_fine")
        if a and b:
            grid.append((key, a[0], b[0]))

    # --- text
    f4 = lambda x: f"{x:.4f}"  # noqa: E731
    L = ["% validation 120 - FLAAP UVLM lift build-up of finite wings vs published indicial functions "
         "(written by compare_uvlm_indicial.py)",
         "title  UVLM indicial lift of finite wings: FLAAP vs NACA TR-681 and TN 3748 (analytic level)",
         "s = 2 U t / c_root (half root chords); k = CL / CL_steady of the same FLAAP mesh",
         "% diff_pct = 100 (FLAAP - reference) / |reference|", "table compare",
         "  motion  wing  s  flaap  reference  diff_pct  reference_id"]
    for kind, key, s0, f, r, rk in rows:
        L.append(f'  {kind}  "{EN[key]}"  {s0:g}  {f4(f)}  {f4(r)}  {pct(f, r):+.2f}  {rk}')
    L += ["end", "", "% largest and RMS difference of k over 1 <= s <= 20, absolute (k units; 0.01 = 1 % of steady lift)",
          "table difference", "  motion  wing  max_abs  rms  mean"]
    for kind, key, mx, rms, mean in stats:
        L.append(f'  {kind}  "{EN[key]}"  {mx:.4f}  {rms:.4f}  {mean:+.4f}')
    L += ["end", "", "% steady lift slope CL_alpha per rad, FLAAP steady VLM vs the steady value of the reference",
          "table slope", "  wing  A_flaap  flaap  reference  diff_pct  reference_id"]
    for key, f, A, r, rk in slope:
        L.append(f'  "{EN[key]}"  {A:.3f}  {f4(f)}  {f4(r)}  {pct(f, r):+.2f}  {rk}')
    L += ["end", "", "% consistency: FLAAP against FLAAP (not validation)",
          "table slope_grid", "  wing  coarse  fine  diff_pct   % coarse = mesh of the runs, fine = nchord 16, nspan x2"]
    for key, a, b in grid:
        L.append(f'  "{EN[key]}"  {f4(a)}  {f4(b)}  {pct(a, b):+.2f}')
    L += ["end", "", "table sensitivity", "  wing  variant  k_s1  k_s3  k_s8  k_s20  k_end"]
    for key, lab, ks, kend in sens:
        L.append(f'  {key}  "{lab}"  ' + "  ".join(f4(x) for x in ks) + f"  {f4(kend)}")
    L.append("end")
    L += ["", "table sensitivity_gust", "  rect4_variant  k_s1  k_s1.75  k_s2  k_s2.5  k_s3  k_s5  k_s8  k_s12"]
    for lab, ks in gsens:
        L.append(f'  "{lab}"  ' + "  ".join(f4(x) for x in ks))
    L.append("end")
    # first-step spike (not compared)
    L += ["", "% first time step (s = 0.25): CL / CL_steady (contains the non-circulatory start impulse; not compared)"]
    for (key, kind), (s, k) in curves.items():
        if kind == "impulsive":
            L.append(f"% {key} impulsive: s {s[0]:.3f} k {k[0]:.3f}; s {s[1]:.3f} k {k[1]:.3f}")
    with open(os.path.join(OUT, "compare_uvlm_indicial.txt"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")
    print("\n".join(L))
    plot(curves)


def plot(curves):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    GREEN, GREY, INK, MUTED = "#0F5C4D", "#8A94A0", "#1F2933", "#5B6673"
    sg = np.linspace(0.0, 24, 400)
    fig, ax = plt.subplots(2, 2, figsize=(12.5, 8.4), sharex=True)
    spec = [
        (ax[0, 0], "impulsive", ("ell3", "ell6"), {"ell3": "jones_k1_a3", "ell6": "jones_k1_a6"},
         "Angle step (impulsive start), elliptic wings", "k1 = CL / CL steady"),
        (ax[0, 1], "impulsive", ("rect4", "rect6"), {}, "Angle step, rectangular wings (no reference in hand)", ""),
        (ax[1, 0], "gust", ("rect4", "rect6"), {"rect4": "drischler_k2_a4", "rect6": "drischler_k2_a6"},
         "Sharp-edged gust penetration, rectangular wings", "k2 = CL / CL steady"),
        (ax[1, 1], "gust", ("ell3", "ell6"), {"ell3": "jones_k2_a3", "ell6": "jones_k2_a6"},
         "Sharp-edged gust penetration, elliptic wings", ""),
    ]
    styles = {0: "-", 1: "--"}
    for a, kind, keys, rk, title, ylab in spec:
        for i, key in enumerate(keys):
            if key in rk:
                a.plot(sg, ref_curve(rk[key], sg), styles[i], color=GREY, lw=2.4, zorder=2,
                       label=f"{EN[key]}: {'Jones 1940' if key.startswith('ell') else 'Drischler 1956'}")
            c = curves.get((key, kind))
            if c is not None:
                s, k = c
                if kind == "impulsive":
                    s, k = s[1:], k[1:]
                a.plot(s, k, styles[i], marker="o", ms=3, color=GREEN, lw=1.4, zorder=3, label=f"{EN[key]}: FLAAP UVLM")
        a.set_title(title, fontsize=10.5, color=INK, loc="left")
        a.set_ylabel(ylab, color=MUTED)
        a.grid(color="#E4E7EB", lw=0.6)
        a.set_ylim(0.5 if kind == "impulsive" else 0.0, 1.03)
        a.legend(fontsize=8.5, loc="lower right", frameon=False)
    for a in ax[1]:
        a.set_xlabel("s = 2 U t / c_root  (half root chords travelled)", color=MUTED)
    for a in ax.ravel():
        a.set_xlim(0, 24)
        for sp in ("top", "right"):
            a.spines[sp].set_visible(False)
    ax[0, 0].text(0.02, 0.06, "first step (s = 0.25) not shown: contains the start impulse",
                  transform=ax[0, 0].transAxes, fontsize=8, color=MUTED)
    fig.suptitle("FLAAP UVLM lift build-up vs published indicial functions (analytic level)", fontsize=12, color=INK)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "compare_uvlm_indicial.png"), dpi=130)


if __name__ == "__main__":
    main()
