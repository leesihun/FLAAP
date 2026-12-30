"""Validation 119 - FLAAP UVLM / DLM flutter of the Goland wing against the other codes.

Reads the FLAAP run folders in ../output and the reference file reference_goland_uvlm.csv, writes
../output/compare_goland_uvlm.txt (config grammar) and ../output/compare_goland_uvlm.png.  Computes nothing new
except the percentages.  Run from the repo root:

    python -X utf8 validation/119_flutter_uvlm_goland/input/compare_goland_uvlm.py
"""
import csv
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "..", "output")
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "..")))
from flaap.io.results_txt import read_result  # noqa: E402

TWO_PI = 2 * np.pi


def ref_table():
    rows = [ln for ln in open(os.path.join(HERE, "reference_goland_uvlm.csv"), encoding="utf-8")
            if not ln.startswith("%")]
    return {r["id"]: r for r in csv.DictReader(rows)}


def repaired_crossing(folder):
    """First damping zero crossing of the FLAAP state-space roots after re-pairing the columns of
    curves_uvlm_ss_*.txt by frequency continuity (check of FLAAP's own crossing; before the 2026-12-23 fix of uvlm.py it could jump branches, see README).
    Returns (V, omega) or None.  Post-processing of FLAAP output only."""
    from itertools import permutations
    pz = os.path.join(OUT, folder, "curves_uvlm_ss_damping.txt")
    if not os.path.exists(pz):
        return None
    cz, cf = read_result(pz), read_result(os.path.join(OUT, folder, "curves_uvlm_ss_frequency.txt"))
    V = np.asarray(cz["x"], float)
    names = list(cz["curves"])
    Z = np.array([cz["curves"][n] for n in names], float).T
    F = np.array([cf["curves"][n] for n in names], float).T
    for i in range(1, V.size):
        best = min(permutations(range(len(names))), key=lambda p: np.sum(np.abs(F[i, list(p)] - F[i - 1])))
        Z[i], F[i] = Z[i, list(best)], F[i, list(best)]
    out = None
    for j in range(Z.shape[1]):
        idx = np.where((Z[:-1, j] > 0) & (Z[1:, j] <= 0))[0]
        if idx.size:
            i = idx[0]
            t = Z[i, j] / (Z[i, j] - Z[i + 1, j])
            v = V[i] + t * (V[i + 1] - V[i])
            w = (F[i, j] + t * (F[i + 1, j] - F[i, j])) * TWO_PI
            if out is None or v < out[0]:
                out = (float(v), float(w))
    return out


def run(name):
    p = os.path.join(OUT, name, "results.txt")
    if not os.path.exists(p):
        return None
    s = read_result(p)["summary"]
    pk = s.get("flutter_pk") or {}
    ss = s.get("flutter_uvlm_state_space") or {}
    fix = repaired_crossing(name)
    return {"pk_v": pk.get("velocity"), "pk_w": None if pk.get("freq_hz") is None else pk["freq_hz"] * TWO_PI,
            "ss_v": ss.get("velocity"), "ss_w": None if ss.get("freq_hz") is None else ss["freq_hz"] * TWO_PI,
            "fix_v": None if fix is None else fix[0], "fix_w": None if fix is None else fix[1],
            "rho": s.get("density"), "f_hz": s.get("frequencies_hz")}


def pct(a, b):
    return 100.0 * (a - b) / abs(b)


def main():
    R = ref_table()
    rv = lambda k: float(R[k]["value"])  # noqa: E731
    src = lambda k: f'{R[k]["source"]}, PDF p.{R[k]["pdf_page"]} {R[k]["where"]}' if R[k]["pdf_page"] \
        else f'{R[k]["source"]}, {R[k]["file"]} {R[k]["where"]}'  # noqa: E731
    u = run("uvlm_rho102")
    d = run("dlm_pk_rho102")
    h = run("uvlm_h1500")
    ps = run("uvlm_rho102_preset")
    rows = []   # quantity, condition, unit, flaap, reference, source, level

    def add(q, c, unit, f, rk, level="other code"):
        rows.append((q, c, unit, f, rv(rk), src(rk), level))

    add("flutter speed", "FLAAP UVLM state space vs SHARP eigenvalue, symmetric, rho 1.02", "m/s", u["ss_v"], "murua_eig_v")
    add("flutter frequency", "same", "rad/s", u["ss_w"], "murua_eig_w")
    add("flutter speed", "FLAAP UVLM state space vs SHARP time marching", "m/s", u["ss_v"], "murua_tm_v")
    add("flutter frequency", "same", "rad/s", u["ss_w"], "murua_tm_w")
    add("flutter speed", "FLAAP UVLM PK vs SHARP eigenvalue", "m/s", u["pk_v"], "murua_eig_v")
    add("flutter speed", "FLAAP UVLM state space vs SHARPy regression test (rho 1.02, M 16, N 32)", "m/s",
        u["ss_v"], "sharpy_test_v")
    add("flutter speed", "FLAAP UVLM state space vs Wang et al. UVLM (Table 5.2)", "m/s", u["ss_v"], "wang_uvlm_v")
    add("flutter speed", "FLAAP UVLM state space vs ZAERO (Table 5.2)", "m/s", u["ss_v"], "zaero_v")
    add("flutter speed", "FLAAP DLM PK (Mach 0) vs ZAERO (Table 5.2)", "m/s", d["pk_v"], "zaero_v")
    add("flutter speed", "FLAAP DLM PK (Mach 0) vs SHARP eigenvalue", "m/s", d["pk_v"], "murua_eig_v")
    if h:
        add("flutter speed", "FLAAP UVLM state space at 1500 m (ISA density, assumed) vs Maraniello 2019", "m/s",
            h["ss_v"], "maraniello_v", "other code, partial")
        add("flutter frequency", "same", "rad/s", h["ss_w"], "maraniello_w", "other code, partial")
        add("flutter speed", "FLAAP UVLM PK at 1500 m (ISA density, assumed) vs Maraniello 2019", "m/s",
            h["pk_v"], "maraniello_v", "other code, partial")
        add("flutter frequency", "same", "rad/s", h["pk_w"], "maraniello_w", "other code, partial")
    for i in range(4):
        add(f"natural frequency mode {i + 1}", "clamped beam, FLAAP 20 elements vs SHARPy beam (Maraniello)",
            "rad/s", u["f_hz"][i] * TWO_PI, f"maraniello_w{i + 1}")

    # consistency (FLAAP vs FLAAP)
    cons = [("UVLM PK vs UVLM state space", "m/s", u["pk_v"], u["ss_v"]),
            ("DLM PK vs UVLM state space (same lattice 16 x 16)", "m/s", d["pk_v"], u["ss_v"]),
            ("DLM PK vs UVLM state space, frequency", "rad/s", d["pk_w"], u["ss_w"])]
    cons.append(("UVLM state space, FLAAP crossing vs re-paired roots, rho 1.02", "m/s", u["ss_v"], u["fix_v"]))
    if h:
        cons.append(("UVLM state space at 1500 m, FLAAP crossing vs re-paired roots (branch tracking fixed 2026-12-23)", "m/s",
                     h["ss_v"], h["fix_v"]))
        cons.append(("UVLM PK vs UVLM state space at 1500 m", "m/s", h["pk_v"], h["ss_v"]))
        cons.append(("UVLM PK vs UVLM state space at 1500 m, frequency", "rad/s", h["pk_w"], h["ss_w"]))
    if ps:
        cons.append(("built-in Goland wing (Studio walk) vs SHARPy section values, UVLM state space", "m/s",
                     ps["ss_v"], u["ss_v"]))

    sens = []
    for name, label in [("sens_uvlm_c8_s16_w10", "UVLM nchord 8, nspan 16, wake 10 c"),
                        ("uvlm_rho102", "UVLM nchord 16, nspan 16, wake 10 c (result)"),
                        ("sens_uvlm_c24_s16_w10", "UVLM nchord 24, nspan 16, wake 10 c"),
                        ("sens_uvlm_c32_s16_w10", "UVLM nchord 32, nspan 16, wake 10 c"),
                        ("sens_uvlm_c16_s32_w10", "UVLM nchord 16, nspan 32, wake 10 c"),
                        ("sens_uvlm_c16_s16_w30", "UVLM nchord 16, nspan 16, wake 30 c"),
                        ("sens_ex6_original", "configs/uvlm/ex6 as shipped: nchord 8, nspan 12, wake 30 c, goland"),
                        ("sens_dlm_c8_s12", "DLM nchord 8, nspan 12"),
                        ("dlm_pk_rho102", "DLM nchord 16, nspan 16 (FLAAP second method)"),
                        ("sens_dlm_c24_s24", "DLM nchord 24, nspan 24"),
                        ("sens_dlm_c32_s16", "DLM nchord 32, nspan 16")]:
        r = run(name)
        if r:
            sens.append((label, r["pk_v"], r["pk_w"], r["ss_v"], r["ss_w"], r["fix_v"]))

    f = lambda x: "-" if x is None else f"{x:.4g}"  # noqa: E731
    L = ["% validation 119 - FLAAP flutter of the Goland wing against other codes (written by compare_goland_uvlm.py)",
         "title  Goland wing UVLM flutter: FLAAP vs other codes", f"density  {u['rho']}",
         "", "% diff_pct = 100 (FLAAP - reference) / |reference|", "table compare",
         '  quantity  condition  unit  flaap  reference  diff_pct  level  source']
    for q, c, unit, fl, rf, s, lev in rows:
        L.append(f'  "{q}"  "{c}"  {unit}  {fl:.4f}  {rf:g}  {pct(fl, rf):+.2f}  "{lev}"  "{s}"')
    L += ["end", "", "% consistency: FLAAP against FLAAP (not validation)", "table consistency",
          "  item  unit  a  b  diff_pct"]
    for it, unit, a, b in cons:
        L.append(f'  "{it}"  {unit}  {a:.4f}  {b:.4f}  {pct(a, b):+.2f}')
    L += ["end", "", "% lattice / wake sensitivity (labelled sensitivity, not the result); rho 1.02",
          "table sensitivity", "  run  pk_velocity  pk_omega  ss_velocity  ss_omega  ss_repaired_velocity"]
    for lab, a, b, c, e, g in sens:
        L.append(f'  "{lab}"  {f(a)}  {f(b)}  {f(c)}  {f(e)}  {f(g)}')
    L.append("end")
    with open(os.path.join(OUT, "compare_goland_uvlm.txt"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(L) + "\n")
    print("\n".join(L))
    plot(R, u, d, h)


def plot(R, u, d, h):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    GREEN, GREY, INK, MUTED = "#0F5C4D", "#8A94A0", "#1F2933", "#5B6673"
    rv = lambda k: float(R[k]["value"])  # noqa: E731
    items = [  # label, value, FLAAP?
        ("SHARP UVLM, time marching (Murua 2012)", rv("murua_tm_v"), False),
        ("SHARP UVLM, eigenvalues (Murua 2012)", rv("murua_eig_v"), False),
        ("SHARPy regression test, 1 % tol.", rv("sharpy_test_v"), False),
        ("Wang et al. UVLM (Murua Tab. 5.2)", rv("wang_uvlm_v"), False),
        ("ZAERO (Murua Tab. 5.2)", rv("zaero_v"), False),
        ("FLAAP UVLM, state space", u["ss_v"], True),
        ("FLAAP UVLM, PK", u["pk_v"], True),
        ("FLAAP DLM, PK (Mach 0)", d["pk_v"], True),
    ]
    alt = [("SHARPy UVLM, 1500 m (Maraniello 2019)", rv("maraniello_v"), False)]
    if h:
        alt.append(("FLAAP UVLM state space, 1500 m (ISA density)", h["ss_v"], True))
        alt.append(("FLAAP UVLM PK, 1500 m (ISA density)", h["pk_v"], True))
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(13.0, 6.2), gridspec_kw={"width_ratios": [1.15, 1.0]})
    rows = items + [None] + alt
    y = np.arange(len(rows))[::-1]
    for yi, it in zip(y, rows):
        if it is None:
            a1.axhline(yi, color="#D5DAE0", lw=0.8)
            a1.text(152.2, yi, "altitude 1500 m (other density):", va="center", fontsize=9, color=MUTED)
            continue
        lab, val, fl = it
        a1.plot([150, val], [yi, yi], color="#E4E7EB", lw=1.0, zorder=1)
        a1.plot(val, yi, "o" if fl else "s", ms=9, color=GREEN if fl else GREY, mec="white", mew=1.5, zorder=3)
        a1.text(val + 0.6, yi, f"{val:.1f}", va="center", fontsize=9, color=INK)
    a1.set_yticks(y)
    a1.set_yticklabels(["" if it is None else it[0] for it in rows], fontsize=9.5)
    for t, it in zip(a1.get_yticklabels(), rows):
        if it is not None and it[2]:
            t.set_color(GREEN)
            t.set_fontweight("bold")
    a1.set_xlim(150, 180)
    a1.set_xlabel("flutter speed [m/s]   (rho = 1.02 kg/m^3 unless noted)")
    a1.set_title("Goland wing flutter speed: FLAAP (green) and other codes (grey)", fontsize=11, color=INK, loc="left")
    a1.grid(axis="x", color="#EEF0F2", lw=0.8)
    for s in ("top", "right"):
        a1.spines[s].set_visible(False)

    c = read_result(os.path.join(OUT, "uvlm_rho102", "curves_uvlm_ss_damping.txt"))
    V = np.asarray(c["x"], float)
    z = np.asarray(c["curves"]["mode 2"], float)
    a2.plot(V, z, color=GREEN, lw=2.2, label="UVLM state space, zeta")
    p = read_result(os.path.join(OUT, "uvlm_rho102", "flutter_pk.txt"))
    pd = read_result(os.path.join(OUT, "dlm_pk_rho102", "flutter_pk.txt"))
    for res, ls, lab in [(p, "--", "UVLM PK, g/2"), (pd, ":", "DLM PK, g/2")]:
        Vp = np.asarray(res["V"], float)
        g = np.asarray(res["g"], float)
        if g.shape[0] != Vp.shape[0]:
            g = g.T
        Vb = Vp[:, 1] if Vp.ndim == 2 else Vp
        a2.plot(Vb, -0.5 * g[:, 1], color=GREEN, lw=1.6, ls=ls, label=lab)
    for val, lab, dy in [(rv("murua_tm_v"), "165", 0.0), (rv("murua_eig_v"), "166", 0.0)]:
        a2.axvline(val, color=GREY, lw=1.2, ls="-")
    a2.text(163.5, -0.015, "SHARP UVLM\n165 / 166 m/s", fontsize=9, color=MUTED, ha="right",
            bbox=dict(fc="white", ec="none", pad=1))
    a2.axhline(0, color=INK, lw=0.8)
    a2.set_xlim(120, 220)
    a2.set_ylim(-0.03, 0.08)
    a2.set_xlabel("V [m/s]")
    a2.set_ylabel("damping ratio of the torsion branch (+ = stable)")
    a2.set_title("FLAAP damping of the torsion branch, rho = 1.02", fontsize=11, color=INK, loc="left")
    a2.legend(fontsize=9, frameon=False, loc="upper right")
    a2.grid(color="#EEF0F2", lw=0.8)
    for s in ("top", "right"):
        a2.spines[s].set_visible(False)
    fig.text(0.01, 0.01, "References: Murua 2012 PhD thesis pp.111-113 (Table 5.2); SHARPy test_goland_flutter.py lines 241, 263; "
             "Maraniello & Palacios 2019 p.26. Other codes, not experiments.", fontsize=8.5, color=MUTED)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    fig.savefig(os.path.join(OUT, "compare_goland_uvlm.png"), dpi=150)


if __name__ == "__main__":
    main()
