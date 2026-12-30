"""Collects the FLAAP runs of the case and compares them with Kanda & Dowell (JAXA-RR-04-012): writes
output/comparison.txt and output/comparison.png.  Source numbers: reference_kanda_dowell_2004.csv (page / figure given there).

usage: python -X utf8 input/compare_section.py          (run from the case folder, after the FLAAP runs of README)
"""
import os
import re
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CASE = os.path.dirname(HERE)
OUT = os.path.join(CASE, "output")
sys.path.insert(0, os.path.abspath(os.path.join(CASE, "..", "..")))
from flaap.io.results_txt import read_result                      # noqa: E402

b, U = 1.143, 28.6
SRC = {"mft": 0.0167, "cos": 0.0123, "crit_max": 1.55, "crit_min": -0.75, "cos_peak": 2.1, "n_cos": 1.1, "x_peak": 0.55}
# Fig 5 of the report read by eye (reference_kanda_dowell_2004.csv): n, max plunge of the same-sigma 1-cos
FIG5 = [(0.0, 0.0099), (1.1, 0.0123), (2, 0.0098), (3, 0.0084), (4, 0.0070), (5, 0.0062), (10, 0.0050), (15, 0.0043), (20, 0.0039)]


def val(run, key):
    txt = open(os.path.join(OUT, run, "results.txt"), encoding="utf-8").read()
    m = re.search(r"^summary\." + re.escape(key) + r"\s+(\S+)", txt, re.M)
    return float(m.group(1)) if m else float("nan")


def main():
    lines = []

    def P(s=""):
        print(s)
        lines.append(s)

    mf = 'matched_filter."node2.uz".'
    fine = {k: val("mft_AR100", mf + k) for k in ("peak", "A_bar", "time_integration_peak", "gust_max", "gust_min")}
    deflines = val("mft_AR100_defaultlines", mf + "peak") if os.path.isdir(os.path.join(OUT, "mft_AR100_defaultlines")) else float("nan")
    l762 = val("mft_AR100_L762", mf + "peak")
    noflap = val("mft_AR100_noflap", mf + "peak")
    # energy of the worst gust (integral of its square), full resolution: capture_worst_gust_energy.py
    # (the time-history file of the run is decimated to 0.374 s and cannot be integrated)
    e = {}
    for ln in open(os.path.join(OUT, "worst_gust_energy.txt"), encoding="utf-8"):
        if not ln.startswith("#") and ln.strip():
            k, v = ln.split()
            e[k] = float(v)
    E = e["E_int_wg2_dt_m2_per_s"]
    hist = np.loadtxt(os.path.join(OUT, "worst_gust_history.txt"))          # t [s], gust [m/s], plunge [m]; peak of the plunge at t = 0
    t, wg, hh = hist[:, 0], hist[:, 1], hist[:, 2]
    # 1-cos sweep (unit peak velocity, node2.uz), the same-energy scaling, the optimum
    sw = read_result(os.path.join(OUT, "dis_AR100_sweep", "curves_gust_envelope.txt"))
    H = np.array(sw["x"])
    y = np.array(sw["curves"]["node2.uz"])
    what = np.sqrt(E / (0.75 * H / U))
    pk = y * what
    i = int(np.argmax(pk))
    n_opt, pk_opt = H[i] / (2 * b), pk[i]
    cos11 = val("dis_AR100_n1p1", "peak.eta:plunge")
    wg11 = np.sqrt(E / (0.75 * (2 * SRC["n_cos"] * b) / U))
    cosopt = val("dis_AR100_Hopt", "peak.eta:plunge")

    P("# Kanda and Dowell typical section: worst gust (matched filter) and 1-cos gust, FLAAP (DLM, aspect ratio 100) against JAXA-RR-04-012")
    P("# gust filter = the report's eq (37)-(38) read literally = von Karman L b^2/U^2 = 1.2171 m, intensity sqrt(U/(pi b)) = 2.8222 m/s (README)")
    P(f"# energy of the FLAAP worst gust: E = int wg^2 dt = {E:.6f} m^2/s  (= {E * U / b:.4f} m^2 in tau)")
    P("")
    P("quantity                                       FLAAP        report       diff [%]   report source")
    rows = [("MFT max plunge [m]", fine["peak"], SRC["mft"], "p.8 (printed 7) sec 4.3"),
            ("1-cos max plunge, n = 1.1, same sigma [m]", cos11, SRC["cos"], "p.8 sec 4.3, Fig 6b"),
            ("MFT / 1-cos plunge ratio", fine["peak"] / cos11, SRC["mft"] / SRC["cos"], "p.8: about 36 % larger"),
            ("critical gust profile, largest value [m/s]", fine["gust_max"], SRC["crit_max"], "Fig 6a, read (+-0.05)"),
            ("critical gust profile, smallest value [m/s]", fine["gust_min"], SRC["crit_min"], "Fig 6a, read (+-0.05)"),
            ("1-cos peak velocity, n = 1.1, same sigma [m/s]", wg11, SRC["cos_peak"], "Fig 6b, read (+-0.1)"),
            ("n of the largest 1-cos plunge", n_opt, SRC["n_cos"], "Fig 5, read (+-0.1)"),
            ("1-cos max plunge at that n [m]", pk_opt, SRC["cos"], "Fig 5, read")]
    for name, a, r, s in rows:
        P(f"{name:46s} {a:10.5f}   {r:10.5f}   {100 * (a - r) / abs(r):+7.1f}    {s}")
    P("")
    P("FLAAP, other settings of the same model (no report value):")
    P(f"  MFT max plunge, default 4000 frequency lines (0.0134 Hz spacing)           : {deflines:.6f} m")
    P(f"  MFT max plunge, same worst gust integrated in time on the Roger state space : {fine['time_integration_peak']:.6f} m")
    P(f"  MFT max plunge, flap locked (2 DOF), default lines                          : {noflap:.6f} m")
    P(f"  MFT max plunge, printed gust inputs L = 762 m, sigma_g = 1 m/s              : {l762:.6f} m (the report gives no value for them)")
    P(f"  1-cos max plunge, best gradient H = 2.4 m of the sweep (direct run)         : {cosopt:.6f} m")
    P("")
    P("1-cos same-energy curve (Fig 5): n, FLAAP, report (read)")
    for n, s in FIG5:
        h = 2 * n * b
        if h < H[0] or h > H[-1]:
            continue
        P(f"  n {n:5.1f}   {np.interp(h, H, pk):.5f}   {s:.4f}   {100 * (np.interp(h, H, pk) - s) / s:+6.1f} %")
    open(os.path.join(OUT, "comparison.txt"), "w", encoding="utf-8").write("\n".join(lines) + "\n")

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    GREY, GREEN = "#7f7f7f", "#2e8b57"
    fig = plt.figure(figsize=(12.5, 7.2))
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 1], hspace=0.38, wspace=0.32)
    tau = 80.0 + U * t / b
    a1 = fig.add_subplot(gs[0, :2])
    a1.plot(tau, wg, color=GREEN, lw=1.2, label="FLAAP worst gust")
    a1.plot([78], [SRC["crit_max"]], "o", color=GREY, label="report Fig 6a (read): +1.55, -0.75 m/s")
    a1.plot([75], [SRC["crit_min"]], "o", color=GREY)
    a1.set_xlim(0, 160)
    a1.set_ylabel("gust velocity [m/s]")
    a1.legend(fontsize=8, loc="upper left")
    a1.grid(alpha=0.3)
    a2 = fig.add_subplot(gs[1, :2], sharex=a1)
    a2.plot(tau, hh, color=GREEN, lw=1.2, label="FLAAP plunge response")
    a2.plot([80], [SRC["mft"]], "o", color=GREY, label="report: 0.0167 m at tau = 80")
    a2.set_xlabel("nondimensional time  tau = U t / b  (peak at 80, as in the report)")
    a2.set_ylabel("plunge [m]")
    a2.legend(fontsize=8, loc="upper left")
    a2.grid(alpha=0.3)
    a3 = fig.add_subplot(gs[0, 2])
    nn = H / (2 * b)
    a3.plot(nn, pk, color=GREEN, lw=1.5, label="FLAAP")
    a3.plot([n for n, _ in FIG5], [s for _, s in FIG5], "o", color=GREY, ms=4, label="report Fig 5 (read)")
    a3.set_xlim(0, 20)
    a3.set_xlabel("gust gradient n = H / 2b")
    a3.set_ylabel("max plunge, 1-cos gust of the same energy [m]")
    a3.legend(fontsize=8)
    a3.grid(alpha=0.3)
    a4 = fig.add_subplot(gs[1, 2])
    x = np.arange(2)
    a4.bar(x - 0.18, [SRC["mft"], SRC["cos"]], 0.36, color=GREY, label="report")
    a4.bar(x + 0.18, [fine["peak"], cos11], 0.36, color=GREEN, label="FLAAP")
    for xi, (r, f) in zip(x, ((SRC["mft"], fine["peak"]), (SRC["cos"], cos11))):
        a4.text(xi - 0.18, r, f"{r:.4f}", ha="center", va="bottom", fontsize=8)
        a4.text(xi + 0.18, f, f"{f:.4f}\n({100 * (f - r) / r:+.1f} %)", ha="center", va="bottom", fontsize=8)
    a4.set_xticks(x)
    a4.set_xticklabels(["worst gust (MFT)", "1-cos, n = 1.1"])
    a4.set_ylabel("max plunge [m]")
    a4.set_ylim(0, 0.026)
    a4.legend(fontsize=8, loc="upper right")
    fig.suptitle("Typical section with flap, Kanda & Dowell JAXA-RR-04-012 (other analysis): worst gust by matched filter theory, FLAAP DLM aspect ratio 100",
                 fontsize=10)
    fig.savefig(os.path.join(OUT, "comparison.png"), dpi=130, bbox_inches="tight")
    print("figure written")


if __name__ == "__main__":
    main()
