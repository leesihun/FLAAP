"""FLAAP vs the ZAERO NLFLT curve of Aydin (METU 2023) Fig. 3.20 (case A).  Reads output/sensitivity.json (sens_run.py) and
input/reference_metu_agard_rootpivot.txt numbers (typed below with their source line); writes output/compare.txt and
output/figures/*.png.  Percent = FLAAP / reference - 1."""
import csv
import json
import os

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(HERE, "output")
os.makedirs(os.path.join(OUT, "figures"), exist_ok=True)

# reference_metu_agard_rootpivot.txt, table zaero_lco, case A (Fig 3.20 reading): peak 0.86, valley -0.85, 17.7 Hz
REF_AMP = 0.5 * (0.86 + 0.85)
REF_F = 17.7
OTHER_AMP, OTHER_F = 0.975, 17.7             # table equiv_stiffness_lco (the thesis' own code), peak 0.98 / valley -0.97
FREQ_REF = (6.63, 34.91, 38.90, 84.76)       # Table 3.3 nominal modes

res = json.load(open(os.path.join(OUT, "sensitivity.json")))
pct = lambda a, b: float("nan") if a is None or b in (None, 0) else 100.0 * (float(a) / b - 1.0)
L = ["% Case 72: AGARD 445.6 root-pivot freeplay LCO, case A (M 0.678, rho 0.15, V 231.3 m/s, gap +-0.5 deg, 4 deg start).",
     "% Reference: ZAERO NLFLT, Aydin 2023 Fig. 3.20: amplitude 0.855 deg (0.86 / -0.85, reading +-0.03), 17.7 Hz.  Thesis' own 2nd code: 0.975 deg, 17.7 Hz.",
     "% Time-marching amplitude = half peak-to-peak of the last 20 % of the 5.5 s run; kind: lco | decay | growing (no bound by the gap) | irregular.", ""]
L.append("%-15s %-40s %-30s | %-22s | %-26s | %-34s | %s" % ("variant", "change", "ground modes [Hz] (ref 6.63 34.91 38.90 84.76)",
         "linear V_f nominal [m/s] f", "V_f free hinge [m/s] f", "time marching at 231.3: kind amp[deg] f[Hz]", "vs ZAERO amp % / f %"))
CHG = dict(base="pivot 45 % (frequency fit)", damping0="damping 0", damping002="damping 0.02", pivot50="pivot 50 %", pivot40="pivot 40 % (outside +-5 %)",
           pivot55="pivot 55 %", fe_8x16="FE 8x16 QUAD4", fe_16x32="FE 16x32 QUAD4", aero_12x24="aero boxes 12x24", aero_6x12="aero boxes 6x12",
           nmodes4="4 modes", nmodes6="6 modes", nmodes12="12 modes", nosym="no wall image", axis_x="hinge about x (flap), not y",
           matched_mach="Mach 0.784 (matches V, a=295)", init10="start 10 deg", init30="start 30 deg")
for name, r in res.items():
    f = r.get("freq_hz", [])
    df, tm = r.get("df") or {}, r.get("time") or {}
    ma = lambda k: "none" if df.get(k) is None else f"{float(df[k]):.1f}"
    vfn = f"{ma('V_f_nominal')} {ma('f_f_nominal_hz')}"
    vfg = f"{ma('V_f_gap')} {ma('f_f_gap_hz')}"
    if tm.get("kind") in ("lco", "irregular"):
        a, ff = tm.get("amplitude_deg"), tm.get("freq_hz")
        cmp_ = f"{pct(a, REF_AMP):+.0f} / {pct(ff, REF_F):+.0f}"
        t = f"{tm['kind']} {a:.3f} {ff:.2f}"
    elif tm:
        t = f"{tm.get('kind')} (final amp {float(tm.get('amplitude_deg') or 0):.3g}) {float(tm.get('freq_hz') or 0):.1f}"
        cmp_ = "no LCO: -100 / -"
    else:
        t, cmp_ = "error " + str((r.get("time") or r).get("error", ""))[:30], ""
    if name.startswith("pv"):
        CHG[name] = f"pivot {name[2:]} %"
    elif name.startswith(("p55_", "p50_")):
        CHG[name] = f"pivot {name[1:3]} % + " + CHG.get(name[4:], name[4:])
    L.append("%-15s %-40s %-30s | %-22s | %-26s | %-34s | %s" % (name, CHG.get(name, ""), " ".join(f"{x:6.2f}" for x in f), vfn, vfg, t, cmp_))
L.append("")
if "base" in res:
    f = np.array(res["base"]["freq_hz"])
    L.append("ground modes, base vs Table 3.3: " + "  ".join(f"{a:.2f} vs {b} ({pct(a, b):+.1f} %)" for a, b in zip(f, FREQ_REF)))
for nm in ("pivot50", "pivot55"):
    if nm in res:
        f = np.array(res[nm]["freq_hz"])
        L.append(f"ground modes, {nm}: " + "  ".join(f"{a:.2f} ({pct(a, b):+.1f} %)" for a, b in zip(f, FREQ_REF)))
L.append("")
L.append("describing-function ranges (base): " + str((res.get("base", {}).get("df") or {}).get("lco_ranges_note")))
for nm in ("pivot50", "pivot55"):
    if nm in res:
        L.append(f"describing-function ranges ({nm}): " + str((res[nm].get("df") or {}).get("lco_ranges_note")))
L.append(f"thesis' own second code (equivalent stiffness): amplitude {OTHER_AMP} deg = {pct(OTHER_AMP, REF_AMP):+.0f} % vs ZAERO, frequency {OTHER_F} Hz (0 %): the reference spread.")
open(os.path.join(OUT, "compare.txt"), "w", encoding="utf8").write("\n".join(L) + "\n")
print("\n".join(L))

# figure: root rotation histories, ZAERO curve (t 5.0-5.5) vs the FLAAP variants that have an LCO
try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    ref = [tuple(map(float, l.split(","))) for l in open(os.path.join(HERE, "input", "digitized", "metu_p69_ZAERO.csv")) if l[0] != "#"]
    ref = np.array(ref)
    eq = np.array([tuple(map(float, l.split(","))) for l in open(os.path.join(HERE, "input", "digitized", "metu_p69_equiv_stiff.csv")) if l[0] != "#"])
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    ax[0].plot(ref[:, 0], ref[:, 1], "k-", lw=1.6, label="ZAERO NLFLT (Fig. 3.20, digitised)")
    ax[0].plot(eq[:, 0], eq[:, 1], "-", color="0.6", lw=1, label="thesis' own code (equivalent stiffness)")
    ax[0].set(xlabel="t [s]", ylabel="root rotation [deg]", title="ZAERO reference, case A (t = 5.0-5.5 s)")
    for nm, c in (("pivot55", "C3"), ("pivot50", "C0"), ("base", "C2")):
        p = os.path.join(OUT, "sens", f"{nm}_time", "timehist_lco.txt")
        if not os.path.exists(p):
            continue
        rows = []
        on = False
        for line in open(p, encoding="utf8"):
            if line.startswith("table timehist"):
                on = True
                continue
            if on and line.strip() and not line.startswith(("end", "%", "t ", " ")) is False:
                pass
            if on:
                s = line.split()
                try:
                    rows.append((float(s[0]), float(s[1])))
                except (ValueError, IndexError):
                    continue
        rows = np.array(rows)
        ax[1].plot(rows[:, 0], rows[:, 1], "-", color=c, lw=0.8, label=f"FLAAP {CHG.get(nm, nm)}")
        if nm == "pivot55":
            w = (rows[:, 0] >= 5.0) & (rows[:, 0] <= 5.5)
            ax[0].plot(rows[w, 0], rows[w, 1], "-", color=c, lw=1.2, label="FLAAP pivot 55 % (phase arbitrary)")
    ax[0].legend(fontsize=6, loc="lower left")
    ax[0].grid(alpha=0.3)
    ax[1].axhline(0.5, color="k", ls=":", lw=0.7)
    ax[1].axhline(-0.5, color="k", ls=":", lw=0.7)
    ax[1].set(xlabel="t [s]", ylabel="root rotation [deg]", title="FLAAP, 231.3 m/s, start 4 deg (dotted: gap)", ylim=(-4.2, 4.2))
    ax[1].legend(fontsize=7)
    ax[1].grid(alpha=0.3)
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, "figures", "case_A_time_history.png"), dpi=130)
except Exception as exc:                                    # noqa: BLE001
    print("figure not written:", exc)
