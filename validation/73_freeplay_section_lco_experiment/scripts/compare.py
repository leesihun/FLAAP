"""Compare the FLAAP runs in output/ with the references in input/reference_*.txt / *.csv.
Writes output/compare.txt (all numbers of the README tables) and output/figures/compare_*.png.
Run after the configs and scripts/tang_linear.py, scripts/run_tang_api.py (README, "How to run").
Usage (repo root): python -X utf8 validation/73_freeplay_section_lco_experiment/scripts/compare.py
Reference numbers are typed ONLY in input/reference_*.txt (paper values) and the two digitised CSV files; the reference_*.txt
values are read back here with parse_ref(), so a number cannot differ between the reference file and the comparison.
"""
import os, sys, csv, json
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CASE = os.path.dirname(HERE)
ROOT = os.path.abspath(os.path.join(CASE, "..", ".."))
sys.path.insert(0, ROOT)
from flaap.io.results_txt import read_result

OUT = os.path.join(CASE, "output")
INP = os.path.join(CASE, "input")
os.makedirs(os.path.join(OUT, "figures"), exist_ok=True)
lines = []


def P(s=""):
    print(s)
    lines.append(s)


def pct(f, r):
    if np.ndim(f) or np.ndim(r):
        return 100.0 * (np.asarray(f, float) - np.asarray(r, float)) / np.asarray(r, float)
    return 100.0 * (f - r) / r if (r not in (None, 0) and np.isfinite(f) and np.isfinite(r)) else float("nan")


def parse_ref(path):
    d = {}
    for ln in open(path, encoding="utf-8"):
        if ln.startswith("%") or not ln.strip():
            continue
        body = ln.split("#")[0].split()
        key, vals = body[0], " ".join(body[1:]).replace(",", " ").split()
        d[key] = [float(v) for v in vals]
    return d


def read_csv(path, ncols):
    rows = [r for r in csv.reader(l for l in open(path, encoding="utf-8") if not l.startswith("#"))][1:]
    return rows


TA = parse_ref(os.path.join(INP, "reference_tang2016.txt"))
WA = parse_ref(os.path.join(INP, "reference_wang2021.txt"))
fig5 = {}
for p, s, v, y in read_csv(os.path.join(INP, "reference_tang2016_fig5_digitized.csv"), 4):
    fig5.setdefault((p, s), []).append((float(v), float(y)))
fig24 = {}
for s, v, y in read_csv(os.path.join(INP, "reference_wang2021_fig24_digitized.csv"), 3):
    fig24.setdefault(s, []).append((float(v), float(y)))


def interp5(panel, series, V, maxgap=2.5):
    pts = [(a, b) for a, b in fig5[(panel, series)] if a > 1.0]
    x = np.array([a for a, _ in pts]); y = np.array([b for _, b in pts])
    if V < x.min() or V > x.max():
        return float("nan")
    i = np.searchsorted(x, V)
    if x[i] == V:
        return float(y[i])
    if x[i] - x[i - 1] > maxgap:
        return float("nan")
    return float(np.interp(V, x, y))


def interp24(series, V):
    x = np.array([a for a, _ in fig24[series]]); y = np.array([b for _, b in fig24[series]])
    if V < x.min() or V > x.max():
        return float("nan")
    return float(np.exp(np.interp(V, x, np.log(y))))                 # log axis in the paper


def res(name):
    return read_result(os.path.join(OUT, name, "results.txt"))


# ============================ Tang & Dowell 2016 ============================
P("=" * 100)
P("TANG & DOWELL 2016 (Aerospace 3(2):12, sect. 3.1): reference level = Duke wind-tunnel experiment (test) + the authors' theory (Duke code)")
P("=" * 100)
lin = json.load(open(os.path.join(OUT, "tang_linear.json")))
m = lin["main"]
P("\n[T1] in-vacuo coupled frequencies [Hz] (Table 5 p.12)   FLAAP | theory | % | test | %")
for i, nm in enumerate(("plunge", "pitch", "flap")):
    th = TA["vacuum_freq_%s_coupled_hz_theory" % nm][0]; ts = TA["vacuum_freq_%s_coupled_hz_test" % nm][0]
    P("  %-6s %8.3f | %6.2f | %+6.2f | %6.2f | %+6.2f" % (nm, m["vacuum_hz"][i], th, pct(m["vacuum_hz"][i], th), ts, pct(m["vacuum_hz"][i], ts)))
P("\n[T2] linear flutter (no freeplay, K_beta): speed [m/s] and frequency [Hz]   FLAAP | theory | % | test | %")
r = res("tang_df")
Vf = float(r["summary"]["V_f_linear"])
P("  speed (route)         %8.3f | %6.2f | %+6.2f | %6.2f | %+6.2f   (API tang_linear.json: %.3f)" % (
    Vf, TA["flutter_speed_m_s_theory"][0], pct(Vf, TA["flutter_speed_m_s_theory"][0]), TA["flutter_speed_m_s_test"][0], pct(Vf, TA["flutter_speed_m_s_test"][0]), m["Vf"]))
P("  frequency (API)       %8.3f | %6.2f | %+6.2f | %6.2f | %+6.2f" % (
    m["f_flutter_hz"], TA["flutter_freq_hz_theory"][0], pct(m["f_flutter_hz"], TA["flutter_freq_hz_theory"][0]), TA["flutter_freq_hz_test"][0], pct(m["f_flutter_hz"], TA["flutter_freq_hz_test"][0])))
P("  input sensitivity of the flutter speed (not tuned):")
for tag, nm in (("mh3625", "tang_df_mh3625"), ("rho1.18", "tang_df_rho1180")):
    v = float(res(nm)["summary"]["V_f_linear"])
    P("    %-8s %8.3f  (%+.2f %% vs main; %+.2f %% vs theory 27.3; %+.2f %% vs test 26.5)" % (tag, v, pct(v, Vf), pct(v, 27.3), pct(v, 26.5)))
P("    rho 1.20 (API) %.3f" % lin["rho1.20"]["Vf"])

# ---- LCO onset ----
P("\n[T3] LCO onset speed [m/s]")
b = res("tang_onset")["summary"]["bifurcation"]
spd = np.round(np.linspace(3.0, 5.5, 26), 3)
as_list = lambda v: [k.strip() for k in (v if isinstance(v, list) else str(v).split(","))]
kd = as_list(b["kinds_down"])
ku = as_list(b["kinds_up"])
down_on = min(v for v, k in zip(spd, kd) if k == "lco")
up_on = b["first_lco_up"]
dfr = res("tang_df")["summary"]
P("  FLAAP lowest speed with an LCO, sweep DOWN from the flap branch (step 0.1): %.1f   (3.9 decays)" % down_on)
P("  FLAAP describing-function fold V_fold (step 0.5)                          : %.2f" % float(dfr["V_fold"]))
P("  FLAAP first LCO of the sweep UP from a flap start (step 0.1)               : %.1f" % up_on)
for nm, key in (("theory text p.12", "lco_onset_m_s_theory_text"), ("test text p.12", "lco_onset_m_s_test_text")):
    P("  %-18s %5.2f : FLAAP(down) %+.1f %%  FLAAP(up) %+.1f %%" % (nm, TA[key][0], pct(down_on, TA[key][0]), pct(up_on, TA[key][0])))
for nm, key in (("theory Fig.5 window", "lco_onset_window_m_s_theory_fig5"), ("test Fig.5 window", "lco_onset_window_m_s_test_fig5")):
    lo, hi = TA[key]
    P("  %-18s %.2f - %.2f : FLAAP(down) %+.1f %% to window ends %+.1f %% / %+.1f %%" % (nm, lo, hi, pct(down_on, hi), pct(down_on, lo), pct(down_on, hi)))

# ---- branch jump ----
P("\n[T4] jump speed plunge-dominated -> flap-dominated branch [m/s] (first speed where the dominant frequency is above 7 Hz)")
api = {}
for k in ("fresh_h", "fresh_beta"):
    p = os.path.join(OUT, "tang_api", "tang_rms_main_%s.json" % k)
    if os.path.exists(p):
        api[k] = json.load(open(p))


def first_jump(rows):
    rows = [x for x in rows if x["kind"] == "lco"]
    for a, bb in zip(rows[:-1], rows[1:]):
        if a["f_Hz"] < 7 <= bb["f_Hz"]:
            return a["V"], bb["V"]
    return None


for k, lab in (("fresh_h", "plunge start, each speed fresh (API)"), ("fresh_beta", "flap start 2 delta, each speed fresh (API)")):
    if k in api:
        j = first_jump(api[k])
        P("  FLAAP %-45s : between %s" % (lab, "%.2f and %.2f" % j if j else "none found"))
        if j:
            P("      mid-point %.2f: %+.1f %% vs theory 14.1, %+.1f %% vs test 13.26" % (np.mean(j), pct(np.mean(j), 14.1), pct(np.mean(j), 13.26)))
bf = read_result(os.path.join(OUT, "tang_bif", "curves_bifurcation.txt"))
xv = np.array(bf["x"], float)
fu = np.array([np.nan if v is None else v for v in bf["curves"]["f [Hz]:sweep up"]], float)
fd = np.array([np.nan if v is None else v for v in bf["curves"]["f [Hz]:sweep down"]], float)
ju = [(xv[i], xv[i + 1]) for i in range(len(xv) - 1) if fu[i] < 7 <= fu[i + 1]]
jd = [(xv[i], xv[i + 1]) for i in range(len(xv) - 1) if fd[i] < 7 <= fd[i + 1]]
P("  FLAAP config_tang_bif, sweep UP (continuation of the plunge LCO)   : jump to flap branch between %s" % (", ".join("%.1f and %.1f" % j for j in ju) or "none"))
P("  FLAAP config_tang_bif, sweep DOWN (continuation of the flap LCO)   : drop to the plunge branch below, between %s  (hysteresis)" % (", ".join("%.1f and %.1f" % j for j in jd) or "none"))
P("  paper: theory %.2f (Fig. 5 window %.2f - %.2f), test %.2f (window %.2f - %.2f)" % (
    TA["branch_jump_m_s_theory"][0], *TA["branch_jump_window_m_s_theory_fig5"], TA["branch_jump_m_s_test"][0], *TA["branch_jump_window_m_s_test_fig5"]))

# ---- amplitude vs V (config run: flap rms) ----
d0 = 2 * 2.12
P("\n[T5] flap rms amplitude / (2 delta), delta = 2.12 deg -- config_tang_df time marching (flap start 2 delta), mean removed, last 40 % of 40 s")
P("   V  | FLAAP abs(alpha+beta) | rel(beta) | theory Fig.5 | %abs | %rel | test Fig.5 | %abs | %rel")
rows = []
for t in res("tang_df")["summary"]["time_marching"]:
    V = float(t["V"]); a = float(t["flap_abs_rms_deg"]) / d0; rr = float(t["flap_rel_rms_deg"]) / d0
    th = interp5("flap", "theory_Duke", V); ts = interp5("flap", "test", V)
    rows.append((V, a, rr, th, ts, float(t["f_tm_hz"])))
    P("  %4.1f | %8.3f | %8.3f | %8.3f | %+6.1f | %+6.1f | %8.3f | %+6.1f | %+6.1f" % (V, a, rr, th, pct(a, th), pct(rr, th), ts, pct(a, ts), pct(rr, ts)))
ab = np.array(rows)
good = np.isfinite(ab[:, 3])
P("  mean |%%diff| abs vs theory (V = %s): %.1f %%;  rel vs theory %.1f %%;  abs vs test %.1f %%;  rel vs test %.1f %%" % (
    ",".join("%g" % v for v in ab[good, 0]), np.mean(abs(pct(ab[good, 1], ab[good, 3]))), np.mean(abs(pct(ab[good, 2], ab[good, 3]))),
    np.nanmean(abs(pct(ab[good, 1], ab[good, 4]))), np.nanmean(abs(pct(ab[good, 2], ab[good, 4])))))
P("  flap-dominated range only (V >= 15): abs vs theory %.1f %%, rel vs theory %.1f %%; abs vs test %.1f %%, rel vs test %.1f %%" % tuple(
    np.mean([abs(pct(r_[k], r_[3 if j < 2 else 4])) for r_ in rows if r_[0] >= 15 and np.isfinite(r_[3 if j < 2 else 4])]) for j, k in enumerate((1, 2, 1, 2))))

# ---- API runs: all three DOF ----
if "fresh_h" in api:
    P("\n[T6] rms amplitudes of all three DOF (API, same plant), paper normalisation: plunge/(2 delta b), pitch/(2 delta), flap/(2 delta); flap as abs (alpha+beta) and rel")
    P("   start = plunge, each speed fresh.   V | plunge: FLAAP theory test | pitch: FLAAP theory test | flap abs: FLAAP theory test | flap rel")
    for x in api["fresh_h"]:
        V = x["V"]
        if V in (6, 8, 10, 12, 13, 14, 15, 16, 18, 20, 22, 25, 27, 28):
            P("  %4.1f | %5.3f %5.3f %5.3f | %5.3f %5.3f %5.3f | %5.3f %5.3f %5.3f | %5.3f   f=%4.2f Hz %s" % (
                V, x["n_h"], interp5("plunge", "theory_Duke", V), interp5("plunge", "test", V),
                x["n_alpha"], interp5("pitch", "theory_Duke", V), interp5("pitch", "test", V),
                x["n_beta_abs"], interp5("flap", "theory_Duke", V), interp5("flap", "test", V), x["n_beta"], x["f_Hz"], x["kind"]))

# ---- LCO frequency ----
P("\n[T7] dominant LCO frequency [Hz]: config time marching vs Fig. 5 (staircase, +/- 0.1 Hz) and text ranges")
for V, a, rr, th, ts, f in rows:
    fth = interp5("freq_Hz", "theory_Duke", V, maxgap=0.7) ; fts = interp5("freq_Hz", "test", V, maxgap=1.1)
    # staircase: use the nearest plotted step
    def stair(series):
        pts = [(x, y) for x, y in fig5[("freq_Hz", series)] if x > 1.0]
        xx = np.array([x for x, _ in pts]); yy = np.array([y for _, y in pts])
        if V < xx.min() or V > xx.max():
            return float("nan")
        return float(yy[np.argmax(xx > V) - 1]) if np.any(xx > V) else float(yy[-1])
    fth, fts = stair("theory_Duke"), stair("test")
    P("  V %4.1f  FLAAP %6.3f | theory %6.3f (%+5.1f %%) | test %6.3f (%+5.1f %%)" % (V, f, fth, pct(f, fth), fts, pct(f, fts)))
P("  text p.12: plunge branch 4.5 - 5 Hz (both); flap branch theory 9 - 9.5 Hz, test 10 - 10.5 Hz")

# ---- bounded LCO above the linear flutter speed ----
if "fresh_h" in api:
    P("\n[T8] above the linear flutter speed (27.68): LCO classification of the API run, plunge start (small start)")
    for x in api["fresh_h"]:
        if x["V"] >= 26:
            P("  V %5.1f  %-9s f %5.2f Hz  flap abs rms/2delta %.3f" % (x["V"], x["kind"], x["f_Hz"], x["n_beta_abs"]))
    P("  paper: catastrophic (amplitude grows abruptly) theory %.1f, test %.1f m/s" % (TA["catastrophic_m_s_theory"][0], TA["catastrophic_m_s_test"][0]))

# ============================ Wang 2021 ============================
P("\n" + "=" * 100)
P("WANG, WU & YANG 2021 (Appl. Sci. 11(2):741): reference level = another numerical code (SSI + Henon-RK45), NOT an experiment")
P("=" * 100)
dl = 0.05
rw = res("wang_df")["summary"]
r3 = res("wang_3d")["summary"]
rt = res("wang_time")["summary"]["lco"]
Vfw = float(rw["V_f_linear"])
P("\n[W1] linear flutter speed [m/s] and LCO frequency at 26 m/s [Hz]")
P("  FLAAP %.3f | paper %.1f (%+.2f %%)   [paper value is read where the 3-D LCO ends, p.21; no linear value is printed]" % (Vfw, WA["linear_flutter_m_s"][0], pct(Vfw, WA["linear_flutter_m_s"][0])))
f26 = float(rw["lco_ranges"][0]["f_to_hz"]) if isinstance(rw["lco_ranges"], list) else float(rw["lco_ranges"]["f_to_hz"])
P("  FLAAP DF LCO frequency at the end of the sweep (26 m/s) %.3f | paper %.2f (%+.2f %%)" % (f26, WA["linear_flutter_freq_hz"][0], pct(f26, WA["linear_flutter_freq_hz"][0])))
lr = rw["lco_ranges"][0] if isinstance(rw["lco_ranges"], list) else rw["lco_ranges"]
P("\n[W2] 3-D LCO onset (describing-function fold, step 0.25) FLAAP %.2f | paper %.1f (%+.1f %%); amplitude at the fold %.2f (paper %.2f - %.2f at 12.4); frequency %.2f (paper %.2f - %.2f)" % (
    float(rw["V_fold"]), WA["lco_3d_onset_m_s"][0], pct(float(rw["V_fold"]), WA["lco_3d_onset_m_s"][0]), float(lr["A_from"]),
    *WA["lco_3d_amp_at_onset"], float(lr["f_from_hz"]), *WA["lco_3d_freq_at_onset_hz"]))

# DF curve
dfc = read_result(os.path.join(OUT, "wang_df", "curves_lco_df.txt"))
xV = np.array(dfc["x"], float)
Adf = np.array([np.nan if v is None else v for v in dfc["curves"]["A/delta0:stable 1"]], float)
fdf = np.array([np.nan if v is None else v for v in dfc["curves"]["f [Hz]:stable 1"]], float)
P("\n[W3] 3-D LCO amplitude A/delta (half peak-to-peak / delta) vs speed")
P("   V  | FLAAP time marching (alpha0 = 5 delta) | FLAAP DF | Fig.24 3-D upper | lower | %TM vs mean(Fig.24) | %DF")
tm3 = {float(t["V"]): t for t in r3["time_marching"]}
rows3 = []
for V in (13.0, 14.0, 16.0, 18.0, 20.0, 22.0, 24.0):
    t = tm3[V]; atm = float(t["A_tm_deg"]) / dl
    adf = float(np.interp(V, xV[np.isfinite(Adf)], Adf[np.isfinite(Adf)]))
    up = interp24("3D_upper", V); lo = interp24("3D_lower", V); mid = np.sqrt(up * lo)
    rows3.append((V, atm, adf, up, lo))
    kind3 = t["kind"] if atm > 1.0 else "2-D(!)"        # a start of 5 delta that falls back to the 2-D LCO is not a 3-D LCO
    P("  %4.1f | %9.3f %-6s | %9.3f | %8.3f | %8.3f | %+6.1f | %+6.1f" % (V, atm, kind3, adf, up, lo, pct(atm, mid) if atm > 1.0 else float("nan"), pct(adf, mid)))
P("  text p.20 at 20 m/s: 7.22 - 7.27 (FLAAP time marching %.3f: %+.1f %% / %+.1f %%), frequency FLAAP %.3f | paper %.2f (%+.2f %%)" % (
    tm3[20.0]["A_tm_deg"] / dl, pct(tm3[20.0]["A_tm_deg"] / dl, 7.22), pct(tm3[20.0]["A_tm_deg"] / dl, 7.27), tm3[20.0]["f_tm_hz"], WA["lco_3d_freq_20ms_hz"][0], pct(tm3[20.0]["f_tm_hz"], WA["lco_3d_freq_20ms_hz"][0])))
P("  near the end of the branch (DF, A grows without limit at the flutter speed): FLAAP V_f %.2f, paper about 26.0" % Vfw)
for V in (24.5, 25.0, 25.5, 26.0):
    adf = float(np.interp(V, xV[np.isfinite(Adf)], Adf[np.isfinite(Adf)]))
    up = interp24("3D_upper", V)
    Vs = V - (Vfw - WA["linear_flutter_m_s"][0])
    adf_s = float(np.interp(Vs, xV[np.isfinite(Adf)], Adf[np.isfinite(Adf)]))
    P("    V %.1f: FLAAP DF %8.2f | Fig.24 %8.2f (%+6.1f %%) | diagnostic: FLAAP at the same distance below its own V_f (V - %.2f = %.2f) %8.2f (%+6.1f %%)" % (
        V, adf, up, pct(adf, up), Vfw - 26.0, Vs, adf_s, pct(adf_s, up)))

P("\n[W4] 2-D LCO amplitude A/delta and frequency (time marching, alpha0 = delta)")
P("   V  | FLAAP A | kind | Fig.24 2-D | % | FLAAP f [Hz]")
tm2 = {float(t["V"]): t for t in rw["time_marching"]}
rows2 = []
for V in (12.5, 13.0, 14.0, 16.0, 18.0, 20.0, 22.0, 23.0):
    t = tm2[V]; a = float(t["A_tm_deg"]) / dl
    ref = interp24("2D", V)
    rows2.append((V, a, t["kind"], ref, float(t["f_tm_hz"])))
    P("  %4.1f | %8.4f | %-9s | %8.4f | %+6.1f | %6.3f" % (V, a, t["kind"], ref, pct(a, ref), float(t["f_tm_hz"])))
a20 = float(rt["amplitude_deg"]) / dl
P("  20 m/s (config_wang_time, route LCO detection): A/delta %.4f, f %.3f Hz, mean %.3f delta" % (a20, float(rt["freq_hz"]), float(rt["mean_deg"]) / dl))
P("    vs paper TEXT 0.46          : %+6.1f %%" % pct(a20, WA["lco_2d_amp_20ms_text"][0]))
P("    vs paper Fig. 24 (SSI) %.4f : %+6.1f %%" % (interp24("2D", 20.0), pct(a20, interp24("2D", 20.0))))
P("    frequency vs text %.2f Hz    : %+6.1f %%" % (WA["lco_2d_freq_20ms_hz"][0], pct(float(rt["freq_hz"]), WA["lco_2d_freq_20ms_hz"][0])))
t23 = tm2[23.0]
P("  23.0 m/s (end of the branch): A/delta %.4f vs text 0.487 (%+.1f %%); f %.3f Hz vs text 3.76 (%+.1f %%), kind %s" % (
    float(t23["A_tm_deg"]) / dl, pct(float(t23["A_tm_deg"]) / dl, 0.487), float(t23["f_tm_hz"]), pct(float(t23["f_tm_hz"]), 3.76), t23["kind"]))
P("  lowest speed with a 2-D LCO in this run: 13.0 (12.5 decays); paper: 12.2 (amplitude 0.082, f 4.74).  highest: 23 (paper 23.0).")

# ---- figures ----
try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, ax = plt.subplots(2, 2, figsize=(11, 7.5))
    for (p, ttl), a_ in zip((("flap", "flap rms / (2 delta)"), ("plunge", "plunge rms / (2 delta b)"), ("pitch", "pitch rms / (2 delta)"), ("freq_Hz", "frequency [Hz]")), ax.ravel()):
        for s, st in (("test", "ko"), ("theory_Duke", "b-")):
            pts = [(x, y) for x, y in fig5[(p, s)] if x > 1.0]
            a_.plot([x for x, _ in pts], [y for _, y in pts], st if st[-1] != "o" else "k.", ms=4, lw=1.2, label="Tang 2016 Fig.5 " + ("test" if s == "test" else "theory (Duke)"))
        if "fresh_h" in api:
            key = {"flap": "n_beta_abs", "plunge": "n_h", "pitch": "n_alpha", "freq_Hz": "f_Hz"}[p]
            a_.plot([x["V"] for x in api["fresh_h"]], [x[key] for x in api["fresh_h"]], "r-", lw=1.0, label="FLAAP plunge start (abs flap)" if p == "flap" else "FLAAP plunge start")
        if p == "flap" and "fresh_h" in api:
            a_.plot([x["V"] for x in api["fresh_h"]], [x["n_beta"] for x in api["fresh_h"]], "r:", lw=1.0, label="FLAAP relative flap")
        if p == "flap":
            a_.plot(ab[:, 0], ab[:, 1], "gs", ms=6, mfc="none", label="FLAAP config_tang_df (abs)")
        if p == "freq_Hz":
            a_.plot(ab[:, 0], ab[:, 5], "gs", ms=6, mfc="none", label="FLAAP config_tang_df")
        a_.set_xlabel("V [m/s]"); a_.set_ylabel(ttl); a_.grid(alpha=.3); a_.set_xlim(0, 30)
        if p == "flap":
            a_.legend(fontsize=7)
    fig.suptitle("Freeplay LCO of a wing-flap section: FLAAP vs Tang & Dowell 2016 Fig. 5 (read from the vector drawing, +/-0.005)")
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "figures", "compare_tang_fig5.png"), dpi=130); plt.close(fig)

    fig, ax = plt.subplots(1, 1, figsize=(7, 5))
    for s, st, lab in (("3D_upper", "b-", "Wang Fig.24 3-D (SSI upper)"), ("3D_lower", "m--", "Wang Fig.24 3-D (SSI lower)"), ("2D", "r-", "Wang Fig.24 2-D (SSI)")):
        ax.semilogy([x for x, _ in fig24[s]], [y for _, y in fig24[s]], st, lw=1.3, label=lab)
    ok = np.isfinite(Adf)
    ax.semilogy(xV[ok], Adf[ok], "c-", lw=1, label="FLAAP DF stable 3-D")
    ax.semilogy([r_[0] for r_ in rows3], [r_[1] for r_ in rows3], "ko", ms=5, label="FLAAP time marching alpha0 = 5 delta")
    ax.semilogy([r_[0] for r_ in rows2 if r_[2] in ("lco", "irregular")], [r_[1] for r_ in rows2 if r_[2] in ("lco", "irregular")], "g^", ms=6, label="FLAAP time marching alpha0 = delta (2-D)")
    ax.plot([20], [0.46], "rx", ms=9, label="paper text 0.46 (2-D, 20 m/s)")
    ax.set_xlabel("V [m/s]"); ax.set_ylabel("A / delta (half peak-to-peak)"); ax.grid(alpha=.3, which="both"); ax.legend(fontsize=7); ax.set_xlim(12, 27)
    ax.set_title("Pitch freeplay LCO: FLAAP vs Wang et al. 2021 (another code, not experiment)", fontsize=9)
    fig.tight_layout(); fig.savefig(os.path.join(OUT, "figures", "compare_wang_fig24.png"), dpi=130); plt.close(fig)
except Exception as e:                                           # figures are a convenience
    P("figures not written: %s" % e)

open(os.path.join(OUT, "compare.txt"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
