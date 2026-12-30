"""Compare the FLAAP runs of this case with input/reference_vasconcellos2016.txt.  Writes output/compare.txt.
Run after the five configs (see README, "How to run").  Usage (repo root): python -X utf8 validation/70_freeplay_section_vasconcellos2016/compare.py"""
import os, sys
import numpy as np
CASE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(CASE, "..", "..")))
from flaap.io.results_txt import read_result
OUT = os.path.join(CASE, "output")
lines = []
P = lambda s="": (print(s), lines.append(s))


def parse_ref(path):
    d = {}
    for ln in open(path, encoding="utf-8"):
        if ln.startswith("%") or not ln.strip():
            continue
        b = ln.split("#")[0].split()
        d[b[0]] = float(b[1])
    return d


R = parse_ref(os.path.join(CASE, "input", "reference_vasconcellos2016.txt"))
pct = lambda f, r: 100.0 * (f - r) / r
res = lambda n: read_result(os.path.join(OUT, n, "results.txt"))["summary"]
Uf = R["experimental_flutter_speed_m_s"]

P("[V1] linear flutter speed of the Table 1 section (config_section_df, no calibration): FLAAP | paper numerical | %% | experiment | %%")
s = res("df")
v = float(s["V_f_linear"])
P("   %.3f | %.2f | %+.2f %% | %.2f | %+.2f %%   (other-code level for the first; experiment has the hardening pitch spring)" % (
    v, R["numerical_linear_flutter_speed_m_s"], pct(v, R["numerical_linear_flutter_speed_m_s"]), Uf, pct(v, Uf)))
P("   FLAAP describing function of the uncalibrated section (freeplay half gap 1 deg): LCO from V_fold %.3f m/s, K=0 flutter V_f0 %.3f m/s; no reference value exists" % (float(s["V_fold"]), float(s["V_f0"])))

P("\n[V2] calibrated rig case (pitch frequency raised so that the LINEAR flutter speed is 15.2 m/s; freeplay half gap 3.57 deg)")
s = res("rig_df")
P("   V_f_linear (route) %.3f  [equal to 15.2 by construction: NOT a validation]" % float(s["V_f_linear"]))
P("   describing function: V_fold %.3f, V_f0 (K=0 inside the gap) %.3f m/s;  stable LCO ranges:" % (float(s["V_fold"]), float(s["V_f0"])))
for r in s["lco_ranges"]:
    P("      %.2f - %.2f m/s (U/Uf %.3f - %.3f), amplitude %.3f -> %.3f delta0" % (r["V_from"], r["V_to"], r["V_from"] / Uf, r["V_to"] / Uf, r["A_from"], r["A_to"]))
P("   time marching (flap start 2 delta, 60 s): U/Uf | V | kind | flap RMS (relative, mean removed) [deg] | paper Fig. 8a (RMS)")
for t in s["time_marching"]:
    P("      %.3f | %.2f | %-8s | %10.3f" % (float(t["V"]) / Uf, float(t["V"]), t["kind"], float(t["flap_rel_rms_deg"])))
P("   paper Fig. 8a: RMS 2.25 at 0.902 (decreasing path), 3.1 at 1.00 (increasing), about 3.4 at 1.065; the paper's own numerical model (Fig. 8b): 3.03 at 0.935, 3.25 at 1.00")

b = res("rig_bif")["bifurcation"]
as_list = lambda x: [k.strip() for k in (x if isinstance(x, list) else str(x).split(","))]
ku, kd = as_list(b["kinds_up"]), as_list(b["kinds_down"])
spd = np.linspace(7.6, 16.5, 50)


def windows(kinds, tag="lco"):
    out, cur = [], None
    for v, k in zip(spd, kinds):
        if k == tag:
            cur = [v, v] if cur is None else [cur[0], v]
        elif cur is not None:
            out.append(tuple(cur)); cur = None
    if cur is not None:
        out.append(tuple(cur))
    return out


P("\n[V3] time-marching continuation (config_rig_calibrated_bif, step %.3f m/s = %.3f Uf): speed windows classified as a limit cycle" % (spd[1] - spd[0], (spd[1] - spd[0]) / Uf))
for nm, k in (("sweep up", ku), ("sweep down", kd)):
    P("   %-10s: %s" % (nm, "; ".join("%.2f-%.2f m/s (%.3f-%.3f Uf)" % (a, c, a / Uf, c / Uf) for a, c in windows(k))))
    gr = windows(k, "growing")
    P("   %-10s growing (unbounded) from %s" % ("", ", ".join("%.2f m/s (%.3f Uf)" % (a, a / Uf) for a, _ in gr[:1]) or "none"))
wd = windows(kd)
hi = [w for w in wd if w[0] > 12.5]
if hi:
    lowest = hi[0][0]
    P("   decreasing-path lowest LCO of the upper window: %.3f Uf (reference exp %.3f: %+.1f %%; paper numerical %.3f: %+.1f %%)" % (
        lowest / Uf, R["fig8a_decreasing_lowest_LCO_over_Uf"], pct(lowest / Uf, R["fig8a_decreasing_lowest_LCO_over_Uf"]), R["fig8b_decreasing_lowest_LCO_over_Uf"], pct(lowest / Uf, R["fig8b_decreasing_lowest_LCO_over_Uf"])))
wu = windows(ku)
hu = [w for w in wu if w[0] > 12.5]
if hu:
    P("   increasing-path first LCO of the upper window: %.3f Uf (reference exp %.3f: %+.1f %%; paper numerical %.3f: %+.1f %%)" % (
        hu[0][0] / Uf, R["fig8a_increasing_first_LCO_over_Uf"], pct(hu[0][0] / Uf, R["fig8a_increasing_first_LCO_over_Uf"]), R["fig8b_increasing_first_LCO_over_Uf"], pct(hu[0][0] / Uf, R["fig8b_increasing_first_LCO_over_Uf"])))
open(os.path.join(OUT, "compare.txt"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
