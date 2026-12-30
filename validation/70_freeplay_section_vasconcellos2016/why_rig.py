"""One change at a time on the calibrated rig case (config_rig_calibrated_df.txt): what moves the LCO window, the RMS amplitude and the low-speed LCO.
Each variant re-runs the config through flaap.launcher.run_config with ONE key changed (mode describing_function; time marching at 0.92 / 0.95 / 0.98 of the
variant's own linear flutter speed).  Output: output/why_rig.txt.   Usage (repo root): python -X utf8 validation/70_freeplay_section_vasconcellos2016/why_rig.py"""
import os, re, sys
CASE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(CASE, "..", "..")))
from flaap.launcher import run_config
from flaap.io.results_txt import read_result
BASE = open(os.path.join(CASE, "input", "config_rig_calibrated_df.txt")).read()
SCR = os.path.join(CASE, "..", "research", "run_2026-12-16", "freeplay_sec", "why_rig"); os.makedirs(SCR, exist_ok=True)


def setkey(txt, key, val):
    pat = re.compile(r"^(%s\s+)\S.*$" % key, re.M)
    if pat.search(txt):
        return pat.sub(lambda m: "%s%s" % (m.group(1), val), txt, count=1)
    return txt + "\n%s %s\n" % (key, val)


VARS = [
    ("baseline (delta 3.57, f_alpha calibrated to 15.2)", {}, 15.2),
    ("delta 1.785 (3.57 read as the FULL gap)", {"freeplay_deg": 1.785, "initial_deflection_deg": 3.57}, 15.2),
    ("f_alpha calibrated to 15.1 (paper numerical value)", {"section_f_alpha": 5.3249882}, 15.1),
    ("no calibration: f_alpha = 17.16 rad/s (Table 1), delta 3.57", {"section_f_alpha": 2.7310988}, 9.232),
    ("damping zeta x 2 (Conner 1997 values x 2)", {"section_zeta": "0.0226, 0.03252, 0.023"}, 15.2),
    ("damping zeta x 0.5", {"section_zeta": "0.00565, 0.00813, 0.00575"}, 15.2),
]
lines = []
P = lambda s: (print(s), lines.append(s))
P("Vasconcellos 2016 rig case, one change at a time.  V_f = linear flutter speed; V_f0 = flutter speed with zero stiffness inside the gap; DF windows = stable LCO ranges of the describing function [m/s];")
P("RMS = flap rms relative to the wing, mean removed [deg], time marching 60 s from a flap start of 2 delta at U/Uf = 0.92 / 0.95 / 0.98 (Uf = the variant's own V_f) and kind")
for name, chg, uf in VARS:
    txt = BASE
    for k, v in chg.items():
        txt = setkey(txt, k, v)
    txt = setkey(txt, "tm_velocities", ", ".join("%.3f" % (f * uf) for f in (0.92, 0.95, 0.98)))
    tag = re.sub(r"[^a-z0-9]+", "_", name.lower())[:26]
    cfg = os.path.join(SCR, "config_%s.txt" % tag); open(cfg, "w").write(txt)
    run_config(cfg, output_dir=os.path.join(SCR, tag), verbose=False, overrides={"plots": False})
    s = read_result(os.path.join(SCR, tag, "results.txt"))["summary"]
    rr = "; ".join("%.2f-%.2f" % (r["V_from"], r["V_to"]) for r in s["lco_ranges"]) if s.get("lco_ranges") else "none"
    tm = "  ".join("%s %.2f" % (t["kind"], float(t["flap_rel_rms_deg"])) for t in s["time_marching"])
    P("%-60s V_f %7.3f V_f0 %7.3f | DF windows %s | RMS (0.92/0.95/0.98): %s" % (name, float(s["V_f_linear"]), float(s["V_f0"]) if s["V_f0"] not in (None, "none") else float("nan"), rr, tm))
open(os.path.join(CASE, "output", "why_rig.txt"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
