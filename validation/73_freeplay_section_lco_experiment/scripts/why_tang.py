"""One-at-a-time input changes of the Tang & Dowell 2016 section (config_tang_df.txt), to see what moves the compared quantities that are
off by more than about 5 % (LCO frequency of the flap branch, flap amplitude, onset).  Each variant re-runs the config with ONE key changed through
flaap.launcher.run_config; the DF sweep gives the fold speed, time marching at 10 / 20 / 25 m/s gives the flap rms (abs) and frequency.
Output: output/why_tang.txt.  Nothing here is tuned to a reference value; the numbers only show sensitivity.
Usage (repo root): python -X utf8 validation/73_freeplay_section_lco_experiment/scripts/why_tang.py"""
import os, re, sys, json
HERE = os.path.dirname(os.path.abspath(__file__)); CASE = os.path.dirname(HERE)
sys.path.insert(0, os.path.abspath(os.path.join(CASE, "..", "..")))
from flaap.launcher import run_config
from flaap.io.results_txt import read_result
BASE = open(os.path.join(CASE, "input", "config_tang_df.txt")).read()
BASE = re.sub(r"^tm_velocities.*$", "tm_velocities   10.0, 20.0, 25.0", BASE, flags=re.M)
SCR = os.path.join(CASE, "..", "research", "run_2026-12-16", "freeplay_sec", "why_tang"); os.makedirs(SCR, exist_ok=True)
D0 = 2 * 2.12


def setkey(txt, key, val):
    return re.sub(r"^(%s\s+)\S.*$" % key, lambda m: "%s%s" % (m.group(1), val), txt, count=1, flags=re.M)


V = [
    ("baseline", {}),
    ("m_total 3.625 (printed Mh)", {"section_total_mass": 3.625}),
    ("rho 1.18", {"density": 1.18}),
    ("rho 1.30", {"density": 1.30}),
    ("flap natural frequency x 1.10 (K_beta x 1.21)", {"section_f_beta": 16.186926 * 1.10}),
    ("flap natural frequency x 0.90 (K_beta x 0.81)", {"section_f_beta": 16.186926 * 0.90}),
    ("pitch natural frequency x 1.05", {"section_f_alpha": 8.0117625 * 1.05}),
    ("plunge natural frequency x 1.05", {"section_f_h": 6.3516917 * 1.05}),
    ("flap damping zeta_beta = 0", {"section_zeta": "0.0033, 0.0175, 0.0"}),
    ("all damping zeta = 0", {"section_zeta": "0.0, 0.0, 0.0"}),
    ("flap damping zeta_beta x 2", {"section_zeta": "0.0033, 0.0175, 0.064"}),
]
lines = []
P = lambda s: (print(s), lines.append(s))
P("Tang & Dowell 2016 section: one change at a time. V_f = linear flutter speed [m/s]; fold = DF fold speed [m/s] (step 0.5);")
P("for V = 10 / 20 / 25 m/s from a flap start of 2 delta: flap rms (alpha+beta)/(2 delta) and frequency [Hz]")
P("%-48s %7s %5s | %7s %5s | %7s %5s | %7s %5s" % ("variant", "V_f", "fold", "A10", "f10", "A20", "f20", "A25", "f25"))
out = []
for name, chg in V:
    txt = BASE
    for k, v in chg.items():
        txt = setkey(txt, k, v)
    tag = re.sub(r"[^a-z0-9]+", "_", name.lower())[:28]
    cfg = os.path.join(SCR, "config_%s.txt" % tag); open(cfg, "w").write(txt)
    run_config(cfg, output_dir=os.path.join(SCR, tag), verbose=False, overrides={"plots": False})
    s = read_result(os.path.join(SCR, tag, "results.txt"))["summary"]
    tm = {float(t["V"]): t for t in s["time_marching"]}
    fl = lambda v: float("nan") if v in (None, "none") else float(v)
    row = dict(name=name, Vf=fl(s["V_f_linear"]), fold=fl(s["V_fold"]))
    for v in (10, 20, 25):
        row["A%d" % v] = float(tm[float(v)]["flap_abs_rms_deg"]) / D0; row["f%d" % v] = float(tm[float(v)]["f_tm_hz"]); row["k%d" % v] = tm[float(v)]["kind"]
    out.append(row)
    P("%-48s %7.3f %5.2f | %7.3f %5.2f | %7.3f %5.2f | %7.3f %5.2f   %s" % (name, row["Vf"], row["fold"], row["A10"], row["f10"], row["A20"], row["f20"], row["A25"], row["f25"], "/".join(row["k%d" % v] for v in (10, 20, 25))))
open(os.path.join(CASE, "output", "why_tang.txt"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
json.dump(out, open(os.path.join(CASE, "output", "why_tang.json"), "w"), indent=1)
