"""Why does the Wang 2021 2-D LCO amplitude at 20 m/s differ from the paper text (0.46)?
Re-runs input/config_wang_time.txt with one change at a time (mode time, 20 m/s) through flaap.launcher.run_config,
then evaluates several amplitude definitions on the same time history.  Output: output/why_wang_2d.txt
Usage (repo root):  python -X utf8 validation/73_freeplay_section_lco_experiment/scripts/why_wang_2d.py
"""
import os, re, sys, tempfile, json
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__))
CASE = os.path.dirname(HERE)
sys.path.insert(0, os.path.abspath(os.path.join(CASE, "..", "..")))
from flaap.launcher import run_config
from flaap.io.results_txt import read_result

BASE = open(os.path.join(CASE, "input", "config_wang_time.txt")).read()
DELTA = 0.05            # deg
SCR = os.path.join(CASE, "..", "research", "run_2026-12-16", "freeplay_sec", "why_wang")
os.makedirs(SCR, exist_ok=True)


def setkey(txt, key, val):
    pat = re.compile(r"^(%s\s+)\S.*$" % key, re.M)
    if pat.search(txt):
        return pat.sub(lambda m: "%s%s" % (m.group(1), val), txt, count=1)
    return txt + "\n%s %s\n" % (key, val)


def run(tag, **chg):
    txt = BASE
    for k, v in chg.items():
        txt = setkey(txt, k, v)
    cfg = os.path.join(SCR, "config_%s.txt" % tag)
    open(cfg, "w").write(txt)
    out = os.path.join(SCR, tag)
    run_config(cfg, output_dir=out, verbose=False, overrides={"plots": False})
    r = read_result(os.path.join(out, "results.txt"))
    th = read_result(os.path.join(out, "timehist_lco.txt"))
    return r, th



def defs(th, t0frac=0.7):
    t = np.asarray(th["t"], float)
    a = np.asarray(th["series"]["hinge [deg]"], float) / DELTA        # alpha / delta
    sel = t > t0frac * t[-1]
    x = a[sel]
    from numpy.fft import rfft
    xm = x - x.mean()
    spec = np.abs(rfft(xm * np.hanning(xm.size)))
    dt = t[1] - t[0]
    k = 1 + np.argmax(spec[1:])
    f = k / (xm.size * dt)
    # first harmonic amplitude by projection at the dominant frequency
    w = 2 * np.pi * f
    ts = t[sel]
    c = 2 * np.mean(xm * np.cos(w * ts)); s_ = 2 * np.mean(xm * np.sin(w * ts))
    return {
        "halfpp": 0.5 * np.ptp(x), "max|a|": np.abs(x).max(), "max-mean": x.max() - x.mean(),
        "mean-min": x.mean() - x.min(), "rms(mean removed)": xm.std(), "rms(with mean)": np.sqrt(np.mean(x ** 2)),
        "1st harmonic": np.hypot(c, s_), "pp(full)": np.ptp(x), "mean": x.mean(), "f_Hz": f,
    }


lines = []
P = lambda s: (print(s), lines.append(s))
P("Wang 2021 2-D LCO at 20 m/s: amplitude definitions on the baseline time history (alpha/delta, window t > 0.7 t_end)")
base_r, base_th = run("base")
D0 = defs(base_th)
for k, v in D0.items():
    if k != "f_Hz":
        P("  %-20s %8.4f" % (k, v))
P("  reference text p.20: 0.46 (paper, definition not stated); Fig. 24 SSI curve read: 0.322, Henon-RK45 point 0.311")
P("")
P("One change at a time (mode time, 20 m/s); columns: half p-p / delta (window), f [Hz] (route), max|a|/delta, rms/delta, route kind and amplitude/delta")
variants = [
    ("baseline (alpha0 = 1 delta, t_end 20, dt 0.002)", {}),
    ("alpha0 = 0.5 delta", {"initial_deflection_deg": 0.025}),
    ("alpha0 = 2 delta", {"initial_deflection_deg": 0.10}),
    ("alpha0 = 3 delta", {"initial_deflection_deg": 0.15}),
    ("t_end 40 s (window t > 28 s)", {"t_end": 40.0}),
    ("dt 0.0005", {"dt": 0.0005}),
    ("density 1.18", {"density": 1.18}),
    ("density 1.30", {"density": 1.30}),
    ("damping zeta x 0", {"section_zeta": "0.0, 0.0"}),
    ("damping zeta x 2", {"section_zeta": "0.04002964534, 0.043335139"}),
    ("x_alpha 0.05 (c.g. closer to e.a.)", {"section_x_alpha": 0.05}),
    ("x_alpha 0.15", {"section_x_alpha": 0.15}),
    ("alpha0 = 5 delta (3-D LCO start)", {"initial_deflection_deg": 0.25}),
]
res = []
for name, chg in variants:
    tag = re.sub(r"[^a-z0-9]+", "_", name.lower())[:30]
    try:
        r, th = run(tag, **chg)
        d = defs(th)
        lco = r["summary"]["lco"]
        d["f_Hz"] = float(lco["freq_hz"])                 # route's own frequency estimate
        d["route_amp_over_delta"] = float(lco["amplitude_deg"]) / DELTA
        d["kind"] = lco["kind"]
        P("  %-46s %8.4f %7.3f %8.4f %8.4f  route: %s %.4f" % (name, d["halfpp"], d["f_Hz"], d["max|a|"], d["rms(mean removed)"], d["kind"], d["route_amp_over_delta"]))
        res.append(dict(name=name, **d))
    except Exception as e:                      # keep going, record
        P("  %-46s ERROR %s" % (name, e))
        res.append(dict(name=name, error=str(e)))
open(os.path.join(CASE, "output", "why_wang_2d.txt"), "w", encoding="utf-8").write("\n".join(lines) + "\n")
json.dump(dict(defs=D0, variants=res), open(os.path.join(CASE, "output", "why_wang_2d.json"), "w"), indent=1)
