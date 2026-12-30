"""Energy E = int wg^2 dt of the FLAAP worst gust of config_section_mft_AR100.txt (needed to scale the 1-cos gusts of the same energy).
The time-history file of the run is written every 0.374 s (decimated) and cannot be integrated, so the full-resolution gust is taken
from flaap.gust.matched_filter while the headline config is run again with the stored GAF table (gaf_file instead of gaf_save).
Writes output/worst_gust_energy.txt.   usage: python -X utf8 input/capture_worst_gust_energy.py   (after the headline run)
"""
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
CASE = os.path.dirname(HERE)
sys.path.insert(0, os.path.abspath(os.path.join(CASE, "..", "..")))
import flaap.gust as G                                            # noqa: E402
from flaap.launcher import run_config                              # noqa: E402

store = []
orig = G.matched_filter


def wrap(om, H, Phi, i, us, n=None):
    m = orig(om, H, Phi, i, us, n=n)
    m["iz"] = i
    store.append(m)
    return m


G.matched_filter = wrap
txt = open(os.path.join(HERE, "config_section_mft_AR100.txt"), encoding="utf-8").read()
txt = txt.replace("gaf_save              ../output/gaf_AR100.txt", "gaf_file              ../output/gaf_AR100.txt")
txt = txt.replace("output_dir            ../output/mft_AR100", "output_dir            ../output/_energy_tmp")
tmp = os.path.join(HERE, "_tmp_energy_config.txt")
open(tmp, "w", encoding="utf-8").write(txt)
try:
    run_config(tmp, verbose=False, overrides={"plots": False})
finally:
    os.remove(tmp)
m = store[0]
t, w = np.asarray(m["t"]), np.asarray(m["wg"])
E = float(np.trapezoid(w ** 2, t))
out = os.path.join(CASE, "output", "worst_gust_energy.txt")
open(out, "w", encoding="utf-8").write(
    "# energy of the FLAAP worst gust of config_section_mft_AR100.txt, full resolution (capture_worst_gust_energy.py)\n"
    f"E_int_wg2_dt_m2_per_s {E:.8f}\npeak_m {m['peak']:.8f}\nwg_max {w.max():.6f}\nwg_min {w.min():.6f}\nn_time_points {t.size}\n")
# worst gust and plunge response around the peak (peak at t = 0), 0.005 s steps, for the comparison figure
tt = np.arange(-3.2, 3.2 + 1e-9, 0.005)
wg_i = np.interp(tt + m["t0"], t, w)
y_i = np.interp(tt + m["t0"], t, np.asarray(m["y"])[:, m["iz"]])
with open(os.path.join(CASE, "output", "worst_gust_history.txt"), "w", encoding="utf-8") as f:
    f.write("# worst gust of config_section_mft_AR100.txt and its plunge response, peak of the plunge at t = 0\n# t [s]   gust [m/s]   plunge [m]\n")
    for a, b_, c in zip(tt, wg_i, y_i):
        f.write(f"{a:.4f} {b_:.6f} {c:.8f}\n")
print(open(out).read(), "max plunge in history", y_i.max(), "at t", tt[np.argmax(y_i)])
