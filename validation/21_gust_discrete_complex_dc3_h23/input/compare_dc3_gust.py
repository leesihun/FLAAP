"""FLAAP vs the published LoadsKernel gust response of the DC-3 (H = 23 m): wing-root bending Mx(t) (right wing, WR01) and the span envelope of Mx.
usage (repository root):  python validation/21_gust_discrete_complex_dc3_h23/input/compare_dc3_gust.py [run_dir]
FLAAP total = level-trim steady load (run_dc3_trim_level) + gust increment (run_dc3_gust_H23).  Reference: digitised Mx_time.png (+-3.4e3 N m, +-0.003 s)."""
import csv, sys, pathlib
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from flaap.io.results_txt import read_result
OUT = HERE.parent / "output"
gdir = pathlib.Path(sys.argv[1]) if len(sys.argv) > 1 else OUT / "run_dc3_gust_H23"
st = {(x["monitor"], x["component"]): x["total"] for x in read_result(str(OUT / "run_dc3_trim_level" / "monitors_trim.txt"))["values"]}
th = read_result(str(gdir / "timehist_gust.txt")); t = np.array(th["t"])
ref = np.genfromtxt(HERE / "reference_gust_H23_Mx_time_digitised.csv", delimiter=",", names=True)
lines = []
def p(s=""):
    print(s); lines.append(s)
def total(label, comp):
    return st[(label, comp)] + np.array(th["series"][f"{label}.{comp}.total"])
mx = total("WR01", "Mx"); tt = ref["t_s"]; r = ref["Mx_Nm"]; mi = np.interp(tt, t, mx); pp = r.max() - r.min()
sel = (t < 2.0)
p("== root bending moment Mx(t), WR01 (right wing), H = 23 m")
p("                      FLAAP        reference(digitised)   difference")
p("Mx(t=0)         %12.0f %12.0f   %6.1f %%" % (mx[0], r[0], 100 * (mx[0] / r[0] - 1)))
p("Mx peak        %12.0f %12.0f   %6.1f %%" % (mx[sel].max(), r.max(), 100 * (mx[sel].max() / r.max() - 1)))
p("t of peak [s]  %12.3f %12.3f   %6.3f s" % (t[sel][np.argmax(mx[sel])], tt[r.argmax()], t[sel][np.argmax(mx[sel])] - tt[r.argmax()]))
m2 = (t > 0.5) & sel; j = np.argmin(mx[m2]); jr = np.argmin(np.where(tt > 0.5, r, 1e99))
p("Mx min (>0.5 s)%12.0f %12.0f   %6.1f %%  (= %.1f %% of the reference peak-to-peak %.0f)" % (mx[m2].min(), r[jr], 100 * (mx[m2].min() / r[jr] - 1), 100 * (mx[m2].min() - r[jr]) / pp, pp))
p("t of min [s]   %12.3f %12.3f   %6.3f s" % (t[m2][j], tt[jr], t[m2][j] - tt[jr]))
p("Mx(t=2 s)      %12.0f %12.0f   %6.1f %%" % (mi[-1], r[-1], 100 * (mi[-1] / r[-1] - 1)))
p("RMS difference over 0..2 s = %.2f %% of the reference peak-to-peak, largest difference %.2f %%" % (100 * np.sqrt(np.mean((mi - r) ** 2)) / pp, 100 * np.abs(mi - r).max() / pp))
with open(OUT / "Mx_t_FLAAP_vs_reference.csv", "w", newline="") as f:
    w = csv.writer(f); w.writerow(["t_s", "Mx_FLAAP_Nm", "Mx_reference_digitised_Nm"])
    for a, b, c in zip(tt, mi, r): w.writerow([a, round(b), round(c)])
env = {x["station_right"]: x for x in csv.DictReader(open(HERE / "ref_gust_H23_Mx_span_envelope_digitised.csv"))}
p(); p("== Mx envelope over time along the right wing (Fig. Mx_y_gust.png, digitised; max = t 0.50-0.54 s, min = t 0.87-0.88 s)")
p("stn     y     max_FLAAP   max_ref     %      min_FLAAP   min_ref")
for n, e in env.items():
    s = total(n, "Mx"); a = s[sel]
    mr = float(e["Mx_max_over_time_Nm"]) if e["Mx_max_over_time_Nm"] else np.nan
    lr = float(e["Mx_min_over_time_Nm"]) if e["Mx_min_over_time_Nm"] else np.nan
    if abs(mr) < 3.0e4: mr = np.nan                      # one pixel = 3e3 N m: markers merge with the zero line
    if abs(lr) < 2.5e4: lr = np.nan
    p("%s %6.2f %10.0f %10.0f %6.1f   %10.0f %10.0f" % (n, float(e["y_m"]), a.max(), mr, 100 * (a.max() / mr - 1), a[(t[sel] > 0.5)].min(), lr))
p("(min column: reference only where two markers could be separated; tip stations are pixel limited)")
r2 = (st[("WL01", "My")] + np.array(th["series"]["WL01.My.total"]))
p(); p("== root torsion My (WL01): FLAAP at the time of the Mx extremum vs MyMx_gust.png (digitised peak point Mx = -6.577e5, My = -9.31e4 N m, +-0.3e4)")
jm = np.argmin(total("WL01", "Mx")[sel]); p("FLAAP WL01 at its Mx peak: Mx %.0f My %.0f   (t = %.3f s)" % (total("WL01", "Mx")[sel][jm], r2[sel][jm], t[sel][jm]))
(OUT / "comparison_dc3_gust.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
try:
    import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
    fig, ax = plt.subplots(figsize=(7, 3.6)); ax.plot(tt, r / 1e5, "k-", label="LoadsKernel (tutorial figure, digitised)"); ax.plot(t[sel], mx[sel] / 1e5, "r--", label="FLAAP")
    ax.set_xlabel("t [s]"); ax.set_ylabel("Mx root, right wing [1e5 N m]"); ax.grid(True); ax.legend(); fig.tight_layout(); fig.savefig(OUT / "Mx_t_compare.png", dpi=150)
except Exception as exc:
    print("plot skipped:", exc)
