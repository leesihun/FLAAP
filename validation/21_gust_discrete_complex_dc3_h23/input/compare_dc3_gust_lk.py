"""DC-3 H 23 m gust: FLAAP against LoadsKernel numeric histories at the right-wing monitoring stations.
The increments about the level-flight load are compared (the static part is validated in case 42 / 31).
usage (repository root): python validation/21_gust_discrete_complex_dc3_h23/input/compare_dc3_gust_lk.py [RUN ...]"""
import pathlib
import sys
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from flaap.io.results_txt import read_result  # noqa: E402

OUT = HERE.parent / "output"
runs = sys.argv[1:] or ["run_dc3_gust_H23", "run_dc3_gust_H23_rfa"]
rd = lambda n: np.genfromtxt(HERE / f"ref_gust_H23_loadskernel_{n}.csv", delimiter=",", names=True)  # noqa: E731
LK = {n: rd(n) for n in ("default_4poles", "8poles", "freqdomain", "linear_eom")}
t = LK["default_4poles"]["t_s"]
st = {(x["monitor"], x["component"]): x["total"] for x in read_result(str(OUT / "run_dc3_trim_level/monitors_trim.txt"))["values"]}
lines = []


def p(s=""):
    print(s)
    lines.append(s)


def lk(n, k):
    return np.interp(t, LK[n]["t_s"], LK[n][k] - LK[n][k][0])


s = t > 0.5
p("Root bending moment Mx, WR01 (increment about level flight, N m)")
p(f"{'':34s}{'peak':>10s} {'min t>0.5':>10s}")
for n in LK:
    d = lk(n, "WR01_Mx")
    p(f"LoadsKernel {n:22s}{d.max():10.0f} {d[s].min():10.0f}")
for run in runs:
    h = read_result(str(OUT / run / "timehist_gust.txt"))
    T = np.asarray(h["t"])
    fl = lambda k: np.interp(t, T, np.asarray(h["series"][k.replace("_", ".") + ".total"]))  # noqa: E731
    d = fl("WR01_Mx")
    p(f"FLAAP {run:28s}{d.max():10.0f} {d[s].min():10.0f}")
    p()
    p(f"## {run}: difference from LoadsKernel 8 poles  (and from its default 4 poles)")
    p("station   total peak %   increment peak %   min diff, % of p-p   RMS, % of p-p")
    a = {c: [] for c in ("Mx", "Fz", "My")}
    for c in a:
        for i in range(1, 28, 2):
            k = f"WR{i:02d}_{c}"
            f = fl(k)
            row = []
            for n in ("8poles", "default_4poles"):
                r = lk(n, k)
                r0, f0 = LK[n][k][0], st[(k[:4], c)]
                j = np.argmax(np.abs(r))
                g = np.sign(r[j])
                pp = np.ptp(r)
                row.append((100 * ((f0 * g + (g * f).max()) / (r0 * g + (g * r).max()) - 1), 100 * ((g * f).max() / (g * r).max() - 1),
                            100 * ((g * f)[s].min() - (g * r)[s].min()) / pp, 100 * np.sqrt(np.mean((f - r) ** 2)) / pp))
            a[c].append(row)
            p(f"{k}  " + "  ".join("%+7.2f (%+7.2f)" % (row[0][q], row[1][q]) for q in range(4)))
        m = np.array(a[c])
        p(f"{c} mean {np.array2string(m.mean(0)[0], precision=2)}  ({np.array2string(m.mean(0)[1], precision=2)})")
(OUT / "comparison_dc3_gust_loadskernel.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
