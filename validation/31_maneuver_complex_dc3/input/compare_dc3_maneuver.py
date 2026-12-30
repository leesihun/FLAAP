"""Compare the five FLAAP runs of this case folder with the published DC-3 results (Carvalho 2024 tables and LoadsKernel figures).
usage (repository root):  python validation/31_maneuver_complex_dc3/input/compare_dc3_maneuver.py   -> prints and writes output/comparison_dc3_maneuver.txt
The figure values are digitised (ref_*_digitised.csv, reading uncertainty +-1.5 px: Mx +-3.4e3 / +-4.6e3 N m, My +-0.5e3 N m, Fz +-0.25 kN)."""
import csv, re, sys, pathlib
import numpy as np
HERE = pathlib.Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[2]))
from flaap.io.results_txt import read_result
OUT = HERE.parent / "output"
RUNS = {"level": 1.0, "pushdown": -1.0, "pullup": 2.5, "roll_right": 1.0, "roll_left": 1.0}
lines = []
def p(s=""):
    print(s); lines.append(s)
def mon(case):
    return {(x["monitor"], x["component"]): x["total"] for x in read_result(str(OUT / f"run_dc3_{case}" / "monitors_trim.txt"))["values"]}
def trim_vals(case):
    txt = (OUT / f"run_dc3_{case}" / "trim.txt").read_text()
    sec = txt.split("Static aeroelastic trim")[0]
    d = {m.group(1): float(m.group(2)) for m in re.finditer(r"^\s*([\w-]+) =\s*([-+0-9.eE]+) ", sec, re.M)}
    q = {}
    for l in txt.split("Static aeroelastic trim")[1].splitlines():
        m = re.match(r"\s*(plunge|pitch|mode\s+\d+)\s*=\s*([-+0-9.eE]+)", l)
        if m: q[m.group(1)] = float(m.group(2))
    return d, q
def tip(case, q, nodes=("64090031", "64090001")):
    m = read_result(str(OUT / f"run_dc3_{case}" / "modes.txt"))
    ids = [int(x) for x in m["node_ids"]]; res = {}
    for nid in nodes:
        j = ids.index(int(nid)); u = np.zeros(6)
        for k, lab in enumerate(m["labels"]):
            if str(lab) in q:
                sc = m["shape_scale"][k] * q[str(lab)]
                u[:3] += sc * np.array(m["shapes"][k][j]); u[3:] += sc * np.array(m["rotations"][k][j])
        res[nid] = u
    return res
ref_trim = {"level": (1.614, 1.639, 0.241, 0.237, 0.641, 0.684, -0.994, -0.944),
            "pushdown": (-8.823, -8.845, -7.687, -7.691, -0.619, -0.628, 0.600, 0.599),
            "pullup": (9.517, 9.502, 6.209, 6.183, 1.636, 1.668, -2.179, -2.101)}
p("== trim angle, elevator, elastic tip (Carvalho 2024 Tables 5.1.1, 5.1.2, 5.1.4, 5.1.5); FLAAP tip values = tip node 64090031 minus root node 64090001")
p("case      quantity        FLAAP      LK_flex  %      SOL144_flex  %")
for c in ("level", "pushdown", "pullup"):
    d, q = trim_vals(c); t = tip(c, q); r = ref_trim[c]
    tp, rt = t["64090031"], t["64090001"]
    f = [d["alpha"], -d["ele-lft"], tp[2] - rt[2], np.degrees(tp[4] - rt[4])]   # eta = -elevator deflection
    for name, fv, lk, so in zip(("alpha deg", "eta=-ele deg", "tip uz m", "tip ry deg"), f, (r[0], r[2], r[4], r[6]), (r[1], r[3], r[5], r[7])):
        p("%-9s %-14s %9.4f %9.4f %6.1f %9.4f %6.1f" % (c, name, fv, lk, 100 * (fv / lk - 1), so, 100 * (fv / so - 1)))
refMx = {r["station_right"]: r for r in csv.DictReader(open(HERE / "ref_maneuver_Mx_span_digitised.csv"))}
refFz = {r["station_right"]: r for r in csv.DictReader(open(HERE / "ref_maneuver_Fz_span_digitised.csv"))}
mk = {"level": "Mx_level_nz1_Nm(blue line, +-)", "pushdown": "Mx_pushdown_nz-1_Nm", "pullup": "Mx_pullup_nz2.5_Nm"}
fk = {"level": "Fz_level_nz1_N(blue band centre)", "pushdown": "Fz_pushdown_nz-1_N", "pullup": "Fz_pullup_nz2.5_N"}
for c in ("level", "pushdown", "pullup"):
    m = mon(c)
    p(); p(f"== {c}: right-wing station Mx, Fz (LK figure 5.2.2 / 5.2.4, digitised) vs FLAAP monitors_trim total")
    p("stn     y_m   Mx_FLAAP    Mx_ref      %   Fz_FLAAP    Fz_ref      %")
    for n in refMx:
        a, b = refMx[n], refFz[n]
        mxr = float(a[mk[c]]) if a[mk[c]] else np.nan; fzr = float(b[fk[c]]) if b[fk[c]] else np.nan
        if abs(mxr) < 3.0e4: mxr = np.nan           # one pixel = 3e3 N m: markers merge with the zero line / labels, not readable
        if abs(fzr) < 2.0e3 or n in ("WR31",): fzr = np.nan
        mx, fz = m[(n, "Mx")], m[(n, "Fz")]
        p("%s %6.2f %10.0f %10.0f %6.1f %9.0f %9.0f %6.1f" % (n, float(a["y_m"]), mx, mxr, 100 * (mx / mxr - 1), fz, fzr, 100 * (fz / fzr - 1)))
p("       (nan: reference not readable - |Mx_ref| < 3e4 N m or |Fz_ref| < 2e3 N, markers merge with the zero line / labels)")
ref = {(r["station"], r["case"]): r for r in csv.DictReader(open(HERE / "ref_maneuver_root_kink_MxMy_digitised.csv"))}
p(); p("== Mx-My loops at root WL01 and kink WL09 (LK figures 5.2.5 / 5.2.6, digitised) vs FLAAP monitors (left wing; WL = mirror of WR)")
p("stn  case          Mx_FLAAP   Mx_ref     %    My_FLAAP   My_ref   diff[Nm]   diff/|My_root_level_ref|")
for c in RUNS:
    m = mon(c)
    for st in ("WL01", "WL09"):
        r = ref[(st, c)]; mx, my = m[(st, "Mx")], m[(st, "My")]; mxr, myr = float(r["Mx_Nm"]), float(r["My_Nm"])
        p("%s %-11s %9.0f %9.0f %6.1f %9.0f %9.0f %8.0f   %5.1f %%" % (st, c, mx, mxr, 100 * (mx / mxr - 1), my, myr, my - myr, 100 * (my - myr) / 49529))
(OUT / "comparison_dc3_maneuver.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
