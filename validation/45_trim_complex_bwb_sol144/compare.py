"""Compare FLAAP trim / derivatives of the N2A BWB with the archived Simcenter Nastran SOL 144 output.

Run from the case folder after the six configs in input/ have been run:
    python -X utf8 compare.py
Writes output/comparison.txt.  Every reference number is parsed from input/reference_nx_sol144*.txt
(which were copied from the f06), nothing is typed in here.
"""
import re
import sys
from pathlib import Path

import numpy as np

here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[1]))
from flaap.io.results_txt import read_result  # noqa: E402

LBFIN_TO_NM = 0.1129848290276167          # 1 lbf in = 0.112984829 N m (exact: 4.4482216152605 * 0.0254)

ref_text = (here / "input" / "reference_nx_sol144.txt").read_text()


def ref(key, col=0):
    m = re.search(r"^%s\s+(.*?)(?:\s+%%.*)?$" % re.escape(key), ref_text, re.M)
    return float(m.group(1).split()[col])


nx = dict(alpha=ref("trim.alpha_deg"), tflap=ref("trim.tflap_deg"), hinge=ref("trim.hinge_moment_lbf_in") * LBFIN_TO_NM)
cl_struct = ref("monitor.structural.CL", 0)
cl_aero = ref("monitor.aerodynamic.CL", 0)
cl_bal_struct = ref("monitor.structural.CL", 2)
cl_bal_aero = ref("monitor.aerodynamic.CL", 2)
pres = {}
for m in re.finditer(r"^\s*(\d{6,7})\s+(\S+)\s+(\S+)\s*$", (here / "input" / "reference_nx_sol144_pressure.txt").read_text(), re.M):
    pres[int(m.group(1))] = float(m.group(2))
assert len(pres) == 225


def pct(a, b):
    return 100 * (a / b - 1)


lines = []
P = lines.append
P("% FLAAP vs Simcenter Nastran 2306 SOL 144 (archived f06), N2A BWB half model, Mach 0.789, q 1.5 psi, 2.5 g, PITCH 0")
P("% reference level: other code (not experiment).  diff % = 100 (FLAAP / NX - 1)")
P("")
P("TRIM (40 elastic modes + plunge + pitch)")
P("%-34s %12s %12s %10s %10s %10s %10s" % ("quantity", "NX", "mean", "energy", "parabolic", "(mean %)", "(energy %)"))
res = {}
for v in ("mean", "energy", "parabolic"):
    r = read_result(here / "output" / ("trim_" + v) / "results.txt")
    assert r["status"] == "ok", v
    s = r["summary"]
    res[v] = dict(alpha=s["alpha_deg"], tflap=s["tflap_deg"], hinge=s["hinge_moments_Nm"]["tflap"], cl=s["CL_trim"])
for q, label in (("alpha", "alpha [deg]"), ("tflap", "flap angle [deg]"), ("hinge", "flap hinge moment [N m]")):
    P("%-34s %12.5g %12.5g %10.5g %10.5g %+9.2f%% %+9.2f%%  (parabolic %+.2f%%)" % (
        label, nx[q], res["mean"][q], res["energy"][q], res["parabolic"][q],
        pct(res["mean"][q], nx[q]), pct(res["energy"][q], nx[q]), pct(res["parabolic"][q], nx[q])))
P("%-34s NX structural %.5g / aerodynamic %.5g (f06 balance column) ; FLAAP CL_trim energy %.5g (%+.2f%% / %+.2f%%)" % (
    "CL at trim", cl_bal_struct, cl_bal_aero, res["energy"]["cl"],
    pct(res["energy"]["cl"], cl_bal_struct), pct(res["energy"]["cl"], cl_bal_aero)))
P("")

P("PRESSURE COEFFICIENT dCp per box at the trim point (225 boxes, area weighted), FLAAP vs NX")
for v in ("mean", "energy", "parabolic"):
    a = read_result(here / "output" / ("trim_" + v) / "aero_mesh.txt")
    cp = np.array(read_result(here / "output" / ("trim_" + v) / "cp.txt")["re"]).ravel()
    ids = np.array(a["surface_id"], int)
    boxes = np.zeros(len(ids), int)
    for i, s in enumerate(a["surfaces"]):
        boxes[ids == i] = int(s[5:]) + np.arange(sum(ids == i))
    ref_cp = np.array([pres[b] for b in boxes])
    area = np.array(a["area"])
    flap = (boxes >= 110000) & (boxes <= 110102)
    out = []
    for name, mask in (("all", np.ones(len(boxes), bool)), ("flap", flap), ("rest", ~flap)):
        w = area[mask]
        l2 = np.sqrt(np.average((cp[mask] - ref_cp[mask]) ** 2, weights=w) / np.average(ref_cp[mask] ** 2, weights=w))
        out.append("%s (%d boxes) rel L2 %.1f%%" % (name, mask.sum(), 100 * l2))
    cl_f = -np.sum(cp * area * 1.0)  # not used for the table, only a sanity quantity below
    P("  %-10s %s" % (v, " ; ".join(out)))
P("")

P("DERIVATIVES per rad (direct static solve of the FE, 10 modes, rigid-body modes plunge+pitch; elastic unrestrained = NX 4th column)")
dfiles = {v: here / "output" / ("derivatives_" + v) / "derivatives.txt" for v in ("mean", "energy", "parabolic")}
dres = {}
for v, f in dfiles.items():
    if f.exists():
        dres[v] = {(x["variable"], x["coefficient"]): x for x in read_result(f)["derivatives"]}
nxmap = {("alpha", "CL"): "ANGLEA.CZ", ("alpha", "Cm"): "ANGLEA.CMY", ("pitch_rate", "CL"): "PITCH.CZ",
         ("pitch_rate", "Cm"): "PITCH.CMY", ("tflap", "CL"): "TFLAP.CZ", ("tflap", "Cm"): "TFLAP.CMY"}
P("%-16s %-9s %11s %11s %9s %11s %9s %11s %9s" % ("derivative", "column", "NX", "energy", "diff", "mean", "diff", "parabolic", "diff"))
for key, nm in nxmap.items():
    for col, ci, fk in (("rigid(unspl)", 0, "rigid"), ("rigid(splined)", 1, "rigid"), ("unrestrained", 3, "unrestrained")):
        if col == "rigid(splined)":
            continue
        rv = ref("deriv." + nm, ci)
        cells = []
        for v in ("energy", "mean", "parabolic"):
            if v in dres:
                x = dres[v][key][fk]
                cells.append("%11.5g %+8.2f%%" % (x, pct(x, rv)))
            else:
                cells.append("%11s %9s" % ("n/a", ""))
        P("%-16s %-9s %11.5g %s" % ("%s %s" % (key[0], key[1]), col, rv, " ".join(cells)))
P("")
P("rigid splined NX column (not reproduced: FLAAP has no splining loss): tflap CL %.5g, alpha CL %.5g  (NX splined / unsplined: %.3f, %.3f)" % (
    ref("deriv.TFLAP.CZ", 1), ref("deriv.ANGLEA.CZ", 1), ref("deriv.TFLAP.CZ", 1) / ref("deriv.TFLAP.CZ", 0), ref("deriv.ANGLEA.CZ", 1) / ref("deriv.ANGLEA.CZ", 0)))
P("")
P("Ratios that decide the trim flap angle")
for v in ("energy", "mean", "parabolic"):
    if v in dres:
        d = dres[v]
        P("  %-9s Cm_tflap/CL_tflap = %.3f ; Cm_alpha/CL_alpha = %.3f" % (
            v, d[("tflap", "Cm")]["unrestrained"] / d[("tflap", "CL")]["unrestrained"],
            d[("alpha", "Cm")]["unrestrained"] / d[("alpha", "CL")]["unrestrained"]))
P("  NX        Cm_tflap/CL_tflap = %.3f ; Cm_alpha/CL_alpha = %.3f" % (
    ref("deriv.TFLAP.CMY", 3) / ref("deriv.TFLAP.CZ", 3), ref("deriv.ANGLEA.CMY", 3) / ref("deriv.ANGLEA.CZ", 3)))

(here / "output" / "comparison.txt").write_text("\n".join(lines) + "\n", encoding="utf-8")
print("\n".join(lines))
