"""Compare the FLAAP runs with the Delft-Pazy measurements and diagnose the lift gap (diagnosis only: nothing is tuned).

python validation/46_static_aeroelastic_wing_experiment/compare.py   (after the three FLAAP runs in output/)
Writes output/comparison.txt and output/diagnosis.txt.
"""
import sys, warnings
from pathlib import Path
import numpy as np
warnings.simplefilter("ignore")
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[1]))
from flaap.io.results_txt import read_result
from flaap.geometry import Surface, build_mesh
from flaap.structures.flexible import Cantilever
from flaap.aero.vlm import steady_aic

ref = here / "input" / "reference_data"
st = __import__("json").loads((here / "input" / "stiffness_from_fem.json").read_text())
c, L, EI, GJ, EA = st["c"], st["L"], st["EI"], st["GJ"], st["ea"]
Q = .5 * 1.225 * 18.3 ** 2
lines = ["# Delft-Pazy static response: FLAAP (VLM + elastica, no polar) against the measurements",
         "# reference: input/reference_data (4TU dataset 10.4121/17817476.v1, CC0); balance = first value of Balance_Case*_N.txt",
         ""]
def tip_mm(out):
    e = np.loadtxt(out / "elastica.csv", delimiter=",", skiprows=1)
    return 1000 * (e[-1, 2] + (c * EA - .05) * np.sin(e[-1, 4]))       # tip marker: reference point 0.05 m behind the LE
rows = []
for case, a, tag in ((1, 5, ""), (2, 10, ""), (1, 5, "_timmer_polar_sensitivity"), (1, 5, "_free_root"), (2, 10, "_free_root")):
    out = here / "output" / f"alpha{a}{'_timmer' if tag == '_timmer_polar_sensitivity' else tag}"
    r = read_result(out / "results.txt")
    lift = float(r["summary"]["elastica"]["lift_N"])
    bal = float(np.loadtxt(ref / f"Balance_Case{case}_N.txt"))
    obs = float(np.loadtxt(ref / f"Deflect_Case{case}_mm.txt")[-1])
    tip = tip_mm(out)
    s = np.loadtxt(out / "elastica_strips.csv", delimiter=",", skiprows=1)
    n = len(s)
    eta = (np.arange(n) + .5) / n
    ycl = np.loadtxt(ref / f"cl_span_Case{case}_mm.txt") / 1000 / L
    clm = np.loadtxt(ref / f"cl_Case{case}.txt")
    clc = s[:, 1 if tag == "_timmer_polar_sensitivity" else 0]
    d = clc - np.interp(eta, ycl, clm)
    rows.append((a, tag, lift, bal, tip, obs, d[eta <= .2].mean(), d[eta > .2].mean(), float(np.sqrt(np.mean(d ** 2)))))
lines.append("table comparison")
lines.append("  alpha_deg  model  lift_N  balance_N  lift_diff_pct  tip_mm  tip_measured_mm  tip_diff_pct  dcl_root20pct  dcl_rest  rms_dcl")
for a, tag, lift, bal, tip, obs, d1, d2, rms in rows:
    lines.append(f"  {a}  { {'': 'attached_VLM_image_plane', '_timmer_polar_sensitivity': 'timmer150k_polar', '_free_root': 'attached_VLM_free_root'}[tag] }  {lift:.4f}  {bal:.4f}  {100*(lift/bal-1):+.2f}  {tip:.2f}  {obs:.2f}  {100*(tip/obs-1):+.2f}  {d1:+.4f}  {d2:+.4f}  {rms:.4f}")
lines.append("end")
(here / "output" / "comparison.txt").write_text("\n".join(lines) + "\n")
print("\n".join(lines))

allines = []
for sym in ("symmetric", "none"):
    # ---- diagnosis: what angle would the inviscid VLM need to carry the MEASURED spanwise lift?
    n = 48
    m = build_mesh([Surface("w", (0, 0, 0), c, (0, L, 0), c, 6, n)], sym)
    dl = [f"# --- wing image in the root plane: {sym} ---", "# Diagnosis: angle that the attached VLM needs to carry the measured spanwise cl (diagnosis only, no fit enters FLAAP)",
          "# geo = geometric angle + FLAAP elastic twist; required = angle for which the VLM gives the measured cl (same wake / induced flow);",
          "# missing = geo - required; ratio = required / geo.  A zero-angle offset gives the same 'missing' at 5 and 10 deg,",
          "# a lift-slope loss gives a constant 'ratio'.", ""]
    for case, a in ((1, 5), (2, 10)):
        mod = Cantilever(m, 0, a, np.zeros(m.n), Q, 18.3, EI, GJ, EA)
        ans = mod.solve()
        ys = (np.arange(n) + .5) * L / n
        clm = np.interp(ys, np.loadtxt(ref / f"cl_span_Case{case}_mm.txt") / 1000, np.loadtxt(ref / f"cl_Case{case}.txt"))
        ix, area = mod.index, m.area
        cp = ans["cp"] * (clm / ans["cl_final"])[ix]
        need = -np.bincount(ix, weights=(steady_aic(m, 0) @ cp) * area) / np.bincount(ix, weights=area)
        geo = -np.bincount(ix, weights=(mod.wash - mod.alpha * m.normal[:, 2] - (mod.C @ ans["u"][n:])[ix]) * area) / np.bincount(ix, weights=area)
        need, geo = np.rad2deg(need), np.rad2deg(geo)
        dl.append(f"table diagnosis_{a}deg_{sym}")
        dl.append("  eta  cl_measured  cl_FLAAP  geo_deg  required_deg  missing_deg  ratio")
        for j in range(0, n, 3):
            dl.append(f"  {ys[j]/L:.3f}  {clm[j]:.4f}  {ans['cl_final'][j]:.4f}  {geo[j]:.3f}  {need[j]:.3f}  {geo[j]-need[j]:.3f}  {need[j]/geo[j]:.3f}")
        dl.append("end")
        sel = (ys / L > .25) & (ys / L < .8)
        dl.append(f"mean_{a}deg_{sym}  (0.25<eta<0.8)  missing {np.mean(geo[sel]-need[sel]):.3f} deg   ratio {np.mean(need[sel]/geo[sel]):.3f}")
        dl.append(f"lift_FLAAP_{a}deg_{sym} {ans['force'][:,1].sum():.4f} N   lift_integral_of_measured_cl {np.trapezoid(clm*Q*c, ys):.4f} N")
        dl.append("")
    allines.extend(dl)
(here / "output" / "diagnosis.txt").write_text("\n".join(allines) + "\n")
print("\n".join(allines))
