"""Decisive structure check: the dataset's FEM deck itself (FLAAP nastran_fe) under the MEASURED spanwise cl, linear,
against (a) the converted EI/GJ beam under the same load and (b) the measured tip deflection; plus the deck's first
frequencies against the published ones (Delft2022.pdf Table 2, with skin).   python -X utf8 deck_check.py -> output/deck_check.txt
Load: measured cl(y) * q * c at x = 25.75 mm (the chordwise position of the deck's own LOAD 3 nodes), lumped to the
same 14 nodes (tributary spans).  q = 0.5*1.225*18.3^2 (assumed density, as in the cases).  Nothing is fitted."""
import sys, json, numpy as np
from pathlib import Path
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here.parents[1]))
from flaap.io.nastran_fe import build_nastran_fe
ref = here / "input" / "reference_data"
fe = build_nastran_fe(str(ref / "FEM_model.dat"))
ids = list(fe.node_ids)
f3 = fe.load_vector(3).reshape(-1, 6)
rows = np.nonzero(np.abs(f3).sum(1))[0]
rows = rows[np.argsort(fe.nodes[rows, 1])]
ny = fe.nodes[rows, 1]
xl = float(np.mean(fe.nodes[rows, 0]))
rod = sorted({int(b[k]) for b in fe.deck.bars if int(b["pid"]) == 13 for k in ("ga", "gb")})
ridx = np.array([ids.index(i) for i in rod])
A = np.c_[np.ones(len(ridx)), 50 - fe.nodes[ridx, 0]]
def tip(u):
    u = u.reshape(-1, 6)
    return np.linalg.lstsq(A, u[ridx, 2], rcond=None)[0]            # (uz at x = 50 mm [mm], twist [rad])
st = json.loads((here / "input" / "stiffness_from_fem.json").read_text())
EI, GJ, ea, c, L = st["EI"], st["GJ"], st["ea"], st["c"], st["L"]
q = .5 * 1.225 * 18.3 ** 2
out = ["# FEM deck of the dataset (FLAAP nastran_fe, linear) under the measured cl vs converted beam vs measured tip",
       f"# load: measured cl * q * c at x = {xl:.2f} mm, q = {q:.2f} Pa, lumped to the {len(rows)} nodes of the deck's own LOAD 3", ""]
out.append("table tip_deflection")
out.append("  case  alpha_deg  load_N  deck_tip_mm  beam_tip_mm  measured_mm  deck_vs_measured_pct  beam_vs_measured_pct  beam_vs_deck_pct  deck_twist_deg")
for case, a in ((1, 5), (2, 10)):
    y = np.loadtxt(ref / f"cl_span_Case{case}_mm.txt"); cl = np.loadtxt(ref / f"cl_Case{case}.txt")
    ys = np.linspace(0, L * 1000, 5001); p = q * c * np.interp(ys, y, cl) / 1000          # N/mm
    edges = np.r_[0., (ny[1:] + ny[:-1]) / 2, L * 1000]
    F = np.array([np.trapezoid(p[(ys >= lo) & (ys <= hi)], ys[(ys >= lo) & (ys <= hi)]) for lo, hi in zip(edges[:-1], edges[1:])])
    f = np.zeros_like(f3); f[rows, 2] = F * 1000.                                          # mN (UNITSYS MN-MM)
    dz, th = tip(fe.static(f.ravel()))
    s = ys / 1000
    w = np.trapezoid(p * 1000 * s ** 2 * (3 * L - s) / (6 * EI), s)
    thb = np.trapezoid(p * 1000 * (ea * c - xl / 1000) * s / GJ, s)
    beam = 1000 * (w + (ea * c - .05) * thb)
    obs = float(np.loadtxt(ref / f"Deflect_Case{case}_mm.txt")[-1])
    out.append(f"  {case}  {a}  {F.sum():.4f}  {dz:.2f}  {beam:.2f}  {obs:.2f}  {100*(dz/obs-1):+.1f}  {100*(beam/obs-1):+.1f}  {100*(beam/dz-1):+.1f}  {np.degrees(th):.3f}")
out.append("end")
dz3, _ = tip(fe.static(fe.load_vector(3)))
out.append(f"deck LOAD 3 as written in the deck: sum {f3[:,2].sum()/1000:.4f} N, tip {dz3:.2f} mm (own distribution; the case-2 balance is 7.8282 N, LPT lift 7.49 N)")
m = fe.modes(5)
pub = dict(fem=[3.3, 21.9, 28.1, 63.1, 105.9], gvt=[3.2, 22.5, 29.5, 65.0, 119.7])
out += ["", "table frequencies  (published: Delft2022.pdf Table 2, 'With Oralight skin', p.7)", "  mode  deck_FLAAP_Hz  published_FEM_Hz  published_GVT_Hz  FLAAP_vs_pubFEM_pct  FLAAP_vs_GVT_pct"]
for i in range(5):
    fr = float(m.freq_hz[i])
    out.append(f"  {i+1}  {fr:.3f}  {pub['fem'][i]}  {pub['gvt'][i]}  {100*(fr/pub['fem'][i]-1):+.1f}  {100*(fr/pub['gvt'][i]-1):+.1f}")
out.append("end")
out.append(f"deck mass {fe.mass_summary()['mass']:.4f} (deck units MN-MM: kg); first bending: (f_deck/f_GVT)^2 = {(float(m.freq_hz[0])/3.2)**2:.3f} -> stiffness-to-mass ratio of the deck vs the measured wing")
(here / "output" / "deck_check.txt").write_text("\n".join(out) + "\n", encoding="utf-8")
print("\n".join(out))
