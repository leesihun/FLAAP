"""Point-by-point and per-region comparison of FLAAP dCp with the BSCW Tab 863 taps (same reduction as compare_bscw.py).
usage: python compare_regions.py RUN [RUN ...]     (RUN as for compare_bscw.py)
Prints for every lower-surface tap 0.10 <= x/c <= 0.91: |dCp| reference, |dCp| FLAAP, phase reference / FLAAP,
|diff| / |ref| ; then relative RMS and phase RMS for all 11 taps, the front (0.10 <= x/c <= 0.40) and the rear
(0.50 <= x/c <= 0.91) taps.
"""
import sys
from pathlib import Path
import numpy as np
here = Path(__file__).resolve().parent
sys.path.insert(0, str(here))
import compare_bscw as cb


def dcp_at_taps(path):
    ref = cb.read_reference()
    (xu, pu), (xl, pl) = ref["upper"], ref["lower"]
    x, eta, up, lo = cb.load(path)
    j = min(max(np.searchsorted(eta, 0.6), 1), len(eta) - 1)
    fr = (0.6 - eta[j - 1]) / (eta[j] - eta[j - 1])
    xp = xl[(xl >= .1) & (xl <= .91)]
    r = np.interp(xp, xl, pl) - np.interp(xp, xu, pu)
    c = np.interp(xp, x, (1 - fr) * (lo - up)[j - 1] + fr * (lo - up)[j])
    return xp, c, r


def rms(c, r):
    ph = np.angle(c * r.conj(), deg=True)
    return 100 * np.linalg.norm(c - r) / np.linalg.norm(r), float(np.sqrt(np.mean(ph ** 2)))


def regions(c, r, xp):
    out = {}
    for name, m in (("all", np.ones_like(xp, bool)), ("front 0.10-0.40", xp <= 0.41), ("rear 0.50-0.91", xp >= 0.5)):
        out[name] = rms(c[m], r[m])
    return out


if __name__ == "__main__":
    for path in sys.argv[1:]:
        xp, c, r = dcp_at_taps(path)
        print(f"\n== {path}")
        print(" x/c    |ref|   |FLAAP|  ratio  phase ref  phase FLAAP  |diff|/|ref|")
        for a, ci, ri in zip(xp, c, r):
            print(f"{a:.3f}  {abs(ri):.4f}  {abs(ci):.4f}  {abs(ci) / abs(ri):.2f}   {np.angle(ri, deg=True):7.1f}   {np.angle(ci, deg=True):7.1f}"
                  f"      {100 * abs(ci - ri) / abs(ri):5.1f} %")
        for k, (a, b) in regions(c, r, xp).items():
            print(f"{k:16s} relative RMS {a:6.2f} %   phase RMS {b:5.2f} deg")
