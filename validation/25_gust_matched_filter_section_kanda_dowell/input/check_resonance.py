"""Share of the worst-gust variance (sigma^2 = int |H|^2 Phi dw) that lies in the narrow resonance of the DLM model near 131 rad/s,
for the 3 DOF section (flap 60 rad/s), filter read as in README.  CONSISTENCY CHECK.

usage: python -X utf8 check_resonance.py <gaf file> [AR]  > output/resonance_check.txt
"""
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
import check_hybrid as C                                          # noqa: E402

path = sys.argv[1]
AR = int(sys.argv[2]) if len(sys.argv) > 2 else 100
C.tab = C.Table(path, AR * 2 * C.b / 2)
print("# share of sigma^2 near the narrow resonance (3 DOF, flap 60 rad/s, filter as README)")
for name, kw in (("FLAAP DLM table", dict(source="dlm")), ("2-D theory (exact functions, physical gust moment)", dict(source="2d"))):
    w, H, phi = C.sigma(parts=True, **kw)
    f = np.abs(H) ** 2 * phi
    tot = np.trapezoid(f, w)
    i = int(np.argmax(np.abs(H) * (w > 100)))
    print(f"{name}: sigma = {np.sqrt(tot):.6f} m; largest |H| above 100 rad/s at w = {w[i]:.3f} rad/s, |H| = {abs(H[i]):.4g} m per m/s")
    for lo, hi in ((w[i] - 1.0, w[i] + 1.0), (100.0, 200.0)):
        m = (w >= lo) & (w <= hi)
        part = np.trapezoid(f[m], w[m])
        print(f"   band {lo:.1f} - {hi:.1f} rad/s: {100 * part / tot:.1f} % of sigma^2")
