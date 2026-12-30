"""Where does the gap between FLAAP (DLM section) and the 2-D equations of the report come from?  CONSISTENCY CHECK.

The worst-gust plunge (peak = rms plunge, von Karman filter read as in README) is evaluated in Python from the same
equations of motion with the aerodynamic forces taken (a) all from the 2-D theory of the report with exact Theodorsen /
Sears functions and the physical sign of the gust pitching moment, (b) all from the FLAAP DLM table (saved GAF file, cubic
in k, last value above the table), (c) the DLM table for some parts only.  Reproduces the FLAAP value of (b) when the
pipeline is right.  Convention here is FLAAP's: plunge positive up, force up, pitch nose-up, flap trailing edge down.

usage: python -X utf8 check_hybrid.py <gaf file> [AR]
"""
import os
import sys
import numpy as np
from scipy.interpolate import CubicSpline

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "..")))
import check_source_model as S                                    # noqa: E402
from flaap.aero.gaf_io import load_gaf                           # noqa: E402

S.set_t3_first_term_sign(-1)        # physical flap added inertia (the printed T3 has the wrong sign of its first term)

b, U, rho = S.b, S.U, S.rho
q = 0.5 * rho * U ** 2
D = np.diag([-1.0, 1.0, 1.0])


def structure(wb=60.0, ndof=3):
    Mm = np.array([[S.m, S.Sa, S.Sb], [S.Sa, S.Ia, S.Ib + b * (S.a - S.e) * S.Sb], [S.Sb, S.Ib + b * (S.a - S.e) * S.Sb, S.Ib]])
    K = np.diag([S.m * S.wh ** 2, S.Ia * S.wa ** 2, S.Ib * wb ** 2])
    return D @ Mm @ D, K


def twod(w):
    """2-D forces per span in FLAAP convention: matrix (force per unit x) and gust vector (per unit gust velocity up)."""
    Fa, f = S.matrices(60.0, 3, True, True)(w)
    # report: f = gust force for w_G (down gust), L^G down-positive.  Physical, FLAAP convention, unit upward gust:
    # lift up L = -(L^G per unit w_G ... ) : the report's L^G (down) = +2 pi rho b U S w_G; up gust w_up = -w_G
    L_up = -f[0] * (-1.0)                                      # = 2 pi rho b U S  (force up per unit up-gust)
    fg = np.array([L_up, (0.5 + S.e) * b * L_up, -f[2]])        # pitch: lift at the quarter chord -> nose up; flap: -(report) for w_up = -w_G
    return D @ Fa @ D, fg


class Table:
    def __init__(self, path, s):
        tab, _ = load_gaf(path)[0]
        self.k = tab.k
        self.s = s
        self.Qs = CubicSpline(tab.k, tab.Q / s, axis=0)
        self.Gs = CubicSpline(tab.k, tab.Qg / s, axis=0)

    def get(self, w):
        k = min(w * b / U, self.k[-1])
        return q * self.Qs(k), q * self.Gs(k) / U


def sigma(source, wb=60.0, Leff=None, seff=None, swap=(), ndof=3, parts=False):
    """rms plunge in von Karman turbulence of scale Leff and intensity seff; source = 'dlm' or '2d'; swap: parts taken from DLM
    when source = '2d' (names: 'motion2' = the plunge-pitch block, 'flap' = flap row and column, 'gust' = gust column)."""
    Leff = S.L * b * b / U ** 2 if Leff is None else Leff
    seff = np.sqrt(U / (np.pi * b)) if seff is None else seff
    M, K = structure(wb)
    # log grid + a fine linear grid over 100 ... 200 rad/s (the flap-like resonance of the DLM model is 0.1 rad/s wide)
    w = np.unique(np.concatenate([[1e-7], np.logspace(-5, 3.5, 6000), np.linspace(100.0, 200.0, 50001)]))
    H = np.zeros(w.size, complex)
    for i, x in enumerate(w):
        Q2, g2 = twod(x)
        if source == "dlm" or swap:
            Qd, gd = tab.get(x)
        if source == "dlm":
            Fa, fg = Qd, gd
        else:
            Fa, fg = Q2.copy(), g2.copy()
            if "motion2" in swap:
                Fa[:2, :2] = Qd[:2, :2]
            if "flap" in swap:
                Fa[2, :] = Qd[2, :]
                Fa[:, 2] = Qd[:, 2]
            if "gust" in swap:
                fg = gd
        A = -x * x * M + K - Fa
        n = ndof
        H[i] = np.linalg.solve(A[:n, :n], fg[:n])[0]
    xx = 1.339 * w * Leff / U
    phi1 = seff ** 2 * (Leff / (np.pi * U)) * (1 + (8 / 3) * xx * xx) / (1 + xx * xx) ** (11 / 6)
    if parts:
        return w, H, phi1
    return float(np.sqrt(np.trapezoid(np.abs(H) ** 2 * phi1, w)))


if __name__ == "__main__":
    path = sys.argv[1]
    AR = int(sys.argv[2]) if len(sys.argv) > 2 else 100
    tab = Table(path, AR * 2 * b / 2)
    Q0, g0 = tab.get(1e-6)
    print("# gust column at k -> 0 (FLAAP / 2-D): lift %.4f / %.4f   pitch %.4f / %.4f   flap %.4f / %.4f"
          % (g0[0].real, twod(1e-6)[1][0].real, g0[1].real, twod(1e-6)[1][1].real, g0[2].real, twod(1e-6)[1][2].real))
    print("# rms plunge (peak of the worst gust) for the filter read literally (L b^2/U^2, sqrt(U/(pi b))), omega_beta = 60 rad/s")
    for nd in (3, 2):
      print(f"## {nd} DOF" + (" (flap locked, beta = 0)" if nd == 2 else " (h, alpha, beta)"))
      for name, kw in (("2-D theory (exact functions, physical gust moment)", dict(source="2d")),
                     ("FLAAP DLM table (all)", dict(source="dlm")),
                     ("2-D, DLM for the plunge-pitch block", dict(source="2d", swap=("motion2",))),
                     ("2-D, DLM for the flap row and column", dict(source="2d", swap=("flap",))),
                     ("2-D, DLM for the gust column", dict(source="2d", swap=("gust",))),
                     ("2-D, DLM for plunge-pitch block and gust column", dict(source="2d", swap=("motion2", "gust")))):
        if nd == 2 and "flap" in kw.get("swap", ()):
            continue
        print(f"  {name:55s} {sigma(ndof=nd, **kw):.6f} m")
    print("# printed gust conditions L = 762 m, sigma_g = 1 m/s:")
    for name, kw in (("2-D theory", dict(source="2d")), ("FLAAP DLM table", dict(source="dlm"))):
        print(f"  {name:55s} {sigma(Leff=762.0, seff=1.0, **kw):.6f} m")
