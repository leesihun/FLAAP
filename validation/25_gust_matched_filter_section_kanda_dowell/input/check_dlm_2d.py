"""How close to 2-D is the FLAAP model of the section?  Compares the DLM generalized forces of the high-aspect-ratio wing
(saved GAF tables, key gaf_save) with the 2-D Theodorsen forces of the report's equations (exact Theodorsen function; the
flap terms T1..T13), per unit span.  Also prints the lift-curve slope of the zero-frequency plunge / pitch force.

Q of FLAAP (force / dynamic pressure on the modelled half, harmonic exp(i w t), modes: plunge [m], pitch [rad], flap [rad]) is
compared with s * Fa / q with s = half span, q = rho U^2 / 2 and Fa the aerodynamic force matrix of check_source_model.matrices
(force = Fa x (h, alpha, beta)).

usage: python -X utf8 check_dlm_2d.py <gaf file> [<gaf file> ...] > output/check_dlm_2d.txt
"""
import os
import sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.abspath(os.path.join(HERE, "..", "..", "..")))
import check_source_model as S                                    # noqa: E402
from flaap.aero.gaf_io import load_gaf                           # noqa: E402

S.set_t3_first_term_sign(-1)        # physical flap added inertia (the printed T3 has the wrong sign of its first term)

q = 0.5 * S.rho * S.U ** 2
c = 2 * S.b
D = np.diag([-1.0, 1.0, 1.0])            # report: plunge h positive down (Theodorsen); FLAAP plunge mode positive up


def main(paths):
    print("# DLM generalized forces against 2-D Theodorsen (exact C(k)), per unit span, relative error |Q_DLM - Q_2D| / |Q_2D|")
    print("# elements: hh = lift on plunge, ha = lift on pitch, ah = moment on plunge, aa = moment on pitch, bb = flap hinge moment on flap")
    for path in paths:
        tab, meta = load_gaf(path)[0]
        AR = int("".join(ch for ch in os.path.basename(path).split("_")[1] if ch.isdigit()))    # gaf_AR100_ny100.txt -> 100
        s = AR * c / 2
        print(f"\n## {os.path.basename(path)}   AR {AR}, half span {s:.2f} m, modes {tab.names}, nk {len(tab.k)}")
        print("  k       " + "  ".join(f"{e:>8s}" for e in ("hh", "ha", "ah", "aa", "bb", "hb", "ab")) + "     | Re Q_hh/s  Im Q_hh/s (2-D: Re Im)")
        for ik, k in enumerate(tab.k):
            if k <= 0:
                w = 1e-7
            else:
                w = k * S.U / S.b
            Fa, _ = S.matrices(60.0, 3, True, True)(w)
            ref = s * (D @ Fa @ D) / q                       # report: h and force positive down; FLAAP: up
            Q = tab.Q[ik]
            err = []
            for (i, j) in ((0, 0), (0, 1), (1, 0), (1, 1), (2, 2), (0, 2), (1, 2)):
                err.append(abs(Q[i, j] - ref[i, j]) / max(abs(ref[i, j]), 1e-12))
            print(f"  {k:6.3f}  " + "  ".join(f"{100 * e:7.2f}%" for e in err)
                  + f"     | {Q[0, 0].real / s:10.4f} {Q[0, 0].imag / s:10.4f}  ({ref[0, 0].real / s:10.4f} {ref[0, 0].imag / s:10.4f})")
        # lift-curve slope: Re Q_ha(k -> 0) / s = dL/dalpha per q per span = c * CL_alpha
        i0 = 0
        k0 = tab.k[i0]
        if k0 == 0:
            cla = tab.Q[i0][0, 1].real / s / c
            print(f"  lift-curve slope at k = 0: CL_alpha = Re Q_ha / (s c) = {cla:.4f}  (2-D: 2 pi = {2 * np.pi:.4f}; ratio {cla / (2 * np.pi):.4f})")


if __name__ == "__main__":
    main(sys.argv[1:])

