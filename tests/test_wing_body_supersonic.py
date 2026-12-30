"""Wing-body lift above Mach 1 (``SupersonicBodyModel``): measurement and an independent solution of linear theory.

Measurement: W. C. Pitts, J. N. Nielsen, G. E. Kaattari, "Lift and center of pressure of wing-body-tail combinations at
subsonic, transonic, and supersonic speeds", NACA Report 1307 (1957), Table II, pp. 39-42: shape as ratios, beta C_L,alpha
on the exposed wing area, centre of pressure from the nose over the body length.  The nose is taken as a slender ogive
whose centre of pressure (7/15 of its length) is the one the table gives.  Rows 19 and 20 of the table have l_R, l_W and
beta A interchanged: only the other way round do the span and the chord l_R agree.

Independent solution: the wing on an infinite cylinder, wave equation in x / beta marched with finite differences.
"""
import math

import numpy as np
import pytest

from flaap.aero import zona6 as z6
from flaap.aero.gaf import rigid_aero_modes
from flaap.aero.supersonic_body import SupersonicBodyModel
from flaap.aero.supersonic_panel import panel_mesh
from flaap.geometry import Surface, build_mesh

# M, l / r, l_W / l, beta A, sweep of the leading edge, taper, r / s, l_N / l, measured beta C_L,alpha, measured l_C / l
TABLE = {"2b": (2.00, 14.7, .450, 6.93, 45.0, 0.0, .201, .190, 7.09, .60),
         "3b": (1.40, 31.8, .912, 3.92, 45.0, 0.0, .254, .207, 6.21, .87),
         "18": (1.93, 25.0, .440, 5.24, 0.0, 1.0, .273, .192, 6.69, .42),
         "23a": (1.93, 25.1, .438, 3.17, 0.0, 1.0, .382, .191, 7.93, .37),
         "27a": (1.50, 22.9, .632, 3.30, 14.0, .461, .250, .090, 6.10, .62),
         "28b": (2.00, 22.9, .645, 4.61, 20.5, .5, .314, .090, 8.20, .58),
         "29b": (1.93, 21.8, .870, 2.03, 60.0, .305, .465, .165, 7.78, .64),
         "32": (1.93, 22.9, .633, 1.03, 70.0, .400, .356, .114, 3.90, .73),
         "35a": (1.50, 14.7, .450, 1.50, 71.6, 0.0, .428, .190, 5.86, .53)}


def _shape(row):
    M, length, lw, bA, sweep, taper, rs, _ = row[:8]
    h, beta = 1.0 / rs - 1.0, math.sqrt(M * M - 1.0)
    c = 4.0 * h / (bA / beta * (1.0 + taper))
    return M, beta, length, lw * length, h, c, taper, math.tan(math.radians(sweep)), c * (1.0 + taper) * h


def _model(row, n=10):
    M, beta, length, x0, h, c, taper, tan, area = _shape(row)
    end = max(length, x0 + c)
    wing = Surface("w", (x0, 1.0, 0), c, (x0 + h * tan, 1.0 + h, 0), max(taper, 1e-3) * c, nchord=n, nspan=n)
    m = panel_mesh(build_mesh([wing], "symmetric"), "auto", mach=M)
    nose = row[7] * length * 15.0 / 7.0
    x = np.unique(np.r_[np.linspace(0, nose, 17), np.linspace(nose, end, 40)])
    r = np.where(x < nose, 1.0 - (1.0 - x / nose) ** 2, 1.0)
    bp = z6.body_from_table("b", (0, 0, 0), "circle", np.c_[x, r], end, 0, 8, True)
    bp.symmetry, kinds = "symmetric", ("plunge", "pitch")
    zm = SupersonicBodyModel(m, rigid_aero_modes(m, 0.0, kinds), bp, z6.rigid_body_modes(bp, 0.0, kinds), M, 1.0, n_circ=16)
    return zm, m, beta, length, area


def _wave(row, n=20):
    """Lift slope times beta on the exposed area: (wing, body) of a wing on an infinite cylinder of radius 1."""
    M, beta, length, x0, h, c, taper, tan, area = _shape(row)
    N = int(round(h * n))
    dr, nr = h / N, N + 4 * n
    J = int(round(math.pi / 2 * n))
    da, r, rf = math.pi / 2 / J, 1.0 + (np.arange(nr) + 0.5) * h / N, 1.0 + np.arange(nr + 1) * h / N
    T = (length - x0) / beta
    K = int(math.ceil(T / (0.9 / math.sqrt(1 / dr ** 2 + 1 / da ** 2))))
    dt, wash = T / K, 1.0 + 1.0 / r ** 2                       # incidence of the wing in the cross flow of the cylinder
    le = (r - 1.0) * tan / beta
    te = le + c * (1.0 - (1.0 - taper) * (r - 1.0) / h) / beta
    p, q = np.zeros((nr, J)), np.zeros((nr, J))
    edge, wing, left = np.zeros(nr), np.arange(nr) < N, np.zeros(nr, bool)
    for k in range(K):
        fr, fa = np.zeros((nr + 1, J)), np.zeros((nr, J + 1))
        fr[1:-1] = rf[1:-1, None] * (p[1:] - p[:-1]) / dr
        fa[:, 1:-1] = (p[:, 1:] - p[:, :-1]) / da
        behind = wing & (k * dt >= te)
        new = behind & ~left
        edge[new], left = (p[:, 0] + 0.5 * da * r * wash)[new], left | new
        fa[:, 0] = np.where(wing & (k * dt >= le) & ~behind, -r * wash, (p[:, 0] - edge * behind) * 2.0 / da)
        p, q = 2 * p - q + dt * dt * ((fr[1:] - fr[:-1]) / (dr * r[:, None])
                                      + (fa[:, 1:] - fa[:, :-1]) / (da * r[:, None] ** 2)), p
    assert left[:N].all()
    a = (np.arange(J) + 0.5) * da
    return beta * 8 * edge[:N].sum() * dr / area, beta * 8 * (p[0] * np.sin(a)).sum() * da / area


@pytest.mark.parametrize("no", ["2b", "18", "23a", "28b"])
def test_lift_of_wing_and_body_against_the_wave_equation(no):
    zm, m, beta, _, area = _model(TABLE[no], 12)
    dcp, _, _ = zm._solve(0.0, False)
    tube, p = zm.tubes[0], zm.tube_cp[0][:, 1].real
    wing = abs(2 * (dcp[:, 1].real * m.area).sum()) * beta / area
    body = abs(2 * (p * tube.area * tube.normal[:, 2]).sum()) * beta / area
    w, b = _wave(TABLE[no])
    assert wing == pytest.approx(w, rel=0.05)
    assert body == pytest.approx(b, rel=0.07)


def test_lift_and_centre_of_pressure_against_measurement():
    lift, cp = [], []
    for row in TABLE.values():
        zm, _, beta, length, area = _model(row)
        Q = np.asarray(zm.solve(0.0)[0]).real
        lift.append(beta * 2 * Q[0, 1] / area / row[8] - 1.0)
        cp.append(abs(Q[1, 1] / Q[0, 1]) / length - row[9])
    lift, cp = np.array(lift), np.array(cp)
    assert -0.10 < lift.min() and lift.max() < 0.16 and abs(lift.mean()) < 0.10
    assert np.abs(cp).max() < 0.05 and abs(cp.mean()) < 0.03
