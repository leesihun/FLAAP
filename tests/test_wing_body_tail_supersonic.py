"""Wing-body-tail lift above Mach 1 (``SupersonicBodyModel``, ``wake_align``) against measurement.

W. C. Pitts, J. N. Nielsen, G. E. Kaattari, "Lift and center of pressure of wing-body-tail combinations at subsonic,
transonic, and supersonic speeds", NACA Report 1307 (1957), Table III, pp. 45-46: shape as ratios, beta C_L,alpha on the
exposed area of the larger lifting surface, centre of pressure from the nose over the body length.  Nose: slender ogive.

Not matched: tests 121 to 124 (rectangular wing and tail of the same span): 14 to 21 % low.  There the report itself
needs rolled-up tip vortices; in the flat wake of linear theory the tail carries almost nothing.
"""
import math

import numpy as np
import pytest

from flaap.aero import zona6 as z6
from flaap.aero.gaf import rigid_aero_modes
from flaap.aero.supersonic_body import SupersonicBodyModel
from flaap.aero.supersonic_panel import panel_mesh
from flaap.aero.wake_align import align
from flaap.geometry import Surface, build_mesh

# M, l / r, wing and tail: (l_W / l, beta A, sweep of the leading edge, taper, r / s), l_N / l, measured, measured l_C / l
TABLE = {
    "101": (1.99, 18.6, (.357, 6.88, 45, 0, .200), (.872, 6.88, 45, 0, .310), .154, 7.74, .550),
    "103b": (1.25, 32.6, (.226, 1.73, 60, 0, .467), (.597, 1.73, 60, 0, .226), .104, 3.38, .603),
    "104": (1.90, 31.8, (.389, 1.87, 0, 1, .216), (.809, .78, 0, 1, .405), .182, 5.00, .485),
    "106": (1.93, 22.8, (.507, 1.69, 60, .323, .465), (.947, 5.51, 0, 1, .333), .118, 11.15, .599),
    "107": (1.93, 22.8, (.507, 1.69, 60, .323, .465), (.893, 3.16, 45, .352, .388), .118, 10.72, .555),
    "109": (1.93, 22.8, (.404, 3.81, 60, 0, .579), (.636, 1.03, 70, .4, .356), .118, 3.77, .683),
    "110": (1.93, 22.8, (.376, 3.81, 60, 0, .479), (.636, 1.03, 70, .4, .356), .118, 3.82, .663),
    "117": (1.62, 25.7, (.355, 3.31, 57, 0, .35), (.880, 3.31, 0, 0, .35), .162, 10.02, .515),
}


def _solve(no, n, matched=True):
    """beta C_L,alpha and centre of pressure / body length with n x n boxes per surface."""
    M, L, wing, tail, l_n, _, _ = TABLE[no]
    beta, surfs, area, end = math.sqrt(M * M - 1), [], [], L
    for name, (at, b_ar, sweep, taper, r_s) in (("wing", wing), ("tail", tail)):
        h = 1 / r_s - 1
        c = 4 * h / (b_ar / beta * (1 + taper))
        x0 = at * L
        area.append(c * (1 + taper) * h)
        end = max(end, x0 + c)
        surfs.append(Surface(name, (x0, 1., 0), c, (x0 + h * math.tan(math.radians(sweep)), 1. + h, 0),
                             max(taper, 1e-3) * c, nchord=n, nspan=n))
    if matched:
        align(surfs, "symmetric", log=lambda *_: None)
    mesh = panel_mesh(build_mesh(surfs, "symmetric"), "auto", mach=M)
    nose = l_n * L * 15 / 7
    x = np.unique(np.r_[np.linspace(0, nose, 17), np.linspace(nose, end, 60)])
    r = np.where(x < nose, 1 - (1 - x / nose) ** 2, 1.)
    body = z6.body_from_table("b", (0, 0, 0), "circle", np.c_[x, r], end, 0, 8, True)
    body.symmetry = "symmetric"
    kinds = ("plunge", "pitch")
    model = SupersonicBodyModel(mesh, rigid_aero_modes(mesh, 0., kinds), body, z6.rigid_body_modes(body, 0., kinds),
                                M, 1., n_circ=16)
    Q = np.asarray(model.solve(0.)[0]).real
    return beta * 2 * Q[0, 1] / max(area), abs(Q[1, 1] / Q[0, 1]) / L


@pytest.mark.parametrize("no", TABLE)
def test_measured_lift_and_centre_of_pressure(no):
    lift, cp = _solve(no, 10)
    assert lift == pytest.approx(TABLE[no][5], rel=.16)
    assert cp == pytest.approx(TABLE[no][6], abs=.04)


def test_result_does_not_depend_on_the_box_count():
    """Equal divisions gave between -51 and +165 % on these models."""
    got = [_solve("109", n)[0] for n in (7, 8, 10, 13)]
    assert max(got) / min(got) < 1.04
    raw = [_solve("109", n, False)[0] for n in (7, 10, 13)]
    assert max(raw) / min(raw) > 1.1
