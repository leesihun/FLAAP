"""Wing-body and wing-body-tail lift below Mach 1 (source panels + DLM) against measurement: NACA Report 1307 (1957),
Table II, pp. 39-40, and Table III, pp. 45-46.

Shape as ratios, beta C_L,alpha on the exposed wing area, centre of pressure from the nose over the body length.  The nose is
taken as a slender ogive whose centre of pressure (7/15 of its length) is the one the table gives; the base is blunt.
"""
import math

import numpy as np
import pytest

from flaap.aero import zona6 as z6
from flaap.aero.wake_align import align
from flaap.geometry import Surface, build_mesh

# M, l / r, l_W / l, beta A, sweep of the leading edge, taper, r / s, l_N / l, measured beta C_L,alpha, measured l_C / l
TABLE = {"4a": (.60, 20.0, .547, 2.85, 3.6, .635, .139, .236, 4.01, .57),
         "4d": (.90, 20.0, .547, 1.56, 3.6, .635, .139, .236, 3.12, .60),
         "5a": (.50, 19.6, .380, 1.73, 26.5, 0.0, .243, .102, 3.36, .40),
         "5c": (.90, 19.6, .380, .87, 26.5, 0.0, .243, .102, 2.18, .40),
         "6a": (.50, 19.6, .355, .87, 45.0, 0.0, .327, .102, 2.49, .41),
         "6c": (.90, 19.6, .355, .44, 45.0, 0.0, .327, .102, 1.50, .41)}


@pytest.mark.parametrize("no", list(TABLE))
def test_lift_and_centre_of_pressure_against_measurement(no):
    M, length, lw, bA, sweep, taper, rs, ln, lift, cp = TABLE[no]
    h, beta, x0 = 1.0 / rs - 1.0, math.sqrt(1.0 - M * M), lw * length
    c = 4.0 * h / (bA / beta * (1.0 + taper))
    area = c * (1.0 + taper) * h
    tip = (x0 + h * math.tan(math.radians(sweep)), 1.0 + h, 0)
    mesh = build_mesh([Surface("w", (x0, 1.0, 0), c, tip, max(taper, 0.02) * c, nchord=6, nspan=8),
                       Surface("i", (x0, 0, 0), c, (x0, 1.0, 0), c, nchord=6, nspan=3)], "symmetric")
    nose = ln * length * 15.0 / 7.0
    x = np.unique(np.r_[np.linspace(0, nose, 17), np.linspace(nose, length, 30)])
    r = np.where(x < nose, 1.0 - (1.0 - x / nose) ** 2, 1.0)
    bp = z6.body_from_table("b", (0, 0, 0), "circle", np.c_[x, r], length, 28, 12, True)
    bp.symmetry = "symmetric"
    out = z6.wing_body_alpha(mesh, z6.open_base(bp), M, 0.0, interior=np.abs(mesh.force_point[:, 1]) < 1.0, wake=True)
    total = out["L_wing"] + out["L_body"]
    assert 2.0 * beta * total / area == pytest.approx(lift, rel=0.11)
    assert -(out["M_wing"] + out["M_body"]) / total / length == pytest.approx(cp, abs=0.03)


# M, l / r, wing and tail: (l / l_body, beta A, sweep of the leading edge, taper, r / s), l_N / l, tail body radius / r,
# measured beta C_L,alpha (exposed area of the larger surface), measured l_C / l
TAIL = {"103a": (.89, 32.6, (.226, 1.05, 60, 0, .467), (.597, 1.05, 60, 0, .226), .104, 1., 1.97, .583),
        "102a": (.20, 22.5, (.440, 3.43, 9.45, .546, .179), (.895, 3.43, 9.45, .548, .176), .229, .488, 5.20, .505),
        "102c": (.70, 22.5, (.440, 2.49, 9.45, .546, .179), (.895, 2.50, 9.45, .548, .176), .229, .488, 4.25, .493),
        "102e": (.90, 22.5, (.440, 1.52, 9.45, .546, .179), (.895, 1.53, 9.45, .548, .176), .229, .488, 3.11, .483)}


@pytest.mark.parametrize("no", list(TAIL))
def test_wing_body_tail_against_measurement(no):
    """The table does not say where the rear body of test 102 starts to narrow: taken at the wing trailing edge (half way
    to the tail instead changes the lift by less than 1 %)."""
    M, length, wing, tail, ln, rear, lift, cp = TAIL[no]
    beta, surfs, area, end = math.sqrt(1.0 - M * M), [], [], length
    for name, (at, bA, sweep, taper, rs), r in (("w", wing, 1.0), ("t", tail, rear)):
        h, x0 = r / rs - r, at * length
        c = 4.0 * h / (bA / beta * (1.0 + taper))
        area.append(c * (1.0 + taper) * h)
        end = max(end, x0 + c)
        surfs += [Surface(name, (x0, r, 0), c, (x0 + h * math.tan(math.radians(sweep)), r + h, 0), max(taper, 0.02) * c,
                          nchord=6, nspan=8),
                  Surface(name + "i", (x0, 0, 0), c, (x0, r, 0), c, nchord=6, nspan=3)]
    aft, front = surfs[0].root_le[0] + surfs[0].root_chord, surfs[2].root_le[0]
    align(surfs, "symmetric", log=lambda *_: None)
    mesh = build_mesh(surfs, "symmetric")
    nose = ln * length * 15.0 / 7.0
    x = np.unique(np.r_[np.linspace(0, nose, 17), np.linspace(nose, end, 44)])
    r = np.where(x < nose, 1.0 - (1.0 - x / nose) ** 2, 1.0)
    r = np.where(x > aft, np.maximum(1.0 - (1.0 - rear) * (x - aft) / (front - aft), rear), r)
    bp = z6.body_from_table("b", (0, 0, 0), "circle", np.c_[x, r], end, 40, 12, True)
    bp.symmetry = "symmetric"
    inner = np.isin(np.array([s.name for s in mesh.surfaces])[mesh.surface_id], ["wi", "ti"])
    out = z6.wing_body_alpha(mesh, z6.open_base(bp), M, 0.0, interior=inner, wake=True)
    total = out["L_wing"] + out["L_body"]
    assert 2.0 * beta * total / max(area) == pytest.approx(lift, rel=0.12)
    assert -(out["M_wing"] + out["M_body"]) / total / length == pytest.approx(cp, abs=0.025)
