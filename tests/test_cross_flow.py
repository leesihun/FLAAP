"""Bodies whose section is not round: apparent mass of the section, slender-body force and supersonic load."""
import numpy as np
import pytest
from scipy.special import gamma

from flaap.aero.cross_flow import ellipse_tensor, section_tensor, section_tensors
from flaap.aero.slender_body import SlenderZona6Model
from flaap.aero.supersonic_body import SupersonicBodyModel, mach_radius
from flaap.aero.zona6 import body_from_points, body_from_sections, rigid_body_modes


def turn(P, ang):
    c, s = np.cos(ang), np.sin(ang)
    return P @ np.array([[c, s], [-s, c]])


def ellipse(a, b, ang=0.0, m=96):
    t = 2 * np.pi * np.arange(m) / m
    return turn(np.c_[a * np.cos(t), b * np.sin(t)], ang)


def test_circle_and_ellipse():
    assert section_tensor(ellipse(1, 1)) == pytest.approx(np.pi * np.eye(2), abs=0.003)
    assert section_tensor(ellipse(1, 0.4)) == pytest.approx(ellipse_tensor(1, 0.4)[0], abs=0.004)


def test_turned_ellipse_and_order_of_the_points():
    c, s = np.cos(0.5), np.sin(0.5)
    R = np.array([[c, -s], [s, c]])
    ref = R @ ellipse_tensor(1, 0.4)[0] @ R.T
    P = ellipse(1, 0.4, 0.5)
    assert section_tensor(P) == pytest.approx(ref, abs=0.004)
    assert section_tensor(P[::-1] + [3.0, -2.0]) == pytest.approx(ref, abs=0.004)


@pytest.mark.parametrize("m", [4, 6, 8, 12])
def test_regular_polygon(m):
    """Exact: 2 pi c^2 - S with the outer mapping radius c of the polygon (Polya and Szego) and its area S."""
    t = 2 * np.pi * np.arange(m) / m
    side = 2 * np.sin(np.pi / m)
    c = side * gamma(1 / m) / (np.sqrt(np.pi) * 2 ** (1 + 2 / m) * gamma(0.5 + 1 / m))
    exact = 2 * np.pi * c ** 2 - 0.5 * m * np.sin(2 * np.pi / m)
    assert section_tensor(np.c_[np.cos(t), np.sin(t)]) == pytest.approx(exact * np.eye(2), abs=0.004 * exact)


def test_flat_section_and_its_limit():
    flat = section_tensor(turn(np.array([[-1.0, 0.0], [1.0, 0.0]]), 0.3))
    n = turn(np.array([[0.0, 1.0]]), 0.3)[0]
    assert flat == pytest.approx(np.pi * np.outer(n, n), abs=1e-12)
    thin, thick = section_tensor(ellipse(1, 0.019, 0.3)), section_tensor(ellipse(1, 0.021, 0.3))
    assert thin == pytest.approx(thick, abs=0.003)
    assert np.all(section_tensor(np.zeros((8, 2))) == 0.0)


def test_half_section_is_the_whole_one():
    P = np.array([[0, -1.0], [1, -1], [0.6, 0.4], [0, 1]])
    whole = np.array([[0, -1.0], [1, -1], [0.6, 0.4], [0, 1], [-0.6, 0.4], [-1, -1]])
    assert section_tensor(P, half=True) == pytest.approx(section_tensor(whole), abs=0.01)


X = np.linspace(0, 10, 31)
SIZE = np.where(X < 4, np.sqrt(np.clip(1 - (1 - X / 4) ** 2, 0, 1)), 1.0)


def body(a, b, ang=0.0, m=48, half=False):
    if half:
        t = np.linspace(-np.pi / 2, np.pi / 2, m // 2 + 1)
        P = np.c_[a * np.cos(t), b * np.sin(t)]
        P[[0, -1], 0] = 0.0
    else:
        P = ellipse(a, b, ang, m)
    return body_from_points("f", np.repeat(X[:, None], len(P), 1), SIZE[:, None] * P[:, 0], SIZE[:, None] * P[:, 1], half)


def gaf(bp, mach, k, kinds=("plunge", "pitch", "sway", "yaw")):
    bm = rigid_body_modes(bp, 5.0, kinds)
    model = SlenderZona6Model if mach < 1 else SupersonicBodyModel
    Q, G = model(None, None, bp, bm, mach, 1.0).solve(k)[:2]
    return np.column_stack([Q, G])


@pytest.mark.parametrize("mach", [0.0, 1.0, 1.8])
def test_points_of_an_ellipse_give_the_elliptic_body(mach):
    z = np.zeros_like(X)
    ref = gaf(body_from_sections("f", X, z, z, 0.5 * SIZE, 0.25 * SIZE, 24), mach, 0.2)
    got = gaf(body(0.5, 0.25), mach, 0.2)
    assert got == pytest.approx(ref, abs=0.01 * np.abs(ref).max())


@pytest.mark.parametrize("mach", [0.0, 1.0, 1.3, 2.5])
@pytest.mark.parametrize("k", [0.0, 0.2])
def test_turned_body_is_the_turned_load(mach, k):
    """Plunge / sway and pitch / yaw of an ellipse turned about its axis: the load tensor turns with it."""
    ang = 0.5
    c, s = np.cos(ang), np.sin(ang)
    Q0, Q = gaf(body(0.5, 0.25), mach, k)[:, :4], gaf(body(0.5, 0.25, ang), mach, k)[:, :4]
    # columns / rows as (y, z) pairs: sway, plunge and yaw, -pitch
    T = np.zeros((4, 4))
    T[2, 0] = T[0, 1] = T[3, 2] = 1.0
    T[1, 3] = -1.0
    R = np.kron(np.eye(2), np.array([[c, -s], [s, c]]))
    ref = R @ T.T @ Q0 @ T @ R.T
    assert T.T @ Q @ T == pytest.approx(ref, abs=0.02 * np.abs(ref).max())
    assert abs(Q[2, 1]) > 0.2 * abs(Q[0, 1])                       # an incidence gives a side force


@pytest.mark.parametrize("mach", [0.0, 1.5])
def test_half_body_is_half_the_body(mach):
    a = gaf(body(0.5, 0.25), mach, 0.2, ("plunge", "pitch"))
    b = gaf(body(0.5, 0.25, half=True), mach, 0.2, ("plunge", "pitch"))
    assert 2 * b == pytest.approx(a, abs=0.005 * np.abs(a).max())


def test_square_body_has_the_apparent_mass_of_the_square():
    P = 0.5 * np.array([[-1.0, -1], [1, -1], [1, 1], [-1, 1]])
    bp = body_from_points("f", np.repeat(X[:, None], 4, 1), SIZE[:, None] * P[:, 0], SIZE[:, None] * P[:, 1])
    Q = gaf(bp, 0.0, 0.0)
    assert section_tensors(bp.sections[0])[-1][1, 1] == pytest.approx(1.513 * np.pi * 0.25, rel=0.005)
    assert Q[0, 1].real == pytest.approx(2 * 1.513 * np.pi * 0.25, rel=0.02)


def test_twisted_body_next_to_a_round_one_keeps_the_slender_load():
    """Steady flow at M = 1: the axis solution has no Mach number effect, so it must give the slender-body force also
    for a section that turns along the body."""
    P = np.array([ellipse(0.5, 0.25, a) for a in np.linspace(0.2, 1.0, X.size)]) * SIZE[:, None, None]
    from flaap.aero.zona6 import merge_bodies
    a = body_from_points("t", np.repeat(X[:, None], P.shape[1], 1), P[..., 0], P[..., 1])
    b = body_from_points("r", np.repeat(X[:, None], P.shape[1], 1), P[..., 0] * 0 + SIZE[:, None] * ellipse(.4, .4)[:, 0]
                         + 30.0, SIZE[:, None] * ellipse(.4, .4)[:, 1], body_id=0)
    bp = merge_bodies([a, b])
    bm = rigid_body_modes(bp, 5.0, ("plunge", "pitch", "sway", "yaw"))
    Q = [SupersonicBodyModel(None, None, bp, bm, 1.0, 1.0, theory=t).solve(0.0)[0] for t in ("linear", "slender")]
    assert Q[0] == pytest.approx(Q[1], abs=0.01 * np.abs(Q[1]).max())


# Lift slope of elliptic cones, length / base diameter of the round cone of the same base 3.67: ordinates
# beta/4 dCL/dalpha Ab/Ap of figure 14 (p. 43) of L. H. Jorgensen, "Elliptic cones alone and with wings at supersonic
# speeds", NACA TN 4045, 1957 (NTRS 19930084799), read off the scan to about 0.005; Mach 1.97 and 2.94, major axis across.
JORGENSEN = {1.0: (0.314, 0.509), 1.5: (0.391, 0.595), 3.0: (0.543, 0.771), 6.0: (0.677, 0.931)}


@pytest.mark.parametrize("ratio", list(JORGENSEN))
def test_measured_lift_slope_of_elliptic_cones(ratio):
    """Linear theory is low at the higher Mach number, the round cone included; the axis ratio must not add much to it."""
    L, r = 3.67, 0.5
    a, b = r * ratio ** 0.5, r / ratio ** 0.5
    x = np.linspace(0, L, 31)
    bp = body_from_sections("c", x, 0 * x, 0 * x, a * x / L, b * x / L, 24)
    bm = rigid_body_modes(bp, 0.5 * L, ("plunge",))
    for mach, y, low in zip((1.97, 2.94), JORGENSEN[ratio], (-0.12, -0.15)):
        G = SupersonicBodyModel(None, None, bp, bm, mach, 1.0).solve(0.0)[1]
        slope = abs(np.ravel(G)[0]) / (np.pi * a * b)
        measured = y / (np.sqrt(mach ** 2 - 1) / 4 * np.pi * b / L)
        assert low < slope / measured - 1 < 0.02
        assert slope < 2 * ratio                                    # below slender-body theory, which is 14 .. 56 % high


def test_mach_radius():
    one = np.ones(3)
    assert mach_radius(one, one) == 1.0 and mach_radius(one, 4 * one) == 1.0      # round; along the major axis
    assert mach_radius(one, 0 * one) == pytest.approx(0.675)                      # flat triangular wing
    assert mach_radius(0 * one, one) == 1.0


def test_section_file_of_a_config():
    """The value of body_sectionsN may be the name of a file alone; the example that uses one passes the preflight."""
    from pathlib import Path
    from flaap.launcher import parse_config
    from flaap.launcher.specs import resolve
    p = Path(__file__).parents[1] / "configs/flutter/ex45/config_wing_oval_tank_mach15.txt"
    v, rep = resolve(parse_config(str(p)))
    assert not [d for d in rep.diagnostics if str(d.severity).lower().endswith("error")], rep.diagnostics
