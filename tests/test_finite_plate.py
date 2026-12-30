"""Finite plate spline (``spline fps``, Nastran METH FPS and SPLINE6): exactness, limits, use in a case.

Consistency checks: no reference numbers of another code are available for this spline."""
import types
from pathlib import Path

import numpy as np
import pytest

from flaap.launcher import parse_text, resolve
from flaap.launcher.builder import build_case
from flaap.structures.finite_plate import FinitePlate
from flaap.structures.spline import surface_spline

X, Y = [a.ravel() for a in np.meshgrid(np.linspace(0.1, 0.9, 4), np.linspace(0.1, 2.0, 6))]
GRIDS = np.column_stack([X + 0.4 * Y, Y])                                     # swept wing box
BX, BY = [a.ravel() for a in np.meshgrid(np.linspace(0.0, 1.0, 7), np.linspace(0.0, 2.2, 9))]
BOXES = np.column_stack([BX + 0.4 * BY, BY])


def _f(p):
    x, y = p.T
    return 0.05 * y**2 + 0.1 * (x - 0.4 * y) * y + 0.02 * np.sin(2 * y)


def test_rigid_motion_is_exact_and_grids_are_met():
    p = FinitePlate(GRIDS, BOXES)
    G, Gx = p.evaluate(BOXES)
    plane = lambda q: 0.3 - 0.7 * q[:, 0] + 0.2 * q[:, 1]                     # noqa: E731
    assert np.allclose(G @ plane(GRIDS), plane(BOXES), atol=1e-8)
    assert np.allclose(Gx @ plane(GRIDS), -0.7, atol=1e-8)
    assert np.allclose(p.evaluate(GRIDS)[0] @ _f(GRIDS), _f(GRIDS), atol=1e-7)


def test_streamwise_slope_is_the_derivative():
    p, e = FinitePlate(GRIDS, BOXES), 1e-5
    mid = BOXES * 0.98 + 0.01
    up, dn = (p.evaluate(mid + [s * e, 0.0])[0] @ _f(GRIDS) for s in (1, -1))
    assert np.allclose(p.evaluate(mid)[1] @ _f(GRIDS), (up - dn) / (2 * e), atol=1e-6)


def test_large_dz_is_the_least_squares_plane():
    w = _f(GRIDS)
    A = lambda q: np.column_stack([np.ones(len(q)), q])                       # noqa: E731
    ref = A(BOXES) @ np.linalg.lstsq(A(GRIDS), w, rcond=None)[0]
    assert np.allclose(FinitePlate(GRIDS, BOXES, dz=1e6).evaluate(BOXES)[0] @ w, ref, atol=1e-4)


def test_grid_rotations_give_the_twist_of_a_line_of_grids():
    """Grids on one line carry no twist in their displacements; with their slopes (FPS6) the plate follows it: exact
    slope on the line, and off the line the plate may only relax (its edges are free)."""
    line = np.column_stack([0.5 + 0.0 * np.linspace(0, 2, 6), np.linspace(0, 2, 6)])
    box, k = np.column_stack([BX, BY * 2.0 / 2.2]), np.arange(6)
    tw = lambda q: (q[:, 0] - 0.5) * 0.1 * q[:, 1]                            # noqa: E731
    p = FinitePlate(line, box, slopes=k)
    d = np.concatenate([tw(line), 0.1 * line[:, 1], 0.0 * line[:, 1]])
    assert np.allclose(p.evaluate(line)[1] @ d, 0.1 * line[:, 1], atol=1e-9)
    assert np.abs(p.evaluate(box)[0] @ d - tw(box)).max() < 0.25 * np.abs(tw(box)).max()


def test_more_information_less_error():
    """Error at the boxes, which reach beyond the outer grids: infinite plate > finite plate > with grid slopes."""
    from flaap.structures.spline import ips_evaluate, ips_factor
    e, w = 1e-5, _f(GRIDS)
    err = [np.abs(np.asarray(ips_evaluate(ips_factor(GRIDS), BOXES)[0]) @ w - _f(BOXES)).max(),
           np.abs(FinitePlate(GRIDS, BOXES).evaluate(BOXES)[0] @ w - _f(BOXES)).max()]
    dx, dy = ((_f(GRIDS + s) - _f(GRIDS - s)) / (2 * e) for s in (np.array([e, 0.0]), np.array([0.0, e])))
    err.append(np.abs(FinitePlate(GRIDS, BOXES, slopes=np.arange(len(w))).evaluate(BOXES)[0]
                      @ np.concatenate([w, dx, dy]) - _f(BOXES)).max())
    assert err[0] > err[1] > 2 * err[2]


@pytest.mark.parametrize("gam", [0.0, 0.5, np.pi / 2, np.pi])
def test_rotations_in_a_tilted_plane(gam):
    """Rigid rotation of the nodes, given by displacements and rotations, moves the boxes rigidly for any dihedral."""
    es, n = np.array([0.0, np.cos(gam), np.sin(gam)]), np.array([0.0, -np.sin(gam), np.cos(gam)])
    at = lambda q: np.column_stack([q[:, 0], q[:, 1:] @ es[None, 1:]])        # noqa: E731
    nodes, box = at(GRIDS), at(BOXES)
    for sign in (1.0, -1.0):
        N = np.tile(sign * n, (len(box), 1))
        m = types.SimpleNamespace(colloc=box, force_point=box, normal=N, n=len(box), gamma=np.full(len(box), gam))
        op = surface_spline(m, nodes, "fps", slopes=np.ones(len(nodes), bool))
        rot, t = np.array([0.02, -0.05, 0.03]), np.array([0.0, 0.1, 0.2])
        u = np.hstack([t + np.cross(rot, nodes), np.tile(rot, (len(nodes), 1))]).ravel()
        assert np.allclose(op.h_colloc @ u, np.einsum("ij,ij->i", t + np.cross(rot, box), N), atol=1e-8)
        assert np.allclose(op.hx_colloc @ u, sign * np.cross(rot, [1.0, 0, 0]) @ n, atol=1e-8)


def _cfg(spline):
    return (f"model flutter\nmode pk\nstructure plate\npreset agard445\nmach 0.0\ndensity 0.4\nvelocities 100, 300, 5\n"
            f"nmodes 4\nspline {spline}\nplots false\n")


def test_spline_key_fps():
    m = {}
    for kind in ("ips", "fps"):
        v, rep = resolve(parse_text(_cfg(kind)))
        assert not rep.has_errors(), [d.message for d in rep.diagnostics]
        c = build_case(v, Path("."), log=lambda *a: None)
        m[kind] = np.vstack([c.modes.h_c, c.modes.hx_c])
    d = np.abs(m["ips"] - m["fps"]).max() / np.abs(m["ips"]).max()
    assert 1e-6 < d < 0.1, d


def test_tsd_modes_do_not_depend_on_the_points_asked():
    """The TSD solver asks the modes at its own points, part by part: always the same plate."""
    from flaap.launcher.builder import tsd_mode_funcs
    v, _ = resolve(parse_text(_cfg("fps")))
    c = build_case(v, Path("."), log=lambda *a: None)
    f = tsd_mode_funcs(c)[0][1]
    x, y = c.mesh.colloc[:, 0], c.mesh.colloc[:, 1]
    h, hx = f(x, y)
    assert np.allclose(h, c.modes.h_c[:, 1], atol=1e-9) and np.allclose(hx, c.modes.hx_c[:, 1], atol=1e-8)
    a, b = f(x[:20], y[:20])
    assert np.allclose(a, h[:20], atol=1e-9) and np.allclose(b, hx[:20], atol=1e-8)
