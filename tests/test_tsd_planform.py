"""Cranked half wing (joined trapezoids) in the TSD solvers."""
from pathlib import Path

import numpy as np
import pytest

from flaap.aero.gaf import AeroModel, AeroModes, gust_origin
from flaap.aero.tsd import TSDSolver, tsd_gaf_table
from flaap.aero.tsd_planform import JoinedWing, join_surfaces, span_breaks, span_nodes
from flaap.aero.tsd_transfer import coordinates, project
from flaap.geometry import Surface, build_mesh
from flaap.launcher.main import preflight

EX9 = Path(__file__).parents[1] / "configs" / "tsd" / "ex9" / "config_cranked_wing.txt"
MODES = [lambda x, y: (np.ones_like(x * y), 0 * x * y),
         lambda x, y: (x + 0 * y, np.ones_like(x * y)),
         lambda x, y: (y * y + 0 * x, 0 * x * y)]


def trapezoid():
    return Surface("w", (0, 0, 0), 1.0, (1.0, 2.0, 0), 0.5)


def split(yk):
    """The same wing as two panels with the joint at ``yk``."""
    c = 1.0 - 0.25 * yk
    return [Surface("a", (0, 0, 0), 1.0, (yk / 2, yk, 0), c), Surface("b", (yk / 2, yk, 0), c, (1.0, 2.0, 0), 0.5)]


def cranked(nc=10, ni=6, no=10):
    return [Surface("i", (0, 0, 0), 1.6, (1.0, 0.8, 0), 0.8, nchord=nc, nspan=ni),
            Surface("o", (1.0, 0.8, 0), 0.8, (1.6, 2.2, 0), 0.4, nchord=nc, nspan=no)]


def table(surface, **kw):
    g = dict(nchord=16, nspan=10, nz=16, thickness=lambda x: 0.16 * x * (1 - x))
    return tsd_gaf_table(surface, 0.9, [0.0, 0.3], 0.5, MODES, **{**g, **kw}).Q


def test_split_wing_equals_the_unsplit_wing():
    whole = table(trapezoid())
    dy = 2.0 / 9.5
    on_node = table(join_surfaces(split(4 * dy)[::-1]))             # any order of the panels
    assert np.abs(on_node - whole).max() < 1e-10 * np.abs(whole).max()
    off_node = table(join_surfaces(split(0.7)))
    assert np.abs(off_node - whole).max() < 0.01 * np.abs(whole).max()


def test_flat_cranked_wing_agrees_with_dlm():
    panels, ks = cranked(), [0.05, 0.4]
    mesh = build_mesh(panels, "symmetric")

    def h(p):
        return np.column_stack([np.ones(mesh.n), p[:, 0], p[:, 1] ** 2])
    hx = np.column_stack([np.zeros(mesh.n), np.ones(mesh.n), np.zeros(mesh.n)])
    modes = AeroModes(h(mesh.colloc), hx, h(mesh.force_point), ["heave", "pitch", "bend"])
    dlm = AeroModel(mesh, modes, 0.5, 0.5).table(np.array(ks)).Q
    wing = join_surfaces(panels)
    solver = TSDSolver(wing, 0.5, None, nchord=20, nspan=14, nz=20)
    assert solver.wing_area.sum() == pytest.approx(mesh.total_area, rel=2e-3)
    tab = tsd_gaf_table(wing, 0.5, ks, 0.5, MODES, solver=solver)
    for q, ref in zip(tab.Q, dlm):
        assert np.linalg.norm(q - ref) < 0.04 * np.linalg.norm(ref)


def test_nodes_sit_on_the_kinks():
    y, kinks = span_nodes([0.0, 0.8, 1.0, 2.2], 12)
    assert np.allclose(y[kinks], [0.8, 1.0]) and np.all(np.diff(y) > 0)
    assert 2.2 - y[-1] == pytest.approx(0.5 * (y[-1] - y[-2]))
    y, kinks = span_nodes([0.0, 2.2], 12)
    assert not kinks and np.allclose(np.diff(y), 2.2 / 11.5)
    with pytest.raises(ValueError, match="at least 4"):
        span_nodes([0.0, 0.8, 1.0, 2.2], 3)


def test_join_checks_the_edges():
    a, b = cranked()
    assert join_surfaces([a]) is a
    wing = join_surfaces([b, a])
    assert isinstance(wing, JoinedWing) and wing.name == "i+o"
    assert np.allclose(span_breaks(wing), [[0, 0, 1.6], [0.8, 1.0, 0.8], [2.2, 1.6, 0.4]])
    gap = Surface("o", (1.0, 0.9, 0), 0.8, (1.6, 2.2, 0), 0.4)
    tail = Surface("tail", (4.0, 0.0, 0), 0.6, (4.2, 0.7, 0), 0.4)
    winglet = Surface("tip", (1.6, 2.2, 0), 0.4, (1.8, 2.2, 0.4), 0.3)
    for extra, word in ((gap, "does not meet"), (tail, "tail"), (winglet, "horizontal")):
        with pytest.raises(ValueError, match=word):
            join_surfaces([a, extra] if extra is gap else [a, b, extra])


def test_twist_belongs_to_its_own_panel():
    a, b = cranked()
    b.twist = [(0.0, 2.0), (1.0, -2.0)]
    wing = join_surfaces([a, b])
    assert wing.has_jig
    eta = np.array([0.2, (0.8 + 0.7) / 2.2, 1.0])
    slope = wing.jig_slope(0.5, eta)
    assert slope[0] == 0.0 and slope[1] == pytest.approx(b.jig_slope(0.5, 0.5))
    assert slope[2] == pytest.approx(b.jig_slope(0.5, 1.0)) and slope[2] != 0.0


def test_transfer_to_the_boxes_of_both_panels():
    panels = cranked()
    mesh = build_mesh(panels, "symmetric")
    wing = join_surfaces(panels)
    corner = coordinates(wing, np.array([1.0, 1.8]), 0.8)           # kink: leading and trailing edge
    assert np.allclose(corner, [[0.8 / 2.2, 0.0], [0.8 / 2.2, 1.0]])
    modes = AeroModes(np.ones((mesh.n, 1)), np.zeros((mesh.n, 1)), np.ones((mesh.n, 1)), ["heave"])
    tab = tsd_gaf_table(wing, 0.8, [0.0, 0.2], 0.5, MODES[:1], ["heave"], nchord=16, nspan=10, nz=16,
                        gust=True, x_gust0=gust_origin(mesh), resultants=True)
    cp, error, change = project(tab, mesh, modes, None)
    assert cp.shape == (2, mesh.n, 2) and error < 1e-10 and change < 0.15
    lift = (cp[:, :, 0] * mesh.area).sum(axis=1)                    # both panels carry it: the total is kept
    assert np.allclose(lift, tab.integrated[:, 0, 0])


def report(tmp_path, old, new):
    text = EX9.read_text(encoding="utf-8")
    assert old in text
    cfg = tmp_path / "c.txt"
    cfg.write_text(text.replace(old, new), encoding="utf-8")
    return [d for d in preflight(str(cfg))[-1].diagnostics if d.code == "CFG-TSD-001"]


def test_preflight_names_the_panel_that_does_not_fit(tmp_path):
    assert not report(tmp_path, "tsd_ny         12", "tsd_ny         12")
    found = report(tmp_path, "outer, 1.0, 0.8,", "outer, 1.0, 0.9,")
    assert found and "does not meet" in found[0].message and "inboard" in found[0].hint
    found = report(tmp_path, "tsd_ny         12", "tsd_ny         2")
    assert found and found[0].field == "tsd_ny"
