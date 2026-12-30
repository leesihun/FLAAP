"""Chordwise TSD grid refined at the leading edge (``le_refine``, key ``tsd_le_refine``)."""
from pathlib import Path

import numpy as np
import pytest

from flaap.aero.tsd import TSDSolver, max_le_refine, naca4_thickness, rigid_mode_funcs
from flaap.aero.tsd_lifting import LiftingTSDSolver
from flaap.geometry import Surface
from flaap.launcher import parse_text, resolve

WING = Surface("w", (0, 0, 0), 1.0, (0.5, 1.5, 0), 0.6, nchord=8, nspan=8)
GRID = dict(nchord=24, nspan=6, nz=14, n_up=8, n_down=10, n_out=6)


def test_cells_grow_from_the_leading_edge_and_fill_the_chord():
    sv = TSDSolver(WING, 0.7, le_refine=4.0, **GRID)
    c = sv.cell_u
    assert c.sum() == pytest.approx(1.0, abs=1e-12)
    assert np.all(np.diff(c) > -1e-12) and c[0] < 0.3 * c[-1]
    gaps = np.diff(sv.u[sv.iw0 - 1:sv.iw1 + 2])
    assert np.all(gaps[1:] / gaps[:-1] < 1.16)                       # also across both edges
    assert sv.wing_area.sum() == pytest.approx(TSDSolver(WING, 0.7, **GRID).wing_area.sum(), rel=1e-12)


def test_equal_cells_are_the_default():
    a, b = TSDSolver(WING, 0.7, **GRID), TSDSolver(WING, 0.7, le_refine=1.0, **GRID)
    assert np.array_equal(a.u, b.u) and np.allclose(a.cell_u, 1 / 24, atol=0, rtol=1e-15)


@pytest.mark.parametrize("edge", [False, True])
def test_flat_plate_forces_do_not_depend_on_the_refinement(edge):
    modes = rigid_mode_funcs(0.25)[0]
    for k in (0.0, 0.5):
        q = [TSDSolver(WING, 0.7, le_refine=r, edge_quadrature=edge, **GRID).generalized_forces(k, 0.5, modes)[0]
             for r in (1.0, 4.0)]
        assert np.abs(q[1] - q[0]).max() < 0.01 * np.abs(q[0]).max()


def test_refined_grid_reaches_the_suction_peak_of_a_round_nose():
    peak = {}
    for name, kw in {"equal": {}, "refined": dict(le_refine=4.0), "fine": dict(nchord=48, le_refine=4.0)}.items():
        sv = LiftingTSDSolver(WING, 0.6, naca4_thickness(0.10), alpha_deg=3.0, **{**GRID, **kw})
        r = sv.steady()
        assert r.converged
        peak[name] = -r.cp[2].min()
    assert peak["refined"] > 1.25 * peak["equal"]
    assert abs(peak["refined"] - peak["fine"]) < abs(peak["equal"] - peak["fine"])


def test_too_much_refinement_is_refused():
    with pytest.raises(ValueError, match="le_refine"):
        TSDSolver(WING, 0.7, **{**GRID, "nchord": 12, "le_refine": 4.0})
    text = "\n".join(["model tsd", "mode steady", "mach 0.8", "surface1 wing 0 0 0 1 0.5 1.5 0 0.6 8 8", "tsd_nx 12", "%s"])
    codes = []
    for line in ("tsd_le_refine 4", f"tsd_le_refine {max_le_refine(12) - 0.05:.2f}", "tsd_le_refine 0.5"):
        _, rep = resolve(parse_text(text % line, Path("x.txt").resolve()))
        codes.append({d.code for d in rep.diagnostics if d.field == "tsd_le_refine"})
    assert codes[0] == {"CFG-TSD-021"} and not codes[1] and codes[2]


def _notice(*lines):
    text = ["model tsd", "mode steady", "mach 0.8", "tsd_thickness naca0010", *lines]
    _, rep = resolve(parse_text("\n".join(text), Path("x.txt").resolve()))
    return [d.hint for d in rep.diagnostics if d.code == "CFG-TSD-022"]


def test_notice_names_the_settings_a_lifting_flow_needs():
    straight, swept = "surface1 wing 0 0 0 1 0.1 1.5 0 0.8 8 8", "surface1 wing 0 0 0 1 0.9 1.5 0 0.6 8 8"
    assert _notice(swept, "alpha 1") == []
    assert _notice(straight, "alpha 3") == ["tsd_le_refine 4"]
    assert _notice(swept, "alpha 3") == ["tsd_le_refine 4\ntsd_coefficients nlr"]
    assert _notice(swept, "alphas 0 4 3") == ["tsd_le_refine 4\ntsd_coefficients nlr"]
    assert _notice(swept, "alpha 3", "tsd_le_refine 4", "tsd_coefficients classic") == []
