"""Section thickness of the wing (zona7) together with bodies at M > 1."""
from pathlib import Path

import numpy as np
import pytest

from flaap.io.results_txt import read_result
from flaap.launcher import run_config
from flaap.launcher.builder import build_case
from flaap.launcher.parser import parse_text
from flaap.launcher.runner import _thickness_factors, _wing_body_model
from flaap.launcher.specs import resolve

DECK = (Path(__file__).parents[1] / "configs/flutter/ex36/wing_tiptank.bdf").as_posix()
WING = f"""model flutter
mode pk
structure nastran
structure_file {DECK}
units si
symmetry symmetric
surface1 wing, 0.0, 0.0, 0.0, 0.5, 0.0, 1.5, 0.0, 0.5, 5, 8
bref 0.25
nmodes 3
plots false
mach 1.5
k_list 0.001, 0.1, 0.4
density 0.0184
velocities 50, 900, 171
"""
TANK = "body1 tiptank, -0.2, 1.5, 0.0, 0.9, 0.06, ellipsoid, nearest\nbody_n_axial 12\nbody_n_circ 8\n"
FAR = "body1 far, -0.2, 60.0, 0.0, 0.9, 0.06, ellipsoid, nearest\nbody_n_axial 12\nbody_n_circ 8\n"
THICK = "thickness_section biconvex, 0.06\n"


def _run(tmp_path, name, text):
    cfg = tmp_path / f"{name}.txt"
    cfg.write_text(text + f"output_dir {(tmp_path / name).as_posix()}\n")
    run_config(str(cfg))
    return read_result(tmp_path / name / "results.txt")["summary"]


def _case(text):
    vals, rep = resolve(parse_text(text))
    assert not [d for d in rep.diagnostics if d.severity.name == "ERROR"]
    return build_case(vals, Path("."), log=lambda *_: None)


@pytest.fixture(scope="module")
def tank():
    return _case(WING + TANK + THICK)


def _solve(m, k):
    dcp, _, forces = m._solve(k, gust=True)
    return dcp, forces


def test_factor_one_is_the_flat_wing(tank):
    a, b = (_wing_body_model(tank, lambda *_: None) for _ in "ab")
    a.thickness = None
    b.set_thickness(np.ones(tank.mesh.n), np.ones(tank.mesh.n))
    for k in (0.0, 0.3):
        for x, y in zip(_solve(a, k), _solve(b, k)):
            np.testing.assert_allclose(x, y, rtol=1e-10, atol=1e-12)


def test_uniform_factor_scales_the_wing_pressures(tank):
    """F = H = 1.2 everywhere: the pressures of the flat wing times 1.2; the operator of the corrections agrees."""
    a, b = (_wing_body_model(tank, lambda *_: None) for _ in "ab")
    a.thickness = None
    b.set_thickness(1.2)
    for k in (0.0, 0.3):
        np.testing.assert_allclose(_solve(b, k)[0], 1.2 * _solve(a, k)[0], rtol=1e-9)
        np.testing.assert_allclose(b.wing_operator(k)[np.ix_(b.exposed, b.exposed)],
                                   a.wing_operator(k)[np.ix_(b.exposed, b.exposed)] / 1.2, rtol=1e-9)


def test_body_far_away_gives_the_wing_alone():
    from flaap.aero.supersonic_panel import zona7_gaf_table
    case = _case(WING + FAR + THICK)
    m = _wing_body_model(case, lambda *_: None)
    opt, info = _thickness_factors(case)
    assert info["F_max"] > 1.05 and info["H_max"] != pytest.approx(info["F_max"], rel=1e-3)
    kv = np.array([0.0, 0.1, 0.4])
    alone = zona7_gaf_table(case.mesh, case.modes, case.mach, case.bref, kv, gust=False, keep_cp=True, **opt)
    n = case.modes.h_c.shape[1]
    for i, k in enumerate(kv):
        got = _solve(m, k)[0][:, :n]
        ref = np.asarray(alone.cp[i])[:, :n]
        assert np.abs(got - ref).max() < 2e-3 * np.abs(ref).max()


def test_flutter_run_with_thick_wing_and_tank(tmp_path):
    flat = _run(tmp_path, "flat", WING + TANK)
    thick = _run(tmp_path, "thick", WING + TANK + THICK)
    assert thick["thickness_F_max"] > 1.05
    assert "thickness_F_max" not in flat
    vf, vt = (float(s["flutter_pk"]["velocity"]) for s in (flat, thick))
    assert vf != pytest.approx(vt, rel=1e-3)
    assert vf == pytest.approx(vt, rel=0.25)
