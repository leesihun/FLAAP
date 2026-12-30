"""Static aeroelasticity with strip theory (route trim, aero_method strip) against closed-form solutions: thin-aerofoil
theory of the section, and the uniform cantilever wing in torsion (lift growth, divergence, aileron effectiveness and
reversal; GJ theta'' + q c e a0 theta = -q c (e a0 alpha + (e c_l,delta + c c_m,delta) delta))."""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
import pytest

from flaap.aero.gaf import AeroModes, rigid_aero_modes
from flaap.aero.strip import mesh_strips, strip_mesh_table
from flaap.geometry import Surface, build_mesh
from flaap.io.results_txt import read_result
from flaap.launcher import run_config
from flaap.models.goland import CHORD, PROPS, SPAN, X_EA
from flaap.trim import jig_mode, trim_parameter_modes

A0 = 2 * math.pi
E = X_EA - 0.25 * CHORD                                     # elastic axis behind the aerodynamic centre


@pytest.mark.parametrize("nchord", [2, 4, 9])
def test_section_loads_of_incidence_pitch_rate_and_camber(nchord):
    c = 2.0
    mesh = build_mesh([Surface("w", (0, 0, 0), c, (0, 5, 0), c, nchord, 3)], "none")
    f = 0.02                                                 # parabolic mean line z = 4 f c (x/c) (1 - x/c)
    modes = trim_parameter_modes(mesh, (0.5 * c, 0.0), ("alpha", "pitch_rate"), c, 10.0)
    modes = modes + jig_mode(4 * f * (1 - 2 * mesh.colloc[:, 0] / c))
    t = strip_mesh_table(mesh, modes, 0.0, 1.0, [0.0], pressures=True)
    force = t.cp[0].real * mesh.area[:, None] / mesh.area.sum()
    arm = (0.5 * (mesh.A[:, 0] + mesh.B[:, 0]) - 0.25 * c) / c
    cl, cm = force.sum(axis=0), -(force * arm[:, None]).sum(axis=0)
    assert cl == pytest.approx([A0, math.pi, 4 * math.pi * f], rel=1e-5)          # q c / 2V = 1 about mid-chord
    assert cm == pytest.approx([0.0, -math.pi / 4, -math.pi * f], abs=1e-5)
    assert np.all(t.Q == 0)                                  # a given flow angle takes no work of the loads


def test_a_uniform_incidence_at_k_is_a_heave_velocity():
    mesh = build_mesh([Surface("w", (0, 0, 0), 2.0, (0, 5, 0), 1.0, 4, 6)], "none")
    k = 0.3
    heave = AeroModes(np.ones((mesh.n, 1)), np.zeros((mesh.n, 1)), np.ones((mesh.n, 1)), ["heave"])
    t = strip_mesh_table(mesh, rigid_aero_modes(mesh, 0.0, ("alpha",)) + heave, 0.0, 1.0, [k], pressures=True)
    # heave h = 1: w / U = i k h / b, incidence -i k / b
    assert t.cp[0][:, 1] == pytest.approx(-1j * k * t.cp[0][:, 0], rel=1e-9)
    assert t.Q[0][1, 1] == pytest.approx(-1j * k * t.Q[0][1, 0], rel=1e-9)


def test_camber_on_a_strip_with_a_control_keeps_the_section_lift():
    mesh = build_mesh([Surface("w", (0, 0, 0), 2.0, (0, 5, 0), 2.0, 8, 2)], "none")
    jig = jig_mode(0.08 * (1 - mesh.colloc[:, 0]))
    hinge = np.where(mesh.colloc[:, 0] > 1.5, 1.5, np.nan)
    lift = []
    for h in (None, hinge):
        t = strip_mesh_table(mesh, jig, 0.0, 1.0, [0.0], strips=mesh_strips(mesh, jig, h), pressures=True)
        lift.append(float((t.cp[0][:, 0].real * mesh.area).sum() / mesh.area.sum()))
    assert lift[0] == pytest.approx(4 * math.pi * 0.02, rel=1e-5)
    assert lift[1] == pytest.approx(lift[0], rel=0.01)       # the same mean line, split at the hinge


def _run(tmp_path, text):
    cfg = tmp_path / "c.txt"
    cfg.write_text(text + "structure goland\nsymmetry none\naero_method strip\nmach 0.0\ndensity 1.225\nnchord 8\n"
                   "nspan 40\nnmodes 16\n", encoding="utf-8")
    run_config(str(cfg), output_dir=str(tmp_path / "o"), overrides={"plots": False}, verbose=False)
    r = read_result(tmp_path / "o" / "results.txt")
    assert r["error"] is None, r["error"]
    return r["summary"]


def test_lift_growth_of_the_uniform_wing(tmp_path):
    s = _run(tmp_path, "model trim\nmode loads\nvelocity 120\nalpha 2.0\n")
    q = 0.5 * 1.225 * 120.0 ** 2
    lam = math.sqrt(q * CHORD * E * A0 / PROPS.GJ) * SPAN
    assert s["lift_rigid"] == pytest.approx(q * CHORD * SPAN * A0 * math.radians(2.0), rel=1e-6)
    assert s["lift"] / s["lift_rigid"] == pytest.approx(math.tan(lam) / lam, rel=1e-3)
    assert s["q_divergence"] == pytest.approx((0.5 * math.pi / SPAN) ** 2 * PROPS.GJ / (CHORD * E * A0), rel=2e-3)


def test_effectiveness_and_reversal_of_a_full_span_aileron(tmp_path):
    from scipy.optimize import brentq
    s = _run(tmp_path, "model trim\nmode control\ncontrol1 aileron, goland, 0.75, 0.0, 1.0\ncontrol aileron\n"
             "effectiveness_output lift\namplitude_deg 2\nvelocities 20, 400, 100\nvelocity 120\n")
    th = math.acos(1 - 2 * 0.75)                             # Glauert's plain flap, hinge at 75 % chord
    cl_d = 2 * ((math.pi - th) + math.sin(th))
    cm_d = -0.5 * math.sin(th) * (1 - math.cos(th))

    def effect(q):
        lam = math.sqrt(q * CHORD * E * A0 / PROPS.GJ) * SPAN
        return 1 + (1 + CHORD * cm_d / (E * cl_d)) * (math.tan(lam) / lam - 1)

    assert s["response"]["lift_rigid"] == pytest.approx(
        s["response"]["q"] * CHORD * SPAN * cl_d * math.radians(2.0), rel=1e-4)
    assert s["response"]["effectiveness"] == pytest.approx(effect(s["response"]["q"]), rel=2e-3)
    assert s["q_reversal"] == pytest.approx(brentq(effect, 1e3, 3.5e4), rel=2e-3)


def test_freeplay_with_strip_theory(tmp_path):
    """A hinge with its nominal stiffness (10 Hz) leaves the flutter speed near that of the wing without the hinge."""
    root = Path(__file__).resolve().parents[1]
    out = {}
    for name, cfg, over in (("lco", "configs/freeplay/ex5", {"tm_velocities": "60"}),
                            ("pk", "configs/flutter/ex1", {})):
        path = sorted((root / cfg).glob("config_*.txt"))[0]
        run_config(path, output_dir=tmp_path / name, verbose=False,
                   overrides={"aero_method": "strip", "plots": False, "symmetry": "symmetric"})
        r = read_result(tmp_path / name / "results.txt")
        assert r["error"] is None, r["error"]
        out[name] = r["summary"]
    assert out["lco"]["V_f_nominal"] == pytest.approx(out["pk"]["flutter_pk"]["velocity"], rel=0.02)
