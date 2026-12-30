"""Preflight: blade data without lag inertia, more inertia values than controls; mass model without a static moment."""
from pathlib import Path

import pytest

from flaap.launcher import parse_text, resolve
from flaap.whirl_coupled import blade_masses


def _codes(path, *changes):
    p = Path(path).resolve()
    text = p.read_text(encoding="utf-8")
    for old, new in changes:
        assert old in text
        text = text.replace(old, new)
    _, rep = resolve(parse_text(text, p))
    return {d.code: d for d in rep.diagnostics}


def test_lag_hinge_needs_a_blade_that_moves_about_it():
    f = next(Path("configs/whirl/ex8").glob("config_*.txt"))
    assert "CFG-WHIRL-052" not in _codes(f)
    old = "rotor_blade_static_moment 0.094855"
    assert _codes(f, (old, "rotor_blade_static_moment 0"))["CFG-WHIRL-052"].field == "rotor_blade_static_moment"
    d = _codes(f, ("rotor_lag_offset       0.22386", "rotor_lag_offset 0.8"))["CFG-WHIRL-052"]
    assert d.field == "rotor_lag_offset"


def test_two_values_for_the_lift_slope_correction():
    f = next(Path("configs/whirl/ex6").glob("config_*.txt"))
    c = _codes(f, ("\nrotor_lift_slope_correction ", "\nrotor_lift_slope_correction aspect_ratio, "))
    assert any(d.severity.name == "ERROR" and "give one value" in d.message for d in c.values())


def test_more_control_masses_than_controls():
    f = "configs/ase/ex6/config_goland_mimo_margins.txt"
    assert "CFG-ASE-028" not in _codes(f)
    assert _codes(f, ("1.0, 1.0 ", "1.0, 1.0, 1.0 "))["CFG-ASE-028"].field == "control_mass"


@pytest.mark.parametrize("S", [0.0, 0.09])
def test_blade_masses_keep_mass_static_moment_and_inertia(S):
    pts = blade_masses(0.7, S, 0.0175)
    assert [sum(m * s ** k for s, m in pts) for k in range(3)] == pytest.approx([0.7, S, 0.0175])
