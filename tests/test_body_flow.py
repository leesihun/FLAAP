"""body_flowN: air through a body (inlet to exhaust) and the pressure on its blunt base."""
from pathlib import Path

import numpy as np
import pytest

from flaap.aero import zona6 as z6
from flaap.aero.inlet_flow import InletFlow, base_drag_area, parse_flow, resolve_flow
from flaap.aero.slender_body import SlenderZona6Model
from flaap.aero.supersonic_body import SupersonicBodyModel
from flaap.io.results_txt import read_result
from flaap.launcher import run_config
from flaap.launcher.parser import parse_text
from flaap.launcher.specs import resolve

ROOT = Path(__file__).resolve().parents[1]
R, L, X0, B = 0.25, 5.0, 1.0, 0.5
A = np.pi * R * R
KINDS = ("alpha", "plunge")


def _tube(half=False):
    """Open cylinder: a blunt front and a blunt base."""
    bp = z6.body_from_table("b", (X0, 0, 0), "circle", np.array([[x, R] for x in np.linspace(0, L, 21)]), L, 20,
                            6 if half else 12, half, 0, True)
    if half:
        bp.symmetry = "symmetric"
    return bp


def _flow(bp, text):
    return resolve_flow(parse_flow(text), bp.sections[0], "b")


def _add(bp, text, k, gust=False):
    bm = z6.rigid_body_modes(bp, 0.0, KINDS, 0.0)
    return InletFlow(bp, bm, [_flow(bp, text)], B, 0.0).add(k, gust)[0] / (A * (0.5 if bp.symmetry == "symmetric" else 1.0))


@pytest.mark.parametrize("cls, closed", [(SlenderZona6Model, 2.0), (z6.Zona6Model, None)])
def test_steady_normal_force_is_two_m_alpha(cls, closed):
    """2 m A alpha at the lip; with the slender blunt front 4 A alpha, the slender ring wing."""
    bp = _tube()
    zm = cls(None, None, bp, z6.rigid_body_modes(bp, 0.0, KINDS, 0.0), 0.3, B)
    q0 = zm.solve(0.0, False)[0].real[1, 0] / A
    zm.inlet = InletFlow(bp, zm.bm, [_flow(bp, "inlet=1")], zm.bref, zm.x_gust0)
    q1, _, _, _, cp = zm.solve(0.0, False)
    q1 = q1.real[1, 0] / A
    assert abs(q1 - q0) == pytest.approx(2.0, rel=1e-6)
    if closed:
        assert abs(q0) == pytest.approx(closed, rel=1e-6) and abs(q1) == pytest.approx(4.0, rel=1e-6)
    f = np.sum(-cp[:, 0].real[:, None] * bp.area[:, None] * bp.normal, axis=0) / A      # the pressures carry the force
    assert abs(f[2]) == pytest.approx(abs(q1), rel=1e-3)


@pytest.mark.parametrize("half", [False, True])
def test_oscillating_forces_equal_the_closed_form(half):
    """-2 m A [i wu int W dx + W(exit)] with W = i wu (plunge), -1 (alpha), -exp(-i wu x) (gust)."""
    k = 0.3
    wu = k / B
    q = _add(_tube(half), "inlet=1", k, True)[1]
    plunge = -2 * (1j * wu * 1j * wu * L + 1j * wu)
    alpha = -2 * (1j * wu * -L - 1)
    gust = 2.0 * np.exp(-1j * wu * X0)                             # the force of the lip only
    assert q[1] == pytest.approx(plunge, rel=1e-6)
    assert q[0] == pytest.approx(alpha, rel=1e-6)
    assert abs(q[2] - gust) < 0.01


def test_place_and_size_of_the_duct():
    bp = _tube()
    k, wu = 0.3, 0.3 / B
    q = _add(bp, "inlet=0.5 area=0.1 x=1.13 exit=3.4", k)[1, 1]
    assert q == pytest.approx(-2 * 0.5 * 0.1 / A * (-wu ** 2 * (3.4 - 1.13) + 1j * wu), rel=1e-6)
    steady = _add(bp, "inlet=1 x=1.13", 0.0)[1, 0]                  # where the lip is does not matter for the steady force
    assert abs(steady) == pytest.approx(2.0, rel=1e-6)
    m0 = z6.rigid_body_modes(bp, 0.0, ("plunge", "pitch"), 0.0)
    q = InletFlow(bp, m0, [_flow(bp, "inlet=1 x=2")], B, 0.0).add(0.0, False)[0]
    arm = abs(q[1, 1] / q[0, 1])
    assert arm == pytest.approx(X0 + 2.0, abs=0.13)                 # acts at the lip (within half a ring)


def test_supersonic_bodies_carry_the_same_inlet_force():
    bp = z6.body_from_table("b", (0, 0, 0), "circle", np.array([[0, 0.0], [2, R], [L, R]]), L, 20, 12, False, 0)
    zm = SupersonicBodyModel(None, None, bp, z6.rigid_body_modes(bp, 0.0, KINDS, 0.0), 1.5, B)
    q0 = zm.solve(0.0, False)[0].real[1, 0]
    zm.inlet = InletFlow(bp, zm.bm, [_flow(bp, "inlet=0.8 area=0.1 x=2")], zm.bref, zm.x_gust0)
    assert abs(zm.solve(0.0, False)[0].real[1, 0] - q0) == pytest.approx(2 * 0.8 * 0.1, rel=1e-6)


def test_defaults_and_base_area():
    bp = _tube()
    f = _flow(bp, "inlet=1 base_cp=-0.2 base_area=0.05")
    assert f.area == pytest.approx(A, rel=0.05) and f.x == 0.0 and f.exit == pytest.approx(L)
    f = _flow(bp, "inlet=1 area=0.1 base_cp=-0.2")
    S = _flow(bp, "base_cp=-0.2").base_area
    assert f.base_area == pytest.approx(S - 0.1)                    # the exhaust fills part of the rear end
    assert _flow(bp, "inlet=1 area=0.1 exit=4 base_cp=-0.2").base_area == pytest.approx(S)
    assert base_drag_area(bp, [f]) == pytest.approx(0.2 * (S - 0.1))
    hp = _tube(True)
    assert base_drag_area(hp, [_flow(hp, "base_cp=-0.2")]) == pytest.approx(0.1 * S, rel=1e-6)


@pytest.mark.parametrize("text, words", [
    ("0.8", "is not one of"), ("inlet=x", "needs a number"), ("inlet=1.2", "0 to 1"), ("area=0.1", "give inlet="),
    ("base_cp=-0.1 x=1", "belong to inlet="), ("inlet=1 base_area=0.1", "belongs to base_cp="), ("inlet=1 inlet=1", "twice"),
    ("inlet=1 area=9", "larger than the largest"), ("inlet=1 x=4 exit=3", "exit lies behind"),
    ("inlet=1 base_cp=-0.1", "no blunt base left")])
def test_bad_rows_say_what_is_wrong(text, words):
    with pytest.raises(ValueError, match=words):
        _flow(_tube(), text)


def test_a_pointed_nose_needs_the_capture_area():
    bp = z6.body_from_table("b", (0, 0, 0), "circle", np.array([[0, 0.0], [2, R], [L, R]]), L, 20, 12, False, 0)
    with pytest.raises(ValueError, match="pointed"):
        _flow(bp, "inlet=1")


CFG = """model aero
mode steady
surface1 w, 0, 0, 2, 0, 0.25, 0, 0.25, 4, 0, 1, 1, 4, 6
aero_method zona6
body1 b, -2, 0, 0, 6, 0.25
mach 0.3
"""


@pytest.mark.parametrize("row, code, severity", [
    ("body_flow1 inlet=2", "CFG-BODY-014", "error"), ("body_flow2 inlet=1", "CFG-BODY-009", "error"),
    ("body_flow1 base_cp=-0.1", "CFG-BODY-014", "notice"), ("body_flow1 inlet=1, area=0.05", None, None)])
def test_preflight(row, code, severity):
    _, rep = resolve(parse_text(CFG + row + "\n"))
    own = [d for d in rep.diagnostics if "body_flow" in str(d.field)]
    assert [(d.code, str(getattr(d.severity, "value", d.severity)).lower()) for d in own] == ([(code, severity)] if code else [])


def _trim(tmp_path, name, **kw):
    cfg = ROOT / "configs/trim/ex22/config_fsw_inlet_thrust.txt"
    run_config(str(cfg), output_dir=str(tmp_path / name), verbose=False, overrides=kw)
    r = read_result(tmp_path / name / "results.txt")
    assert r["status"] == "ok", r.get("error")
    return r


def test_base_pressure_is_drag_in_the_trim(tmp_path):
    row = "inlet=0.8 area=0.3 x=3 exit=13.8 base_cp=%g base_area=1"
    a, b, c = (_trim(tmp_path, f"r{i}", body_flow1=x)["summary"] for i, x in enumerate(
        (row % 0.0, row % -0.2, (row % 0.0).replace("inlet=0.8", "inlet=0"))))
    dcd = b["CD_trim"] - a["CD_trim"]
    assert dcd == pytest.approx(0.2 * 1.0 / 2 / 18.58061, rel=0.02)     # half of the base; reference area of the deck
    assert b["applied_forces"]["thrust"] > a["applied_forces"]["thrust"]
    assert a["alpha_deg"] != c["alpha_deg"]                          # the inlet carries lift
    assert a["alpha_deg"] == pytest.approx(c["alpha_deg"], rel=0.01)


def test_free_aircraft_with_rigid_body_axes_is_refused(tmp_path):
    from flaap.errors import InputError
    from flaap.maneuver import body_axes_model
    from flaap.models.demo_aircraft import demo_aircraft
    with pytest.raises(InputError, match="free aircraft already"):
        body_axes_model(demo_aircraft()[0], ["plunge", "pitch"])
