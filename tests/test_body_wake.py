"""body_wake tube: wake tube behind the blunt base of a source-panel body (subsonic wing-body panels)."""
import numpy as np
import pytest

from flaap.aero import zona6 as z6
from flaap.aero.slender_body import SlenderZona6Model
from flaap.launcher import run_config
from flaap.launcher.parser import parse_text
from flaap.launcher.specs import resolve

R, L = 0.5, 10.0
S = np.pi * R * R
KINDS = ("plunge", "pitch")


def _nose_cylinder(half=False, nc=16):
    return z6.body_of_revolution("b", (0, 0, 0), L, lambda t: R * np.sqrt(max(0.0, 1 - (1 - min(t / 0.4, 1)) ** 2)),
                                 20, nc // 2 if half else nc, half)


def _q(bp, mach, k, **kw):
    f = 0.5 if bp.symmetry == "symmetric" else 1.0
    m = z6.Zona6Model(None, None, bp, z6.rigid_body_modes(bp, 5.0, KINDS), mach, 1.0, **kw)
    q, g = m.solve(k)[:2]
    return q / (S * f), g / (S * f)


@pytest.mark.parametrize("mach", [0.0, 0.6])
def test_lift_of_a_blunt_body_is_two_per_base_area(mach):
    b = _nose_cylinder()
    closed = _q(b, mach, 0.0)[0].real[0, 1]
    tube = _q(z6.open_base(b), mach, 0.0, wake=True)[0].real[0, 1]
    assert closed < 1.0                                       # the flow closes behind the base
    assert tube == pytest.approx(2.0, rel=0.04)               # Munk: d(area)/dx only
    longer = _q(z6.open_base(b), mach, 0.0, wake=True, wake_length=10.0)[0].real[0, 1]
    assert longer == pytest.approx(tube, rel=0.006)


@pytest.mark.parametrize("mach", [0.0, 0.6])
def test_slow_motion_agrees_with_slender_body_theory(mach):
    b = _nose_cylinder()
    k = 0.05
    q, g = _q(z6.open_base(b), mach, k, wake=True)
    m = SlenderZona6Model(None, None, b, z6.rigid_body_modes(b, 5.0, KINDS), mach, 1.0)
    qs, gs = (x / S for x in m.solve(k)[:2])
    assert q[0, 0].imag == pytest.approx(qs[0, 0].imag, rel=0.04)     # damping in plunge
    assert q[1, 0].imag == pytest.approx(qs[1, 0].imag, rel=0.10)
    assert abs(g[0]) == pytest.approx(abs(gs[0]), rel=0.03)            # gust


def test_length_does_not_matter_in_oscillation_and_half_model_is_the_same():
    b, h = (z6.open_base(_nose_cylinder(half)) for half in (False, True))
    q = _q(b, 0.6, 0.3, wake=True)
    ql = _q(b, 0.6, 0.3, wake=True, wake_length=10.0)
    qh = _q(h, 0.6, 0.3, wake=True)
    for i in (0, 1):
        assert np.abs(q[i] - ql[i]).max() < 0.01 * np.abs(q[i]).max()
        assert np.allclose(q[i], qh[i], rtol=1e-6, atol=1e-6)


def test_tube_geometry():
    b = z6.open_base(z6.body_of_revolution("c", (1, 2, 3), 4.0, 0.5, 8, 12, shape="cylinder"))
    assert b.is_cap.sum() == 12                               # the nose cap stays, the rear one is gone
    t, src = z6.wake_tube(b, 0.0)
    assert t.corners[..., 0].min() == pytest.approx(5.0)
    assert t.corners[..., 0].max() == pytest.approx(10.0)     # 5 base diameters
    assert np.allclose(np.hypot(t.corners[..., 1] - 2, t.corners[..., 2] - 3), 0.5)
    assert np.all(np.einsum("ij,ij->i", t.normal, b.normal[src]) > 0.999)
    short = z6.wake_tube(b, 6.0)[0]
    assert np.ptp(short.corners[..., 0], axis=1).max() <= 2 * np.pi / (12 * 6.0) + 1e-12


def test_pointed_body_has_no_tube():
    b = z6.body_of_revolution("e", (0, 0, 0), 4.0, 0.5, 12, 12)
    assert z6.wake_tube(b, 0.0) is None and z6.open_base(b) is b
    assert np.allclose(_q(b, 0.3, 0.2, wake=True)[0], _q(b, 0.3, 0.2)[0])


def test_model_refuses_a_closed_base():
    with pytest.raises(ValueError, match="open"):
        _q(_nose_cylinder(), 0.0, 0.0, wake=True)


CFG = """model trim
mode derivatives
structure demo_aircraft
nmodes 2
aero_method zona6
body1 fuselage, -2.5, 0, 0, 10, 0.5
body_sections1 profile, 0, 0, 1, 0.35, 2.5, 0.5, {end}, 0.5
body_wake tube
body_n_axial 16
velocity 100
density 1.225
mach 0.3
"""


def _run(tmp_path, text):
    p = tmp_path / "c.txt"
    p.write_text(text)
    return run_config(str(p), output_dir=str(tmp_path / "o"), verbose=False)


def test_config_run_gives_the_body_more_lift(tmp_path):
    a = _run(tmp_path, CFG.format(end=10))
    b = _run(tmp_path, CFG.format(end=10).replace("body_wake tube", "body_wake none"))
    cl = [r["summary"]["derivatives_rigid"]["CL_alpha"] for r in (a, b)]
    assert a["status"] == b["status"] == "ok" and cl[0] > cl[1] + 0.01


def test_tail_in_the_wake_is_an_input_error(tmp_path):
    text = CFG.format(end=5).replace("-2.5, 0, 0, 10,", "-2.5, 0, 0, 5,")
    r = _run(tmp_path, text)
    assert r["status"] != "ok" and "wake" in str(r["error"]).lower()


@pytest.mark.parametrize("extra, code", [("body_method slender\n", "CFG-BODY-013"), ("", None)])
def test_preflight(extra, code):
    rep = resolve(parse_text(CFG.format(end=10) + extra))[1]
    got = [d.code for d in rep.diagnostics if d.field == "body_wake"]
    assert got == ([code] if code else [])
