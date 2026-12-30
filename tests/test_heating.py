"""Aerodynamic heating (route aero / mode heating, flaap.aero.heating): relations against closed formulas, the
boundary layer against flat-plate and cone theory, and the route on a small wing and a blunted cone."""
import math

import numpy as np
import pytest

from flaap import launcher
from flaap.aero import heating as H
from flaap.io.results_txt import read_result
from flaap.launcher.diagnostics import Severity
from flaap.launcher.parser import parse_text
from flaap.launcher.specs import resolve

ST = H.Stream(6.0, 1197.0, 226.5)


def plate(st, x, Tw, transition, u=None, cone=False, n=800):
    g = np.linspace(0, 1, n)[:, None] ** 2 * x
    o = np.ones_like(g)
    return H.layer(st, g, o * st.p, o * st.T, o * (u or st.V), g if cone else o, np.array([Tw]), transition)


def test_shock_and_expansion_relations():
    assert math.degrees(H.prandtl_meyer(3.0)) == pytest.approx(49.757, abs=2e-3)       # gas tables, gamma 1.4
    assert H.pitot_ratio(3.0) == pytest.approx(12.061, rel=1e-3)
    M = 3.0
    nu = H.prandtl_meyer(np.array([1.5, 4.0]))
    assert H.inverse_prandtl_meyer(nu) == pytest.approx([1.5, 4.0], rel=1e-3)
    th, p, T, Mc, b = H.cone_table(M)
    assert b[0] == pytest.approx(math.asin(1 / M))                                     # no cone: a Mach wave
    assert np.all(np.diff(b) > 0) and np.all(b[1:] > th[1:])
    # total temperature is kept
    assert T * (1 + 0.2 * Mc ** 2) == pytest.approx(np.full(len(T), 1 + 0.2 * M * M), rel=1e-9)


def test_laminar_plate_and_cone_against_eckert():
    x, Tw = 1.0, 300.0
    q = float(plate(ST, x, Tw, None)["q"][0])
    Taw = ST.T0 - (1 - math.sqrt(ST.pr)) * (ST.T0 - ST.T)
    Ts = 0.5 * (ST.T + Tw) + 0.22 * (Taw - ST.T)
    rs = ST.p / (H.R_AIR * Ts)
    eckert = 0.332 * (rs * ST.V * x / H.viscosity(Ts)) ** -0.5 * ST.pr ** (-2 / 3) * rs * ST.V * ST.cp * (Taw - Tw)
    assert q == pytest.approx(float(eckert), rel=0.04)
    assert float(plate(ST, x, Tw, None, cone=True)["q"][0]) / q == pytest.approx(math.sqrt(3.0), rel=2e-3)   # Mangler


@pytest.mark.parametrize("x", [0.5, 2.0, 10.0])
def test_turbulent_friction_is_schoenherr(x):
    st = H.Stream(1.3, 101325.0, 288.15)
    U = 100.0
    r = plate(st, x, 287.65, 0, u=U, n=600)
    Re = st.rho * U * x / float(H.viscosity(288.15))
    cf = 2 * float(r["h_c"][0]) / (st.rho * U * st.cp) * st.pr ** (2 / 3)
    lo, hi = 1e-4, 0.02
    for _ in range(60):
        m = 0.5 * (lo + hi)
        lo, hi = (m, hi) if 0.242 / math.sqrt(m) > math.log10(Re * m) else (lo, m)
    local = 0.242 * lo / (0.242 + 0.8686 * math.sqrt(lo))
    assert cf == pytest.approx(local, rel=0.03)


def test_transition_lies_between_laminar_and_turbulent():
    qL, qT = (float(plate(ST, 1.0, 300.0, t)["q"][0]) for t in (None, 0))
    r = plate(ST, 1.0, 300.0, 0.3 * ST.reynolds)
    assert bool(r["turbulent"][0]) and qL < float(r["q"][0]) < 1.25 * qT
    late = plate(ST, 1.0, 300.0, 3.0 * ST.reynolds)
    assert not late["turbulent"][0] and float(late["q"][0]) == pytest.approx(qL)


def sphere_cone(rn, half_angle, length):
    th = math.radians(half_angle)
    t = np.linspace(0, math.pi / 2 - th, 30)
    x, r = rn * (1 - np.cos(t)), rn * np.sin(t)
    xc = np.linspace(x[-1], length, 40)[1:]
    x, r = np.r_[x, xc], np.r_[r, r[-1] + (xc - x[-1]) * math.tan(th)]
    return H.body_surface("cone", x, 0 * x, 0 * x, r, r)


@pytest.mark.parametrize("alpha, measured", [
    (5.0, [0.178, 0.162, 0.157, 0.134, 0.126, 0.112, 0.104]),
    (10.0, [0.249, 0.226, 0.204, 0.186, 0.170, 0.147, 0.136])])
def test_windward_ray_of_a_sharp_cone_against_experiment(alpha, measured):
    """Cleary, NASA TN D-5450 (1969), table I(b), pp. 22-23: 15 deg cone, Mach 10.6, 1.2e6 per foot, phi = 180 deg."""
    st = H.Stream(10.6, 132.1, 47.3)
    L, q0 = 22.39 * 0.0254, 19.0 * 11356.5                                             # figure 2; 19.0 Btu/(ft2 s)
    x = np.linspace(0, L, 60)
    r = x * math.tan(math.radians(15.0))
    h = H.body_heating(st, H.body_surface("cone", x, 0 * x, 0 * x, r, r), math.radians(alpha), 294.4,
                       transition=None, n_axial=50, n_circ=8)
    xs = np.array([0.207, 0.250, 0.293, 0.380, 0.466, 0.638, 0.724])
    q = np.interp(xs, h.xyz[:, 0].reshape(h.shape)[:, 0] / L, h.data["q"].reshape(h.shape)[:, 0]) / q0
    assert np.abs(q / np.array(measured) - 1).max() < 0.10
    assert float(H.stagnation_point(st, 1.25 * 0.0254, 294.4)[0]) == pytest.approx(q0, rel=0.06)


@pytest.mark.parametrize("sweep, mach, Tt, alpha, s, measured, limit", [
    (60, 2.98, 397, 0, (.159, .209, .26, .31, .362, .413), (124, 117.5, 109, 106, 101, 99), 0.15),
    (60, 2.98, 397, 10, (.159, .209, .26, .31, .362, .413), (195, 185, 177, 167, 162, 159), 0.15),
    (60, 4.44, 380, 0, (.159, .209, .26, .31, .362), (50, 43, 40, 38, 36), 0.20),
    (60, 4.44, 380, 10, (.159, .209, .26, .31, .362), (111, 106.5, 97, 95, 92), 0.15),
    (70, 2.98, 397, 0, (.2, .3, .4, .5, .6), (117, 107, 101, 98, 94), 0.15),
    (70, 2.98, 397, 5, (.2, .3, .4, .5, .6), (150, 138, 128, 123, 117), 0.15),
    (70, 4.44, 380, 0, (.2, .3, .4, .5, .6), (48, 44, 41, 38, 36), 0.15),
    (70, 4.44, 380, 5, (.2, .3, .4, .5, .6), (69, 63, 60, 57, 54), 0.15)])
def test_turbulent_heating_of_sharp_delta_wings_against_experiment(sweep, mach, Tt, alpha, s, measured, limit):
    """Murray and Stallings, NASA technical note of October 1966 (NTRS 19660028011), figures 16(a), 16(e), 17(a) and
    17(e), pp. 57-67: flat windward side, 9.85e6 per metre, boundary layer tripped, film coefficient [J/(m2 s K)]
    read from the plots; given accuracy 15 %, which one
    condition (60 deg, Mach 4.44, no incidence: 19 % high at the last points) does not keep.  Behind the trip region (s > 0.15 m)."""
    T = Tt / (1 + 0.2 * mach ** 2)
    rho = 9.85e6 * float(H.viscosity(T)) / (mach * math.sqrt(1.4 * H.R_AIR * T))
    st = H.Stream(mach, rho * H.R_AIR * T, T)
    r, _ = H.strip_heating(st, 0.7, np.array(s) / 0.7, lambda x: np.full(np.shape(x), math.radians(alpha)),
                           math.tan(math.radians(sweep)), wall=0.81 * Tt, transition=0)
    ratio = r["h_c"] / np.array(measured)
    assert np.abs(ratio - 1).max() < limit, ratio


def test_shock_of_a_sharp_swept_edge():
    """Attached in the normal plane, detached there only (streamwise section), detached everywhere (Newtonian)."""
    st = H.Stream(2.98, 5000.0, 143.0)
    for deg, kind in ((3.0, ""), (10.0, "swept"), (40.0, "blunt")):
        a = math.radians(deg)
        p, *_, shock = H.strip_edge(st, np.full(3, a), math.tan(math.radians(60.0)))
        assert shock == kind
        if kind == "swept":
            assert p[-1] / st.p == pytest.approx(H.oblique_shock(2.98, a)[0], rel=1e-4)


def test_entropy_swallowing_cools_the_edge_of_the_layer():
    st = H.Stream(10.6, 132.1, 47.3)
    b = sphere_cone(0.028, 15.0, 0.5)
    r = H.body_heating(st, b, 0.0, 300.0, transition=None, n_axial=12, n_circ=2)
    Te = r.data["Te"].reshape(r.shape)[:, 0]
    normal = float(H.blunt_edge(st).at(math.radians(15.0))[1])
    assert Te[1:].max() <= st.T0 and Te[-1] < 0.9 * normal                             # past the normal-shock layer
    sharp = float(H.cone_edge(st)[0].at(math.radians(15.0))[1])
    assert Te[-1] > sharp                                                              # and not yet a sharp cone
    # far enough from the nose the edge is behind the shock of the cone: the entropy of the sharp cone
    p = float(H.cone_edge(st)[0].at(math.radians(15.0))[0])
    far, _ = H.swallowed_edge(st, 0.028, np.array([p]), np.array([math.radians(15.0)]), np.array([50.0]))
    assert float(far[0]) == pytest.approx(sharp, rel=5e-3)


def test_stagnation_point_scales_with_radius_and_sweep():
    a, b = (H.stagnation_point(ST, R, 300.0)[0] for R in (0.01, 0.04))
    assert a / b == pytest.approx(2.0, rel=1e-9)
    straight, swept = (H.stagnation_point(ST, 0.01, 300.0, math.radians(s), True)[0] for s in (0.0, 60.0))
    assert 0.2 < swept / straight < 0.6


BASE = "model aero\nmode heating\nmach 5\naltitude 25000\nsymmetry symmetric\nplots false\n"
WING = "surface1 wing, 0,0,0,1, 0.5,1,0,0.5, 6,4\n"


def run(tmp_path, text, name="a"):
    d = tmp_path / name
    d.mkdir()
    f = d / "config_a.txt"
    f.write_text(BASE + text + "output_dir out\n", encoding="utf-8")
    res = launcher.run_config(str(f), verbose=False)
    return res, read_result(d / "out" / "heating.txt")


def side(h, name):
    return next(p for p in h["parts"] if p["side"] == name)


def test_wing_sides_change_place_with_the_incidence(tmp_path):
    _, up = run(tmp_path, WING + "alpha 5\n", "up")
    _, down = run(tmp_path, WING + "alpha -5\n", "down")
    _, inc = run(tmp_path, WING + "alpha 0\nincidence1 wing, 5\n", "inc")
    assert side(up, "lower")["q_max"] > 2 * side(up, "upper")["q_max"]
    for h in (down, inc):
        a, b = ("upper", "lower") if h is down else ("lower", "upper")
        assert side(h, a)["heat_rate"] == pytest.approx(side(up, "lower")["heat_rate"], rel=1e-6)
        assert side(h, b)["heat_rate"] == pytest.approx(side(up, "upper")["heat_rate"], rel=1e-6)


def test_a_deflected_control_heats_its_windward_side(tmp_path):
    _, clean = run(tmp_path, WING + "alpha 5\n", "clean")
    _, flap = run(tmp_path, WING + "alpha 5\ncontrol1 flap, wing, 0.7, 0.1, 0.9\ndeflections flap 15\n", "flap")
    assert side(flap, "lower")["q_max"] > 1.5 * side(clean, "lower")["q_max"]
    assert side(flap, "lower")["x_max"] > 0.6
    assert side(flap, "upper")["heat_rate"] < side(clean, "upper")["heat_rate"]


def test_radiating_wall_is_in_balance(tmp_path):
    _, h = run(tmp_path, WING + "alpha 2\nheating_wall radiation\nemissivity 0.8\nleading_edge_radius wing, 0.003\n")
    q, Tw = (np.array([p[c] for p in h["points"]]) for c in ("q", "Tw"))
    assert q == pytest.approx(0.8 * H.SIGMA * Tw ** 4, rel=2e-3)
    s = h["stagnation"][0]
    assert s["q"] == pytest.approx(0.8 * H.SIGMA * s["Tw"] ** 4, rel=2e-3) and s["Tw"] > Tw.max()


def test_a_body_alone(tmp_path):
    prof = " ".join(f"{x:.5f} {r:.5f}" for x, r in ((0, 0), (0.0037, 0.0140), (0.0140, 0.0242), (0.0207, 0.0270),
                                                    (0.5, 0.1554)))
    res, h = run(tmp_path, f"body1 cone, 0,0,0, 0.5, 0.1554, ogive\nbody_sections1 profile {prof}\nalpha 10\n"
                           "heating_flow laminar\n")
    assert res["status"] == "ok"
    pts = h["points"]
    aft = [p for p in pts if p["x"] > 0.45]
    assert max(aft, key=lambda p: p["q"])["z"] < 0 < min(aft, key=lambda p: p["q"])["z"]     # windward / lee
    assert h["stagnation"][0]["part"] == "cone"


@pytest.mark.parametrize("text, code", [
    ("mach 0.8\n" + WING, "CFG-HEAT-001"),
    ("heating_wall radiation\nemissivity 1.4\n" + WING, "CFG-"),
])
def test_preflight(text, code):
    base = BASE.replace("mach 5\n", "") if "mach" in text else BASE
    _, rep = resolve(parse_text(base + text))
    assert any(d.code.startswith(code) and d.severity is Severity.ERROR for d in rep.diagnostics)


def test_studio_preview_of_bodies():
    import sys
    from pathlib import Path
    root = Path(__file__).resolve().parents[1]
    sys.path.insert(0, str(root / "studio"))
    try:
        import start_studio as s
    finally:
        sys.path.pop(0)
    body = "body1 store, 0, 0, 0, 3, 0.2, ogive\n"
    only = s.preview_text(BASE + body, None)                       # a body on its own needs no wing or structure
    assert only["ok"] and only["aero"]["n"] == 0 and only["aero"]["bodies"]["names"] == ["store"]
    both = s.preview_text(BASE + body + WING, None)
    assert both["ok"] and both["aero"]["n"] > 0 and both["aero"]["bodies"]["n"] > 0
    assert both["aero"]["aero_method"] == "heating"
    assert not s.preview_text(BASE, None)["ok"]
