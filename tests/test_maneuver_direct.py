"""maneuver_method direct: the control response on the tabulated GAFs by the Fourier transform (flaap.maneuver.DirectManeuver),
and the spline of the GAF table near k = 0 that it needs."""
from pathlib import Path

import numpy as np
import pytest

from flaap.aero.gaf import GAFTable, gaf_spline
from flaap.aero.rfa import fit_roger
from flaap.freqresp import solve
from flaap.io.results_txt import read_result
from flaap.launcher import resolve, run_config
from flaap.launcher.parser import parse_text
from flaap.maneuver import DirectManeuver, command_input, simulate_control
from flaap.timedomain import AeroelasticSystem

ROOT = Path(__file__).resolve().parents[1]


def table(f, k, bref=0.5):
    return GAFTable(np.asarray(k, float), np.array([f(x) for x in k]), None, 0.0, bref, ["a", "b", "ctrl"])


def forces(k):
    """Two modes and a control: a smooth law with one lag (exactly what a Roger fit with this lag can hold)."""
    A0 = np.array([[-0.4, 0.3, 0.8], [0.1, -0.5, 0.2], [0, 0, 0]])
    A1 = np.array([[-1.0, 0.2, 0.1], [0.05, -0.8, 0.1], [0, 0, 0]])
    s = 1j * k
    return A0 + A1 * s + 0.3 * A1 * s / (s + 0.4)


def system(tab, nlag=4):
    return AeroelasticSystem(np.diag([2.0, 1.0]), np.diag([2.0 * 20.0 ** 2, 45.0 ** 2]), fit_roger(tab, nlag=nlag),
                             n_ctrl=1, M_ctrl=np.array([[0.02], [0.01]]), names=["a", "b", "ctrl"])


def test_spline_is_even_and_odd_at_zero():
    k = np.array([0.0, 0.1, 0.25, 0.5, 1.0])
    f = lambda x: 1.0 - 2.0 * x ** 2 / (1 + x ** 2) + 1j * x * (3.0 - x ** 2)
    s = gaf_spline(k, np.array([[f(x)] for x in k]))
    np.testing.assert_allclose(s(k)[:, 0], f(k), atol=1e-12)
    assert abs(s.derivative()(0.0)[0].real) < 1e-12 and abs(s.derivative(2)(0.0)[0].imag) < 1e-12
    assert s(1e-3)[0].real == pytest.approx(1.0, abs=5e-6)


def test_spline_keeps_the_kink_of_two_dimensional_flow():
    k = np.array([0.0, 0.05, 0.1, 0.2, 0.4])
    s = gaf_spline(k, (1.0 - 1.5 * k)[:, None].astype(complex))          # Re C(k) near 0: linear in k
    assert s(0.02)[0].real == pytest.approx(0.97, abs=1e-9)


def test_two_and_three_points():
    for k in ([0.0, 0.5], [0.0, 0.5, 1.0]):
        k = np.array(k)
        s = gaf_spline(k, (1 + k ** 2 + 1j * k)[:, None])
        assert s(0.25)[0] == pytest.approx(1.0625 + 0.25j)


@pytest.mark.parametrize("t0", (0.0, 0.1))
def test_matches_the_state_space_when_the_fit_is_exact(t0):
    k = np.r_[0.0, np.geomspace(0.02, 6.0, 40)]
    tab = table(forces, k)
    sy = system(tab, nlag=6)
    V, rho = 20.0, 1.0
    # t0 = 0: the jump of the rate at the first sample is an acceleration impulse (maneuver.start_state)
    motion = lambda t: command_input(t, [(t0, 0.0), (t0 + 0.2, 0.05)])
    t = np.arange(0.0, 3.0 + 1e-9, 0.005)
    r = simulate_control(sy, V, rho, "ctrl", *motion(t), t)
    d = DirectManeuver(sy, V, rho, tab, "ctrl", 3.0, dt=0.005).run(motion)
    np.testing.assert_allclose(d.t, r.t)
    for name in ("eta:a", "eta:b"):
        assert np.max(np.abs(d.series(name) - r.series(name))) < 0.004 * np.max(np.abs(r.series(name)))


def test_sine_command_settles_on_the_frequency_response():
    k = np.r_[0.0, np.geomspace(0.02, 6.0, 40)]
    tab = table(forces, k)
    sy = system(tab)
    V, rho, w = 20.0, 1.0, 12.0
    d = DirectManeuver(sy, V, rho, tab, "ctrl", 20.0, dt=0.01).run(lambda t: 0.1 * np.sin(w * t))
    e = solve(sy.M, sy.K, sy.C, [w], table=tab, V=V, rho=rho, delta=[[0.1]], ctrl_cols=[2], M_ctrl=sy.M_ctrl).eta[0]
    late = d.t > 14.0
    for j, name in enumerate(("eta:a", "eta:b")):
        want = np.imag(e[j] * np.exp(1j * w * d.t[late]))
        assert np.max(np.abs(d.series(name)[late] - want)) < 0.01 * abs(e[j])


def test_unstable_aircraft_is_refused():
    k = np.r_[0.0, np.geomspace(0.02, 6.0, 20)]
    tab = table(lambda x: -forces(x), k)                     # negative aerodynamic damping
    with pytest.raises(ValueError, match="unstable"):
        DirectManeuver(system(tab), 20.0, 1.0, tab, "ctrl", 2.0)


def text(**over):
    v = {"model": "maneuver", "mode": "abrupt", "structure": "demo_aircraft", "velocity": 100.0, "density": 1.225,
         "control": "elevator", "amplitude_deg": 1.0, "t_end": 4.0, "dt": 0.005, "kmax": 1.0, "plots": "false",
         "animation": "false", "maneuver_method": "direct"}
    v.update(over)
    return "\n".join(f"{a} {b}" for a, b in v.items() if b is not None)


def test_free_aircraft_does_not_depend_on_the_table(tmp_path):
    """A held elevator gives a steady load factor; it is the limit k -> 0 of the table (Re Q even in k)."""
    nz = []
    for i, kl in enumerate((None, "0, 0.0005, 0.001, 0.002, 0.004, 0.007, 0.01, 0.02, 0.05, 0.1, 0.2, 0.3, 0.5, 0.75, 1.0")):
        p = tmp_path / f"c{i}.txt"
        p.write_text(text(k_list=kl), encoding="utf-8")
        s = run_config(p, output_dir=tmp_path / f"o{i}", verbose=False)
        assert s["status"] == "ok", s["error"]
        assert s["summary"]["maneuver_method"] == "direct"
        h = read_result(tmp_path / f"o{i}" / "timehist_maneuver.txt")
        nz.append(np.asarray(h["series"]["n_z"]))
    assert nz[0][-1] == pytest.approx(nz[1][-1], rel=2e-3)
    assert nz[0][-1] == pytest.approx(nz[0][nz[0].size // 2], rel=2e-3)          # steady


def codes(**over):
    return {(d.code, d.field) for d in resolve(parse_text(text(**over)))[1].diagnostics}


def test_messages():
    assert ("CFG-VALUE-001", "maneuver_method") in codes(maneuver_method="fourier")
    assert ("CFG-KEY-003", "gaf_interp") in codes(maneuver_method="rfa", gaf_interp="linear")
    assert not {c for c in codes(gaf_interp="linear") if c[1] in ("gaf_interp", "maneuver_method")}
    assert ("CFG-KEY-003", "maneuver_method") in codes(mode="checked", t_end=None, amplitude_deg=None)
