"""The load factors n_z / n_y are the acceleration of the centre of gravity, whatever point the rigid modes refer to and
whether or not the elastic modes carry the centre of gravity with them (maneuver, gust, transient share one definition)."""
from pathlib import Path
from types import SimpleNamespace

import numpy as np

from flaap.aero.gaf import GAFTable
from flaap.aero.rfa import fit_roger
from flaap.launcher import builder, resolve
from flaap.launcher.parser import parse_text
from flaap.launcher.response import attach_load_factor
from flaap.maneuver import DirectManeuver, checked_pitch_maneuver, command_input, flight_states, simulate_controls
from flaap.timedomain import AeroelasticSystem, cg_translation

ROOT = Path(__file__).resolve().parents[1]
G, B, V, RHO = 9.80665, 0.5, 40.0, 1.0
NAMES = ["plunge", "pitch", "bend", "elev"]
# about the c.g., free-free elastic mode: the mass matrix is diagonal
M = np.diag([10.0, 3.0, 1.0])
K = np.diag([0.0, 0.0, 900.0])
A0 = np.array([[0.0, 1.00, 0.05, -0.10], [0.0, -0.30, 0.02, 0.40], [0.0, 0.20, 0.00, 0.03], [0] * 4])
A1 = np.array([[-1.0, 0.30, -0.10, 0.0], [0.30, -0.90, 0.05, 0.0], [-0.20, 0.10, -0.40, 0.0], [0] * 4])
# the same motions in other coordinates: pitch about a point 0.4 m away, elastic mode that moves the c.g. (clamped wing)
T = np.array([[1.0, 0.4, 0.3], [0.0, 1.0, -0.2], [0.0, 0.0, 1.0]])


def system(t=np.eye(3), names=NAMES):
    k = np.r_[0.0, np.geomspace(0.01, 4.0, 30)]
    tt = np.eye(4)
    tt[:3, :3] = t
    tab = GAFTable(k, np.array([tt.T @ (A0 + 1j * x * A1) @ tt for x in k]), None, 0.0, B, list(names))
    return AeroelasticSystem(t.T @ M @ t, t.T @ K @ t, fit_roger(tab, nlag=2), n_ctrl=1, names=list(names)), tab


def test_maneuver_load_factor_does_not_depend_on_the_coordinates():
    t = np.arange(0.0, 1.0 + 1e-9, 0.0025)
    pulse = [(0.0, 0.0), (0.1, 0.02), (0.4, 0.02), (0.5, 0.0)]
    (s1, _), (s2, tab2) = system(), system(T)
    r1, r2 = (simulate_controls(s, V, RHO, {"elev": command_input(t, pulse)}, t) for s in (s1, s2))
    size = np.abs(r1.nz - 1).max()
    np.testing.assert_allclose(r1.nz - 1, r1.series("etadd:plunge") / G, atol=1e-12)       # c.g. coordinates
    np.testing.assert_allclose(r2.nz, r1.nz, atol=1e-3 * size)
    assert np.abs(r2.series("etadd:plunge") / G - (r1.nz - 1)).max() > 0.05 * size         # the coordinate alone is not n_z
    d = DirectManeuver(s2, V, RHO, tab2, "elev", 1.0).run(lambda x: command_input(x, pulse))
    np.testing.assert_allclose(np.interp(t, d.t, d.nz), r1.nz, atol=0.03 * size)


def test_checked_maneuver_reaches_the_limit_at_the_centre_of_gravity():
    a = [checked_pitch_maneuver(system(t)[0], V, RHO, "elev", nz_limit=2.5, V_A=V).scale for t in (np.eye(3), T)]
    assert abs(a[1] / a[0] - 1) < 2e-3


def test_side_load_factor():
    names = ["lateral", "roll", "bend", "elev"]
    t = np.arange(0.0, 0.5 + 1e-9, 0.0025)
    out = []
    for tr in (np.eye(3), T):
        s, _ = system(tr, names)
        r = simulate_controls(s, V, RHO, {"elev": command_input(t, [(0.0, 0.0), (0.1, 0.02)])}, t)
        out.append(flight_states(r, V, s)["n_y"])
    np.testing.assert_allclose(out[1], out[0], atol=1e-3 * np.abs(out[0]).max())


def test_gust_and_transient_use_the_same_weights():
    s, _ = system(T)
    assert attach_load_factor(s) == ["dnz"]
    np.testing.assert_allclose(s.groups[-1].inertia[0] * G, cg_translation(s.M, 0))
    np.testing.assert_allclose(cg_translation(s.M, 0), T[0], atol=1e-12)                   # c.g. motion of each coordinate


def _case(text, x):
    vals, _ = resolve(parse_text(text, ROOT / "configs/gust/ex11/x.txt"))
    return SimpleNamespace(values=vals, bref=1.0, mesh=SimpleNamespace(n=2, colloc=np.array([[0.0, 0, 0], [x, 0, 0]])))


def test_frequencies_of_a_gust_on_a_long_aircraft():
    base = "model gust\nmode discrete\nstructure demo_aircraft\nvelocity 100\nkmax 1.0\n"
    short, long_ = (builder.case_k_values(_case(base, x)) for x in (0.5, 10.0))
    np.testing.assert_allclose(short, builder.k_values(_case(base, 0.5).values))
    assert set(np.round(short, 9)) <= set(np.round(long_, 9)) and long_.size > short.size
    assert np.diff(long_).max() * 10.0 <= builder.GUST_PHASE_STEP + 1e-9
    own = _case(base + "k_list 0.0, 0.5, 1.0\n", 10.0)                                      # the user's list stays
    np.testing.assert_allclose(builder.case_k_values(own), [0.0, 0.5, 1.0])
