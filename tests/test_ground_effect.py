"""Ground effect by the method of images (key ground_height) in the steady and the unsteady lattice."""
import numpy as np
import pytest

from flaap import launcher
from flaap.aero.dlm import DLM
from flaap.aero.uvlm import trefftz_drag
from flaap.aero.vlm import steady_aic
from flaap.geometry import Surface, build_mesh

H = 0.7


def _swept(z0=0.0, s=1.0):
    """Swept, tapered wing with dihedral; ``s = -1``: its mirror below."""
    return Surface("w" if s > 0 else "g", [0, 0, z0], 1.0, [0.5, 3, z0 + 0.3 * s], 0.6, nchord=5, nspan=8)


@pytest.mark.parametrize("symmetry", ["none", "symmetric", "antisymmetric"])
@pytest.mark.parametrize("k", [0.0, 0.3])
def test_ground_plane_equals_the_mirrored_wing(symmetry, k):
    one = build_mesh([_swept()], symmetry)
    one.ground_z = -H
    two = build_mesh([_swept(), _swept(-2 * H, -1.0)], symmetry)
    w = np.random.default_rng(1).normal(size=one.n)
    c1 = np.linalg.solve(DLM(one, 0.4).aic(k, 0.5), w)
    c2 = np.linalg.solve(DLM(two, 0.4).aic(k, 0.5), np.r_[w, -w])
    assert np.allclose(c2[:one.n], c1, rtol=0, atol=1e-12 * abs(c1).max())
    assert np.allclose(c2[one.n:], -c1, rtol=0, atol=1e-12 * abs(c1).max())


def test_two_dimensional_limit():
    """One box per chord on a very long wing: Gamma / Gamma_free = 1 + (c / 4h)^2 (vortex at c/4, flow tangency at 3c/4)."""
    def lift(h):
        m = build_mesh([Surface("w", [0, 0, 0], 1.0, [0, 4.0e5, 0], 1.0, nchord=1, nspan=3)], "symmetric")
        m.ground_z = None if h is None else -h
        return np.linalg.solve(steady_aic(m), np.ones(m.n))[0]
    for h in (0.5, 1.0, 3.0):
        assert lift(h) / lift(None) == pytest.approx(1.0 + (1.0 / (4.0 * h)) ** 2, rel=1e-5)


def test_induced_drag_with_the_ground_image():
    y = np.linspace(0, 1, 13)
    g = np.sqrt(1 - (0.5 * (y[1:] + y[:-1])) ** 2)
    up = [((a, 0.0), (b, 0.0), 0) for a, b in zip(y, y[1:])]
    dn = [((a, -0.6), (b, -0.6), 1) for a, b in zip(y, y[1:])]
    d = trefftz_drag(up, g, "symmetric", ground_z=-0.3)
    assert 2 * d == pytest.approx(trefftz_drag(up + dn, np.r_[g, -g], "symmetric"), rel=1e-12)
    assert d < trefftz_drag(up, g, "symmetric")


def _run(tmp_path, name, txt):
    p = tmp_path / f"{name}.txt"
    p.write_text(txt + f"\noutput_dir {tmp_path / name}\nplots false\n", encoding="utf-8")
    return launcher.run_config(p, verbose=False)


def test_key_in_the_routes(tmp_path):
    aero = "model aero\nmode steady\nsurface1 w, 0, 0, 0, 1, 0, 4, 0, 1, 4, 8\nsymmetry symmetric\nalpha 2\n"
    a, b = _run(tmp_path, "a", aero)["summary"], _run(tmp_path, "b", aero + "ground_height 0.8")["summary"]
    lc = lambda s: (s["load_case"]["CL"], s["load_case"]["CDi"])                       # noqa: E731
    assert lc(b)[0] > 1.05 * lc(a)[0]
    assert lc(b)[1] / lc(b)[0] ** 2 < 0.8 * lc(a)[1] / lc(a)[0] ** 2
    trim = "model trim\nmode static\nstructure demo_aircraft\nvelocity 60\ncontrol elevator\n"
    t0, t1 = _run(tmp_path, "t0", trim)["summary"], _run(tmp_path, "t1", trim + "ground_height 1.5")["summary"]
    assert t1["alpha_deg"] < t0["alpha_deg"] and t1["elevator_deg"] < t0["elevator_deg"]      # more lift, less downwash
    r = _run(tmp_path, "bad", trim + "ground_height -1")
    assert r["status"] == "error" and "ground" in r["error"]
