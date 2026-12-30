"""Matched-filter gust, discrete gust on the tabulated GAFs and the turbulence frequency lines."""
import numpy as np
import pytest

from flaap import gust as G
from flaap import launcher

BASE = {"model": "gust", "structure": "goland", "symmetry": "symmetric", "nmodes": 3, "damping": 0.03, "kmax": 2.0, "nk": 16,
        "velocity": 100.0, "altitude": 0.0, "station1": "root, 0.0, 0.05, 0.0, 0.0, 1.0, 0.0", "plots": False,
        "animation": False, "span_stations": 4}


def run(tmp_path, name, **kv):
    p = tmp_path / f"{name}.txt"
    p.write_text("\n".join(f"{k} {str(x).lower() if isinstance(x, bool) else x}" for k, x in {**BASE, **kv}.items())
                 + f"\noutput_dir {tmp_path / name}\n", encoding="utf-8")
    r = launcher.run_config(p, verbose=False)
    assert r["status"] == "ok", r["error"]
    return r["summary"]


def test_turbulence_lines_integrate_the_spectrum():
    for V, top in ((100.0, 1000.0), (60.0, 900.0), (250.0, 300.0)):
        ref = np.unique(np.r_[np.linspace(1e-3, 20 * V / 762, 20001), np.geomspace(20 * V / 762, top, 20001)])
        om = G.turbulence_lines(top, V)
        for psd in (G.von_karman_psd, G.dryden_psd):
            m = lambda w: G.spectral_moments(w, psd(w, V)[:, None])[0][0]                  # noqa: E731
            assert m(om) == pytest.approx(m(ref), rel=1e-3)


def test_matched_filter_is_the_bound_of_all_gusts():
    """First-order lag load: peak = sigma A_bar, and no other gust of the same energy gives more."""
    om = np.linspace(0.01, 200.0, 20000)
    H = np.column_stack([1.0 / (1 + 0.3j * om), 1j * om / (1 + 0.1j * om) ** 2])
    Phi = G.dryden_psd(om, 50.0, 1.0, 100.0)
    A = np.sqrt(G.spectral_moments(om, np.abs(H) ** 2 * Phi[:, None])[0])
    m0, m1 = (G.matched_filter(om, H, Phi, i, 2.0) for i in (0, 1))
    for i, m in ((0, m0), (1, m1)):
        assert m["peak"] == pytest.approx(2.0 * A[i], rel=1e-4)
        assert m["y"][:, i].max() == pytest.approx(m["peak"], rel=1e-3)
        assert m["t"][np.argmax(m["y"][:, i])] == pytest.approx(m["t0"], abs=0.02)
    assert np.abs(m1["y"][:, 0]).max() < m0["peak"] and np.abs(m0["y"][:, 1]).max() < m1["peak"]
    # reciprocity of the correlated loads: rho_01 = rho_10
    k0 = np.argmin(abs(m0["t"] - m0["t0"]))
    assert m0["y"][k0, 1] / m1["peak"] == pytest.approx(m1["y"][k0, 0] / m0["peak"], abs=1e-3)


def test_matched_filter_route_agrees_with_continuous_turbulence_and_time_integration(tmp_path):
    c = run(tmp_path, "c", mode="continuous", turbulence_duration=1.0)
    m = run(tmp_path, "m", mode="matched_filter")
    assert set(m["matched_filter"]) == {"root.Fz", "root.Mx", "root.My"}
    for k, r in m["matched_filter"].items():
        assert r["peak"] == pytest.approx(c["design_increment"][k], rel=3e-3)
        assert r["time_integration_peak"] == pytest.approx(r["peak"], rel=1e-3)
    one = run(tmp_path, "o", mode="matched_filter", matched_loads="root.Mx")      # the parser lower-cases list values
    assert set(one["matched_filter"]) == {"root.Mx"}


@pytest.mark.parametrize("shape", [{}, {"gust_shape": "sine"}, {"gust_shape": "sharp", "gust_velocity": 5.0}])
def test_direct_gust_agrees_with_the_state_space(tmp_path, shape):
    """Two solutions of one model (time integration of the rational fit, Fourier transform of the tabulated GAFs)."""
    kv = dict(mode="discrete", gust_gradients="10, 60, 3", gust_refine=0, nlag=6, **shape)
    a, b = run(tmp_path, "a", **kv), run(tmp_path, "b", gust_method="direct", **kv)
    assert b["gust_method"] == "direct"
    for k in ("root.Fz", "root.Mx", "root.My"):
        assert b["peak"][k] == pytest.approx(a["peak"][k], rel=0.03)


def test_direct_gust_free_flying(tmp_path):
    kv = dict(structure="demo_aircraft", velocity=60.0, mode="discrete", gust_gradients="10, 60, 2", gust_refine=0,
              station1="root, 0.0, 0.05, 0.0, 0.0, 1.0, 0.0", nmodes=4)
    a, b = run(tmp_path, "a", **kv), run(tmp_path, "b", gust_method="direct", **kv)
    for k in ("root.Mx", "etadd:plunge", "eta:plunge"):
        assert b["peak"][k] == pytest.approx(a["peak"][k], rel=0.05), k


def test_direct_gust_refuses_an_unstable_aircraft(tmp_path):
    with pytest.raises(AssertionError, match="unstable"):
        run(tmp_path, "u", mode="discrete", gust_method="direct", velocity=200.0)
