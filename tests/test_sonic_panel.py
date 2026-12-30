"""Panels at Mach 1 exactly (aero_method sonic, flaap.aero.sonic_panel) and their use by the launcher."""
import numpy as np
import pytest
from scipy.integrate import quad

from flaap.aero.sonic_panel import SonicPanel, sonic_edge_functions, sonic_mesh, sonic_requirements
from flaap.aero.supersonic_panel import SupersonicPanel, panel_mesh
from flaap.geometry import Surface, build_mesh
from flaap.launcher.parser import parse_text
from flaap.launcher.specs import resolve


def _lift(mesh, D, w):
    cp = np.linalg.solve(D, np.asarray(w, complex))
    area = np.abs(mesh.area)
    return (cp * area).sum() / area.sum()


@pytest.mark.parametrize("X, r, nu", [(1.0, 0.5, 2.0), (0.1, 0.05, 1.0), (0.05, 0.3, 1.0), (1.0, 3.0, 3.0), (6.0, 0.4, 5.0)])
def test_edge_functions_against_direct_integration(X, r, nu):
    """P1, P2 = integrals over u from u0 to infinity, done here on the path u = u0 + tail with the oscillating tail
    integrated by parts through a complex detour that starts beyond the stationary point."""
    s = r * r
    u0 = nu * s / (2 * X)

    def F(u):
        x = X * u0 / u
        return (1 - np.exp(-1j * nu * (X - x))) / (1j * nu) * np.exp(-0.5j * nu * x)

    um = max(u0, np.sqrt(nu * nu * s / 4)) + 30.0             # real axis up to um, then u = um - i v

    def path(p):
        f = lambda u: F(u) * u ** p * np.exp(-1j * u)
        cq = lambda g, a, b: (quad(lambda t: g(t).real, a, b, limit=800, epsabs=1e-12)[0]
                              + 1j * quad(lambda t: g(t).imag, a, b, limit=800, epsabs=1e-12)[0])
        return cq(f, u0, um) + cq(lambda t: -1j * f(um - 1j * t), 0.0, 45.0)

    P1, P2 = sonic_edge_functions(np.array([X]), np.array([r]), nu)[:2]
    assert abs(np.ravel(P1)[0] - 2j * path(0)) < 1e-7 * max(1.0, abs(2 * path(0)))
    assert abs(np.ravel(P2)[0] - 4 * path(1)) < 1e-6 * max(1.0, abs(4 * path(1)))


def test_steady_lift_tends_to_jones_slender_wing():
    """CL_alpha = pi AR / 2 (Jones, NACA Rep. 835), approached at first order in the strip width."""
    err = []
    for n in (6, 12):
        m = sonic_mesh(build_mesh([Surface("w", [0, 0, 0], 1.0, [0.0, 0.5, 0], 1.0, n, n)], symmetry="symmetric"))
        err.append(abs(_lift(m, SonicPanel(m).aic(0.0, 0.5), -np.ones(m.n))) / (np.pi / 2) - 1)
    assert 0 < err[1] < 0.6 * err[0] < 0.06


def test_two_dimensional_sonic_plunge():
    """Mid strip of a 40-chord wing against the closed-form two-dimensional potential at M = 1."""
    k, nu = 0.5, 1.0

    def cint(f, a, b):
        return quad(lambda x: f(x).real, a, b)[0] + 1j * quad(lambda x: f(x).imag, a, b)[0]

    dphi = lambda x: 2 * cint(lambda s: 2 * np.exp(-0.5j * nu * s * s), 0, np.sqrt(x)) / np.sqrt(2j * np.pi * nu)
    exact = 2 * (dphi(1.0) + 1j * nu * cint(dphi, 0, 1))
    m = sonic_mesh(build_mesh([Surface("w", [0, 0, 0], 1.0, [0, 20.0, 0], 1.0, 10, 10)], symmetry="symmetric"))
    cp = np.linalg.solve(SonicPanel(m).aic(k, 0.5), -np.ones(m.n, complex))
    mid = np.abs(m.colloc[:, 1]) < 2.01
    assert abs(cp[mid].mean() - exact) < 0.04 * abs(exact)


@pytest.mark.parametrize("k", [0.1, 0.5])
def test_continuous_with_the_supersonic_panels(k):
    b, base = 0.28, build_mesh([Surface("w", [0, 0, 0], 0.56, [0.8, 0.76, 0], 0.37, 8, 8)], symmetry="symmetric")
    m1, m2 = sonic_mesh(base), panel_mesh(base, mach=1.001, control=0.85)
    w = lambda m: -(1 + 1j * k / b * m.colloc[:, 0])
    a, c = _lift(m1, SonicPanel(m1).aic(k, b), w(m1)), _lift(m2, SupersonicPanel(m2, 1.001).aic(k, b), w(m2))
    assert abs(a - c) < 0.005 * abs(c)


def test_supersonic_class_still_refuses_mach_one():
    base = build_mesh([Surface("w", [0, 0, 0], 1.0, [0, 1.0, 0], 1.0, 4, 4)], symmetry="symmetric")
    with pytest.raises(ValueError):
        SupersonicPanel(sonic_mesh(base), 1.0)


def test_requirements_name_a_coarse_mesh():
    m = sonic_mesh(build_mesh([Surface("w", [0, 0, 0], 1.0, [0, 1.0, 0], 1.0, 3, 3)], symmetry="symmetric"))
    assert not sonic_requirements(m, kmax=0.1, bref=0.5)
    assert [c for _l, c, _m in sonic_requirements(m, kmax=20.0, bref=0.5)] == ["CFG-SONIC-001"]


BASE = """model flutter
mode pk
structure goland
symmetry symmetric
velocities 50, 400, 36
nchord 6
nspan 8
k_list 0.0001, 0.1, 0.3, 0.6
"""


def _codes(text):
    vals, rep = resolve(parse_text(BASE + text))
    return {(d.code, d.severity.name) for d in rep.diagnostics}


def test_rules():
    assert ("CFG-AUTO-001", "NOTICE") in _codes("mach 1.0\n")
    assert not any(s == "ERROR" for _c, s in _codes("mach 1.0\n") | _codes("mach 1.0\naero_method sonic\n"))
    assert ("CFG-RANGE-003", "ERROR") in _codes("mach 0.9\naero_method sonic\n")
    assert ("CFG-RANGE-003", "ERROR") in _codes("mach 1.0\naero_method zona7\n")
    assert ("CFG-RANGE-002", "ERROR") in _codes("mach 1.0\naero_method dlm\n")
    assert not any(s == "ERROR" for _c, s in _codes("mach 0.9\nmach_list 0.9, 1.0, 1.1\n"))
    assert ("CFG-ROUTE-003", "ERROR") in _codes("mach 1.0\naero_method sonic\nmach_list 0.9, 1.0\n")


def test_flutter_run_and_mach_list_give_the_same_table(tmp_path):
    from flaap.launcher import run_config
    from flaap.io.results_txt import read_result
    for name, extra in (("one", "mach 1.0\n"), ("list", "mach 0.9\nmach_list 0.9, 1.0, 1.1\n")):
        cfg = tmp_path / f"config_{name}.txt"
        cfg.write_text(BASE + extra + f"plots false\noutput_dir {(tmp_path / name).as_posix()}\n")
        run_config(str(cfg))
    one = read_result(tmp_path / "one" / "results.txt")["summary"]
    rows = (tmp_path / "list" / "curves_machlist_pk.txt").read_text(encoding="utf-8").splitlines()
    i = next(j for j, s in enumerate(rows) if s.split()[:2] == ["mach", "density"])
    col = rows[i].split().index("V_f")
    at_1 = next(s.split() for s in rows[i + 1:] if s.split() and s.split()[0] in ("1", "1.0"))
    assert "Sonic panel GAF table" in (tmp_path / "one" / "log.txt").read_text(encoding="utf-8")
    assert abs(float(at_1[col]) - one["flutter_pk_boundary"]["V_tas"]) < 1e-3 * one["flutter_pk_boundary"]["V_tas"]
