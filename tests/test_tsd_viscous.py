"""Boundary layer of the TSD solvers (aero.tsd_viscous): closure, coupling, linearisation, config keys, result files."""
import numpy as np
import pytest

from flaap.aero.tsd import TSDSolver, naca4_thickness
from flaap.aero.tsd_lifting import LiftingTSDSolver
from flaap.aero.tsd_viscous import Closure, ViscousOptions
from flaap.geometry import Surface
from flaap.io.results_txt import read_result
from flaap.launcher import run_config
from flaap.launcher.main import preflight

WING = Surface(name="w", root_le=(0, 0, 0), tip_le=(0.3, 2.0, 0), root_chord=1.0, tip_chord=0.7, nchord=4, nspan=4)


def _solver(alpha, mach, visc=ViscousOptions(1e7), single=False):
    kw = dict(nchord=24, nspan=6, n_up=8, n_down=8, n_out=5, nz=12, flux_scheme="eo", viscous=visc)
    if single:
        return TSDSolver(WING, mach, naca4_thickness(0.12), **kw)
    return LiftingTSDSolver(WING, mach, naca4_thickness(0.12), alpha_deg=alpha, **kw)


def _pitch(x, y):
    return -(x - 0.25), -np.ones_like(x)


def test_flat_plate_follows_the_power_law():
    """Closure alone, marched along a flat plate from x = 0 with theta = 320 / Re: skin friction within 6 % of the 1/7
    power law 0.0592 Re_x^-0.2 where the layer is developed."""
    re_ = 1e7
    cl = Closure(0.01, re_)
    wake = np.zeros((), bool)
    q = np.array([float(a) for a in cl.flat_plate(np.array(320 / re_))])
    n = 5000
    for i in range(n):
        q = q + np.asarray(cl.rates(*q, 0.0, wake)[0]) / n
    cf = float(cl.friction(q[0], q[1], 0.0, wake)[0])
    assert cf == pytest.approx(0.0592 * re_ ** -0.2, rel=0.06)


def test_lift_tends_to_the_inviscid_value_with_the_reynolds_number():
    cl = [_solver(2.0, 0.5, ViscousOptions(r)).steady().CL for r in (1e6, 1e7, 1e10)]
    inv = _solver(2.0, 0.5, None).steady().CL
    assert cl[0] < cl[1] < cl[2] < inv
    assert (inv - cl[2]) < 0.2 * (inv - cl[0])


def test_layer_lowers_the_lift():
    v, i = _solver(1.5, 0.8).steady(), _solver(1.5, 0.8, None).steady()
    assert v.converged and v.viscous.converged
    assert v.CL < i.CL
    assert v.shock_upper[0] <= i.shock_upper[0]      # the shock moves by whole cells of this coarse grid
    assert i.viscous is None


@pytest.mark.parametrize("mach, alpha", [(0.5, 2.0), (0.8, 1.5)])
def test_quasi_steady_limit_is_the_derivative_of_the_steady_solution(mach, alpha):
    d = 2e-3
    p, m = (_solver(alpha + e, mach).steady() for e in (d, -d))
    fd = ((p.cp_lower - p.cp) - (m.cp_lower - m.cp)) / np.radians(2 * d)
    s = _solver(alpha, mach)
    s.steady()
    un = s.unsteady(0.0, 0.5, _pitch)
    assert np.abs(un.real - fd).max() < 1e-4 * np.abs(fd).max()
    assert np.abs(un.imag).max() < 1e-9 * np.abs(fd).max()


def test_single_field_and_two_field_solvers_agree_for_a_symmetric_mean_flow():
    a, b = _solver(0.0, 0.8), _solver(0.0, 0.8, single=True)
    sa, sb = a.steady(), b.steady()
    assert np.allclose(sa.cp, sb.cp, atol=1e-8)
    ua, ub = a.unsteady(0.2, 0.5, _pitch), b.unsteady(0.2, 0.5, _pitch)
    assert np.abs(ua - ub).max() < 1e-7 * np.abs(ub).max()


BASE = """model tsd
mode steady
symmetry symmetric
surface1 wing, 0,0,0, 1.0, 0.3,2.0,0, 0.7, 6, 6
mach {mach}
alpha {alpha}
tsd_thickness naca0012
tsd_flux_scheme eo
tsd_nx 24
tsd_ny 6
tsd_nz 12
"""


def _cfg(tmp_path, more, mach=0.8, alpha=1.0):
    p = tmp_path / "c.txt"
    p.write_text(BASE.format(mach=mach, alpha=alpha) + more)
    return p


def _found(p, code):
    return [d for d in preflight(p)[-1].diagnostics if d.code == code]


def test_config_rules(tmp_path):
    ds = _found(_cfg(tmp_path, "tsd_transition 0.1\n"), "CFG-TSD-015")
    assert [d.field for d in ds] == ["tsd_transition"]
    assert _found(_cfg(tmp_path, "tsd_reynolds 1e5\n"), "CFG-TSD-016")
    ok = preflight(_cfg(tmp_path, "tsd_reynolds 1e7\ntsd_transition 0.1\n"))[-1]
    assert not [d for d in ok.diagnostics if "tsd_reynolds" in (d.field or "") or d.code.startswith("CFG-TSD-01")]
    ds = _found(_cfg(tmp_path, "tsd_reynolds 1e7\ntsd_pitch_k 0.1\ntsd_pitch_deg 1\ntsd_pitch_axis_x 0.25\n"), "CFG-TSD-015")
    assert ds and ds[0].field == "tsd_pitch_order"
    assert not _found(_cfg(tmp_path, "tsd_reynolds 1e7\ntsd_pitch_k 0.1\ntsd_pitch_deg 1\ntsd_pitch_axis_x 0.25\n"
                                     "tsd_pitch_order 0\n"), "CFG-TSD-015")


def test_small_pitch_with_the_layer(tmp_path):
    """The launcher gives the layer's own pitch response: it differs from the inviscid one, and a slow oscillation
    has the lift slope of the steady viscous flow."""
    pitch = "tsd_pitch_k 1e-4\ntsd_pitch_deg 0.5\ntsd_pitch_axis_x 0.25\ntsd_pitch_order 0\n"
    jump = {}
    for name, extra in (("visc", "tsd_reynolds 1e7\n"), ("inv", "")):
        run = run_config(_cfg(tmp_path, extra + pitch), output_dir=tmp_path / name, verbose=False)
        assert run["status"] == "ok", run.get("error")
        with np.load(tmp_path / name / "tsd_periodic.npz") as d:
            jump[name] = (d["cp_lower"][1] - d["cp_upper"][1]).real
    assert 0.5 < jump["visc"].sum() / jump["inv"].sum() < 0.99


def test_run_writes_the_layer(tmp_path):
    out = tmp_path / "out"
    run_config(_cfg(tmp_path, "tsd_reynolds 1e7\n"), output_dir=out, verbose=False)
    r = read_result(out / "results.txt")
    s = r.get("summary", r)
    assert s["tsd_reynolds"] == 1e7 and s["tsd_reynolds_length"] == pytest.approx(1.0)
    assert s["tsd_separated_span_percent"] == 0
    d = read_result(out / "tsd_steady.txt")
    b = d["boundary_layer"]
    assert set(b) == {"dstar", "theta", "hbar", "cf", "dstar_lower", "theta_lower", "hbar_lower", "cf_lower"}
    assert np.shape(b["dstar"]) == np.shape(d["cp"])
    up = np.asarray(b["dstar"], float)
    assert np.all(up > 0) and np.all(up[:, -1] > up[:, 2])      # grows towards the trailing edge
    assert np.all(up[:, -1] < 0.05)                             # metres on a 1 m chord


def test_a_flow_without_a_coupled_solution_is_refused():
    s = _solver(1.5, 0.8, ViscousOptions(1e7, maxiter=2))
    st = s.steady()
    assert not st.converged and not st.viscous.converged
    with pytest.raises(Exception, match="boundary layer"):
        s.require_converged_mean_flow()
