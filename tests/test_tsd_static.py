"""TSD mean flow on the statically deformed wing (tsd_static_q)."""
from types import SimpleNamespace

import numpy as np
import pytest

from flaap.aero.tsd_lifting import LiftingTSDSolver
from flaap.aero.tsd_static import StaticDivergence, deformed_mean_flow, divergence_q
from flaap.geometry import Surface, build_mesh
from flaap.io.results_txt import read_result
from flaap.launcher import run_config
from flaap.launcher.aero_db import _section_hash
from flaap.launcher.main import preflight

# bending, and nose-up twist about the mid chord (behind the lift): h(x, y) -> (h, dh/dx)
FUNCS = [lambda x, y: (y * y + 0 * x, 0 * x * y),
         lambda x, y: (-(x - 0.5 - 0.2 * y) * y, -y + 0 * x)]
K = np.diag([4.0e4, 3.0e4])


def solver(thickness=None, mach=0.6, alpha=1.0):
    wing = Surface("w", (0, 0, 0), 1.0, (0.6, 2.0, 0), 0.6)
    return LiftingTSDSolver(wing, mach, thickness, nchord=16, nspan=8, nz=12, alpha_deg=alpha, verbose=False)


def rigid(sol):
    sol.steady()
    return sol.steady_forces(FUNCS), sol.generalized_forces(0.0, 0.5, FUNCS)[0].real


def test_flat_wing_equals_the_closed_form():
    sol = solver()
    F, Q0 = rigid(sol)
    qd = divergence_q(K, Q0)
    q = 0.4 * qd
    s = deformed_mean_flow(sol, FUNCS, K, q, bref=0.5)
    assert s.converged and s.iterations <= 4
    assert s.eta == pytest.approx(np.linalg.solve(K / q - Q0, F), rel=1e-3)
    assert s.q_divergence == pytest.approx(qd, rel=5e-3)       # the finite incidence changes it a little
    assert s.CL > s.CL_undeformed > 0 and s.twist_deg[-1] > 0


def test_transonic_shape_is_an_equilibrium_from_any_start():
    def sol():
        return solver(lambda x: 0.16 * x * (1 - x), 0.88)
    a = sol()
    s = deformed_mean_flow(a, FUNCS, K, 3000.0, bref=0.5)
    assert s.converged
    assert K @ s.eta == pytest.approx(3000.0 * a.steady_forces(FUNCS), rel=1e-4)
    t = deformed_mean_flow(sol(), FUNCS, K, 3000.0, bref=0.5, eta0=1.5 * s.eta)
    assert t.eta == pytest.approx(s.eta, rel=1e-4)


def test_pressure_above_divergence_is_refused():
    sol = solver()
    qd = divergence_q(K, rigid(sol)[1])
    with pytest.raises(StaticDivergence) as err:
        deformed_mean_flow(solver(), FUNCS, K, 1.2 * qd, bref=0.5)
    assert err.value.q_divergence == pytest.approx(qd, rel=1e-3)
    with pytest.raises(ValueError, match="clamped"):
        deformed_mean_flow(solver(), FUNCS, np.diag([0.0, 1.0]), 100.0)


HEAD = """model tsd
mode {mode}
title static
structure agard445
symmetry symmetric
nmodes 3
mach 0.80
tsd_thickness naca65a004
tsd_nx 12
tsd_ny 6
tsd_nz 10
figures false
output_dir out
"""


def config(tmp_path, mode, extra):
    p = tmp_path / "case.txt"
    p.write_text(HEAD.format(mode=mode) + extra, encoding="utf-8")
    return p


def codes(path):
    return {(d.code, d.field) for d in preflight(path)[-1].diagnostics if d.severity.name != "INFO"}


def test_steady_sweep_and_gaf(tmp_path):
    out = run_config(config(tmp_path, "steady", "alphas 0 2 3\ntsd_static_q 3000\n"), verbose=False)
    sm = read_result(tmp_path / "out" / "results.txt")["summary"]
    twist, cl, cl0 = sm["tsd_static_tip_twist_deg"], sm["CL"], sm["tsd_static_CL_undeformed"]
    assert twist[0] == 0 and twist[2] < twist[1] < 0                   # a swept wing washes out
    assert 0 < cl[1] < cl0[1] and cl[2] == pytest.approx(2 * cl[1], rel=0.05)
    assert (tmp_path / "out" / "curves_tsd_static_twist.txt").is_file() and out is not None
    run_config(config(tmp_path, "gaf", "alpha 1\ntsd_static_q 3000\nk_list 0.0 0.2\n"), verbose=False)
    sm = read_result(tmp_path / "out" / "results.txt")["summary"]
    assert sm["tsd_static_tip_twist_deg"] == pytest.approx(twist[1], rel=1e-3)


def test_pressure_above_divergence_names_the_key(tmp_path):
    text = HEAD.replace("structure agard445", "structure goland").replace("0.80", "0.30")
    p = tmp_path / "case.txt"
    p.write_text(text.format(mode="steady") + "alpha 1\ntsd_static_q 90000\n", encoding="utf-8")
    run_config(p, verbose=False)
    res = read_result(tmp_path / "out" / "results.txt")
    assert res["error_field"] == "tsd_static_q" and "diverges" in str(res["error"])


def test_rules(tmp_path):
    bad = ("CFG-TSD-017", "tsd_static_q")
    assert bad not in codes(config(tmp_path, "gaf", "alpha 1\ntsd_static_q 3000\n"))
    assert bad in codes(config(tmp_path, "gaf", "tsd_static_q 3000\n"))                    # no lift: a warning
    assert not preflight(config(tmp_path, "gaf", "tsd_static_q 3000\n"))[-1].has_errors()
    assert any(f == "tsd_static_q" for _, f in codes(config(tmp_path, "gaf", "alpha 1\ntsd_static_q -5\n")))
    assert ("CFG-KEY-003", "nmodes") in codes(config(tmp_path, "steady", "alpha 1\n"))     # modes without the key
    planform = tmp_path / "wing.txt"
    planform.write_text("model tsd\nmode steady\nmach 0.8\nsymmetry symmetric\nalpha 1\ntsd_static_q 3000\n"
                        "surface1 wing 0 0 0 1.0 0.6 2.0 0 0.6 8 8\noutput_dir out\n", encoding="utf-8")
    assert bad in codes(planform)


def test_stored_tables_know_the_shape():
    mesh = build_mesh([Surface("w", (0, 0, 0), 1.0, (0.6, 2.0, 0), 0.6, nchord=2, nspan=2)], "symmetric")

    def h(k=1.0, **v):
        return _section_hash(SimpleNamespace(values={"aero_method": "tsd", "tsd_thickness": "naca0004", "alpha": 1.0, **v},
                                             K=k * np.eye(2), extra={}, mach=0.8, bref=0.5, mesh=mesh, modal=None))
    assert h() == h(k=2.0)
    assert len({h(), h(tsd_static_q=100.0), h(tsd_static_q=200.0), h(k=2.0, tsd_static_q=100.0)}) == 4
