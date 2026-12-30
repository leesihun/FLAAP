"""Numerical invariants behind the PAPA, Delft and BAH comparisons."""
import numpy as np
import pytest
from scipy import sparse

from flaap.aero.tsd import TSDSolver, naca4_thickness
from flaap.flutter_param import flight_columns
from flaap.geometry import Surface
from flaap.gust import spectral_moments
from flaap.loads_net import correlation_stats
from flaap.structures.membrane import equilibrate
from flaap.structures.strip_loads import transfer_strips


def test_nonuniform_linear_spectra():
    w = np.array([0., .03, .56, 1.99, 2.])
    # Over [0, 2], integral(w^2 * (2-w)) = 4/3.
    s = np.column_stack((2-w, w))
    m0, m2 = spectral_moments(w, s)
    np.testing.assert_allclose(m0, [2, 2])
    np.testing.assert_allclose(m2, [4/3, 4])
    sig, corr, n0, cov = correlation_stats(w, np.sqrt(s), np.ones(len(w)))
    np.testing.assert_allclose(sig**2, m0)
    np.testing.assert_allclose(n0, np.sqrt(m2/m0)/(2*np.pi))
    np.testing.assert_allclose(cov, cov.T)


@pytest.mark.parametrize("w, psd", [([0, 0], [1, 1]), ([0, 1], [0, -1]),
                                   ([-1, 2], [1, 1]), ([1, 2], [1, np.nan])])
def test_invalid_spectral_data(w, psd):
    with pytest.raises(ValueError):
        spectral_moments(w, psd)


def test_tunnel_speed_of_sound():
    c = flight_columns([154., 154.], [.1, .3], speed_of_sound=200)
    np.testing.assert_allclose(c['mach_flight'], [.77, .77])
    np.testing.assert_allclose(c['q'], .5*np.array([.1, .3])*154**2)
    with pytest.raises(ValueError):
        flight_columns([154.], .1, speed_of_sound=0.)


def test_strip_transfer_conserves_work_including_overhangs():
    rng = np.random.default_rng(154)
    x = np.array([[.3, 1., 0], [.5, 0., 1.]])
    p = np.array([[0., -.2, 0.], [1., .25, 2.], [2., 1.1, 1.]])
    f, m = rng.normal(size=(2, 3, 3))
    F = transfer_strips(x, p, f, m)
    np.testing.assert_allclose(F[:, :3].sum(0), f.sum(0))
    np.testing.assert_allclose((F[:, 3:] + np.cross(x, F[:, :3])).sum(0),
                               (m + np.cross(p, f)).sum(0))
    u = rng.normal(size=F.shape)
    work = 0.
    for i, t in enumerate([1., .75, 0.]):
        for j, a in enumerate([1-t, t]):
            v = u[j, :3] + np.cross(u[j, 3:], p[i]-x[j])
            work += a * (v @ f[i] + u[j, 3:] @ m[i])
    assert work == pytest.approx(np.sum(u*F))
    with pytest.raises(ValueError):
        transfer_strips(x[[0, 0]], p, f)


def test_skin_unilateral_energy():
    K = sparse.diags([5., 5.]).tocsc()
    B = sparse.eye(2, format='csr')*2.
    for retained, compression in [(0., -5.), (.25, -2.5), (1., -1.)]:
        u, info = equilibrate(K, [5., -5.], B, retention=retained)
        np.testing.assert_allclose(u, [1., compression])
        assert info['compressed'] == 1 and info['residual'] < 1.e-12
    assert equilibrate(K, [0., 0.], B)[1]['iterations'] == 0
    with pytest.raises(RuntimeError, match='residual'):
        equilibrate(K, [5., -5.], B, max_iter=1)


def _tsd(**kw):
    wing = Surface("wing", (0, 0, 0), 1., (.1, 2., 0), .8)
    return TSDSolver(wing, .77, naca4_thickness(.12), nchord=16, nspan=5, nz=12,
                     flux_scheme='eo', conservative_thickness=True, **kw)


def test_closed_thickness_no_net_flux():
    s = _tsd()
    rhs = s._thickness_rhs()
    assert np.linalg.norm(rhs) > 0.
    for j in range(s.nspan):
        i = s._node(np.arange(1, len(s.u)-1), j, 0)
        assert abs(rhs[i].sum()) < 1.e-13


def test_sonic_flux_derivative_matches_difference():
    s = _tsd()
    rng = np.random.default_rng(44)
    p = rng.uniform(-.3, .7, s.Du.shape[0])
    d = rng.normal(size=p.size)
    _, div, a = s._flux_divergence(p, None)
    assert np.any(a < 0.) and np.any(a > 0.)
    h = 1.e-7
    fd = (s._flux_divergence(p+h*d, None)[0]-s._flux_divergence(p-h*d, None)[0])/(2*h)
    np.testing.assert_allclose(div @ (a*d), fd, atol=2.e-8, rtol=2.e-7)

def test_follower_torque_and_units():
    from types import SimpleNamespace
    from flaap.structures.membrane import static_skin
    for length in (1., 1000.):
        # Rigid pitch theta drives lift, with no reciprocal torque.
        T = sparse.eye(12, format="csc")[:, [8, 10]]
        K = sparse.diags([2./length, 3.*length])
        fe = SimpleNamespace(ndof=12, info={}, nodes=np.array([[0., 0., 0.], [0., length, 0.]]),
                             reduced=lambda: (K, None, T), ind_dofs=np.array([8, 10]),
                             free=np.arange(2))
        op = sparse.csr_matrix((1, 12))
        J = sparse.csr_matrix(([4.], ([8], [10])), shape=(12, 12))
        F = np.zeros(12)
        F[10] = 3.*length
        u, info = static_skin(fe, F, op, load_jacobian=J)
        np.testing.assert_allclose(u[1, [2, 4]], [2.*length, 1.])
        assert info["residual"] < 1.e-12


def test_conservative_transonic_steady_and_unsteady():
    from flaap.aero.tsd import rigid_mode_funcs, cp_critical
    from flaap.aero.tsd_lifting import shock_positions
    wing = Surface("wing", (0, 0, 0), 1., (0, 2., 0), 1.)
    s = TSDSolver(wing, .77, naca4_thickness(.12), nchord=24, nspan=10, nz=22,
                  flux_scheme="eo", conservative_thickness=True)
    mean = s.steady()
    s.require_converged_mean_flow()
    xs, jump = shock_positions(s.wing_xi, mean.cp, cp_critical(.77, s.gamma, tsd=True))
    assert np.isfinite(xs).any() and np.nanmax(jump) > .05
    q = s.generalized_forces(.021, .5, rigid_mode_funcs(.5)[0])[0]
    assert np.isfinite(q).all() and s.last_linear_residual < 1.e-8


def test_open_edge_diagnostic():
    from types import SimpleNamespace
    from flaap.launcher.runner import _write_tsd_mean
    messages = []
    out = SimpleNamespace(log=messages.append, summary={}, data=lambda *args: None)
    wing = Surface("wing", (0, 0, 0), 1., (0, 2., 0), 1.)
    s = TSDSolver(wing, .5, lambda x: .01*x, nchord=12, nspan=4, nz=10,
                  conservative_thickness=True, flux_scheme="eo")
    st = s.steady()
    _write_tsd_mean(out, st, .5, s)
    assert any("blunt trailing edge" in m for m in messages)
    assert out.summary["tsd_thickness_source_integral"] == pytest.approx(.01)
