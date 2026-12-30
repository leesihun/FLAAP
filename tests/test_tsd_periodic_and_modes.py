"""Numerical verification independent of the experimental target values."""
import numpy as np
import pytest
from flaap.geometry import Surface
from flaap.aero.tsd import TSDSolver, naca4_thickness
from flaap.aero.tsd_lifting import LiftingTSDSolver
from flaap.aero.tsd_periodic import _basis, _remainder, periodic_pitch
from flaap.structures.wing_modes import section_modes, match_families


def small(cls=TSDSolver, **kw):
    surface = Surface("wing", (0., 0., 0.), 1., (.2, 1.8, 0.), .7)
    return cls(surface, .67, naca4_thickness(.06), nchord=9, nspan=4, nz=7,
               n_up=4, n_down=4, n_out=4, flux_scheme='eo', **kw)


@pytest.mark.parametrize('coefficients', ['classic', 'ames', 'nlr'])
def test_spatial_tangent(coefficients):
    s = small(coefficients=coefficients)
    rng = np.random.default_rng(440)
    # Includes both signs of the local streamwise derivative.
    base, d = rng.normal(size=(2, s.N))*.025
    def residual(phi):
        f, _, _ = s._flux_divergence(s.Du @ phi/s.b_uf, None)
        return s.Vfac_u*f + s.Llin @ phi + s._span_flux(phi)
    h = 1.e-6
    diff = (residual(base+h*d)-residual(base-h*d))/(2*h)
    tangent = s._unsteady_x(base, None, s, 0.)+s._linear_spatial(base)
    np.testing.assert_allclose(tangent @ d, diff, atol=2.e-8, rtol=1.e-6)
    assert s._flux(np.array([-s.sonic_cp/2]))[1][0] == pytest.approx(0.)
    if coefficients != "classic":
        assert np.linalg.norm(s._span_flux(base)) > 1.e-5


@pytest.mark.parametrize("coefficients", ["ames", "nlr"])
def test_lifting_zero_frequency_is_steady_sensitivity(coefficients):
    s = small(LiftingTSDSolver, alpha_deg=2., coefficients=coefficients)
    s.steady(tol=1.e-11)
    def pitch(x, y):
        return .3-x, -np.ones_like(x)
    upper, lower = s.unsteady_surfaces(0., .5, pitch)
    h = 1.e-5
    cp = []
    for a in (2.+np.degrees(h), 2.-np.degrees(h)):
        s.set_alpha(a)
        st = s.steady(tol=1.e-11)
        assert st.converged
        cp.append(np.stack([st.cp, st.cp_lower]))
    np.testing.assert_allclose([upper, lower], (cp[0]-cp[1])/(2*h), atol=1.e-6, rtol=1.e-5)
    assert np.isfinite(s.unsteady(.1, .5, pitch)).all()


def test_phase_projection_and_split_remainder():
    s = small()
    synth, analysis = _basis(3, 16)
    x = np.array([2, 3-2j, 1j, -3])
    np.testing.assert_allclose((x @ synth).real @ analysis, x, atol=1.e-13)
    base = np.array([-.1, -.5*s.sonic_cp, .9])
    delta = np.array([[.01, .9], [-.02, .03], [-.8, 1.]])
    full, split = _remainder(s, base, delta)
    def dec(p):
        return -.5*s.beta_x*np.maximum(p+.5*s.sonic_cp, 0.)**2
    a = base[:, None]
    np.testing.assert_allclose(split, dec(a+delta)-dec(a)-np.minimum(s._flux(a)[1], 0.)*delta)
    np.testing.assert_allclose(full, s._flux(a+delta)[0]-s._flux(a)[0]-s._flux(a)[1]*delta)


def test_periodic_pitch_linear_limit_and_second_harmonic():
    s = small(LiftingTSDSolver, alpha_deg=1.)
    original = s.steady()
    def pitch(x, y):
        return .3-x, -np.ones_like(x)
    u, l = s.unsteady_surfaces(.1, .5, pitch)
    powers = []
    for amp in (.01, .02):
        result = periodic_pitch(s, .1, .5, .3, amp, order=2, phases=12, tol=1.e-8, reuse_lu=(amp == .02))
        assert result.history[-1] <= 1.e-8
        np.testing.assert_allclose(result.upper[1]/np.radians(amp), u, rtol=1.e-4, atol=1.e-5)
        np.testing.assert_allclose(result.lower[1]/np.radians(amp), l, rtol=1.e-4, atol=1.e-5)
        powers.append(np.linalg.norm(result.upper[2]))
    assert powers[1]/powers[0] == pytest.approx(4., rel=1.e-3)
    assert s.mean_flow is original
    with pytest.raises(RuntimeError, match="unconverged"):
        periodic_pitch(s, .1, .5, .3, 1., tol=1.e-13, maxiter=1)
    with pytest.raises(ValueError):
        periodic_pitch(s, .1, .5, .3, 1., order=2, phases=5)


def test_modes_by_shape_independent_of_sign_scale_and_number():
    xyz = np.array([[.25, 3., 0.], [.25, 1., 0.], [.25, 2., 0.]])
    shapes = np.zeros((3, 6, 4))
    shapes[:, 0, 0] = 1.
    shapes[:, 2, 1] = [1., 2., 4.]
    shapes[:, 4, 2] = [1., -3., -2.]
    shapes[:, 2, 2] = .25*shapes[:, 4, 2]
    desc = section_modes(xyz, shapes*[1., -2., -1.e-8, 1.], x_le=0., chord=1.)
    assert desc[0]["family"] == "chordwise"
    assert desc[3]["family"] == "unobserved"
    assert desc[2]["shares"]["torsion"] == pytest.approx(1.)
    assert list(match_families(desc, [("bending", 1), ("torsion", 2)])) == [1, 2]
    with pytest.raises(ValueError):
        match_families(desc+[desc[2]], [("torsion", 2)])
    with pytest.raises(ValueError):
        match_families(desc, [("torsion", 1)])


def test_launcher_pitch_and_fail_closed(tmp_path):
    from flaap.launcher import run_config
    from flaap.launcher.main import preflight, Severity
    cfg = tmp_path/"pitch.txt"
    text = """model tsd
mode steady
surface1 test, 0, 0, 0, 1, 0, 2, 0, 1, 6, 5
alpha 2
mach .6
tsd_thickness naca0012
tsd_nx 10
tsd_ny 5
tsd_nz 8
tsd_flux_scheme eo
tsd_pitch_k 0.1
tsd_pitch_deg 0.2
tsd_pitch_axis_x 0.3
tsd_pitch_reuse_lu true
plots false
verbose false
"""
    cfg.write_text(text)
    out = tmp_path/"periodic"
    run = run_config(cfg, output_dir=out, verbose=False)
    assert run["status"] == "ok", run.get("error")
    with np.load(out/"tsd_periodic.npz") as d:
        assert d["cp_upper"].shape == d["cp_lower"].shape == (3, 5, 10)
        assert d["residuals"][-1] < 1.e-6
        assert d["bref"] == .5 and d["amplitude_deg"] == .2
        np.testing.assert_array_equal(d["harmonic"], [0, 1, 2])
    for coeff in ("ames","nlr"):
        cfg.write_text(text+f"tsd_coefficients {coeff}\n")
        assert preflight(cfg)[2].count(Severity.ERROR) == 0
        out = tmp_path/coeff
        run = run_config(cfg, output_dir=out, verbose=False)
        assert run["status"] == "ok", run.get("error")
        with np.load(out/"tsd_periodic.npz") as d:
            assert str(d["coefficients"]) == coeff
            assert d["residuals"][-1] < 1.e-6
    for invalid in (text.replace("tsd_pitch_k 0.1", ""),
                    text+"tsd_pitch_order -1\n", text.replace("eo", "murman"),
                    text+"alphas 1,2,2\n", text+"tsd_coefficients bogus\n"):
        cfg.write_text(invalid)
        assert preflight(cfg)[2].count(Severity.ERROR) > 0
    # order 0: the small-amplitude response, close to the first harmonic of the 0.2 deg solution
    cfg.write_text(text + "tsd_pitch_order 0\n")
    out = tmp_path/"linear"
    run = run_config(cfg, output_dir=out, verbose=False)
    assert run["status"] == "ok", run.get("error")
    with np.load(out/"tsd_periodic.npz") as d, np.load(tmp_path/"periodic"/"tsd_periodic.npz") as p:
        np.testing.assert_array_equal(d["harmonic"], [0, 1])
        for side in ("cp_upper", "cp_lower"):
            assert np.linalg.norm(d[side][1]-p[side][1]) < 2.e-3*np.linalg.norm(p[side][1])
    # the pressures are also written as text, for Studio
    names = sorted(f.name for f in out.glob("curves_tsd_pitch_y*.txt"))
    assert names[0] == "curves_tsd_pitch_y01.txt" and names[-1] == "curves_tsd_pitch_y05.txt"


def test_pml_damps_outgoing_waves_on_both_sides():
    s = small()
    x, y, z = s._pml_coords()
    # exp(+i omega t), outgoing phase -k * distance in each outward direction.
    assert x[0].imag > 0 and y[-1].imag < 0 and z[-1].imag < 0
    for distance in (-x[::-1], y, z):
        amplitude = np.abs(np.exp(-.25j * distance))
        assert np.all(np.diff(amplitude) <= 1.e-14)
        assert amplitude[0] == pytest.approx(1.) and amplitude[-1] < .95
    np.testing.assert_array_equal(x.real,s.u)
    np.testing.assert_array_equal(x.imag[s.iw0:],0.)


@pytest.mark.parametrize("coeff",["ames","nlr"])
def test_periodic_span_flux_is_projection_of_full_nonlinear_balance(coeff):
    from flaap.aero.tsd_periodic import _transverse_remainder
    s = small(coefficients=coeff,pml=False)
    rng = np.random.default_rng(879)
    base = .005*rng.standard_normal(s.N)
    phasors = .001*(rng.normal(size=(s.N,4))+1j*rng.normal(size=(s.N,4)))
    phasors[:,0] = phasors[:,0].real
    synthesis, analysis = _basis(3,19)
    actual = _transverse_remainder(s,[s]*4,phasors,synthesis,analysis)
    R = s._linear_spatial(base)-s.Llin
    d = (phasors@synthesis).real
    expected = np.column_stack([s._span_flux(base+x)-s._span_flux(base)-R@x for x in d.T])@analysis
    np.testing.assert_allclose(actual,expected,rtol=1.e-9,atol=1.e-14)
    assert np.linalg.norm(actual)>1.e-9


@pytest.mark.parametrize("coeff",["ames","nlr"])
def test_periodic_modified_flux_returns_linear_pitch_and_second_harmonic(coeff):
    s = small(LiftingTSDSolver,alpha_deg=1.,coefficients=coeff)
    s.steady()
    u,l=s.unsteady_surfaces(.1,.5,lambda x,y:(.3-x,-np.ones_like(x)))
    amplitudes=[]
    for amp in (.01,.02):
        res=periodic_pitch(s,.1,.5,.3,amp,order=2,phases=12,tol=1.e-8,reuse_lu=(amp==.02))
        assert res.history[-1]<1.e-8
        for arr,linear in [(res.upper,u),(res.lower,l)]:
            np.testing.assert_allclose(arr[1]/np.deg2rad(amp),linear,rtol=1.e-4,atol=1.e-5)
        amplitudes.append(np.linalg.norm(res.lower[2]))
    assert amplitudes[1]/amplitudes[0]==pytest.approx(4.,rel=1.e-3)
