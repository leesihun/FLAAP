"""Moving bodies at M >= 1 (flaap.aero.supersonic_body): exact cone, limits, wing-body carry-over, symmetry."""
import numpy as np
import pytest

from flaap.aero import zona6 as z6
from flaap.aero.gaf import rigid_aero_modes
from flaap.aero.slender_body import SlenderZona6Model
from flaap.aero.sonic_panel import sonic_mesh
from flaap.aero.supersonic_body import AxisDoublet, BodyAxis, SupersonicBodyModel
from flaap.aero.supersonic_panel import SupersonicPanel, panel_mesh
from flaap.geometry import Surface, build_mesh


def _body(L, stations, centre=(0.0, 0.0, 0.0), n_circ=12, half=False, sym="none", nx=24):
    st = np.asarray(stations, float)
    x = np.unique(np.r_[np.linspace(0, L, nx + 1), st[:, 0]])
    bp = z6.body_from_table("b", centre, "circle", np.c_[x, np.interp(x, st[:, 0], st[:, 1])], L, 0, n_circ, half)
    bp.symmetry = sym
    return bp


def _wing(M, sym, r, s, cr, ct, xw, n, sweep=True):
    xt = xw + (cr - ct if sweep else 0.0)
    surfs = [Surface("r", (xw, r, 0), cr, (xt, s, 0), ct, nchord=n, nspan=n)]
    if sym == "none":
        surfs.append(Surface("l", (xt, -s, 0), ct, (xw, -r, 0), cr, nchord=n, nspan=n))
    m = build_mesh(surfs, sym)
    return sonic_mesh(m) if M == 1 else panel_mesh(m, "auto", mach=M)


def _wing_body(M, sym="symmetric", n=8, nc=12, r=0.3, s=1.0, cr=8.0, ct=1e-3, xw=4.0, L=12.01, ln=4.0,
               kinds=("alpha",), sweep=True):
    half = sym != "none"
    m = _wing(M, sym, r, s, cr, ct, xw, n, sweep)
    bp = _body(L, [[0, 0], [ln, r], [L, r]], n_circ=nc // 2 if half else nc, half=half, sym=sym)
    return SupersonicBodyModel(m, rigid_aero_modes(m, 0.0, kinds), bp, z6.rigid_body_modes(bp, 0.0, kinds), M, 1.0,
                               n_circ=nc), m


@pytest.mark.parametrize("slope", [0.05, 0.2, 0.3])
def test_cone_normal_force_is_the_exact_linear_value(slope):
    """Conical flow: Phi = c P, P = -(B^2 rho / 2) (t sqrt(t^2 - 1) - arccosh t), t = x / (B rho)."""
    M, B = 2.0, np.sqrt(3.0)
    ax = AxisDoublet([0.0, 1.0], [0.0, slope], M, 60)
    got = ax.load(ax.solve(0.0, -np.ones((len(ax.x), 1)))).sum().real / (np.pi * slope ** 2)

    def P(x, rho):
        t = x / (B * rho)
        return -B * B * rho / 2 * (t * np.sqrt(t * t - 1) - np.arccosh(t))
    h = 1e-6
    px, pr = (P(1 + h, slope) - P(1 - h, slope)) / 2 / h, (P(1, slope + h) - P(1, slope - h)) / 2 / h
    assert got == pytest.approx(-px / (pr - slope * px) / slope, rel=1e-5)


def test_high_frequency_is_piston_theory():
    """k -> infinity: p = 2 W / M on the side of a cylinder, per length and q: -2 pi r W / M."""
    M, r = 2.0, 0.5
    ax = BodyAxis([0.0, 2.0, 6.0], [0.0, r, r], M, 100)
    nu = 60.0
    f = ax.load(ax.solve(nu, np.full((ax.x.size, 1), -1j * nu)))[:, 0] / np.diff(ax.x)
    xm = 0.5 * (ax.x[1:] + ax.x[:-1])
    mean = f[(xm > 4.0) & (xm < 5.8)].mean()
    assert abs(mean / (2 * np.pi * r * 1j * nu / M) - 1) < 0.03


@pytest.mark.parametrize("M", [1.002, 1.02, 1.2, 2.0, 3.0])
def test_axis_doublets_and_local_solution_agree_where_they_are_blended(M):
    r, L = 0.5, 20.0
    ax = BodyAxis([0.0, 2.0, L], [0.0, r, r], M, 100)
    xm = 0.5 * (ax.x[1:] + ax.x[:-1])
    lo, hi = ax.range
    for nu in (lo, 0.5 * (lo + hi), hi):
        W = np.full((ax.x.size, 1), -1j * nu)
        a, b = (q.load(q.solve(nu, W))[xm < L].sum() for q in (ax.lin, ax.loc))
        assert abs(a / b - 1) < (0.08 if M < 1.005 else 0.05)        # see blend_range
    assert ax.weight(lo) == 0.0 and ax.weight(hi) == 1.0


def test_wing_body_carry_over_against_slender_theory():
    """Slender delta on a cylinder at M = 1.05: K_W 1.253, K_B 0.437 (r / s = 0.3); the wing-alone lift of the same
    mesh is the reference. The tube load must rise smoothly (control points at mid panel oscillate and grow)."""
    M, n = 1.05, 24
    zm, m = _wing_body(M, n=n, nc=36)
    dcp, _, F = zm._solve(0.0, False)
    tube, p = zm.tubes[0], zm.tube_cp[0][:, 0].real
    wing = 2 * (dcp[:, 0].real * m.area).sum()
    a = _wing(M, "symmetric", 0.0, 0.7, 8.0, 1e-3, 4.0, n)
    alone = 2 * (np.linalg.solve(SupersonicPanel(a, M).aic(0.0, 1.0), -np.ones(a.n)).real * a.area).sum()
    f = p * tube.area * tube.normal[:, 2]
    assert wing / alone == pytest.approx(1.2528, rel=0.05)
    assert 2 * f.sum() / alone == pytest.approx(0.4372, rel=0.08)
    line = np.array([f[tube.jx == j].sum() for j in np.unique(tube.jx)]) if hasattr(tube, "jx") else \
        np.array([f[np.isclose(tube.center[:, 0], x)].sum() for x in np.unique(np.round(tube.center[:, 0], 9))])
    assert np.all(np.diff(line[1:-1]) > -0.02 * line.max())
    # nose: slender value 2 pi r^2
    assert 2 * F[:, 2, 0].real.sum() - 2 * f.sum() == pytest.approx(2 * np.pi * 0.09, rel=0.02)


@pytest.mark.parametrize("M", [1.0, 2.0])
def test_half_model_equals_full_model(M):
    kw = dict(r=0.3, s=1.2, cr=1.0, ct=1.0, xw=3.0, L=6.0, ln=2.0, n=4, kinds=("plunge", "pitch"), sweep=False)
    h, f = _wing_body(M, **kw)[0], _wing_body(M, sym="none", **kw)[0]
    for k in (0.0, 0.5):
        qh, gh = h.solve(k)[:2]
        qf, gf = f.solve(k)[:2]
        assert np.allclose(2 * np.asarray(qh), qf, rtol=1e-6, atol=1e-6)
        assert np.allclose(2 * np.asarray(gh), gf, rtol=1e-6, atol=1e-6)
        if k == 0.0:                                         # a steady gust of unit angle is an incidence
            assert np.allclose(np.ravel(gf), np.asarray(qf)[:, 1], rtol=1e-8)


@pytest.mark.parametrize("M", [0.6, 1.0, 1.6])
def test_store_beside_the_plane_of_a_half_model(M):
    """A body at y = 1.5 under the wing: half model with image against the full model with two bodies."""
    res = {}
    for sym in ("symmetric", "none"):
        surfs = [Surface("r", (2.0, 0.0, 0.0), 2.0, (2.0, 3.0, 0.0), 2.0, nchord=4, nspan=6)]
        if sym == "none":
            surfs.append(Surface("l", (2.0, -3.0, 0.0), 2.0, (2.0, 0.0, 0.0), 2.0, nchord=4, nspan=6))
        m = build_mesh(surfs, sym)
        if M >= 1:
            m = sonic_mesh(m) if M == 1 else panel_mesh(m, "auto", mach=M)
        st = [[0, 0], [1.0, 0.2], [4.0, 0.2]]
        bs = [_body(4.0, st, (1.0, y, -0.5), sym=sym) for y in ((1.5,) if sym != "none" else (1.5, -1.5))]
        bp = bs[0] if len(bs) == 1 else z6.merge_bodies(bs)
        bp.symmetry = sym
        kinds = ("plunge", "pitch")
        cls = SlenderZona6Model if M < 1 else SupersonicBodyModel
        zm = cls(m, rigid_aero_modes(m, 0.0, kinds), bp, z6.rigid_body_modes(bp, 0.0, kinds), M, 1.0)
        res[sym] = np.asarray(zm.solve(0.2)[0])
    assert np.allclose(2 * res["symmetric"], res["none"], rtol=1e-6, atol=1e-7)


@pytest.mark.parametrize("M", [1.0, 1.4])
@pytest.mark.parametrize("r, y, z", [(0.12, 1.0, 0.0),       # the wing passes through the body
                                     (0.25, 0.9, 0.85),      # the wing passes between two rows of control points
                                     (0.05, 0.75, 0.0),      # a thin body inside one strip
                                     (0.25, 1.0, 0.0),       # a strip edge lies inside the body
                                     (0.25, 2.9, 1.15),      # a store close to the wing, not attached
                                     (0.25, 3.0, 0.0)])      # on the wing tip
def test_placement_of_a_body_does_not_upset_the_solution(M, r, y, z):
    """The generalized force does not depend on the panels around the body and stays near that of the wing alone."""
    m = build_mesh([Surface("r", (2.0, 0, 0), 1.0, (2.4, 3.0, 0), 0.7, nchord=4, nspan=10)], "symmetric")
    m = sonic_mesh(m) if M == 1 else panel_mesh(m, "auto", mach=M)
    kinds = ("plunge", "pitch")

    def q(r, centre, n_circ):
        bp = _body(3.0, [[0, 0], [0.8, r], [3.0, r]], centre, sym="symmetric")
        return np.asarray(SupersonicBodyModel(m, rigid_aero_modes(m, 0.0, kinds), bp, z6.rigid_body_modes(bp, 0.0, kinds),
                                              M, 1.0, interior=z6.inside_body(m.center, bp), n_circ=n_circ).solve(0.02)[0])
    q8, q12 = (q(r, (1.2, y, z * r), n) for n in (8, 12))
    assert abs(q8 - q12).max() < 0.05 * abs(q12).max()
    alone = q(1e-3, (1.2, 0.0, 50.0), 8)
    ratio = abs(q12[:, 1]) / abs(alone[:, 1])
    assert np.all((ratio > 0.85) & (ratio < 1.4)), ratio


def test_errors_do_not_grow_along_the_tube():
    """Tip tank, Mach 1.2: at these panel proportions the control points lie on the Mach cones of the opposite side of the
    tube, and without the condition of no flow inside it the error doubled from ring to ring."""
    kinds, q = ("plunge", "pitch"), []
    bp = _body(0.9, [[0, 0], [0.2, 0.06], [0.9, 0.06]], (-0.2, 1.5, 0.0), sym="symmetric")
    for nspan, n_circ in ((20, 12), (26, 12), (26, 16), (26, 24)):
        m = panel_mesh(build_mesh([Surface("r", (0, 0, 0), 0.5, (0, 1.5, 0), 0.5, nchord=12, nspan=nspan)], "symmetric"),
                       "auto", mach=1.2)
        q.append(np.asarray(SupersonicBodyModel(m, rigid_aero_modes(m, 0.25, kinds), bp,
                                                z6.rigid_body_modes(bp, 0.25, kinds), 1.2, 0.25,
                                                interior=z6.inside_body(m.center, bp), n_circ=n_circ).solve(0.017)[0]))
    for a in q[1:]:
        assert abs(a - q[0]).max() < 0.03 * abs(q[0]).max()


def test_sonic_equals_the_limit_from_above():
    q = [np.asarray(_wing_body(M, n=8, kinds=("pitch",))[0].solve(0.3)[0]).ravel()[0] for M in (1.0, 1.002)]
    assert abs(q[1] / q[0] - 1) < 0.05
