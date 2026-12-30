"""Unsteady lift and moment of finite wings against independent results.

CFD: Euler solutions of small heave and pitch (about the leading edge) of rectangular NACA 0004 wings, read from the
vector figures of H. J. A. Bird and K. Ramesh, "Unsteady lifting-line theory and the influence of wake vorticity on
aerodynamic loads", arXiv:2104.09991v2.  k = w c / 2U, moment about mid chord; heave coefficients per k h / c.  The
heave moment of that paper is positive nose down (its pitch moment is nose up), so 180 deg are taken off here.

WIND TUNNEL: section lift of a rectangular NACA 0015 wing (chord 12 in, half span 60.62 in) pitching about its quarter
chord, 3.98 +- 4.25 deg, M 0.288, k 0.133, Re 1.95 million: R. A. Piziali, NASA TM 4632 (1994), as drawn in the same
paper (points of the loops, alpha [deg] and cl).  LIFTING LINE: the unsteady lifting-line curves of that paper for the
same wing (incompressible): lift slope per rad, phase [deg].

LARGE HEAVE: RANS solutions (Re 10,000) of rectangular wings heaving half a chord at k 0.4, H. J. A. Bird, K. Ramesh
et al., arXiv:2104.06091, whole-wing lift read from the vector figure: first harmonic over h0 / c.

The limits below are what the solvers reach, not the accuracy of the references."""
import numpy as np
import pytest

from flaap.aero.gaf import AeroModel, rigid_aero_modes
from flaap.aero.uvlm import UVLM, Kinematics, LinearUVLM
from flaap.geometry import Surface, build_mesh

K = [.125, .25, .5, 1., 1.5]
CFD = {  # (aspect ratio, motion, load): magnitude, phase [deg] at K
    (8, "heave", "cl"): ([8.69, 7.75, 6.87, 7.62, 9.76], [266.0, 268.2, 281.2, 307.8, 323.7]),
    (8, "heave", "cm"): ([2.22, 2.02, 1.79, 1.63, 1.59], [-97.9, -100.6, -100.5, -97.2, -95.1]),
    (8, "pitch", "cl"): ([4.45, 4.24, 4.57, 6.97, 10.83], [6.3, 18.4, 44.7, 82.0, 104.3]),
    (8, "pitch", "cm"): ([1.13, 1.08, 1.06, 1.22, 1.5], [-2.1, -0.0, 6.6, 17.0, 22.4]),
    (4, "heave", "cl"): ([7.2, 6.72, 6.24, 7.11, 9.14], [269.7, 272.9, 285.1, 309.8, 325.0]),
    (4, "heave", "cm"): ([1.92, 1.8, 1.64, 1.52, 1.49], [-94.8, -97.2, -97.9, -95.7, -94.1]),
    (4, "pitch", "cl"): ([3.68, 3.68, 4.17, 6.5, 10.14], [10.4, 23.0, 48.5, 84.0, 105.4]),
    (4, "pitch", "cm"): ([0.95, 0.95, 0.96, 1.12, 1.39], [0.5, 2.6, 8.4, 17.7, 22.3]),
    (2, "heave", "cl"): ([5.12, 5.08, 5.1, 6.12, 7.99], [274.1, 279.1, 291.6, 314.0, 327.5]),
    (2, "heave", "cm"): ([1.44, 1.44, 1.38, 1.32, 1.29], [-92.0, -93.4, -94.0, -93.3, -92.4]),
    (2, "pitch", "cl"): ([2.65, 2.8, 3.43, 5.62, 8.86], [14.8, 29.5, 54.7, 87.8, 107.8]),
    (2, "pitch", "cm"): ([0.74, 0.74, 0.79, 0.94, 1.19], [2.4, 5.1, 10.2, 17.9, 21.5])}
LOOPS = {  # y / half span: alpha, cl around the measured loop
    0.25: [(-0.24, 0.003), (0.01, 0.016), (0.7, 0.064), (1.93, 0.174), (2.68, 0.234), (3.38, 0.29), (4, 0.346),
        (4.7, 0.409), (5.31, 0.459), (5.91, 0.51), (6.66, 0.576), (7.22, 0.624), (7.67, 0.664), (8.16, 0.712),
        (7.61, 0.675), (6.7, 0.604), (6.11, 0.562), (5.12, 0.48), (4.17, 0.405), (3.14, 0.317), (2.23, 0.238),
        (1.36, 0.158), (0.45, 0.077), (-0.2, 0.01)],
    0.475: [(-0.28, 0.026), (1.84, 0.197), (4.2, 0.385), (5.58, 0.502), (7, 0.63), (8.15, 0.717), (7.58, 0.674),
        (6.51, 0.59), (5.26, 0.487), (3.72, 0.367), (2.16, 0.241), (1.15, 0.149), (0.21, 0.073), (-0.27, 0.027)],
    0.8: [(-0.27, 0.009), (0.73, 0.082), (2.3, 0.194), (3.61, 0.283), (4.52, 0.349), (5.72, 0.431), (7.01, 0.519),
        (7.59, 0.562), (7.87, 0.577), (8.13, 0.587), (7.59, 0.549), (7.05, 0.506), (6.45, 0.467), (5.57, 0.404),
        (4.49, 0.333), (3.53, 0.262), (2.99, 0.228), (2.02, 0.164), (0.86, 0.079), (-0.16, 0.005), (-0.27, 0.007)],
    0.966: [(-0.3, 0.013), (0.89, 0.077), (2.23, 0.137), (3.55, 0.202), (4.8, 0.265), (6.22, 0.332), (7.52, 0.396),
        (7.83, 0.407), (8.23, 0.412), (7.66, 0.382), (7.06, 0.342), (5.95, 0.294), (4.77, 0.235), (3.22, 0.161),
        (2.02, 0.106), (0.8, 0.051), (0.35, 0.028), (-0.19, 0.008), (-0.29, 0.008)]}
LIFTING_LINE = {.25: (5.033, 1.8), .475: (4.943, 2.6), .8: (4.367, 5.5), .966: (2.588, 8.8)}


def _wing(chord, half_span, nchord, nspan):
    return build_mesh([Surface("w", (0, 0, 0), chord, (0, half_span, 0), chord, nchord=nchord, nspan=nspan)], "symmetric")


def _errors(table, ar):
    """{(motion, load): (relative magnitude error, phase error [deg]) at K}"""
    out = {}
    for j, motion in enumerate(("heave", "pitch")):
        for i, load in ((0, "cl"), (2, "cm")):
            q = np.array([table.Q[n][i, j] for n in range(len(K))]) / (ar / 2)
            if motion == "heave":
                q = q / np.array(K)
            mag, ph = CFD[ar, motion, load]
            out[motion, load] = (abs(q) / mag - 1, (np.degrees(np.angle(q)) - ph + 180) % 360 - 180)
    return out


@pytest.mark.parametrize("ar", [8, 4, 2])
def test_dlm_against_euler_cfd(ar):
    m = _wing(1., ar / 2, 12, 5 * ar)
    modes = rigid_aero_modes(m, 0.) + rigid_aero_modes(m, .5, kinds=("pitch",))
    for (motion, load), (mag, ph) in _errors(AeroModel(m, modes, 0., .5).table(K, gust=False), ar).items():
        n = 5 if load == "cl" else 3                         # the moment needs more boxes per chord above k = 0.5
        assert abs(mag[:n]).max() < .04 and abs(mag).max() < .12, (motion, load, mag)
        assert abs(ph).max() < 2.5, (motion, load, ph)


@pytest.mark.parametrize("ar", [4, 2])
def test_uvlm_against_euler_cfd(ar):
    m = _wing(1., ar / 2, 12, max(10, 3 * ar))
    modes = rigid_aero_modes(m, 0.) + rigid_aero_modes(m, .5, kinds=("pitch",))
    for (motion, load), (mag, ph) in _errors(LinearUVLM(m, modes, .5, wake_chords=40).gaf_table(K, gust=False), ar).items():
        assert abs(mag).max() < .08, (motion, load, mag)
        assert abs(ph[:3]).max() < 4 and abs(ph).max() < 9, (motion, load, ph)


def _measured(points):
    """mean cl, complex lift slope per rad (positive phase: lift leads) of a loop alpha = a0 + A cos(phase)"""
    a, cl = np.array(points).T
    a0, amp = (a.max() + a.min()) / 2, (a.max() - a.min()) / 2
    x = np.clip((a - a0) / amp, -1, 1)
    s = np.sqrt(1 - x * x)
    s[:np.argmax(a)] *= -1                                   # the loop starts with rising incidence
    f = np.linalg.lstsq(np.c_[np.ones_like(x), x, -s], cl, rcond=None)[0]
    return f[0], (f[1] + 1j * f[2]) / np.radians(amp)


def test_dlm_section_lift_against_wind_tunnel():
    c, half = 12 * .0254, 60.62 * .0254
    m = _wing(c, half, 8, 30)
    cp = AeroModel(m, rigid_aero_modes(m, c / 4, kinds=("pitch",)), .288, c / 2).solve(.133, gust=False)[2][:, 0]
    y = np.unique(m.center[:, 1].round(9))
    cl = np.array([np.average(cp[abs(m.center[:, 1] - q) < 1e-8], weights=m.area[abs(m.center[:, 1] - q) < 1e-8]) for q in y])
    for eta, points in LOOPS.items():
        g = np.interp(eta, y / half, cl.real) + 1j * np.interp(eta, y / half, cl.imag)
        mag, ph = LIFTING_LINE[eta]
        measured = _measured(points)[1]
        assert abs(np.degrees(np.angle(g)) - ph) < .8        # another inviscid theory has the same phase ...
        if eta < .9:
            assert abs(abs(g) / mag - 1) < .05               # ... and, with compressibility (2-3 percent), lift
            assert 1.03 < abs(g) / abs(measured) < 1.10      # measured lift is 6 percent lower
        else:
            assert .80 < abs(g) / abs(measured) < .95        # tip vortex, not in a flat-wake linear theory
        assert 2 < np.degrees(np.angle(g / measured)) < 6    # the measured lift lags (boundary layer, thickness)


@pytest.mark.parametrize("ar, ns, lift, phase, limit", [
    (6, 8, 3.111, -87.8, 0.05), (3, 6, 2.658, -83.2, 0.05), (1, 4, 1.698, -75.2, 0.13)])
def test_free_wake_lift_of_a_large_heave_against_rans(ar, ns, lift, phase, limit):
    """Finer meshes (6x14, 10x10, 8x6 boxes, three periods) lie 4, 5 and 15 % below the RANS lift: the solver has no
    leading-edge vortex, which carries much of the lift at aspect ratio 1."""
    mesh = build_mesh([Surface("w", (0, 0, 0), 1.0, (0, ar / 2, 0), 1.0, nchord=5, nspan=ns)], "symmetric")
    w, h0 = 0.8, 0.5
    period = 2 * np.pi / w
    kin = Kinematics(x_ref=0.5, plunge=lambda t: (h0 * np.cos(w * t), -h0 * w * np.sin(w * t)))
    r = UVLM(mesh).simulate(1.0, 2 * period, kin, rho=1.0, free_wake=True, wake_length=20)
    t = np.arange(64) / 64 * period
    first = 2 * np.mean(np.interp(t + period, r.t, r.CL) / h0 * np.exp(-1j * w * t))
    assert abs(first) == pytest.approx(lift, rel=limit)
    assert np.degrees(np.angle(first)) == pytest.approx(phase, abs=10.0)
