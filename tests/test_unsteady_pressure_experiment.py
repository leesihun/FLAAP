"""Unsteady pressures on a finite wing against an experiment: rectangular wing (chord 18 in, half span 27 in, 5 percent
circular-arc section) oscillating in its first bending mode, NASA TN D-344 (Lessing, Troutman and Menees, 1960).

The numbers are read from the figures of the report: figure 6 (mode, wind off), figure 8 (M 0.24, k 0.47, alpha 0) and
figures 9(c) (M 0.90, k 0.13, alpha 0; mean of the two runs) and 9(d) (M 1.00, k 0.12).  Lifting pressure
coefficient per radian of the tip angle of attack w h_T / V, phase from the downward tip displacement, k = w b / V.  Reading accuracy about 0.03 in Cp (figure 8),
0.05 and 3 deg (figure 9).  The limits below are what the solvers reach, not the accuracy of the experiment."""
import numpy as np

from flaap.aero.gaf import AeroModel, AeroModes
from flaap.aero.tsd import TSDSolver, parabolic_arc
from flaap.geometry import Surface, build_mesh

C, SPAN = 18.0 * 0.0254, 27.0 * 0.0254
B = C / 2
Y_MODE = np.arange(0.1, 1.05, 0.1)
H_MODE = np.array([.033, .094, .18, .28, .40, .518, .645, .756, .88, 1.])
X = np.array([.05, .1, .2, .3, .4, .5, .6, .7, .8, .9])
FIG8 = {  # y / half span: real part, imaginary part
    .9: ([.01, -.56, -.82, -.79, -.82, -.81, -.78, -.71, -.81, -.76], [4.13, 2.04, 1.35, .80, .41, .30, .18, .05, -.18, -.29]),
    .7: ([.05, -.64, -.48, -.79, -.98, -.87, -.82, -.75, -.81, -.72], [3.98, 2.83, 1.82, 1.30, .70, .47, .37, .13, 0, -.08]),
    .5: ([.58, -.11, -.61, -.67, -.77, -.76, -.77, -.64, -.60, -.52], [3.32, 2.06, 1.37, 1.09, .82, .55, .43, .29, .15, .01])}
FIG9C = {  # y / half span: magnitude, phase [deg]
    .7: ([4.0, 3.17, 2.0, 1.62, 1.98, .94, 1.66, 3.25, 1.06, 1.18], [51, 64, 73, 70, 98, 59, 74, 180, 218, 222]),
    .5: ([3.1, 2.38, 2.07, 1.81, 1.66, 1.3, 1.8, 2.98, 1.67, .71], [32, 46, 61, 74, 86, 81, 87, 148, 252, 236])}
FIG9D = {  # M 1.00, k 0.12; y / half span: magnitude, phase [deg]
    .9: ([4.05, 2.75, 1.7, .9, .3, .5, .6, .6, .5, .15], [65, 74, 83, 65, 54, 63, 37, 8, -9, -9]),
    .7: ([3.4, 3.0, 1.88, 1.3, 1.1, .8, .83, .43, .6, .2], [54, 63, 74, 75, 91, 49, 45, 32, 6, 15]),
    .5: ([2.8, 2.1, 1.85, 1.63, 1.26, .8, .74, .6, .5, .37], [42, 45, 60, 82, 91, 68, 46, 102, 55, 100])}
_POLY = np.polyfit(Y_MODE, H_MODE / Y_MODE, 4)


def _mode(y):
    return np.polyval(_POLY, y) * y


def _interp(x, xp, p):
    return np.interp(x, xp, p.real) + 1j * np.interp(x, xp, p.imag)


def _dlm(mach, k, nc, ns):
    """x/c of the boxes and a function y -> Cp(x/c) of the doublet lattice."""
    mesh = build_mesh([Surface("w", (0, 0, 0), C, (0, SPAN, 0), C, nchord=nc, nspan=ns)], "symmetric")
    c = mesh.corners.mean(1)
    f = -_mode(c[:, 1] / SPAN)[:, None]                 # the figures count the displacement downward
    t = AeroModel(mesh, AeroModes(f, 0 * f, f, ["bending"]), mach, B).table([k], gust=False)
    cp = np.asarray(t.cp)[0].reshape(len(c), -1)[:, 0] / (k / B)
    o = np.lexsort((c[:, 0], np.round(c[:, 1], 9)))
    x, y, p = c[o, 0].reshape(ns, nc)[0] / C, c[o, 1].reshape(ns, nc)[:, 0] / SPAN, cp[o].reshape(ns, nc)
    return x, lambda s: np.array([_interp(s, y, p[:, j]) for j in range(nc)])


def test_near_sonic_tsd_beats_linear_theory():
    """M 1.00, k 0.12: the transonic solution at M 0.97 (Engquist-Osher flux; the Murman switch does not converge there)
    follows the measured pressures better than the linear panels at Mach 1, at every section."""
    from flaap.aero.sonic_panel import sonic_gaf_table, sonic_mesh
    k, w = 0.12, Surface("w", (0, 0, 0), C, (0, SPAN, 0), C, nchord=16, nspan=12)
    mesh = sonic_mesh(build_mesh([w], "symmetric"))
    c = mesh.corners.mean(1)
    f = -_mode(c[:, 1] / SPAN)[:, None]
    t = sonic_gaf_table(mesh, AeroModes(f, 0 * f, f, ["bending"]), B, [k], gust=False, keep_cp=True)
    cp = np.asarray(t.cp)[0].reshape(len(c), -1)[:, 0] / (k / B)
    o = np.lexsort((c[:, 0], np.round(c[:, 1], 9)))
    xl, yl, p = c[o, 0].reshape(12, 16)[0] / C, c[o, 1].reshape(12, 16)[:, 0] / SPAN, cp[o].reshape(12, 16)
    s = TSDSolver(w, 0.97, parabolic_arc(0.05), nchord=24, nspan=12, flux_scheme="eo")
    assert s.steady().converged

    def bending(x, y):
        x = np.asarray(x, float)
        return -_mode(np.asarray(y) / SPAN) * np.ones_like(x), np.zeros_like(x)
    d = np.asarray(s.unsteady(k, B, bending)) / (k / B)
    xs, ys = np.asarray(s.wing_x), np.ravel(s.wing_y) / SPAN
    xs = (xs[0] if xs.ndim == 2 else xs) / C
    for y, (mag, ph) in FIG9D.items():
        e = np.array(mag) * np.exp(1j * np.radians(ph))
        rms = lambda q: np.sqrt((abs(q - e) ** 2).sum() / (abs(e) ** 2).sum())
        tsd = rms(_interp(X, xs, np.array([_interp(y, ys, d[:, j]) for j in range(d.shape[1])])))
        linear = rms(_interp(X, xl, np.array([_interp(y, yl, p[:, j]) for j in range(16)])))
        assert tsd < 0.8 and tsd < 0.8 * linear, (y, tsd, linear)


def test_dlm_bending_wing_low_speed():
    """M 0.24, k 0.47: behind the nose (x/c 0.2 to 0.8) real and imaginary parts follow the measured ones."""
    x, at = _dlm(0.24, 0.47, 20, 12)
    use = (X >= 0.2) & (X <= 0.8)
    for y, (re, im) in FIG8.items():
        p, e = _interp(X[use], x, at(y)), (np.array(re) + 1j * np.array(im))[use]
        assert np.sqrt((abs(p - e) ** 2).mean() / (abs(e) ** 2).mean()) < 0.25, y
        assert np.corrcoef(p.imag, e.imag)[0, 1] > 0.98, y


def test_tsd_shock_peak_of_the_oscillating_wing():
    """M 0.90, k 0.13: the measured pressure peak near 70 percent chord (moving shock) and the phase reversal behind it are
    in the transonic solution and not in the linear one.  The section lift of this solution is 45 to 60 percent too high at
    the inner sections.  The flux scheme, the coefficients and the thickness flux change it by a few percent, a boundary layer
    takes off 3 to 7 percent; the Mach number matters most (excess 10 to 30 percent at M 0.86, 15 to 27 at 0.94)."""
    s = TSDSolver(Surface("w", (0, 0, 0), C, (0, SPAN, 0), C, nchord=8, nspan=8), 0.90, parabolic_arc(0.05), nchord=24, nspan=12)
    assert s.steady().converged

    def bending(x, y):
        x = np.asarray(x, float)
        return -_mode(np.asarray(y) / SPAN) * np.ones_like(x), np.zeros_like(x)
    d = np.asarray(s.unsteady(0.13, B, bending)) / (0.13 / B)
    xs, ys = np.asarray(s.wing_x), np.ravel(s.wing_y) / SPAN
    xs = (xs[0] if xs.ndim == 2 else xs) / C
    xl, linear = _dlm(0.90, 0.13, 20, 12)
    for y, (mag, ph) in FIG9C.items():
        row = np.array([_interp(y, ys, d[:, j]) for j in range(d.shape[1])])
        aft = (xs > 0.5) & (xs < 0.9)
        peak = xs[aft][np.argmax(abs(row[aft]))]
        assert abs(peak - X[5:][np.argmax(mag[5:])]) < 0.08, (y, peak)
        ahead, behind = _interp(0.6, xs, row), _interp(0.8, xs, row)
        assert abs(row[aft]).max() > 2.0 * abs(ahead), y
        turn = np.degrees(np.angle(behind / ahead)) % 360          # measured: 144 deg (y 0.7), 165 deg (y 0.5)
        assert abs(turn - (ph[8] - ph[6])) < 45, (y, turn)
        lin = abs(_interp(np.array([.5, .6, .7, .8]), xl, linear(y)))
        assert (np.diff(lin) < 0).all(), y                         # linear theory: no peak
