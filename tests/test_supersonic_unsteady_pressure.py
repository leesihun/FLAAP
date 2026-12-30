"""Supersonic lifting-surface pressures (``aero_method zona7``) against a wind-tunnel test: clipped delta wing at
M 1.12 at steady incidence, oscillating in pitch and with an oscillating trailing-edge flap.

Source: R. M. Bennett and C. E. Walker, "Computational test cases for a clipped delta wing with pitching and
trailing-edge control surface oscillations", NASA/TM-1999-209104 (March 1999), NTRS 19990031948,
https://ntrs.nasa.gov/api/citations/19990031948/downloads/19990031948.pdf (the same cases are chapter 9E of RTO-TR-26).
The tests are R. W. Hess, F. W. Cazier and E. C. Wynne, NASA TP-2594 (1986), Langley Transonic Dynamics Tunnel, R-12
heavy gas.  Page numbers are those printed in the TM (pdf page = printed page + 2).

* planform, formulary items 2.1-2.8 pp. 4-5 and figure 3 p. 17: semispan model (splitter plate), root chord
  63.55 in, semispan 45.08 in, leading-edge sweep 50.4 deg, unswept trailing edge, tip chord 9.03 in, no twist, no
  camber, 6 % circular-arc section; trailing-edge flap: hinge at 80 % of the local chord from 56.6 % to 82.9 % span
  (item 2.14 p. 5), hinge sealed, side edges open, about 2 deg twist of the flap;
* pitch axis at 65.22 % of the root chord (item 4.1 p. 6), pitch and flap angles positive trailing edge down;
* k = w Cr / (2 V) on the root semichord (p. 1); dynamic data are first-harmonic upper-surface Cp per radian of the
  motion, phase referred to the motion (p. 4).  TP-2594 ("Oscillating Pressures") calls a negative phase a delay,
  FLAAP's e^{i w t} convention; the signs of the computed and measured imaginary parts agree ahead of and behind
  the pitch axis, as the quasi-steady pitch-rate term predicts;
* point 1.12-S-6 (test case 9E11), M 1.120, alpha 0.99 deg: figure 5(k), printed page 28, upper and lower Cp
  (the lower surface is the upper-surface orifice row at -alpha: item 9.10 p. 9);
* point 1.12-D-5 (9E29), M 1.120, k 0.136, pitch amplitude 0.47 deg, alpha 0: figure 6(g-1), printed page 52;
* point 1.12-D-11 (9E41), M 1.120, k 0.273, flap amplitude 4.37 deg, alpha 0: figure 6(s-1), printed page 76;
* orifice span stations: table 1 (steady, y/s 0.332 ... 0.851) and table 2 (unsteady, y/s 0.337 ... 0.856), p. 12.
  At M 1.12 only the upper surface is tabulated for the dynamic points; the section is symmetric and alpha 0, so the
  upper-surface pressure is compared with -dCp/2 of the linear solution.  No accuracy is stated (items 9.1.x p. 9).

It is the only oscillating supersonic case with printed tables found (TP-2594 has its tables on microfiche; the NLR
F-5 M 1.32 and RAE tailplane M 1.2 / 1.71 pitch runs are in AGARD-R-702, for which no official copy was found).

The model: one flat trapezoid, symmetric half model, flap boxes with edges on the hinge line and on both flap side
edges, flap rotation about the hinge line (``hinge_axis hinge``), 20 x 20 boxes.  The leading edge is subsonic (edge
Mach number beta / tan 50.4 deg = 0.42), the hinge line supersonic (2.1).  Thickness is not modelled: at M 1.12 the
second-order factor of zona7 + thickness is outside its range (``thickness_sweep normal``: normal Mach below 1 on
60 % of the 20 x 20 boxes, C2 beta Y' up to 4.3; ``streamwise``: up to 1.04; F < 0 in some boxes with both), and
piston theory does not apply (with its default Van Dyke factor it gives 4 / beta = 7.9 per rad on every box,
against chord means of 2.7 to 5.1 measured).

Box convergence (zona7, n x n boxes, chordwise mean of the compared quantity, sections A / B / C / D / E):

* static dCp per rad, measured 2.70 / 3.58 / 3.38 / 3.89 / 5.12: n = 10: 3.76 / 4.73 / 5.04 / 5.45 / 5.59,
  n = 20: 3.54 / 4.39 / 4.66 / 4.96 / 5.06, n = 30: 3.49 / 4.31 / 4.58 / 4.87 / 4.96;
* pitch, Re of the upper Cp, measured -1.46 / -1.80 / -1.81 / -1.10 / -2.46 (D with all its points):
  n = 10: -1.81 / -2.26 / -2.42 / -2.54 / -2.71, n = 20: -1.71 / -2.10 / -2.24 / -2.32 / -2.45,
  n = 30: -1.69 / -2.07 / -2.22 / -2.30 / -2.41;
* flap, upper Cp at section D (y/s 0.698), x/c 0.855 / 0.903 / 0.952, measured -1.25 / -1.24 / -1.20:
  n = 10: -3.48 / -2.82 / -2.19, n = 20: -3.64 / -2.91 / -2.27, n = 30: -3.73 / -2.88 / -2.25.
  The Mach box (``machbox``, nx 40 / 80 / 120 boxes per root chord) scatters by about +-10 % around the zona7 means
  at sections A, B, D, E without converging monotonically, and by a factor 2 at section C (three orifices near the
  subsonic leading edge); it is not used here.

Results (n = 20):

* consistency: the steady flap lift of zona7 is within 1.2 % of exact linear theory (reverse-flow theorem: the
  reversed wing has an unswept supersonic leading edge, dCp = 4 alpha / beta, (2 / pi) asin(sqrt t) inside the tip
  Mach cone) at n = 20, 30 and 40 (472.3 / 465.6 / 463.3 against 466.9 in^2 per rad); the Mach box, sampled on
  40 x 40 boxes, gives 505 / 491 / 484 with nx 40 / 80 / 120;
* static incidence: measured chord-mean lift 0.73 to 0.82 of FLAAP at sections A-D, 1.01 at E.  The linear method has
  the 1/sqrt leading-edge peak of a subsonic edge; aft of mid-chord the measured dCp is 0.4 to 0.8 of FLAAP at most
  orifices of A-D (up to 1.1 at a few).  At E the mean agrees but not the shape: the measured loading stays nearly flat to the last orifice
  (x/c 0.80) where FLAAP's falls to 0.4 of it;
* pitch, k 0.136: chord-mean Re 0.81 to 0.86 of FLAAP at A, B, C, 1.00 at E, 0.67 at D; the Im part agrees within
  0.03 at B and C, 0.06 at D.  At A the measured aft pressures lag (Im -0.5 at x/c 0.85-0.95, FLAAP -0.05 or less;
  chord mean -0.09 against +0.09), at E the measured Im is twice FLAAP's.  At section D the values at x/c 0.70, 0.855
  and 0.903 have the opposite sign of their neighbours and of the static derivative of the same orifices (1.12-S-1 to
  1.12-S-6: -1.2, -0.4, -0.6 per rad) and x/c 0.952 is a lost channel (0.0000); they are left out (with them the
  measured D mean is half of FLAAP's);
* flap, k 0.273: ahead of the hinge line and outside the flap's Mach cones both have no pressure (measured |Cp| <=
  0.022 per rad); FLAAP's constant-pressure boxes leak a little across the Mach cone (0.22 at y/s 0.337, x/c 0.95 with
  n = 20, 0.15 with n = 30, 0 in exact linear theory).  On the flap the measured pressure is 0.34 to 0.53 of
  FLAAP's at section D, 0.17 to 0.28 at section C (just outboard of the inboard flap edge; its x/c 0.902 orifice reads
  0.001, a dead channel, not compared) and the carry-over at section B (just inboard of it) 0.21.  The phases agree
  within 7 deg.

Why the measurement is lower: at M 1.12 the 6 % section changes the local Mach number by a large amount.  At
alpha 0 the aft upper surface has Cp = -0.28 to -0.36 (1.12-S-1, figure 5(g) p. 24): isentropic, gamma 1.132, local
M 1.30 to 1.35, where the local linear flap pressure (q_local / q 4 / beta_local) is 0.60 to 0.66 of the free-stream
value.  The rest is the boundary layer at 80 % chord (Re 9.7e6, transition strip at 8 %), the unfaired hinge cove and
the open side edges, which the TM names but does not quantify; TP-2594 (figures 34-36) shows linear theory
over-predicting the pressure near the hinge line already at M 0.40-0.90.  None of this is in a linear method, so the
tolerances below are what was found, not the accuracy of the experiment.
"""
from functools import lru_cache

import numpy as np
import pytest

from flaap.aero.gaf import control_aero_mode, rigid_aero_modes
from flaap.aero.supersonic_panel import panel_mesh, zona7_gaf_table
from flaap.geometry import ControlSurface, Surface, build_mesh

CR, SPAN, SWEEP = 63.55, 45.08, 50.4                     # in, deg; formulary 2.3-2.8 pp. 4-5
TAN = np.tan(np.radians(SWEEP))
CT = CR - SPAN * TAN                                     # 9.03 in, figure 3 p. 17
X_AXIS, B = 0.6522 * CR, CR / 2                          # item 4.1 p. 6; k on the root semichord
MACH, K_PITCH, K_FLAP, ALPHA = 1.120, 0.136, 0.273, 0.99
FLAP_ETA, HINGE = (0.566, 0.829), 0.80                   # item 2.14 p. 5
N = 20

# 1.12-S-6, printed p. 28: y/s -> (x/c, Cp upper, Cp lower); y/s 0.541, x/c 0.3041 has no lower value (left out)
S6 = {
    .332: [(.0778, .0002, .0687), (.1264, -.0359, .0310), (.2020, -.1181, -.0455), (.2523, -.0724, -.0126),
           (.3023, -.0358, .0219), (.3519, -.0508, .0087), (.4510, -.1117, -.0751), (.5523, -.1184, -.0738),
           (.6025, -.1543, -.1101), (.6515, -.2284, -.1972), (.6991, -.2506, -.2146), (.7813, -.2627, -.2268),
           (.8505, -.2916, -.2619), (.9001, -.3354, -.3002), (.9596, -.3547, -.3237)],
    .541: [(.0687, -.0344, .1603), (.1282, .0308, .1083), (.2529, -.0189, .0472), (.3531, -.1262, -.0563),
           (.4530, -.1788, -.1177), (.5036, -.2067, -.1523), (.5534, -.2185, -.1547), (.6040, -.2113, -.1435),
           (.6528, -.2181, -.1827), (.7030, -.2712, -.2370), (.7694, -.3125, -.2711), (.8967, -.2984, -.2639)],
    .587: [(.0818, .1021, .2178), (.1318, .0254, .1111), (.2099, -.0196, .0600), (.7875, -.3982, -.3602),
           (.8522, -.3249, -.2861), (.9017, -.3357, -.3083), (.9514, -.3716, -.3500)],
    .694: [(.0675, .0747, .1675), (.1151, .0639, .1652), (.1980, -.0265, .0651), (.2559, -.0993, -.0136),
           (.3041, -.1080, -.0190), (.3545, -.1590, -.0793), (.4537, -.2337, -.1669), (.5025, -.2343, -.1695),
           (.5527, -.2519, -.1790), (.6038, -.2546, -.1742), (.6538, -.2662, -.1952), (.7025, -.2943, -.2469),
           (.7754, -.2918, -.2542), (.8553, -.3197, -.2909), (.9037, -.3595, -.3263), (.9526, -.3793, -.3481)],
    .851: [(.2070, -.1112, .0090), (.2559, -.1755, -.0665), (.3016, -.1644, -.0628), (.3537, -.1946, -.1025),
           (.4583, -.2489, -.1624), (.5562, -.3082, -.2244), (.6074, -.3069, -.2226), (.6577, -.3305, -.2430),
           (.7071, -.3696, -.2866), (.7975, -.3998, -.3446)]}
# 1.12-D-5, printed p. 52: y/s -> (x/c, Re, Im) of the upper-surface Cp per radian of pitch
D5 = {
    .337: [(.0731, -1.7680, .3597), (.1120, -2.3646, .6424), (.1974, -1.7999, .3859), (.2478, -1.7603, .3358),
           (.2987, -.9459, .4231), (.3486, -1.6414, -.2336), (.4477, -1.4125, -.2720), (.5506, -1.4408, -.1693),
           (.6009, -1.5846, .0249), (.6459, -.9547, -.3703), (.6979, -1.2802, -.3074), (.7805, -1.2994, -.3312),
           (.8500, -1.1141, -.5242), (.8996, -1.2943, -.5388), (.9495, -1.2276, -.5085)],
    .546: [(.0681, -5.8878, 4.2153), (.1217, -2.6376, .4130), (.2485, -2.2896, .3504), (.3004, -1.6289, .1225),
           (.3481, -.7635, -.0829), (.4487, -2.0097, .0842), (.4997, -1.6335, .0114), (.5500, -1.7765, .1087),
           (.6014, -1.9105, .2447), (.6494, -1.3837, -.2916), (.6995, -1.0776, -.3522), (.7747, -1.3775, -.2603),
           (.8964, -1.0775, -.3110)],
    .590: [(.0767, -2.4843, .7124), (.1271, -2.5238, .6106), (.1993, -2.3984, .5581), (.7802, -1.3899, -.1830),
           (.8514, -.6703, -.0176), (.9016, -1.1950, -.2410), (.9511, -.9949, -.1844)],
    .698: [(.0754, -3.1803, 1.0211), (.1237, -1.0096, .2331), (.1980, -2.8866, .3954), (.2502, -1.2242, .2181),
           (.3001, -.8351, .1011), (.3476, -1.6361, .1777), (.4495, -1.6743, .1642), (.4974, -2.4126, .2536),
           (.5484, -2.9903, .5219), (.6007, -1.3086, .2307), (.6514, -1.7213, .1839), (.7000, 1.3880, -.0689),
           (.7795, -.5481, -.2049), (.8547, .6503, .1632), (.9033, .9514, .1497), (.9522, 0., 0.)],
    .856: [(.1955, -3.1790, .6989), (.2458, -2.6284, .4682), (.2915, -2.6007, .4119), (.3454, -2.4403, .3299),
           (.4519, -2.5746, .4911), (.5497, -2.4762, .4858), (.6025, -1.6953, 1.2545), (.6545, -2.4221, .3706),
           (.7049, -2.3134, .2636), (.7808, -2.5947, .0997)]}
D5_LEFT_OUT = {.698: (.7000, .8547, .9033, .9522)}      # sign opposite to the static derivative / lost channel
# 1.12-D-11, printed p. 76: y/s -> (x/c, Re, Im) of the upper-surface Cp per radian of flap rotation
D11 = {
    .337: [(.0731, .0004, -.0079), (.1120, .0049, -.0061), (.1974, -.0007, -.0052), (.2478, -.0030, .0025),
           (.2987, .0010, .0052), (.3486, 0., 0.), (.4477, .0118, .0005), (.5506, .0092, .0004), (.6009, .0050, -.0017),
           (.6459, .0129, .0025), (.6979, .0046, .0026), (.7805, .0104, -.0012), (.8500, -.0023, -.0032),
           (.8996, -.0035, .0018), (.9495, .0006, -.0025)],
    .546: [(.0681, .0030, .0087), (.1217, .0057, .0033), (.2485, .0026, .0005), (.3004, .0179, -.0039),
           (.3481, -.0013, -.0001), (.4487, 0., 0.), (.4997, .0073, .0056), (.5500, .0029, .0026), (.6014, .0066, -.0002),
           (.6494, .0079, -.0003), (.6995, .0103, .0018), (.7747, .0075, .0024), (.8964, -.2583, .0027)],
    .590: [(.0767, -.0009, .0025), (.1271, .0039, -.0002), (.1993, .0104, -.0014), (.7802, .0009, .0009),
           (.8514, -.3985, -.0070), (.9016, -.0010, .0009), (.9511, -.4660, -.0261)],
    .698: [(.0754, .0039, -.0006), (.1237, .0038, .0010), (.1980, .0067, -.0041), (.2502, .0064, -.0045),
           (.3001, .0039, -.0006), (.3476, .0090, -.0019), (.4495, .0105, .0004), (.4974, .0076, .0019),
           (.5484, .0104, -.0017), (.6007, .0046, -.0025), (.6514, .0065, -.0010), (.7000, .0039, -.0007),
           (.7795, -.0222, .0021), (.8547, -1.2507, .0131), (.9033, -1.2350, .0108), (.9522, -1.1970, .0063)],
    .856: [(.1955, .0052, .0008), (.2458, .0091, -.0009), (.2915, .0105, .0008), (.3454, .0117, .0011),
           (.4519, .0079, .0004), (.5497, .0052, -.0003), (.6025, .0051, .0014), (.6545, .0065, .0009),
           (.7049, .0092, .0002), (.7808, .0008, -.0010)]}


def _span_divisions(n):
    """n strips with edges on the flap side edges."""
    a = round(n * FLAP_ETA[0])
    c = round(n * (FLAP_ETA[1] - FLAP_ETA[0]))
    return np.r_[np.linspace(0, FLAP_ETA[0], a + 1), np.linspace(*FLAP_ETA, c + 1)[1:],
                 np.linspace(FLAP_ETA[1], 1, n - a - c + 1)[1:]]


@lru_cache(maxsize=None)
def _mesh(n):
    e = _span_divisions(n)
    w = Surface("cdw", (0, 0, 0), CR, (SPAN * TAN, SPAN, 0), CT, nchord=n, nspan=len(e) - 1, span_spacing=e,
                control_surfaces=[ControlSurface("flap", HINGE, FLAP_ETA)])
    return panel_mesh(build_mesh([w], "symmetric"), mach=MACH)


@lru_cache(maxsize=None)
def _solve(case, n=N):
    """Box dCp of zona7 on the (strip, chord) grid: y/s of the strip centres, x/c of the box centres, dCp."""
    m = _mesh(n)
    if case == "flap":
        modes, k = control_aero_mode(m, "flap", hinge_axis="hinge"), K_FLAP
    else:
        modes, k = rigid_aero_modes(m, X_AXIS, ("pitch",)), (0.0 if case == "static" else K_PITCH)
    cp = np.asarray(zona7_gaf_table(m, modes, MACH, B, [k], gust=False).cp)[0][:, 0]
    c = m.corners.mean(1)
    o = np.lexsort((c[:, 0], np.round(c[:, 1], 9)))
    ns = m.n // n
    return c[o, 1].reshape(ns, n)[:, 0] / SPAN, (np.arange(n) + 0.5) / n, cp[o].reshape(ns, n)


def _sample(sol, eta, x, split=False):
    """dCp at (y/s, x/c): linear between strip and box centres, end values held; with ``split`` only boxes on the
    same side of the hinge line and of the flap side edges are used (the flap pressure jumps there)."""
    y, xc, P = sol
    xr, er = (0.0, HINGE, 1.0), (0.0, *FLAP_ETA, 1.0)
    out = []
    for xx in np.atleast_1d(x):
        sy, sx = np.ones(len(y), bool), np.ones(len(xc), bool)
        if split:
            i, j = np.searchsorted(er, eta) - 1, np.searchsorted(xr, xx) - 1
            sy, sx = (y >= er[i]) & (y <= er[i + 1]), (xc >= xr[j]) & (xc <= xr[j + 1])
        Q = P[np.ix_(sy, sx)]
        col = np.array([np.interp(eta, y[sy], q.real) + 1j * np.interp(eta, y[sy], q.imag) for q in Q.T])
        out.append(np.interp(xx, xc[sx], col.real) + 1j * np.interp(xx, xc[sx], col.imag))
    return np.array(out)


def _mean(x, v):
    """Chordwise mean over the orifice range (trapezoids), the same rule for both sides."""
    return np.sum(0.5 * (v[1:] + v[:-1]) * np.diff(x)) / (x[-1] - x[0])


def _rows(table, eta, left_out=()):
    r = np.array([q for q in table[eta] if q[0] not in left_out])
    return r[:, 0], r[:, 1] + 1j * r[:, 2]


def _flap_lift_exact():
    """Steady flap lift / (q delta) [in^2] of linear theory by the reverse-flow theorem (module docstring)."""
    beta = np.sqrt(MACH ** 2 - 1)
    cos_h = 1 / np.hypot(1, (1 - HINGE) * TAN)            # hinge sweep: tan = 0.2 tan(50.4 deg)
    ne, nx = 400, 400
    eta = FLAP_ETA[0] + (np.arange(ne) + 0.5) / ne * (FLAP_ETA[1] - FLAP_ETA[0])
    lift = 0.0
    for e in eta:
        xle = e * SPAN * TAN
        xh = xle + HINGE * (CR - xle)
        x = xh + (np.arange(nx) + 0.5) / nx * (CR - xh)
        t = np.clip(beta * SPAN * (1 - e) / (CR - x), 0, 1)
        lift += np.sum(4 / beta * cos_h * 2 / np.pi * np.arcsin(np.sqrt(t))) * (CR - xh) / nx
    return lift * SPAN * (FLAP_ETA[1] - FLAP_ETA[0]) / ne


@pytest.mark.parametrize("n, rel", [(20, 0.015), (30, 0.005)])
def test_flap_lift_reverse_flow_theorem(n, rel):
    """Consistency (not validation): steady flap lift of zona7 on the clipped delta wing at M 1.12 against exact linear
    theory, 466.9 in^2 per rad (472.3 with 20 x 20 boxes, 465.6 with 30 x 30, 463.3 with 40 x 40)."""
    m = _mesh(n)
    cp = np.asarray(zona7_gaf_table(m, control_aero_mode(m, "flap", hinge_axis="hinge"), MACH, B, [0.0],
                                    gust=False).cp)[0][:, 0].real
    assert cp @ m.area == pytest.approx(_flap_lift_exact(), rel=rel)


def test_static_incidence_lift():
    """1.12-S-6: chord-mean dCp per rad, measured / FLAAP = 0.76, 0.82, 0.73, 0.78 at sections A-D, 1.01 at E."""
    sol = _solve("static")
    ratio = []
    for eta, rows in S6.items():
        r = np.array(rows)
        meas = (r[:, 2] - r[:, 1]) / np.radians(ALPHA)
        ratio.append(_mean(r[:, 0], meas) / _mean(r[:, 0], _sample(sol, eta, r[:, 0]).real))
    assert np.all((np.array(ratio[:4]) > 0.70) & (np.array(ratio[:4]) < 0.86)), ratio
    assert ratio[4] == pytest.approx(1.0, abs=0.05), ratio


def test_pitch_oscillation_pressures():
    """1.12-D-5, k 0.136: chord-mean real part 0.81-0.86 of FLAAP at sections A, B, C, 0.67 at D and 1.00 at E;
    imaginary part within 0.03 at B and C, 0.06 at D; measured lag aft at A and twice the imaginary part at E (module
    docstring)."""
    sol = _solve("pitch")
    mean = {}
    for eta in D5:
        x, e = _rows(D5, eta, D5_LEFT_OUT.get(eta, ()))
        mean[eta] = _mean(x, e), _mean(x, -0.5 * _sample(sol, eta, x))
    ratio = {eta: me.real / mf.real for eta, (me, mf) in mean.items()}
    for eta in (.337, .546, .590):
        assert 0.78 < ratio[eta] < 0.90, ratio
    assert ratio[.856] == pytest.approx(1.0, abs=0.05), ratio
    assert 0.60 < ratio[.698] < 0.75, ratio
    for eta, tol in ((.546, 0.04), (.590, 0.04), (.698, 0.07)):
        assert abs(mean[eta][0].imag - mean[eta][1].imag) < tol, mean
    assert mean[.337][0].imag < 0 < mean[.337][1].imag, mean
    assert 1.7 < mean[.856][0].imag / mean[.856][1].imag < 2.3, mean


def test_flap_oscillation_pressures():
    """1.12-D-11, k 0.273: no pressure ahead of the hinge line (both), measured flap pressure 0.34-0.53 of FLAAP at
    section D and 0.17-0.28 at section C, carry-over at section B 0.21; phases within 7 deg."""
    sol = _solve("flap")
    for eta in D11:
        x, e = _rows(D11, eta)
        ahead = x < HINGE - 0.01
        assert np.abs(e[ahead]).max() < 0.025
        assert np.abs(_sample(sol, eta, x[ahead], split=True)).max() < 1e-3
    for eta, xs, lo, hi in ((.698, (.8547, .9033, .9522), 0.30, 0.58), (.590, (.8514, .9511), 0.17, 0.32),
                            (.546, (.8964,), 0.17, 0.25)):
        x, e = _rows(D11, eta)
        sel = np.isin(x, xs)
        f = -0.5 * _sample(sol, eta, x[sel], split=True)
        r = e[sel].real / f.real
        assert np.all((r > lo) & (r < hi)), (eta, r)
        assert np.all(np.abs(np.degrees(np.angle(e[sel] / f))) < 7.5), (eta, e[sel], f)
