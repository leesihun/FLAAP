"""Unsteady lifting pressures of the NLR F-5 wing pitching at Mach 0.6 against the wind-tunnel test (linear DLM).

Source: RTO-TR-26, "Verification and validation data for computational unsteady aerodynamics" (NATO RTO, Oct. 2000),
chapter 5E (E.G.M. Geurts, NLR), "F-5 wing & F-5 wing + tip store".  The tests are NLR TR 78106 U = AFFDL-TR-78-194
(Tijdeman, van Nunen et al., 1978, parts I-IV), data report NLR TR 78030 U.  Page numbers are those printed in TR-26.

* planform, formulary item 2 p. 138: root chord 0.6396 m, semi-span 0.6226 m (tip fairing excluded), leading-edge
  sweep 31.917 deg, trailing-edge sweep 5.033 deg (forward, figure 1 p. 151), taper 0.308, area 0.2604 m^2;
* pitch axis at 50 % of the root chord (p. 135 and item 4.1 p. 139), theta positive nose up;
* K = pi F Cr / V (p. 137): reduced frequency on the root semichord; Cpi = Pi / (Q theta) (p. 135), theta in rad;
  CZI = (1/pi) Int (Cpi- - Cpi+) d(x/C), CMI = (2/pi) Int (Cpi- - Cpi+)(x/C - 0.25) d(x/C), nose down (p. 136);
* run 383, clean wing: M 0.597, K 0.399, F 40 Hz, alpha 0.004 deg, theta 0.115 deg (table 3 p. 145).  It is the only
  unsteady run whose numbers are printed: table 6 pp. 149-150 (NLR TR 78030 U tables 1.1 and 1.2).  The other runs,
  the tip-store and the underwing-store configurations are only on the CD-ROM of the report, so they are not here;
* span stations of the sections: chapter 4 (Henshaw and Guillemot), table 3 p. 109;
* uncertainty of the real and imaginary parts of Cpi: +-(0.02 + 0.05 |Cpi|) (item 9.1.6 p. 141).

The rule that reproduces the printed section coefficients from the printed pressures (LE value held from x/c 0 to
0.03, trapezoids, linear to zero at the trailing edge) is applied to the FLAAP pressures too, so both sides use the same
quadrature.  At the inner sections this quadrature gives an in-phase lift about 8 % below the exact strip lift of the
same solution (the leading-edge peak is cut off).  The printed pressures give the printed coefficients at sections 1,
2 and 4 exactly.  At sections 3 and 5 the coefficients come out higher than the pressures give: the report replaced the
upper-surface x/c 0.03 point that chapter 4 (p. 109) calls faulty.  The point at x/c 0.50 upper, section 4 (printed
+1.391, between -1.972 and -1.122) is in the printed CZI and is left out of the chordwise comparison.  Sections 6 to 8
are not compared.  The x/c 0.10 orifices of sections 6 and 7 do not line up with their neighbours (dCp 3.2 between
13.8 and 7.3, and 1.4 between 14.5 and 7.2), and section 8 (eta 0.977) changes sign along the chord.

What the model leaves out: the tip fairing (25 mm), thickness (4.8 %, drooped nose), the boundary layer, the slotted
walls (no wall correction in the data) and the deformation of the model at 40 Hz.  The accelerometers of table 6 show
that deformation: the tip trailing edge moves 1.205 times the reference accelerometer at the trailing edge of section 1,
where a rigid pitch would give less than 1 (the tip trailing edge is nearer the pitch axis).  The orifice pressures and
the in-situ Kulite transducers of section 2 (table 6, p. 150) differ by 14 % rms of the signal; that sets the scale of
the chordwise limit.

Result (DLM 16 x 16 boxes; 8 x 8 to 32 x 28 change the section lift by about 1 %):
* section lift CZI, sections 1-5: modulus 1 to 10 % below the measured one (0.99, 0.96, 0.90, 0.95, 0.94);
* the measured lift leads the motion by 3 to 9 deg more than the computed one at every section.  The imaginary part is
  19 to 31 % lower in FLAAP (0.43 against 0.58 at section 1).  The moment CMI has the measured imaginary part within 0.035, so
  the deficit is in the lift, not in the pitch damping.  The full-potential and Euler solutions of chapter 4, figure
  13 p. 124, also lie inside the measured imaginary pressures at mid-chord (read from the figure; no numbers taken).
  A linear-theory defect is therefore not the likely cause; the deformation of the model or the walls may be, but
  neither is known well enough from the printed report to be modelled;
* chordwise dCp, sections 1-5, x/c 0.10-0.90: rms of the complex difference 0.16 to 0.19 of the measured rms.
  At x/c 0.03 the computed leading-edge peak still grows with the number of chordwise boxes, so that point is not
  compared on its own.  It only enters the section coefficients through the quadrature, which is why they move by 1 %.
"""
from functools import lru_cache

import numpy as np

from flaap.aero.gaf import AeroModel, rigid_aero_modes
from flaap.geometry import Surface, build_mesh

CR, SPAN, CT = 0.6396, 0.6226, 0.197                    # formulary item 2, p. 138; tip chord 0.197 m, figure 1 p. 151
X_TIP = SPAN * np.tan(np.radians(31.917))
MACH, K, B = 0.597, 0.399, CR / 2                       # run 383, table 3 p. 145; K on the root semichord, p. 137
X = np.array([.03, .1, .2, .3, .4, .5, .6, .7, .8, .9])
ETA = np.array([.181, .352, .512, .641, .721])          # chapter 4, table 3 p. 109 (sections 1-5)
# run 383, table 6 pp. 149-150, Cpi per radian: upper real, upper imaginary, lower real, lower imaginary
CPI = {
    1: ([-4.519, -2.821, -2.624, -2.106, -1.393, -1.032, -.988, -.398, -.061, .236],
        [.882, .066, -.571, -.787, -1.394, -1.518, -1.189, -1.268, -1.060, -.856],
        [2.910, 3.380, 2.347, 2.134, 1.524, 1.122, .972, .510, .462, .073],
        [.232, .344, .835, 1.324, 1.601, 1.431, 1.447, 1.329, 1.020, .811]),
    2: ([-4.544, -3.263, -2.429, -1.945, -1.502, -1.228, -.684, -.403, -.246, .228],
        [.447, .095, -.373, -.770, -.933, -1.276, -1.297, -1.252, -1.022, -.688],
        [8.541, 4.076, 2.778, 2.203, 1.259, 1.125, .884, .381, .357, .013],
        [-1.319, .615, 1.033, 1.215, 1.679, 1.405, 1.474, 1.585, .844, .918]),
    3: ([.002, -4.234, -3.121, -2.444, -1.755, -1.140, -.876, -.493, -.177, .002],
        [-.047, -.189, -.705, -.776, -1.098, -1.389, -1.336, -1.111, -.916, -.702],
        [8.569, 5.190, 2.969, 2.370, 1.601, 1.432, .911, .660, .429, .124],
        [-1.276, .342, .679, 1.205, 1.346, 1.331, 1.235, .987, .958, .673]),
    4: ([-5.379, -3.592, -2.932, -2.259, -1.972, 1.391, -1.122, -.597, -.180, .090],
        [.450, -.064, -.371, -.773, -.951, -1.295, -.987, -.987, -.854, -.573],
        [8.299, 7.206, 3.354, 2.543, 1.801, 1.239, 1.008, .494, .272, .091],
        [-1.950, .280, .829, 1.019, 1.256, 1.290, 1.239, 1.077, .920, .703]),
    5: ([-.002, -4.410, -3.141, -2.409, -1.566, -.974, -.849, -.506, -.175, .112],
        [.045, -.203, -.683, -.718, -.859, -1.134, -1.059, -.971, -.755, -.486],
        [4.996, 5.360, 3.504, 2.614, 1.903, 1.338, .970, .593, .351, .154],
        [.311, .410, .804, 1.015, 1.304, 1.240, 1.060, 1.064, .882, .496])}
CZI = {1: .88 + .58j, 2: 1.02 + .54j, 3: 1.19 + .50j, 4: 1.16 + .44j, 5: 1.16 + .48j}           # table 6 p. 149
CMI = {1: .021 + .357j, 2: -.052 + .357j, 3: -.036 + .320j, 4: -.093 + .307j, 5: -.025 + .257j}
FAULTY = {(3, 0), (5, 0), (4, 5)}                        # (section, orifice index), see the module docstring


def _measured(sec):
    ur, ui, lr, li = (np.array(a) for a in CPI[sec])
    return (lr - ur) + 1j * (li - ui)                    # dCp = Cp lower - Cp upper, lift positive as in FLAAP


def _section(dcp, weight):
    """Quadrature of the report: LE value held from x/c 0, trapezoids, linear to zero at the trailing edge."""
    x = np.r_[0.0, X, 1.0]
    f = np.r_[dcp[0], dcp, 0.0] * weight(x)
    return (0.5 * (f[1:] + f[:-1]) * np.diff(x)).sum()


def _czi(dcp):
    return _section(dcp, np.ones_like) / np.pi


def _cmi(dcp):
    return 2.0 / np.pi * _section(dcp, lambda x: x - 0.25)


@lru_cache(maxsize=None)
def _dlm(nc, ns):
    """dCp per radian of nose-up pitch about 50 % root chord at the orifices of sections 1-5, shape (5, 10)."""
    wing = Surface("w", (0, 0, 0), CR, (X_TIP, SPAN, 0), CT, nchord=nc, nspan=ns)
    mesh = build_mesh([wing], "symmetric")
    cp = AeroModel(mesh, rigid_aero_modes(mesh, 0.5 * CR, ("pitch",)), MACH, B).solve(K, gust=False)[2][:, 0]
    y = mesh.corners[:, :, 1].mean(1)
    o = np.lexsort((mesh.corners[:, :, 0].mean(1), np.round(y, 9)))
    eta, p = y[o].reshape(ns, nc)[:, 0] / SPAN, cp[o].reshape(ns, nc)
    # box j covers x/c j/nc .. (j+1)/nc; dCp = f(x) sqrt((1 - x)/x) with f smooth: f from the box means, then f at x
    a, b = np.arange(nc) / nc, np.arange(1, nc + 1) / nc
    G = lambda t: np.sqrt(t * (1 - t)) + np.arcsin(np.sqrt(t))
    f = p / ((G(b) - G(a)) / (b - a))
    out = []
    for e in ETA:
        fe = np.array([np.interp(e, eta, f[:, j].real) + 1j * np.interp(e, eta, f[:, j].imag) for j in range(nc)])
        fx = np.interp(X, 0.5 * (a + b), fe.real) + 1j * np.interp(X, 0.5 * (a + b), fe.imag)
        out.append(fx * np.sqrt((1 - X) / X))
    return np.array(out)


def test_printed_pressures_give_printed_section_coefficients():
    """Check of the transcription and of the quadrature: sections 1, 2 and 4 to the printed digits."""
    for sec in (1, 2, 4):
        d = _measured(sec)
        assert abs(_czi(d) - CZI[sec]) < 0.006, sec
        assert abs(_cmi(d) - CMI[sec]) < 0.0015, sec


def test_dlm_section_lift_and_moment():
    """Sections 1-5: lift modulus within 12 %, phase within 12 deg (FLAAP lags the measurement by 3 to 9 deg at every
    section), imaginary part of the moment within 0.05.  Measurement uncertainty +-(0.02 + 0.05|Cpi|) on each value; the
    rest of the margin is what the model leaves out (module docstring)."""
    d = _dlm(16, 16)
    for i, sec in enumerate(CZI):
        cz = _czi(d[i])
        assert abs(abs(cz) / abs(CZI[sec]) - 1) < 0.12, (sec, cz)
        assert abs(np.degrees(np.angle(cz / CZI[sec]))) < 12.0, (sec, cz)
        assert abs(_cmi(d[i]).imag - CMI[sec].imag) < 0.05, (sec, _cmi(d[i]))


def test_dlm_chordwise_pressures():
    """Sections 1-5, x/c 0.10 to 0.90 (the faulty points left out): rms of the complex difference below 0.25 of the
    measured rms; observed 0.16 to 0.19."""
    d = _dlm(16, 16)
    for i, sec in enumerate(CZI):
        use = np.array([j >= 1 and (sec, j) not in FAULTY for j in range(X.size)])
        e, p = _measured(sec)[use], d[i][use]
        assert np.sqrt((abs(p - e) ** 2).sum() / (abs(e) ** 2).sum()) < 0.25, sec


def test_dlm_mesh_converged_for_these_limits():
    """12 x 12 against 24 x 20 boxes: section lift within 1 %, chordwise values within 0.06 of the measured rms."""
    a, b = _dlm(12, 12), _dlm(24, 20)
    for i, sec in enumerate(CZI):
        assert abs(_czi(a[i]) / _czi(b[i]) - 1) < 0.01, sec
        e = _measured(sec)[1:]
        assert np.sqrt((abs(a[i][1:] - b[i][1:]) ** 2).sum() / (abs(e) ** 2).sum()) < 0.06, sec
