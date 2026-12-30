"""Linear unsteady lifting-surface method at Mach 1 exactly (``aero_method sonic``).

The subsonic (DLM) and the supersonic (zona7) influence functions have the same finite limit as M -> 1.  This
module is the constant-pressure panel method of :mod:`flaap.aero.supersonic_panel` with that limit: the same
boxes, unknowns (one complex ``dCp`` per box), edge functions and spanwise finite-part integration, so any
number of lifting surfaces in any planes and the y = 0 image work as there.

Formulation
-----------
Notation of :mod:`flaap.aero.supersonic_panel` (``nu = w / U``, ``r`` = cross-flow distance, X = distance of the
control point downstream of a box edge).  For M -> 1+ the slow (upstream-running) wave of the source solution keeps
a finite phase, the fast one oscillates infinitely fast and has no effect:

    e^{-i lam x0} cos(kap R) / R  ->  e^{-i (nu/2) (x0 + r^2/x0)} / (2 x0)      for x0 > 0,   0 for x0 <= 0

which solves ``phi_yy + phi_zz = 2 i nu phi_x - nu^2 phi`` (a point is influenced by everything upstream of it and
by nothing downstream).  With ``V = Int_0^X E(X - x) G dx``, ``s = r^2`` the edge functions are ``P1 = -4 s V_s``
and ``P2 = -8 s^2 V_ss``.  The variable ``u = nu s / (2 x)`` and ``u0 = nu s / (2 X)`` give

    P1 = 2 i Int_u0^inf F e^{-i u} du,     P2 = 4 Int_u0^inf F u e^{-i u} du,
    F(u) = E(X - x) e^{-i nu x / 2},   x = X u0 / u,   E(d) = (1 - e^{-i nu d}) / (i nu)

(steady: ``P1 = 2 X``, ``P2 = -4 X``: the cross flow of slender-wing theory).  They are evaluated

* for ``u0 < 8`` by the power series of F in ``x``, whose terms are exponential integrals ``E_n(i u0)``;
* otherwise on the path ``u = u0 - i v``, where the integrand decays like ``e^{-v}`` (Gauss-Laguerre rule).
  The part ``e^{-i(u + c/u)}``, ``c = nu^2 s / 4``, has a stationary point at ``u = sqrt(c)`` when
  ``u0 < q = nu X / 2`` and grows on that path; it is then (double-exponential rule) the integral from 0,
  ``2 sqrt(c) K_1(2 i sqrt(c))`` (``2 c K_2`` for P2), minus the piece below ``u0``, which decays in ``w = c/u``.

The control point is at 85 % of the box chord for every sweep.  The recursion from box to box is then stable (its
factor is ``(1 - x_c) / x_c``: an error must not grow downstream), and of 0.75 / 0.85 / 0.95 this fraction gave the
fastest convergence with the number of chordwise boxes and the smallest error against the exact two-dimensional
solution.

Limits
------
Linear theory at M = 1 is meaningful for thin wings that are slender or oscillate fast enough: the transonic
non-linearity is negligible when ``k`` (semi-chord) is large against ``(thickness ratio)^(2/3)``, or when the aspect
ratio is small against ``(thickness ratio)^(-1/3)`` (Landahl).  There are no shocks and no thickness; for a thick
wing of large aspect ratio at low frequency use ``aero_method tsd`` with ``tsd_flux_scheme eo`` at M 0.95 to 0.99
(on an unswept wing the default Murman switch can stop converging from about 0.97).  Measured size of the difference: rectangular wing of
aspect ratio 3, 5 % thick, bending at ``k`` 0.12 and M 1.00 (NASA TN D-344, figure 9(d)): section lift over the
orifices 2 % (90 % half span) to 82 % (root) above the measurement with these panels, 9 to 27 % above it with the TSD
at M 0.99.  The steady limit is R. T. Jones' slender wing (``CL_alpha = pi AR / 2``), which for a rectangular wing puts
all the lift on the leading edge.  The panels agree with ZONA7 at M 1.001 to three digits; DLM boxes at M 0.999 and
above still change with the mesh there and are not a reference for them.

References
----------
* M. T. Landahl, "Unsteady Transonic Flow", Pergamon (1961) (validity, sonic kernel).
* R. T. Jones, "Properties of low-aspect-ratio pointed wings at speeds below and above the speed of sound",
  NACA Rep. 835 (1946).
"""
from __future__ import annotations

import numpy as np
from scipy.special import exp1, kv

from ..geometry import AeroMesh
from .supersonic_panel import BOX_PER_WAVE, SupersonicPanel, panel_mesh

__all__ = ["SonicPanel", "sonic_mesh", "sonic_gaf_table", "sonic_requirements", "SONIC_CONTROL"]

SONIC_CONTROL = 0.85                  # control point chord fraction
_U_SERIES, _Q_SERIES = 8.0, 15.0      # series below this u0 (and nu X / 2), contour rules above
_XL, _WXL = np.polynomial.laguerre.laggauss(20)       # u0 above it and q <= u0: smooth integrand
_H = 0.16                             # step of the double-exponential rule on (0, inf), weight e^{-v}
_Y = np.arange(-3.4, 4.3, _H)
_V = np.exp(_Y - np.exp(-_Y))
_WV = _H * _V * (1.0 + np.exp(-_Y)) * np.exp(-_V)
_HL = 0.1                             # step of the rule in ln v, for u0 < 1 with a large nu X
_VL = np.exp(np.arange(-45.0, 3.75, _HL))
_WL = _HL * _VL * np.exp(-_VL)
_CHUNK = 20000


def sonic_edge_functions(X, r, nu):
    """P1(X, r), P2(X, r) of the module docstring for flat arrays ``X > 0``, ``r >= 0``."""
    X = np.asarray(X, float)
    r = np.asarray(r, float)
    if nu == 0.0:
        return 2.0 * X, -4.0 * X
    u0 = 0.5 * nu * r * r / X
    q = 0.5 * nu * X
    P1 = np.empty(X.shape, complex)
    P2 = np.empty(X.shape, complex)
    E0 = -np.expm1(-2j * q) / (1j * nu)
    foot = u0 < 1e-14
    P1[foot], P2[foot] = 2.0 * E0[foot], -4.0 * E0[foot]
    ser = ~foot & (u0 < _U_SERIES) & (q < _Q_SERIES)
    idx = np.flatnonzero(ser)
    if idx.size:
        order = idx[np.argsort(q[idx], kind="stable")]
        for i0 in range(0, order.size, _CHUNK):
            g = order[i0:i0 + _CHUNK]
            P1[g], P2[g] = _series(q[g], u0[g], nu, E0[g])
    idx = np.flatnonzero(~foot & ~ser)
    for i0 in range(0, idx.size, _CHUNK):
        g = idx[i0:i0 + _CHUNK]
        P1[g], P2[g] = _contour(q[g], u0[g], nu)
    return P1, P2


def _ray(a, c, sign, power, v, w):
    """``Int_a^inf u^p e^{-i u + sign i c/u} du`` for each p of ``power`` on ``u = a - i v``."""
    z = a[:, None] - 1j * v[None, :]
    f = np.exp(sign * 1j * c[:, None] / z)
    e = -1j * np.exp(-1j * a)
    if power == (0, 1):
        return [e * (f @ w), e * ((f * z) @ w)]
    return [e * ((f * z ** p) @ w) for p in power]


def _contour(q, u0, nu):
    """``F = [e^{-i c/u} - e^{-2 i q} e^{i c/u}] / (i nu)`` with ``c = q u0``; each part on a path where it decays."""
    c = q * u0
    A = np.empty((2, q.size), complex)
    B = np.empty((2, q.size), complex)
    lo = u0 < q
    if (~lo).any():
        rule = (_XL, _WXL) if u0[~lo].min() >= _U_SERIES else (_V, _WV)
        A[:, ~lo] = _ray(u0[~lo], c[~lo], -1.0, (0, 1), *rule)
    if lo.any():
        cl, root = c[lo], np.sqrt(c[lo])
        i2, i3 = _ray(q[lo], cl, -1.0, (-2, -3), _V, _WV)          # w = c/u:  du = -c/w^2 dw
        A[0, lo] = 2.0 * root * kv(1, 2j * root) - cl * i2
        A[1, lo] = 2.0 * cl * kv(2, 2j * root) - cl * cl * i3
    small, big = u0 < 1.0, u0 >= _U_SERIES
    for m, v, w in ((small, _VL, _WL), (~small & ~big, _V, _WV), (big, _XL, _WXL)):
        if m.any():
            B[:, m] = _ray(u0[m], c[m], 1.0, (0, 1), v, w)
    F = (A - np.exp(-2j * q) * B) / (1j * nu)
    return 2j * F[0], 4.0 * F[1]


def _series(q, u0, nu, E0):
    """``F = Sum c_n (u0/u)^n``, ``Int_u0^inf u^-n e^{-iu} du = u0^{1-n} E_n(i u0)``."""
    z = 1j * u0
    ez = np.exp(-z)
    ph = np.exp(-2j * q)
    nmax = int(2.8 * float(q.max()) + 18)
    # n = 0:  c_0 = E(X),  E_0 = e^-z / z,  E_-1 = e^-z (1 + z) / z^2
    p1 = E0 * (-1j * ez)
    p2 = -E0 * ez * (1.0 + z)
    a = np.ones(q.shape, complex)      # (-i q)^n / n!
    b = np.ones(q.shape, complex)      # (+i q)^n / n!
    En1, En = ez / z, exp1(z)          # E_(n-1), E_n
    for n in range(1, nmax + 1):
        a = a * (-1j * q / n)
        b = b * (1j * q / n)
        c = (a - ph * b) / (1j * nu)
        p1 = p1 + u0 * c * En
        p2 = p2 + u0 * u0 * c * En1
        En1, En = En, (ez - z * En) / n
    return 2j * p1, 4.0 * p2


class SonicPanel(SupersonicPanel):
    """Constant-pressure panel AIC generator at M = 1.

    >>> sp = SonicPanel(sonic_mesh(mesh))
    >>> D = sp.aic(k=0.3, bref=0.5)        # complex (N, N):  w / U = D dCp
    """
    _MACH = 1.0

    def __init__(self, mesh: AeroMesh, receivers=None, receiver_gamma=None, n_near: int = 12, n_far: int = 8,
                 far: bool = True):
        super().__init__(mesh, 1.0, receivers, receiver_gamma, n_near=n_near, n_far=n_far, far=far)


def sonic_mesh(mesh: AeroMesh, control: float = SONIC_CONTROL) -> AeroMesh:
    """Box mesh with the control / load points of the sonic panels (build the aero modes on it)."""
    return panel_mesh(mesh, control=float(control), mach=1.0)


def sonic_gaf_table(mesh: AeroMesh, modes, bref: float, kvals, gust: bool = True, keep_cp: bool = True,
                    x_gust0: float | None = None, verbose: bool = False, **options):
    """GAF table Q(k) (with the gust column) at Mach 1; ``mesh`` from :func:`sonic_mesh`, ``modes`` built on it."""
    from .gaf import AeroModel
    if not hasattr(mesh, "panel_control"):
        raise ValueError("sonic_gaf_table needs the panel mesh: mesh = sonic_mesh(mesh), and the aero modes built on it")
    sp = SonicPanel(mesh, **options)
    model = AeroModel(mesh, modes, 1.0, bref, x_gust0, aic_provider=lambda k: sp.aic(k, bref))
    return model.table(kvals, gust=gust, keep_cp=keep_cp, verbose=verbose)


def sonic_requirements(mesh: AeroMesh, kmax: float | None = None, bref: float = 1.0):
    """Mesh checks: list of ``(level, code, message)`` as :func:`flaap.aero.supersonic_panel.mesh_requirements`."""
    out = []
    c = np.asarray(mesh.corners, float)
    if kmax:
        dx, nu = float(np.abs(np.asarray(mesh.chord, float)).max()), float(kmax) / bref
        if dx * nu > 2.0 * np.pi * BOX_PER_WAVE:
            out.append(("warning", "CFG-SONIC-001",
                        f"box chord {dx:.4g} resolves the convected wave at k = {kmax:g} with only "
                        f"{2 * np.pi / (dx * nu):.1f} boxes per wavelength (>= {1 / BOX_PER_WAVE:.1f} "
                        "recommended): raise nchord or lower kmax"))
    width = 2.0 * np.asarray(mesh.e, float)
    side = np.concatenate([c[:, 0], c[:, 1]])
    tol, bad = 1e-3 * float(width.min()), 0
    rec = np.asarray(mesh.colloc, float)
    for i0 in range(0, mesh.n, 256):
        q = rec[i0:i0 + 256]
        dyz = np.hypot(q[:, None, 1] - side[None, :, 1], q[:, None, 2] - side[None, :, 2])
        bad += int(np.count_nonzero(np.any((dyz < tol) & (side[None, :, 0] < q[:, None, 0]), axis=1)))
    if bad:
        out.append(("warning", "CFG-SONIC-002",
                    f"{bad} control points lie on the downstream extension of a side edge of an upstream box "
                    "(logarithmic singularity): align the spanwise box divisions of surfaces that lie behind each other"))
    return out
