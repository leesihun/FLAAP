"""Lift of a pointed body of revolution at supersonic speed with its thickness: the second-order shock-expansion method.

C. A. Syvertson and D. H. Dennis, "A second-order shock-expansion method applicable to bodies of revolution near zero
lift", NACA TN 3527 (1956), superseded by NACA Report 1328 (1957).  Equation numbers below are those of TN 3527.  The body
is a chain of cone frustums tangent to the contour.  Behind each corner the pressure follows Prandtl-Meyer, then goes to
the pressure of the tangent cone with the exponential of eq. (8); the lifting load ``Lambda`` does the same (eq. 19).
The two ends of that curve need the cone alone: its pressure (Taylor-Maccoll, :mod:`flaap.aero.heating`) and its
normal-force slope (:func:`cone_lift`).

Linear theory (:class:`flaap.aero.supersonic_body.AxisDoublet`) leaves out what the flow of the thickness does to the lift.
:class:`ShockExpansionBody` gives the steady lift of the thick body; :mod:`flaap.aero.supersonic_body` adds the difference
between the two to its loads (key ``body_thickness shock_expansion``).

Against Table I of the report (dCN/dalpha of cone-cylinders, noses of 3, 5 and 7 diameters, Mach 3 .. 6.28, up to 10
diameters of cylinder): within 0.07 of the values the report computed with the same method for the noses of 3 and 5
diameters, up to 0.15 above them for the nose of 7 diameters at Mach 6.28; within 0.18 of the experiment for 3 and 5
diameters and within 0.25 for 7.  The nose of 7 diameters is a cone of 4.1 deg: the loading behind the corner is that of
the report, its decay is 6 to 15 % slower.  The decay hangs on the small difference between the pressure behind the corner
and the free stream; the cone pressure used here agrees with a separate integration of the Taylor-Maccoll equation to
0.1 %, while the report took it from tables or its figure 1: a value 5 % higher at Mach 6.28 would give the report's decay.
Tangent ogives of the same table (ten-step solution): within 0.14 of the report, within 0.18 of the experiment, except 0.27
at one point (3 diameters, Mach 5.05, 10 diameters of cylinder).

Below the Mach numbers of that report the method gives too much lift.  Bodies alone in Table II of NACA Report 1307 (ogive
noses of 2 to 5 diameters, 7 to 14 diameters long, Mach 1.5 .. 2.4): 29 % above the measured lift slope on average, linear
theory 5 %.  :data:`MACH_CHECKED` is the range with a good comparison; the launcher warns below it.
"""
from __future__ import annotations

import math
from functools import lru_cache

import numpy as np

from .heating import GAMMA, _deflection, _shock, cone_table, inverse_prandtl_meyer, prandtl_meyer

__all__ = ["ConeFlow", "ShockExpansionBody", "cone_flow", "cone_lift"]

MACH_CHECKED = (3.0, 6.28)  # Mach numbers of the measurements in TN 3527
SIMILARITY_MAX = 2.5        # sqrt(M^2-1) tan(delta_v): above it the pressure gradient behind a corner has the wrong sign (p. 18)
DETACH = 0.97               # largest cone angle used, as a share of the angle where the shock detaches


def cone_lift(M: float, b: float, g: float = GAMMA) -> tuple[float, float]:
    """(cone angle [rad], dCN/dalpha on the base area) of the cone whose shock at zero incidence has the angle ``b``.

    First-order perturbation of the conical flow in body axes (A. H. Stone, 1948): u, v, p, rho vary with cos(phi), w with
    sin(phi); the entropy perturbation is constant between the shock and the thin vortical layer on the surface, which
    carries no pressure difference.  The shock keeps a circular section and is tilted by ``sigma`` alpha; ``sigma`` follows
    from the condition of no flow through the surface.  Velocities are in units of the free stream."""
    from scipy.integrate import solve_ivp
    a2inf = 1.0 / (M * M)
    H = a2inf / (g - 1) + 0.5
    sb, cb = math.sin(b), math.cos(b)
    pinf = a2inf / g                                                     # rho_inf = V = 1

    def behind(vn):                                                      # normal shock relations, vn < 0
        pr, rr = _shock(vn * vn / a2inf, g)
        return vn / rr, pinf * pr, rr

    v2, p2, r2 = behind(-sb)

    def base(t, u, v):
        a2 = (g - 1) * (H - 0.5 * (u * u + v * v))
        return a2, (v * v * u - a2 * (2 * u + v / math.tan(t))) / (a2 - v * v)

    dv2 = base(b, cb, v2)[1]
    e = 1e-5
    lo, hi = behind(-sb * (1 + e)), behind(-sb * (1 - e))
    dvn, dp, dr = [(h - l) / (2 * e * sb) for l, h in zip(lo, hi)]       # per unit of vn
    start, entropy = [], []
    for s in (0.0, 1.0):
        du, dv = sb * (1 - s), cb * (1 - s)                              # free stream seen by the tilted shock
        start += [du - s * v2, dvn * dv - s * dv2, -1.0 + s / sb * (v2 + sb)]
        entropy.append(dp * dv / p2 - g * dr * dv / r2)

    def rhs(t, y):
        u, v = y[0], y[1]
        a2, dv = base(t, u, v)
        ct, sn = 1.0 / math.tan(t), math.sin(t)
        R = -v * (u + dv) / a2                                           # rho0'/rho0
        da2 = -(g - 1) * v * (u + dv)
        out = [v, dv]
        for i, S in enumerate(entropy):
            u1, v1, w1 = y[2 + 3 * i: 5 + 3 * i]
            q = u * u1 + v * v1
            r = -q / a2 - S / (g - 1)                                    # rho1/rho0
            p1 = a2 / g * (S + g * r)                                    # p1/rho0
            known = (2 * u1 + 2 * r * u + v1 * R + r * dv + r * v * R + (v1 + r * v) * ct + w1 / sn
                     + v * (-(v * u1 + u * v1 + dv * v1) / a2 + q * da2 / a2 ** 2))
            out += [v1, -known / (1 - v * v / a2), (p1 / sn - u * w1) / v - w1 * ct]
        return out

    wall = lambda t, y: y[1] + 1e-7
    wall.terminal = True
    sol = solve_ivp(rhs, (b, 1e-4), [cb, v2] + start, method="LSODA", events=wall, rtol=1e-9, atol=1e-11)
    if not sol.t_events[0].size:
        raise ValueError(f"no cone found for the shock angle {math.degrees(b):.4g} deg at Mach {M:g}")
    t, y = float(sol.t_events[0][0]), sol.y_events[0][0]
    u, v = y[0], y[1]
    a2 = base(t, u, v)[0]
    c = -y[3] / (y[6] - y[3])                                            # sigma = c: v1 = 0
    pc = p2 * (a2 / base(b, cb, v2)[0]) ** (g / (g - 1))
    p1 = [pc * (S - g * (u * y[2 + 3 * i] + v * y[3 + 3 * i]) / a2 - g * S / (g - 1)) for i, S in enumerate(entropy)]
    return t, -(p1[0] + c * (p1[1] - p1[0])) / math.tan(t)               # -p1 / (2 q tan), q = 1/2


class ConeFlow:
    """Pressure ``p`` (over the free stream), surface Mach number and dCN/dalpha of cones up to the detachment angle."""

    def __init__(self, M: float, g: float = GAMMA):
        th, pr, _, Mc, sh = cone_table(M, g)
        self.theta_max = DETACH * float(th[-1])
        i = np.unique(np.linspace(1, len(th) - 1, min(28, len(th) - 1)).astype(int))
        i = i[(th[i] > math.radians(0.5)) & (th[i] <= th[-1])]
        slope = [cone_lift(M, float(sh[j]), g)[1] for j in i]
        self._t, self._p, self._m = th, pr, Mc
        self._tn, self._n = np.concatenate([[0.0], th[i]]), np.concatenate([[2.0], slope])     # slender body: 2

    def pressure(self, d):
        """``d`` <= 0: the free-stream value (p. 12, footnote 8)."""
        return np.interp(d, self._t, self._p)

    def mach(self, d):
        return np.interp(d, self._t, self._m)

    def lift(self, d):
        return np.interp(d, self._tn, self._n)


@lru_cache(maxsize=32)
def cone_flow(M: float, g: float = GAMMA) -> ConeFlow:
    return ConeFlow(M, g)


def _area_ratio(M, g):
    return ((1 + 0.5 * (g - 1) * M * M) / (0.5 * (g + 1))) ** ((g + 1) / (2 * (g - 1))) / M               # eq. (7)


class ShockExpansionBody:
    """Steady pressure and lift along the contour ``xs``, ``r`` (radius) at Mach ``mach``.

    ``x`` (n,): stations (middle of the frustums); ``pressure``: p / p_inf at zero incidence; ``loading``: Lambda, so that
    the lift per length, per q and per radian is ``2 pi r Lambda`` (:attr:`load`); ``memory`` (n,): share of the state at
    the previous station that is left.  A nose steeper than the method allows is replaced by a cone tangent to the contour
    (``changed`` says so)."""

    def __init__(self, xs, r, mach: float, n: int = 400, g: float = GAMMA):
        if not mach > 1.0:
            raise ValueError("the shock-expansion method needs a Mach number above 1")
        xs, r = np.asarray(xs, float), np.asarray(r, float)
        self.mach, self.changed = float(mach), ""
        cones = cone_flow(float(mach), g)
        lim = min(cones.theta_max, math.atan(SIMILARITY_MAX / math.sqrt(mach * mach - 1)))
        grid = np.linspace(xs[0], xs[-1], n + 1)
        # a grid point next to a given station would leave a frustum of rounding length, with any slope
        near = np.abs(grid[:, None] - xs[None, :]).min(1) < 1e-3 * (xs[-1] - xs[0]) / n
        xc = np.union1d(grid[~near], xs)
        rc = np.interp(xc, xs, r)
        d = np.arctan(np.diff(rc) / np.diff(xc))
        top = int(np.argmax(rc))
        steep = np.flatnonzero(d[:max(top, 1)] > lim * (1 + 1e-9))
        blunt = rc[0] > 1e-3 * rc.max()
        if steep.size or blunt:
            i = int(steep[-1]) + 1 if steep.size else 0
            # cone from the axis to station i, with the slope the contour has there (never above the limit)
            slope = min(math.tan(lim), max(float(np.diff(rc)[i] / np.diff(xc)[i]) if i < len(d) else 0.0, 0.0) or math.tan(lim))
            if blunt and not steep.size:
                slope = math.tan(lim)
            apex = xc[i] - rc[i] / slope
            self.changed = (f"blunt or steep nose replaced by a cone of {math.degrees(math.atan(slope)):.3g} deg up to "
                            f"x = {xc[i]:.4g} m")
            keep = xc[i:]
            m = max(3, int(round((xc[i] - apex) / (xc[-1] - xc[0]) * n)))
            nose = np.linspace(apex, xc[i], m + 1)[:-1]
            rc = np.concatenate([slope * (nose - apex), rc[i:]])
            xc = np.concatenate([nose, keep])
            d = np.arctan(np.diff(rc) / np.diff(xc))
        d = np.minimum(d, lim)
        self.apex = float(xc[0])
        self.x, self.dx, self.r = 0.5 * (xc[1:] + xc[:-1]), np.diff(xc), 0.5 * (rc[1:] + rc[:-1])
        self._march(xc, rc, d, cones, g)
        self.load = 2 * math.pi * self.r * self.loading

    def _march(self, xc, rc, d, cones, g):
        M0 = self.mach
        pc = cones.pressure(d)
        lc = np.tan(d) * cones.lift(np.maximum(d, 0.0))
        n = len(d)
        P, L, E = np.empty(n), np.empty(n), np.zeros(n)
        P[0], L[0] = pc[0], lc[0]
        p1, m1, grad, l1 = pc[0], float(cones.mach(d[0])), 0.0, lc[0]
        head = p1 * (1 + 0.5 * (g - 1) * m1 * m1) ** (g / (g - 1))        # total pressure along the surface
        mach_of = lambda p: math.sqrt(max(2 / (g - 1) * ((head / p) ** ((g - 1) / g) - 1), 1.0002))
        lam = lambda p, m: g * p * m * m / math.sqrt(m * m - 1)          # eq. (5): 2 gamma p / sin 2 mu
        B = lambda p, m: g * p * m * m / (2 * (m * m - 1))               # eq. (6)
        for i in range(1, n):
            turn = d[i] - d[i - 1]
            if abs(turn) > 1e-12:
                m2 = float(inverse_prandtl_meyer(max(float(prandtl_meyer(m1, g)) - turn, 1e-4), g))
                p2 = p1 * ((1 + 0.5 * (g - 1) * m1 * m1) / (1 + 0.5 * (g - 1) * m2 * m2)) ** (g / (g - 1))
                w = _area_ratio(m1, g) / _area_ratio(m2, g)
                grad = (B(p2, m2) / rc[i] * (w * math.sin(d[i - 1]) - math.sin(d[i]))
                        + B(p2, m2) / B(p1, m1) * w * grad)              # eq. (4), straight elements
                l2 = lam(p2, m2) / lam(p1, m1) * l1
            else:
                m2, p2, l2 = m1, p1, l1
            gap = pc[i] - p2
            rate = grad / (gap * math.cos(d[i])) if abs(gap) > 1e-12 * p2 else 0.0                     # eq. (9)
            rate = max(rate, 0.0)                                        # negative: generalized method, no decay
            h = xc[i + 1] - xc[i]
            mid, e = math.exp(-0.5 * rate * h), math.exp(-rate * h)
            P[i], L[i], E[i] = pc[i] - gap * mid, (1 - mid) * lc[i] + mid * l2, e
            p3 = pc[i] - gap * e                                         # eq. (8)
            grad = grad * e if rate > 0 else 0.0                         # eq. (10)
            l1 = (1 - e) * lc[i] + e * l2                                # eq. (19)
            p1, m1 = p3, mach_of(p3)
        self.pressure, self.loading, self.memory = P, L, E

    def lift_slope(self, area: float | None = None) -> tuple[float, float]:
        """(dCN/dalpha on ``area``, default the largest section; x of the centre of pressure)."""
        f = self.load * self.dx
        area = math.pi * float(self.r.max()) ** 2 if area is None else area
        return float(f.sum() / area), float((f * self.x).sum() / f.sum())

    def average(self, x0, x1):
        """Mean load per length over the intervals ``x0`` .. ``x1`` (the nose cone ahead of the contour goes to the first)."""
        e = np.concatenate([[self.x[0] - 0.5 * self.dx[0]], self.x + 0.5 * self.dx])
        c = np.concatenate([[0.0], np.cumsum(self.load * self.dx)])
        x0, x1 = np.array(x0, float), np.array(x1, float)
        lo = x0.copy()
        lo[np.argmin(x0)] = min(lo.min(), e[0])
        return (np.interp(x1, e, c) - np.interp(lo, e, c)) / (x1 - x0)
