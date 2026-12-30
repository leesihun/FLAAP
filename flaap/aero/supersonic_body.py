"""Moving bodies next to the constant-pressure panels at M >= 1 (``bodyN`` with aero_method zona7 / sonic).

Three parts, solved in this order for every reduced frequency:

1. **Body alone** - linear supersonic theory of a slender-to-moderate body of revolution in cross flow (Tsien;
   von Karman and Ferri), extended to harmonic motion.  With ``nu = w/U``, ``beta^2 = M^2 - 1``,
   ``lam = nu M^2 / beta^2``, ``kap = nu M / beta^2`` the potential of an axis doublet line ``f`` is::

       phi = sin(theta) Phi(x, rho),   Phi = d psi / d rho
       psi = int_0^chi_m f(x - beta rho cosh chi) exp(-i lam beta rho cosh chi) cos(kap beta rho sinh chi) dchi

   and the condition on the body axis motion ``W = h' + i nu h`` is ``Phi_rho - r' Phi_x = W`` at ``rho = r(x)``.
   ``f`` is a sum of ``(xi - xi_j)^2 / 2`` elements starting on the Mach cones of the stations, plus an
   ``(xi - xi_j)^(3/2)`` element at every corner of the contour, whose strength is the jump of ``Phi_x`` that the
   turn of the wall produces (Mach wave: ``Phi_rho = -beta Phi_x`` across it).  The system is lower triangular and
   is marched downstream.  The force per length and per ``q`` is ``2 pi r (i nu Phi + Phi_x)``; for a slender body it
   becomes the slender-body force ``-2 (i nu + d/dx)(S W)`` of :mod:`flaap.aero.slender_body`.
   With ``body_method slender`` that slender-body force and its two-dimensional cross flow ``W r^2 / rho`` are used
   directly.

   At high frequency the marching solution of the axis doublets is ill-conditioned (it diverges above ``nu r`` of
   about 1).  There the cross section is an oscillating cylinder in compressible two-dimensional flow::

       Phi = W H1(M nu rho) / (M nu H1'(M nu r)),   H1 = Hankel function of the second kind

   which is slender-body theory for ``M nu r -> 0`` and piston theory for ``M nu r -> infinity``.  The two solutions
   agree within a few per cent where they are blended (:func:`blend_range`).  At M = 1 this local solution is used at
   every frequency.

2. **Body on the wing** - the cross flow of the doublet line (with its image on a half model) is taken off the
   normalwash of the wing boxes: a wing next to a body at incidence sees ``alpha (1 + r^2 / y^2)``.

3. **Wing on the body** - a tube of constant section around the body, of constant-pressure panels like the wing
   (Woodward's interference shell), carries the pressure that the wing induces on the body.  Wing boxes and tube
   panels are solved together: the wing boxes meet their normalwash, the tube lets no wing flow through.  The tube
   starts at the leading edge of the first surface attached to the body, runs to the body end, and has panel edges
   on the lines where the wing roots meet the body.  Its load is handed to the body strips.  Points inside the tube
   (``TUBE_INNER``) hold the flow there at zero, by least squares: panels alone leave the flow inside free, and it carries
   errors downstream without damping, at some panel proportions growing from ring to ring.

Wing boxes inside a body carry no load (the tube replaces the carry-through); boxes that only reach into it are cut at
its surface (:func:`cut_at_bodies`).

A body without an attached surface (a store under the wing) has no tube.  The wash that the wing panels induce on its
axis is added to the cross flow ``W`` of point 1, and the doublets this gives act back on the wing; both are solved
together with the wing pressures.  Panels around such a body would lie close to the wing panels without meeting their
edges, which makes the system nearly singular.

A thin body that lies within the width of one wing strip carries the load it has alone, and the strip stays whole
(:func:`pierced_strips`): taking the strip out would open a gap in the wing, and the wash of the panels on an axis in
their own plane is singular.  The interference left out is of the order of the load of the thin body itself.

Limits: small perturbations, attached flow, no body vortices; the steady flow of the body thickness changes the lift of the
body only with :meth:`SupersonicBodyModel.set_body_thickness`; no thickness effect of the body on the wing.  The section thickness of the wing itself enters by the
factors of the wing-alone method (:meth:`SupersonicBodyModel.set_thickness`).  The contour is limited to slopes below the Mach
angle (``SLOPE_MAX / beta``): a blunt nose is replaced by the tangent cone, a steep tail by a cone of that slope.  The
tube has one elliptic section along the body.  A section that is not round enters by its apparent mass
(:mod:`flaap.aero.cross_flow`; an ellipse: the half-axis across the motion): the body has the axis doublets of the round
body with the same apparent mass in that direction, so the slender-body load is that of the section.  The Mach number
effect is that of a round body of a smaller radius for the motion along the minor axis (``mach_radius``: elliptic cones in
linear theory, from the round cone to the flat triangular wing); the frequency effect is that of the round body.  Both are
approximations.  Against the lift slopes of elliptic cones measured at Mach 1.97 and 2.94 (Jorgensen, NACA TN 4045, 1957,
fig. 14, axis ratio 1 .. 6, major axis across): 0 .. -11 % and -10 .. -14 % (round cone 0 and -10 %).  For a section turned about the body axis this is done in the mean principal axes of the body; a twist of the
section along the body adds its slender-body part.

References
----------
* H. S. Tsien, "Supersonic flow over an inclined body of revolution", J. Aeronaut. Sci. 5 (1938).
* F. A. Woodward, "Analysis and design of wing-body combinations at subsonic and supersonic speeds",
  J. Aircraft 5 (1968) (interference shell).
"""
from __future__ import annotations

import copy

import numpy as np
from scipy.linalg import solve_triangular
from scipy.special import h2vp, hankel2

from ..geometry import AeroMesh
from .dlm import plane_boxes
from .slender_body import SlenderZona6Model, _strips
from .supersonic_panel import SupersonicPanel
from .zona6 import BodyModes, BodyPanels

__all__ = ["AxisDoublet", "BodyAxis", "LocalAxis", "SupersonicBodyModel", "blend_range", "body_tube", "cut_at_bodies",
           "exposed_interior", "pierced_strips", "SLOPE_MAX"]

SLOPE_MAX = 0.9                       # largest |dr/dx| x beta of the contour
SLOPE_CAP = 1.0                       # and largest |dr/dx| (45 deg) near Mach 1
N_FINE = 100                          # marching stations along a body
TUBE_COLLOC = 0.85         # control point of a tube panel; at 0.5 the solution marching downstream oscillates and grows
TUBE_INNER = 0.5       # radius of the points inside the tube over its radius
ROOT_BAND = 0.25                      # a surface edge within +-25 % of the body section is attached to it
GRAZE = 0.9                           # a surface that passes the axis at more than this share of the radius is not cut
SLIVER = 0.25                         # what sticks out of a body is kept from this share of the strip width on
_GX, _GW = np.polynomial.legendre.leggauss(12)
_GX, _GW = 0.5 * (_GX + 1.0), 0.5 * _GW
_CHUNK = 60000


# ====================================================================== axis doublets
def doublet_elements(T, rho, nu: float, mach: float, power: float):
    """``Phi, Phi_x, Phi_rho`` of the elements ``f = u^p / norm``, ``u = xi - xi_j >= 0``, at distances ``T = x - xi_j``
    behind their vertex and radius ``rho`` (flat arrays).  ``power`` 2: ``f = u^2 / 2``; 1.5: ``f = u^1.5``.
    Steady part and phase are integrated together (Gauss in ``s``, ``chi = chi_m - s^2``)."""
    T, rho = np.broadcast_arrays(np.asarray(T, float), np.asarray(rho, float))
    beta2 = mach * mach - 1.0
    beta = np.sqrt(beta2)
    lam, kap = nu * mach * mach / beta2, nu * mach / beta2
    out = np.zeros((3,) + T.shape, complex if nu else float)
    a_ = beta * rho
    on = np.flatnonzero((T > a_ * (1.0 + 1e-12)).ravel())
    if not on.size:
        return out
    Tf, af = T.ravel()[on], a_.ravel()[on]
    cm = np.arccosh(Tf / af)
    ph = 0.25 * (lam + kap) * af                              # segments: at most 2 in chi and 4 rad of phase
    G = 0.5 * cm + ph * np.sinh(cm)
    nseg = np.maximum(1, np.ceil(G)).astype(int)
    res = np.zeros((3, on.size), out.dtype)
    for n in np.unique(nseg):
        g_all = np.flatnonzero(nseg == n)
        step = max(1, _CHUNK // (n * _GX.size))
        for i0 in range(0, g_all.size, step):
            g = g_all[i0:i0 + step]
            a, chm = af[g][:, None], cm[g][:, None]
            # breakpoints chi_i with g(chi_i) = i G / n  (Newton, g is convex and increasing)
            tgt = G[g][:, None] * np.arange(1, n)[None, :] / n
            chi = np.minimum(2.0 * tgt, chm)
            if ph[g].any() and n > 1:
                p_ = ph[g][:, None]
                chi = np.minimum(chi, np.arcsinh(tgt / np.maximum(p_, 1e-300)))
                for _ in range(30):
                    d = (0.5 * chi + p_ * np.sinh(chi) - tgt) / (0.5 + p_ * np.cosh(chi))
                    chi = chi - d
                    if np.abs(d).max() < 1e-10:
                        break
            chi = np.hstack([np.zeros((g.size, 1)), np.clip(chi, 0.0, chm), chm])
            s = np.sqrt(np.maximum(chm - chi, 0.0))           # decreasing
            ds = s[:, :-1] - s[:, 1:]
            sq = (s[:, 1:, None] + ds[..., None] * _GX).reshape(g.size, -1)
            w = (ds[..., None] * _GW).reshape(g.size, -1) * 2.0 * sq
            x = chm - sq * sq
            c, sh = np.cosh(x), np.sinh(x)
            u = 2.0 * a * np.sinh(0.5 * (chm + x)) * np.sinh(0.5 * sq * sq)
            if power == 2:
                f0, f1, f2 = 0.5 * u * u, u, 1.0
            else:
                r = np.sqrt(u)
                f0, f1, f2 = u * r, 1.5 * r, 0.75 / r
            if nu:
                e = np.exp(-1j * lam * a * c)
                cs, sn = np.cos(kap * a * sh), np.sin(kap * a * sh)
                E = e * cs
                Ea = -1j * lam * c * E - kap * sh * e * sn
                Eaa = -(lam * c) ** 2 * E + 2j * lam * kap * c * sh * e * sn - (kap * sh) ** 2 * E
                res[0, g] = np.sum(w * (-c * f1 * E + f0 * Ea), axis=1)
                res[1, g] = np.sum(w * (-c * f2 * E + f1 * Ea), axis=1)
                res[2, g] = np.sum(w * (c * c * f2 * E - 2.0 * c * f1 * Ea + f0 * Eaa), axis=1)
            else:
                res[0, g] = -np.sum(w * c * f1, axis=1)
                res[1, g] = -np.sum(w * c * f2, axis=1)
                res[2, g] = np.sum(w * c * c * f2, axis=1)
    o = out.reshape(3, -1)
    o[0, on], o[1, on], o[2, on] = beta * res[0], beta * res[1], beta2 * res[2]
    return out


def marching_contour(xs, r, mach: float, n: int = N_FINE, x_far: float | None = None):
    """Contour the axis doublets are marched on: dict ``x, r`` (stations; corners included), ``rp`` (slope of each
    interval), ``x0, x1`` (body ends) and ``changed`` (what was replaced, text or None).

    The given contour is linear between its stations.  Nose: where it is steeper than the limit, a tangent cone; tail
    likewise.  Behind the body end (up to ``x_far``) the last radius goes on as a cylinder."""
    xs, r = np.asarray(xs, float), np.asarray(r, float)
    beta = np.sqrt(mach * mach - 1.0)
    m = min(SLOPE_MAX / beta, SLOPE_CAP)
    L, rmax = float(xs[-1] - xs[0]), float(r.max())
    if not rmax > 0.0:
        raise ValueError("a body needs a radius > 0")
    note = []
    # nose: the lowest line of slope m that touches the contour from above, up to the touching point
    c0 = r - m * (xs - xs[0])
    it = int(len(c0) - 1 - np.argmax(c0[::-1]))
    X, R = xs, r
    if c0[it] > 1e-9 * rmax:
        X = np.r_[xs[it] - r[it] / m, xs[it:]]
        R = np.r_[0.0, r[it:]]
        note.append("blunt nose replaced by the tangent cone")
    # tail: same from the end; stops at the body end
    keep = [0]
    steep = False
    for i in range(1, len(X)):
        lim = R[keep[-1]] - m * (X[i] - X[keep[-1]])
        if R[i] < lim - 1e-12 * rmax:
            steep = True
            R = R.copy()
            R[i] = lim
        keep.append(i)
    if steep:
        note.append("steep tail replaced by a cone")
    r_end = max(float(R[-1]), 0.05 * rmax)
    if R[-1] < r_end:                                          # pointed tail: thin sting
        j = int(np.flatnonzero(R >= r_end)[-1])
        if j < len(R) - 1:
            xc = X[j] + (R[j] - r_end) / (R[j] - R[j + 1]) * (X[j + 1] - X[j])
            X, R = np.r_[X[:j + 1], xc, X[-1]], np.r_[R[:j + 1], r_end, r_end]
            if X[-1] - xc < 1e-9 * L:
                X, R = X[:-1], R[:-1]
    ok = np.r_[True, np.diff(X) > 1e-9 * L]
    X, R = X[ok], R[ok]
    if x_far is not None and x_far > X[-1] + 1e-9 * L:
        X, R = np.r_[X, x_far], np.r_[R, r_end]
    # collinear stations need no corner; fine division of every segment.  The step is also held below beta r
    # near a corner so that the wave of the corner is resolved
    h = (X[-1] - X[0]) / n if x_far is None else max(L / n, (X[-1] - X[0]) / (4 * n))
    x_, r_ = [X[0]], [R[0]]
    for i in range(len(X) - 1):
        k = max(1, int(np.ceil((X[i + 1] - X[i]) / h - 1e-9)))
        t = np.arange(1, k + 1) / k
        x_ += list(X[i] + t * (X[i + 1] - X[i]))
        r_ += list(R[i] + t * (R[i + 1] - R[i]))
    x_, r_ = np.array(x_), np.array(r_)
    return {"x": x_, "r": r_, "rp": np.diff(r_) / np.diff(x_), "x0": float(xs[0]), "x1": float(xs[-1]),
            "changed": "; ".join(note) or None}


class AxisDoublet:
    """Axis doublets of one body for one direction of motion at one Mach number > 1.

    >>> ad = AxisDoublet(xs, r, mach=2.0)
    >>> s = ad.solve(nu, ad.x[:, None] * 0 - 1.0)      # W at the stations ``ad.x`` (here: unit incidence)
    >>> ad.load(s), ad.field(s, x, rho)
    """

    def __init__(self, xs, r, mach: float, n: int = N_FINE, x_far: float | None = None):
        if not mach > 1.0:
            raise ValueError("axis doublets need M > 1")
        self.mach = float(mach)
        self.beta = float(np.sqrt(mach * mach - 1.0))
        g = marching_contour(xs, r, mach, n, x_far)
        self.x, self.r, self.rp = g["x"], g["r"], g["rp"]
        self.x0, self.x1, self.changed = g["x0"], g["x1"], g["changed"]
        self.xi = self.x - self.beta * self.r                    # vertex of the Mach cone through each station
        turn = np.diff(self.rp)                                   # corner at station 1 .. n-1
        self.corner = 1 + np.flatnonzero(np.abs(turn) > 1e-9)
        self._cache: dict = {}

    def _elements(self, x, rho, nu):
        """Influence of all elements (quadratic per interval, then the corners) on points: 3 x (Np, Nel)."""
        x, rho = np.atleast_1d(x)[:, None], np.atleast_1d(rho)[:, None]
        q = doublet_elements(x - self.xi[None, :-1], rho, nu, self.mach, 2)
        if self.corner.size:
            c = doublet_elements(x - self.xi[None, self.corner], rho, nu, self.mach, 1.5)
            q = np.concatenate([q, c], axis=2)
        return q

    def _system(self, nu):
        key = round(float(nu), 14)
        if key not in self._cache:
            E = self._elements(self.x[1:], self.r[1:], nu)
            self._cache = {key: E}
        return self._cache[key]

    def solve(self, nu: float, W: np.ndarray) -> dict:
        """Element strengths for the cross flow ``W`` (n_stations, ncol) on the stations ``self.x``."""
        n = len(self.x) - 1
        W = np.asarray(W)
        E = self._system(nu)
        P, Px, Pr = E
        nc = self.corner.size
        dtype = np.result_type(E.dtype, W.dtype)
        A = Pr[:, :n] - self.rp[:, None] * Px[:, :n]
        # strength of a corner element per jump of Phi_x: just behind its Mach cone psi_x' ~ integral of f'' over the
        # front -> Phi_x jumps by -beta * 0.75 * pi / sqrt(2 beta r)
        jump = -self.beta * 0.75 * np.pi / np.sqrt(2.0 * self.beta * self.r[self.corner]) \
            if nc else np.zeros(0)
        B = np.zeros((nc, n), dtype)                               # corner strengths = B q (+ earlier corners)
        full = np.zeros((nc, n), dtype)
        Ac = Pr[:, n:] - self.rp[:, None] * Px[:, n:]
        for i, s in enumerate(self.corner):
            # Phi_x in front of the corner: station s, elements before it (the own corner starts there)
            row = np.array(Px[s - 1, :n], dtype)
            row[s:] = 0.0
            for j in range(i):
                row = row + Px[s - 1, n + j] * full[j]
            tw = (self.rp[s - 1] - self.rp[s]) / (self.beta + self.rp[s])
            full[i] = tw * row / jump[i]
        B = full
        M = np.array(A, dtype)
        if nc:
            # a corner acts on the stations behind it only
            act = (np.arange(1, n + 1)[:, None] > self.corner[None, :])
            M = M + (Ac * act) @ B
        q = solve_triangular(np.tril(M), W[1:], lower=True)
        c = B @ q if nc else np.zeros((0, q.shape[1]), dtype)
        return {"nu": float(nu), "q": np.vstack([q, c]), "W": W}

    def surface(self, sol):
        """``Phi`` and ``Phi_x`` on the contour at the stations (n + 1, ncol), ``Phi_x`` in front of a corner."""
        n = len(self.x) - 1
        E = self._system(sol["nu"])
        q = sol["q"]
        act = np.ones((n, q.shape[0]))
        if self.corner.size:
            act[:, n:] = np.arange(1, n + 1)[:, None] > self.corner[None, :]
        z = np.zeros((1, q.shape[1]))
        return np.vstack([z, (E[0] * act) @ q]), np.vstack([z, (E[1] * act) @ q])

    def load(self, sol):
        """Force per length and per ``q`` along the motion, integrated over each interval (n, ncol):
        ``-2 d(S W) ...`` of slender theory generalised, ``int 2 pi r (i nu Phi + Phi_x) dx``."""
        P, Px = self.surface(sol)
        g = 1j * sol["nu"] * P + Px
        nc = self.corner.size
        gl, gr = g[:-1].copy(), g[1:].copy()                       # values at the two ends of every interval
        gl[0] = gr[0]                                              # cone tip: conical flow, Phi_x constant
        if nc:
            jump = -self.beta * 0.75 * np.pi / np.sqrt(2.0 * self.beta * self.r[self.corner])
            gl[self.corner] += jump[:, None] * sol["q"][len(self.x) - 1:]
        r0, r1 = self.r[:-1, None], self.r[1:, None]
        dx = np.diff(self.x)[:, None]
        return 2.0 * np.pi * dx * ((2 * r0 + r1) * gl + (r0 + 2 * r1) * gr) / 6.0

    def field(self, sol, x, rho, chunk: int = 200):
        """``Phi / rho`` and ``Phi_rho`` at points (Np,) -> two arrays (Np, ncol)."""
        x, rho = np.atleast_1d(np.asarray(x, float)), np.atleast_1d(np.asarray(rho, float))
        a = np.zeros((x.size, sol["q"].shape[1]), complex)
        b = np.zeros_like(a)
        for i in range(0, x.size, chunk):
            s = slice(i, i + chunk)
            E = self._elements(x[s], rho[s], sol["nu"])
            a[s] = (E[0] @ sol["q"]) / rho[s, None]
            b[s] = E[2] @ sol["q"]
        return a, b


class _SlenderAxis:
    """Same interface with the slender-body force and the two-dimensional cross flow ``Phi = -W r^2 / rho``."""

    def __init__(self, xs, r, n: int = N_FINE):
        xs, r = np.asarray(xs, float), np.asarray(r, float)
        h = (xs[-1] - xs[0]) / n
        x_ = [xs[0]]
        for a, b in zip(xs[:-1], xs[1:]):
            k = max(1, int(np.ceil((b - a) / h - 1e-9)))
            x_ += list(a + np.arange(1, k + 1) / k * (b - a))
        self.x = np.array(x_)
        self.r = np.interp(self.x, xs, r)
        self.x0, self.x1, self.changed = float(xs[0]), float(xs[-1]), None

    def solve(self, nu, W):
        return {"nu": float(nu), "W": np.asarray(W)}

    def load(self, sol):
        SW = np.pi * self.r[:, None] ** 2 * sol["W"]
        lo = SW[:-1].copy()
        lo[0] = 0.0
        return -2.0 * (0.5j * sol["nu"] * (SW[1:] + SW[:-1]) * np.diff(self.x)[:, None] + SW[1:] - lo)

    def field(self, sol, x, rho):
        x, rho = np.atleast_1d(np.asarray(x, float)), np.atleast_1d(np.asarray(rho, float))
        D = self.r[:, None] ** 2 * sol["W"]
        xc = np.minimum(x, self.x[-1])
        d = np.stack([np.interp(xc, self.x, D[:, j].real) + 1j * np.interp(xc, self.x, D[:, j].imag)
                      for j in range(D.shape[1])], axis=1)
        d = d * np.exp(-1j * sol["nu"] * np.maximum(x - self.x[-1], 0.0))[:, None] * (x >= self.x[0])[:, None]
        return -d / rho[:, None] ** 2, d / rho[:, None] ** 2


class LocalAxis(_SlenderAxis):
    """Every section as an oscillating cylinder in two-dimensional compressible flow (module text)."""

    def __init__(self, xs, r, mach: float, n: int = N_FINE, x_far: float | None = None):
        super().__init__(xs, r, n)
        self.mach = float(mach)
        if x_far is not None and x_far > self.x[-1] * (1 + 1e-12):          # wake cylinder, as for the axis doublets
            self.x, self.r = np.r_[self.x, x_far], np.r_[self.r, self.r[-1]]

    def solve(self, nu, W):
        W = np.asarray(W)
        z = self.mach * abs(float(nu)) * self.r
        g, a = np.ones(z.size, complex), np.zeros(z.size, complex)
        on = z > 1e-6
        dh = h2vp(1, z[on])
        g[on] = -hankel2(1, z[on]) / (z[on] * dh)                       # Phi on the body = -g r W
        a[on] = 1.0 / dh
        if nu < 0:
            g, a = g.conj(), a.conj()
        return {"nu": float(nu), "W": W, "Wg": W * g[:, None], "A": W * a[:, None]}

    def load(self, sol):
        return super().load({"nu": sol["nu"], "W": sol["Wg"]})

    def field(self, sol, x, rho):
        z = self.mach * abs(sol["nu"]) * np.atleast_1d(np.asarray(rho, float))
        if not np.all(z > 1e-6) or not np.any(sol["A"]):
            return super().field(sol, x, rho)
        x = np.atleast_1d(np.asarray(x, float))
        xc = np.minimum(x, self.x[-1])
        a = np.stack([np.interp(xc, self.x, c.real) + 1j * np.interp(xc, self.x, c.imag) for c in sol["A"].T], axis=1)
        a = a * np.exp(-1j * sol["nu"] * np.maximum(x - self.x[-1], 0.0))[:, None] * (x >= self.x[0])[:, None]
        u, v = hankel2(1, z) / z, h2vp(1, z)
        if sol["nu"] < 0:
            u, v = u.conj(), v.conj()
        return a * u[:, None], a * v[:, None]


def blend_range(mach: float) -> tuple[float, float]:
    """``nu r_max`` between which the axis doublets hand over to the local solution.

    The marched solution grows without bound for ``nu r M / beta`` above about 2.7 .. 3.2 (cone-cylinders of length
    20 .. 40 r, 100 and 200 stations, M 1.2 .. 3); the range ends below that at every Mach number.
    Close to Mach 1 the range therefore moves to low frequency, where the local solution is less accurate: the total
    loads of the two differ there by 4 .. 7 % at M 1.002, below 3.5 % from M 1.005 and 2.5 % from M 1.01."""
    hi = 0.75 + 0.45 * float(np.clip((mach - 1.05) / 0.15, 0.0, 1.0))
    hi = min(hi, 2.4 * float(np.sqrt(mach * mach - 1.0)) / mach)
    return 2.0 * hi / 3.0, hi


# Round body with the Mach number effect of an elliptic one: radius over sqrt(S / pi), S the apparent mass of the motion
# along the minor axis, against minor / major axis.  From elliptic cones in linear theory (beta tan(eps) = 0.4) with the
# doublets on the segment between the foci of the section, density sqrt(c^2 - y^2): that is the axis doublet for a
# circle and the exact flat triangular wing, 1 / E(k), at ratio 0.  0.1 .. 0.9 in beta tan(eps) change it by about 0.02.
_FLATNESS = np.linspace(0.0, 1.0, 11)
_RADIUS = np.array([0.675, 0.763, 0.815, 0.851, 0.882, 0.909, 0.934, 0.956, 0.975, 0.989, 1.0])


def mach_radius(S, other) -> float:
    """Radius factor of a body for the motion with the apparent mass ``S`` (stations); ``other``: the direction across.

    1 for a round body and for the motion along the major axis, where the Mach number effect is small."""
    S, other = np.maximum(np.asarray(S, float), 0.0), np.maximum(np.asarray(other, float), 0.0)
    if not S.sum() > 0:
        return 1.0
    e = np.sqrt(np.clip(other / np.where(S > 0, S, 1.0), 0.0, 1.0))
    return float(np.average(np.interp(e, _FLATNESS, _RADIUS), weights=S))


class BodyAxis:
    """Axis doublets, with the local compressible solution at high frequency; interface of :class:`AxisDoublet`.

    ``shrink``: the doublets stand on a body of ``shrink`` times the radius and carry ``1 / shrink**2`` of its load, so
    the slender-body load stays and the Mach number effect is that of the thinner body (:func:`mach_radius`)."""

    def __init__(self, xs, r, mach: float, n: int = N_FINE, x_far: float | None = None, shrink: float = 1.0):
        self.lin = AxisDoublet(xs, shrink * np.asarray(r, float), mach, n, x_far)
        self.gain = 1.0 / shrink ** 2
        self.r = self.lin.r / shrink
        self.loc = LocalAxis(self.lin.x, self.r, mach, 1)                   # on the same stations
        for q in ("x", "x0", "x1", "changed"):
            setattr(self, q, getattr(self.lin, q))
        self.range = tuple(v / float(self.r.max()) for v in blend_range(mach))

    def weight(self, nu) -> float:
        """Share of the local solution (0 .. 1, smooth)."""
        t = float(np.clip((abs(nu) - self.range[0]) / (self.range[1] - self.range[0]), 0.0, 1.0))
        return t * t * (3.0 - 2.0 * t)

    def solve(self, nu, W):
        w = self.weight(nu)
        return {"w": w, "lin": self.lin.solve(nu, W) if w < 1 else None, "loc": self.loc.solve(nu, W) if w > 0 else None}

    def load(self, sol):
        w = sol["w"]
        return (0.0 if w >= 1 else (1 - w) * self.gain * self.lin.load(sol["lin"])) + (0.0 if w <= 0 else w * self.loc.load(sol["loc"]))

    def field(self, sol, x, rho):
        w = sol["w"]
        if w <= 0:
            return tuple(self.gain * p for p in self.lin.field(sol["lin"], x, rho))
        b = self.loc.field(sol["loc"], x, rho)
        if w >= 1:
            return b
        a = self.lin.field(sol["lin"], x, rho)
        return tuple((1 - w) * self.gain * p + w * q for p, q in zip(a, b))


# ====================================================================== interference tube
def _exposed_strips(mesh: AeroMesh, interior):
    """Boxes of the exposed strips and, per strip, whether its inboard / outboard side edge is free: not shared with
    another exposed strip and not on the plane of a half model (the root of a fin that lies in that plane is free)."""
    c = mesh.corners
    strips = [i[~np.asarray(interior)[i]] for i in (np.asarray(i) for _, i in mesh.strips())]
    strips = [i for i in strips if i.size]
    tol = 1e-6 * max(float(np.ptp(c.reshape(-1, 3), axis=0).max()), 1e-12)
    ends = np.array([[np.r_[c[i[0], a], c[i[-1], b]] for a, b in ((0, 3), (1, 2))] for i in strips]).reshape(-1, 2, 6)
    half = mesh.symmetry in ("symmetric", "antisymmetric")
    free = np.ones(ends.shape[:2], bool)
    for n in range(len(strips)):
        for a in (0, 1):
            d = np.abs(ends - ends[n, a]).max(axis=2)
            d[n] = np.inf
            on_plane = half and max(abs(ends[n, a, 1]), abs(ends[n, a, 4])) < tol
            in_plane = on_plane and max(abs(ends[n, 1 - a, 1]), abs(ends[n, 1 - a, 4])) < tol
            free[n, a] = d.min() >= tol and (in_plane or not on_plane)
    return strips, free


def _attached_edges(mesh: AeroMesh, interior, sec, half_centre: bool):
    """Side edges of the exposed strips that lie on the body section: list of (e, angle, x_le, x_te, width, chord)."""
    out = []
    xs = np.asarray(sec["xs"], float)
    c = mesh.corners
    for idx, free in zip(*_exposed_strips(mesh, interior)):
        for a, b in ((0, 3), (1, 2)):
            if not free[a]:
                continue
            le, te = c[idx[0], a], c[idx[-1], b]
            xm = 0.5 * (le[0] + te[0])
            if not xs[0] <= xm <= xs[-1]:
                continue
            ry, rz = np.interp(xm, xs, sec["ry"]), np.interp(xm, xs, sec["rz"])
            if min(ry, rz) <= 0.0:
                continue
            dy, dz = le[1] - np.interp(xm, xs, sec["yc"]), le[2] - np.interp(xm, xs, sec["zc"])
            e = float(np.hypot(dy / ry, dz / rz))
            if abs(e - 1.0) <= ROOT_BAND:
                other = c[idx[0], 1 - a]                       # the strip must lead away from the body, not pass it
                away = (other[1] - le[1]) * dy / ry ** 2 + (other[2] - le[2]) * dz / rz ** 2
                if away > 1e-9 * e * np.hypot((other[1] - le[1]) / ry, (other[2] - le[2]) / rz):
                    out.append(dict(e=e, th=float(np.arctan2(dz / rz, dy / ry)), x0=float(le[0]), x1=float(te[0]),
                                    ry=ry, rz=rz, y=float(le[1]), z=float(le[2]),
                                    dx=float(np.mean(mesh.chord[idx]))))
    return out


def _crossing(c, idx, sec):
    """Where the strip ``idx`` meets the section of a body at its mid chord: ``(e, tn, t0, t1)`` = smallest distance from
    the axis over the radius, its place on the strip (0 .. 1) and the two crossings (None when it passes outside).
    None: no body beside the strip."""
    xs = np.asarray(sec["xs"], float)
    xm = 0.5 * (c[idx[0], [0, 1], 0].mean() + c[idx[-1], [2, 3], 0].mean())
    if xs[0] <= xm <= xs[-1]:
        ry, rz, yc, zc = (float(np.interp(xm, xs, sec[q])) for q in ("ry", "rz", "yc", "zc"))
    else:
        j = int(np.argmax(np.minimum(sec["ry"], sec["rz"])))
        ry, rz, yc, zc = (float(np.asarray(sec[q])[j]) for q in ("ry", "rz", "yc", "zc"))
        if c[idx[0], :2, 0].mean() >= xs[-1] or c[idx[-1], 2:, 0].mean() <= xs[0]:
            return None
    if min(ry, rz) <= 0.0:
        return None
    s = np.array([1.0 / ry, 1.0 / rz])
    p = (c[idx[0], 0, 1:] - [yc, zc]) * s
    d = (c[idx[0], 1, 1:] - c[idx[0], 0, 1:]) * s
    dd = float(d @ d)
    b = float(p @ d) / dd
    tn = float(np.clip(-b, 0.0, 1.0))
    e = float(np.hypot(*(p + tn * d)))
    h2 = b * b - (float(p @ p) - 1.0) / dd
    return e, tn, None if h2 <= 0.0 else -b - np.sqrt(h2), None if h2 <= 0.0 else -b + np.sqrt(h2)


def pierced_strips(mesh: AeroMesh, sections):
    """Bodies that lie within the width of one strip and pass through it: ``(boxes of these strips, bodies)``."""
    on, hit = np.zeros(mesh.n, bool), set()
    for b, sec in enumerate(sections):
        for _, idx in mesh.strips():
            r = _crossing(mesh.corners, np.asarray(idx), sec)
            if r is not None and r[0] < GRAZE and r[2] is not None and r[2] > 0.0 and r[3] < 1.0:
                on[idx] = True
                hit.add(b)
    return on, hit


def exposed_interior(mesh: AeroMesh, interior, sections):
    """``interior`` (boxes with their centre inside a body) without the strips of which a part sticks out of the body: that
    part has to stay in the solution (:func:`cut_at_bodies` cuts it), or there is a gap between body and wing."""
    keep, drop = np.zeros(mesh.n, bool), np.zeros(mesh.n, bool)
    for sec in sections:
        for _, idx in mesh.strips():
            idx = np.asarray(idx)
            r = _crossing(mesh.corners, idx, sec)
            if r is None or r[2] is None or r[0] >= GRAZE:
                continue
            out = max(np.clip(r[2], 0.0, 1.0), 1.0 - np.clip(r[3], 0.0, 1.0))
            (keep if out >= SLIVER else drop)[idx] = True
    return np.asarray(interior, bool) & ~(keep & ~drop)


def cut_at_bodies(mesh: AeroMesh, interior, sections):
    """Wing boxes that reach into a body but have their centre outside it, cut at the body surface.

    A free side edge inside the body moves out to the surface as well, and an edge next to a strip that was left out moves
    in to it, so that no gap stays between wing and body.  Not cut: a strip that only grazes the body (``GRAZE``).

    A panel that passes through the interference tube makes the system nearly singular (at M = 1 without bound).
    Returns ``(mesh, share, cut)``: the mesh of the solution, the share of the width that is left of every box and the
    number of boxes cut.  ``mesh`` itself is returned when there is nothing to cut.  A whole strip is cut at the section
    at its mid chord; of a strip that only starts or ends within the length of the body, the boxes beside it."""
    c = mesh.corners
    lo, hi = np.zeros(mesh.n), np.ones(mesh.n)
    strips, free = _exposed_strips(mesh, interior)
    left_out = c[np.asarray(interior, bool)]
    tol = 1e-6 * max(float(np.ptp(c.reshape(-1, 3), axis=0).max()), 1e-12)

    def beside_interior(idx, side):
        return all(bool((np.abs(left_out - p).max(axis=2) < tol).any())
                   for p in (c[idx[0], side], c[idx[-1], 3 - side])) if len(left_out) else False
    for sec in sections:
        xs = np.asarray(sec["xs"], float)
        for idx, root in zip(strips, free):
            x0, x1 = c[idx][:, [0, 1], 0].mean(axis=1), c[idx][:, [2, 3], 0].mean(axis=1)
            r = _crossing(c, idx, sec)
            if r is None:
                continue
            e, tn, t0, t1 = r
            attached = tn in (0.0, 1.0) and root[int(tn)]
            if attached and t0 is not None and e > 1.02 and beside_interior(idx, int(tn)):
                if xs[0] <= 0.5 * (x0[0] + x1[-1]) <= xs[-1]:
                    if tn > 0.5:
                        hi[idx] = np.clip(t0, 1.0, 1.5)
                    else:
                        lo[idx] = np.clip(t1, -0.5, 0.0)
                continue
            if t0 is None or e >= (0.98 if attached else GRAZE):          # beside the body or attached to it
                continue
            if not xs[0] <= 0.5 * (x0[0] + x1[-1]) <= xs[-1]:
                idx = idx[(x1 > xs[0]) & (x0 < xs[-1])]
            if 0.5 * (t0 + t1) > 0.5:                                     # keep the side of the box centre
                hi[idx] = np.minimum(hi[idx], np.clip(t0, 0.0, 1.0))
            else:
                lo[idx] = np.maximum(lo[idx], np.clip(t1, 0.0, 1.0))
    on = ((lo != 0.0) | (hi != 1.0)) & (hi - lo > 1e-6)
    if not on.any():
        return mesh, np.ones(mesh.n), 0
    lo, hi = np.where(on, lo, 0.0)[:, None], np.where(on, hi, 1.0)[:, None]
    le, te = c[:, 1] - c[:, 0], c[:, 2] - c[:, 3]
    new = copy.copy(mesh)
    new.corners = np.stack([c[:, 0] + lo * le, c[:, 0] + hi * le, c[:, 3] + hi * te, c[:, 3] + lo * te], axis=1)
    x0, x1 = 0.5 * (c[:, 0, 0] + c[:, 1, 0]), 0.5 * (c[:, 2, 0] + c[:, 3, 0])
    f = ((mesh.colloc[:, 0] - x0) / (x1 - x0))[:, None]                   # chord fraction of the control points
    new.__post_init__()
    n = new.corners
    new.colloc = np.where(on[:, None], 0.5 * ((1 - f) * (n[:, 0] + n[:, 1]) + f * (n[:, 2] + n[:, 3])), mesh.colloc)
    new.force_point = np.where(on[:, None], new.force_point, mesh.force_point)
    return new, new.area / mesh.area, int(on.sum())


def body_tube(mesh: AeroMesh, interior, sec, half_centre: bool, n_circ: int, symmetry: str, log=None, name="body"):
    """Interference tube of one body as panels (:class:`AeroMesh`, normals outward), or None without an attached wing.

    ``half_centre``: the body lies on the plane of a half model (half tube, angles -90 .. 90 deg)."""
    xs = np.asarray(sec["xs"], float)
    roots = _attached_edges(mesh, interior, sec, half_centre)
    L = float(xs[-1] - xs[0])
    if not roots:
        return None
    x0 = max(min(q["x0"] for q in roots), float(xs[0]))
    first = max((q for q in roots), key=lambda q: q["x1"] - q["x0"])             # the largest root sets the section
    if max(q["e"] for q in roots) - min(q["e"] for q in roots) > 0.1:                 # no edge may lie inside the tube
        first = min(roots, key=lambda q: q["e"])
    ry, rz = first["e"] * first["ry"], first["e"] * first["rz"]
    yc, zc = first["y"] - ry * np.cos(first["th"]), first["z"] - rz * np.sin(first["th"])
    dx = min(q["dx"] for q in roots)
    angles = [q["th"] for q in roots]
    off = max(abs(float(np.hypot((q["y"] - yc) / ry, (q["z"] - zc) / rz)) - 1.0) for q in roots)
    if off > 0.1 and log:
        log(f"  WARNING {name}: the surfaces attached to it end at different distances from its axis (up to "
            f"{100 * off:.0f} % of the radius). The interference tube has one section, set by the nearest edge: the "
            "carry-over of the other surfaces is approximate")
    if half_centre:
        yc = 0.0
    x1 = float(xs[-1])
    if x1 - x0 < 1e-6 * L or x0 > x1:
        return None
    nx = int(np.clip(np.ceil((x1 - x0) / dx), 2, 60))
    # panel edges: the root lines first, equal division between them
    if half_centre:
        fixed = sorted({round(float(np.clip(a, -0.5 * np.pi, 0.5 * np.pi)), 9) for a in angles}
                       | {round(-0.5 * np.pi, 9), round(0.5 * np.pi, 9)})
    else:
        fixed = sorted({round(a % (2 * np.pi), 9) for a in angles}) or [0.0]
        fixed.append(fixed[0] + 2 * np.pi)
    dth = (np.pi if half_centre else 2 * np.pi) / n_circ
    th = [fixed[0]]
    for a, b in zip(fixed[:-1], fixed[1:]):
        k = max(1, int(np.ceil((b - a) / dth - 1e-6)))
        th += list(a + np.arange(1, k + 1) / k * (b - a))
    th = np.array(th)
    sx = np.linspace(x0, x1, nx + 1)
    i, j = np.indices((len(th) - 1, nx)).reshape(2, -1)
    cs, sn = np.cos(th), np.sin(th)
    if half_centre:
        cs[[0, -1]] = 0.0

    def pt(a, b):
        return np.c_[sx[b], yc + ry * cs[a], zc + rz * sn[a]]
    # corners inboard LE, outboard LE, outboard TE, inboard TE: increasing angle gives inward normals, so go back
    C = np.stack([pt(i + 1, j), pt(i, j), pt(i, j + 1), pt(i + 1, j + 1)], axis=1)
    tube = AeroMesh(C, np.zeros_like(i), i, j, [], symmetry)
    out = np.einsum("ij,ij->i", tube.normal, tube.center - np.array([0.0, yc, zc]) * [0, 1, 1]
                    - tube.center * [1, 0, 0])
    if np.median(out) < 0:
        C = C[:, [1, 0, 3, 2]]
        tube = AeroMesh(C, np.zeros_like(i), i, j, [], symmetry)
    le, te = 0.5 * (tube.corners[:, 0] + tube.corners[:, 1]), 0.5 * (tube.corners[:, 2] + tube.corners[:, 3])
    tube.colloc = le + TUBE_COLLOC * (te - le)
    tube.force_point = tube.center.copy()
    tube.attached = len(roots)
    tube.axis = np.array([yc, zc])
    return tube


# ====================================================================== coupled model
class SupersonicBodyModel(SlenderZona6Model):
    """Wing (constant-pressure panels) + moving bodies at M >= 1; results as :class:`Zona6Model` (solve / table).

    ``theory``: ``"linear"`` (axis doublets, the local compressible solution at high frequency and at M = 1) or
    ``"slender"`` (slender-body force at every frequency).
    ``n_circ``: tube panels around a full body.  ``interference`` False: no tube and no body wash on the wing."""

    def __init__(self, mesh, modes, bodies: BodyPanels, body_modes: BodyModes, mach: float, bref: float,
                 x_gust0: float | None = None, interior: np.ndarray | None = None, theory: str = "linear",
                 n_circ: int = 12, interference: bool = True, n_fine: int = N_FINE, log=None):
        if not mach >= 1.0:
            raise ValueError("SupersonicBodyModel needs M >= 1")
        self.mesh, self.modes, self.bodies, self.bm = mesh, modes, bodies, body_modes
        self.mach, self.bref = float(mach), float(bref)
        self.nw, self.nb = (0 if mesh is None else mesh.n), bodies.n
        self.carry, self.carry_load = {}, True
        self.correction = None                              # steady AIC correction, see Zona6Model
        self.thickness = None                               # section thickness of the wing, see set_thickness
        self.body_thickness = None                          # thickness of the bodies, see set_body_thickness
        self._still = None
        x = [bodies.corners[:, :, 0].min()] + ([mesh.corners[:, :, 0].min()] if mesh is not None else [])
        gx = None if mesh is None else getattr(mesh, "gust_x0", None)
        self.x_gust0 = float(x_gust0 if x_gust0 is not None else gx if gx is not None else min(x))
        self.interior = np.zeros(self.nw, bool) if interior is None else np.asarray(interior, bool)
        self.theory = theory
        if self.theory not in ("linear", "slender"):
            raise ValueError(f"theory {theory!r}: linear or slender")
        self._st = _strips(bodies)
        self._setup_bodies(bodies)
        rows = self._st["rows"]
        ctr = [np.average(bodies.centroid[r["panels"], 0], weights=bodies.area[r["panels"]]) if r["panels"].size
               else 0.5 * (r["x0"] + r["x1"]) for r in rows]
        whole, thin = pierced_strips(mesh, bodies.sections) if mesh is not None and interference else ([], set())
        if thin:
            self.interior = self.interior & ~whole
        if mesh is not None and interference and self.interior.any():
            self.interior = exposed_interior(mesh, self.interior,
                                             [s for b, s in enumerate(bodies.sections) if b not in thin])
        self.exposed = np.flatnonzero(~self.interior)
        self.held = np.flatnonzero(np.isin(self.exposed, plane_boxes(mesh)))      # a fin in the symmetry plane: no load
        self.wing, self.share, cut = (mesh, np.ones(self.nw), 0) if mesh is None or not interference else \
            cut_at_bodies(mesh, self.interior, [s for b, s in enumerate(bodies.sections) if b not in thin])
        x_far = max([float(b["x"][-1]) for b in self._sta]
                    + ([float(mesh.corners[:, :, 0].max())] if mesh is not None else []))
        self.axes, self.notes, k0 = [], [], 0
        if cut:
            self.notes.append(f"{cut} wing boxes reach into a body and are cut at its surface (their pressure is given "
                              "as the mean over the whole box; the body carries the load of the part cut off)")
        if thin:
            self.notes.append(", ".join(bodies.names[b] for b in sorted(thin)) + ": thinner than the wing strip it passes "
                              "through; the strip stays whole and the body carries the load it has alone (no interference)")
        for b, s in enumerate(self._sta):
            ns = len(s["x"]) - 1
            w = np.maximum(s["Sz"] + s["Sy"], 1e-300)
            yc, zc = float(np.average(s["yc"], weights=w)), float(np.average(s["zc"], weights=w))
            ax = {}
            for c in self._comps[b]:
                r = np.sqrt((s["Sz"] if c == 2 else s["Sy"]) / np.pi)
                ax[c] = _SlenderAxis(s["x"], r, n_fine) if self.theory == "slender" else \
                    LocalAxis(s["x"], r, 1.0, n_fine) if mach == 1.0 else BodyAxis(s["x"], r, mach, n_fine, x_far, mach_radius(*((s["Sz"], s["Sy"]) if c == 2 else (s["Sy"], s["Sz"]))))
            ch = next((a.changed for a in ax.values() if a.changed), None)
            if ch:
                self.notes.append(f"{bodies.names[b]}: {ch} (slope limit {min(SLOPE_MAX / np.sqrt(mach ** 2 - 1), SLOPE_CAP):.3g})")
            self.axes.append(dict(axis=ax, y=yc, z=zc, x=s["x"], r=np.sqrt(np.sqrt(s["Sz"] * s["Sy"]) / np.pi), k0=k0, ns=ns, xc=np.array(ctr[k0:k0 + ns])))
            k0 += ns
        self._turned_axes(x_far, n_fine)
        self.tubes = []
        half = bodies.symmetry in ("symmetric", "antisymmetric")
        if mesh is not None and self.exposed.size and interference:
            for b, sec in enumerate(bodies.sections):
                if b in thin:
                    continue
                centre = half and self._centre[b]
                t = body_tube(self.wing, self.interior, sec, centre, max(3, n_circ // 2) if centre else n_circ,
                              bodies.symmetry, log, bodies.names[b])
                if t is not None:
                    t.body = b
                    self.tubes.append(t)
        self.thin = thin
        self.free = []                                             # bodies without a tube: coupled at their axis
        if mesh is not None and self.exposed.size and interference:
            for b, a in enumerate(self.axes):
                if b in thin or b in [t.body for t in self.tubes]:
                    continue
                x0, x1 = float(self._sta[b]["x"][0]), float(self._sta[b]["x"][-1])
                nx = int(np.clip(np.ceil((x1 - x0) / float(np.min(mesh.chord))) + 1, 13, 61))
                for c in a["axis"]:
                    self.free.append(dict(body=b, comp=c, x=np.linspace(x0, x1, nx)))
        self.interference = bool(interference)
        self._build_receivers()
        if log:
            for t in self.notes:
                log("  " + t)

    # ---------------------------------------------------------------- set-up
    def _build_receivers(self):
        m, ex = self.wing, self.exposed
        parts, gam = [], []
        if m is not None and ex.size:
            parts.append(m.colloc[ex])
            gam.append(np.asarray(m.gamma)[ex])
        for t in self.tubes:
            parts.append(t.colloc)
            gam.append(t.gamma)
        for t in self.tubes:                                       # points inside: no flow there (see _solve_panels)
            q = t.colloc.copy()
            q[:, 1:] = t.axis + TUBE_INNER * (q[:, 1:] - t.axis)
            parts.append(q)
            gam.append(t.gamma)
        self.blocks, self.axis_blocks = [], []
        if not parts:
            return
        rec, g = np.vstack(parts), np.concatenate(gam)
        self.rec, self.rgam = rec, g
        nrm = [m.normal[ex]] if ex.size else []
        self.rnormal = np.vstack(nrm + 2 * [t.normal for t in self.tubes])
        if self.mach == 1.0:
            from .sonic_panel import SonicPanel
            panel = SonicPanel
        else:
            def panel(q, r, gm):
                return SupersonicPanel(q, self.mach, r, gm)
        self.blocks = [panel(q, rec, g) for q in [m] + self.tubes]
        self.axis_blocks = []
        if self.free:                                              # wash of the panels on the axes of the free bodies
            P = np.vstack([np.c_[f["x"], np.full(f["x"].size, self.axes[f["body"]]["y"]),
                                 np.full(f["x"].size, self.axes[f["body"]]["z"])] for f in self.free])
            g = np.concatenate([np.full(f["x"].size, 0.0 if f["comp"] == 2 else -0.5 * np.pi) for f in self.free])
            self.axis_points = P
            self.axis_blocks = [panel(q, P, g) for q in [m] + self.tubes]

    def clear_cache(self):
        for b in self.blocks + self.axis_blocks:
            b.clear_cache()

    # ---------------------------------------------------------------- body alone
    def _axis_wash(self, wu, gust):
        """Per body {component: W at the marching stations of its axis (n, ncol)}, columns = modes (+ gust)."""
        V = self._ring_means(self.bm.dx) + 1j * wu * self._ring_means(self.bm.d)
        return [{c: self._wash_at(a, ax, c, V, wu, gust) for c, ax in a["axis"].items()} for a in self.axes]

    def _wash_at(self, a, ax, c, V, wu, gust):
        """Cross flow of component ``c`` at the stations of the axis ``ax`` from the strip values ``V`` (nstrip, 3, nm)."""
        W = _interp_extrap(np.clip(ax.x, ax.x0, ax.x1), a["xc"], V[a["k0"]:a["k0"] + a["ns"], c, :])
        W = W * np.exp(-1j * wu * np.maximum(ax.x - ax.x1, 0.0))[:, None]                # wake: carried by the flow
        if gust:
            g = -np.exp(-1j * wu * (ax.x - self.x_gust0)) if c == 2 else np.zeros(ax.x.size)
            W = np.hstack([W, g[:, None]])
        return W

    def _add_load(self, F, b, c, ax, f):
        """Load ``f`` of the axis ``ax`` of body ``b`` onto its strips, direction ``c``."""
        a = self.axes[b]
        xm = 0.5 * (ax.x[1:] + ax.x[:-1])
        on = xm < ax.x1                                             # not the wake cylinder; a nose cone in front of
        i = np.clip(np.searchsorted(self._sta[b]["x"], xm[on], side="right") - 1, 0, a["ns"] - 1)      # the body: strip 0
        np.add.at(F[:, c], a["k0"] + i, self._facs[b] * f[on])

    def _turned_axes(self, x_far, n_fine):
        """Per body with a section turned about its axis: axes with the apparent mass along the mean principal directions
        and the angle.  ``Syz``, ``Ty``, ``Tz`` of the body keep what these axes leave (twist along the body)."""
        self.turned = {}
        for b, s in enumerate(self._sta):
            s["Ty"] = s["Tz"] = np.zeros(len(s["x"]))
            big = max(float(s["Sz"].max()), float(s["Sy"].max()))
            if self.theory == "slender" or len(self._comps[b]) < 2 or np.abs(s["Syz"]).max() <= 1e-6 * big:
                continue
            th = 0.5 * np.arctan2(2.0 * s["Syz"].sum(), float((s["Sy"] - s["Sz"]).sum()))
            c, q = np.cos(th), np.sin(th)
            S1 = c * c * s["Sy"] + q * q * s["Sz"] + 2 * c * q * s["Syz"]
            S2 = q * q * s["Sy"] + c * c * s["Sz"] - 2 * c * q * s["Syz"]
            if min(S1.max(), S2.max()) <= 1e-6 * big:               # a flat body: nothing along it, slender-body force
                continue
            P1, P2 = np.maximum(S1, 0.0), np.maximum(S2, 0.0)
            ax = [LocalAxis(s["x"], np.sqrt(S / np.pi), 1.0, n_fine) if self.mach == 1.0 else
                  BodyAxis(s["x"], np.sqrt(S / np.pi), self.mach, n_fine, x_far, mach_radius(S, T))
                  for S, T in ((P1, P2), (P2, P1))]
            self.turned[b] = (c, q, ax)
            s["Syz"] = s["Syz"] - c * q * (S1 - S2)
            s["Ty"] = s["Sy"] - c * c * S1 - q * q * S2
            s["Tz"] = s["Sz"] - q * q * S1 - c * c * S2

    def _cross_forces(self, wu, W, F):
        super()._cross_forces(wu, W, F)
        if not self.turned:
            return
        V = self._ring_means(self.bm.dx) + 1j * wu * self._ring_means(self.bm.d)
        gust = F.shape[2] > V.shape[2]
        for b, (cs, sn, axes) in self.turned.items():
            sl = slice(self.axes[b]["k0"], self.axes[b]["k0"] + self.axes[b]["ns"])
            for c in (1, 2):                                        # motion along c: the round body of that direction out,
                ax = self.axes[b]["axis"][c]                        # the two of the principal axes in
                self._add_load(F, b, c, ax, -ax.load(ax.solve(wu, self._wash_at(self.axes[b], ax, c, V, wu, gust))))
                F[sl, c] += self._strip_forces(wu, W[c], c, "Ty" if c == 1 else "Tz")[sl]
                for ax, e in zip(axes, ((None, cs, sn), (None, -sn, cs))):
                    f = ax.load(ax.solve(wu, self._wash_at(self.axes[b], ax, c, V, wu, gust)))
                    for i in (1, 2):
                        self._add_load(F, b, i, ax, e[i] * e[c] * f)

    def _body_velocity(self, sols, P, skip=None, ncol=None):
        """Velocity (Np, 3, ncol) of the axis doublets of all bodies (images included) at points ``P``; x-component
        left out (the wing boxes and the tube are parallel to x).  ``skip``: body left out, its image stays.
        A body or component without a solution (None / missing) does not contribute."""
        ncol = self._ncol if ncol is None else ncol
        V = np.zeros((P.shape[0], 3, ncol), complex)
        sym = self.bodies.symmetry
        for b, (a, sol) in enumerate(zip(self.axes, sols)):
            if not sol:
                continue
            sets = [(a["y"], 1.0)] if b != skip else []
            if sym in ("symmetric", "antisymmetric") and not self._centre[b]:
                sets.append((-a["y"], 1.0 if sym == "symmetric" else -1.0))
            for y0, sgn in sets:
                dy, dz = P[:, 1] - y0, P[:, 2] - a["z"]
                rho = np.maximum(np.hypot(dy, dz), 1e-9)
                far = np.maximum(rho, np.interp(P[:, 0], a["x"], a["r"], left=0.0, right=0.0))
                inside = rho < far                                  # inside the body: the flow moves with its section
                cy, cz = dy / rho, dz / rho
                for c, ax in a["axis"].items():
                    if c not in sol:
                        continue
                    fac = sgn * (-1.0 if c == 1 and y0 != a["y"] else 1.0)
                    u, v = ax.field(sol[c], P[:, 0], far)          # Phi / rho, Phi_rho
                    u = np.where(inside[:, None], v, u)
                    e = cz if c == 2 else cy                       # phi = e Phi
                    V[:, 1] += fac * (e * cy)[:, None] * (v - u)
                    V[:, 2] += fac * (e * cz)[:, None] * (v - u)
                    V[:, c] += fac * u
        return V

    # ---------------------------------------------------------------- solution
    def _solve(self, k: float, gust: bool):
        wu = float(k) / self.bref
        nm = self.bm.d.shape[2]
        self._ncol = ncol = nm + (1 if gust else 0)
        W = self._axis_wash(wu, gust)
        F = np.zeros((self._st["nstrip"], 3, ncol), complex)
        sols = [{c: ax.solve(wu, Wb[c]) for c, ax in a["axis"].items()} for a, Wb in zip(self.axes, W)]

        def seen(s):                                                # what the wing and the other bodies see
            return [None if b in self.thin else q for b, q in enumerate(s)]
        others = len(self.axes) > 1 or (self.bodies.symmetry in ("symmetric", "antisymmetric") and not all(self._centre))
        if self.free and others:                                    # wash of the other bodies and images on these axes
            first, i0 = sols, 0
            sols = [dict(s) for s in sols]
            for f in self.free:
                b, c, s = f["body"], f["comp"], slice(i0, i0 + f["x"].size)
                i0 = s.stop
                W[b][c] = W[b][c] - self._axis_basis(f, wu) @ self._body_velocity(seen(first), self.axis_points[s],
                                                                                 skip=b)[:, c]
                sols[b][c] = self.axes[b]["axis"][c].solve(wu, W[b][c])
        dcp = np.zeros((self.nw, ncol), complex)
        self.tube_cp = []
        if self.blocks:
            ne = self.exposed.size
            rhs = np.zeros((self.rec.shape[0], ncol), complex)
            Ww = self.modes.hx_c + 1j * wu * self.modes.h_c
            if gust:
                Ww = np.hstack([Ww, self._wing_gust(wu)[:, None]])
            rhs[:ne] = Ww[self.exposed]
            if self.interference:
                rhs[:ne] -= np.einsum("pk,pkc->pc", self.rnormal[:ne], self._body_velocity(seen(sols), self.rec[:ne]))
                i0 = ne
                if others:                                          # other bodies and images on this tube
                    for t in 2 * self.tubes:
                        s = slice(i0, i0 + t.n)
                        rhs[s] -= np.einsum("pk,pkc->pc", self.rnormal[s],
                                            self._body_velocity(seen(sols), self.rec[s], skip=t.body))
                        i0 += t.n
            A = self._panel_matrix(k)
            rhs[self.held] = 0.0
            p = _solve_panels(A, rhs, ne)
            if self.thickness is not None:
                p = self._thick(A, p, rhs, k)
            if self.correction is not None:
                p = self._corrected(A, p, k)
            for f in self.free:
                b, c = f["body"], f["comp"]
                W[b][c] = W[b][c] - f.pop("wash") @ p
                sols[b][c] = self.axes[b]["axis"][c].solve(wu, W[b][c])
            dcp[self.exposed] = p[:ne] * self.share[self.exposed][:, None]
            i0 = ne
            for t in self.tubes:
                pt = p[i0:i0 + t.n]
                i0 += t.n
                self.tube_cp.append(pt)
                a, edges = self.axes[t.body], self._sta[t.body]["x"]
                i = np.clip(np.searchsorted(edges, t.center[:, 0], side="right") - 1, 0, a["ns"] - 1)
                f = (pt * t.area[:, None])[:, None, :] * t.normal[:, :, None]
                if len(self._comps[t.body]) == 1:                    # half body: the other half takes up the rest
                    f[:, [c for c in range(3) if c != self._comps[t.body][0]]] = 0.0
                np.add.at(F, a["k0"] + i, f)
        for b, (a, s) in enumerate(zip(self.axes, sols)):
            for c, ax in a["axis"].items():
                self._add_load(F, b, c, ax, ax.load(s[c]))
        for t in self.body_thickness or []:
            self._add_thickness_load(F, t, W[t["body"]][t["comp"]])
        self._cross_forces(wu, self._body_w(wu, gust), F)
        if self.inlet is not None:
            F += self.inlet.forces(k, gust)
        cpb = self._panel_pressure(F)
        return dcp, cpb, F

    def _panel_matrix(self, k):
        """Influence of the exposed wing boxes and the tube panels on the wing and tube conditions; keeps the wash on the
        axis of every free body in ``f["wash"]``."""
        wu = float(k) / self.bref
        A = np.hstack([self.blocks[0].aic(k, self.bref)[:, self.exposed]]
                      + [b.aic(k, self.bref) for b in self.blocks[1:]])
        if self.free:                                               # panels -> axis of a free body -> panels
            R = np.hstack([self.axis_blocks[0].aic(k, self.bref)[:, self.exposed]]
                          + [b.aic(k, self.bref) for b in self.axis_blocks[1:]])
            i0 = 0
            for f in self.free:
                f["wash"] = self._axis_basis(f, wu) @ R[i0:i0 + f["x"].size]
                unit = [None] * len(self.axes)
                unit[f["body"]] = {f["comp"]: self.axes[f["body"]]["axis"][f["comp"]].solve(
                    wu, self._axis_basis(f, wu))}
                V = self._body_velocity(unit, self.rec, ncol=f["x"].size)
                A = A - np.einsum("pk,pkc->pc", self.rnormal, V) @ R[i0:i0 + f["x"].size]
                i0 += f["x"].size
        if self.held.size:
            A = np.array(A)
            A[self.held] = 0.0
            A[self.held, self.held] = 1.0
        return A

    def set_thickness(self, factor, rate_factor=None):
        """Section thickness of the wing boxes: the factors F and H per box of
        :func:`flaap.aero.supersonic_panel.zona7_gaf_table` (``dCp = H p(k) + (F - H) p(0)``, p of the flat boxes in the
        presence of the bodies).  The panels around a body follow the wing pressures of the thick sections, so the
        pressure carries over from the wing root to the body side; the body itself stays linear."""
        F = np.broadcast_to(np.asarray(factor, float), (self.nw,)).copy()
        H = F if rate_factor is None else np.broadcast_to(np.asarray(rate_factor, float), (self.nw,)).copy()
        ex = self.exposed
        if not (np.all(np.isfinite(F[ex]) & (F[ex] > 0.0)) and np.all(np.isfinite(H[ex]))):
            raise ValueError("zona7 thickness factor must be finite and > 0 in every box (slope too large for the "
                             "second-order theory)")
        self.thickness, self._still = (F, H), None

    def set_body_thickness(self):
        """Lift of the thick bodies (config ``body_thickness shock_expansion``): the difference between the second-order
        shock-expansion method (:class:`flaap.aero.body_shock_expansion.ShockExpansionBody`) and the theory of the axis,
        both steady at constant cross flow, is added to the load of every strip, times the cross flow of the moment
        (quasi-steady).  That cross flow is averaged over the body ahead with the weights by which the method fades the
        state behind a corner.  Returns one dict per body: ``name``, ``linear`` and ``thick`` (dCN/dalpha on the largest
        section), ``x_linear``, ``x_thick`` (centre of pressure), or ``left`` (why the body stays linear)."""
        from .body_shock_expansion import ShockExpansionBody
        if not self.mach > 1.0:
            raise ValueError("the shock-expansion method needs a Mach number above 1")
        self.clear_cache()
        self.body_thickness, info = [], []
        for b, (a, s) in enumerate(zip(self.axes, self._sta)):
            name, big = self.bodies.names[b], max(float(s["Sz"].max()), float(s["Sy"].max()))
            if len(self._comps[b]) == 2 and np.abs(s["Sz"] - s["Sy"]).max() > 0.01 * big or np.abs(s["Syz"]).max() > 0.01 * big:
                info.append(dict(name=name, left="its section is not round"))
                continue
            x = s["x"]
            r = np.sqrt((s["Sz"] if 2 in a["axis"] else s["Sy"]) / np.pi)
            axis = next(iter(a["axis"].values()))
            cont = marching_contour(x, r, self.mach)
            aft = x >= x[int(np.argmax(r))]                               # a steep tail: the cone the axis has there
            thick = ShockExpansionBody(x, np.where(aft, np.interp(x, cont["x"], cont["r"]), r), self.mach)
            full = np.zeros((self._st["nstrip"], 3), complex)
            fac, sl = self._facs[b], slice(a["k0"], a["k0"] + a["ns"])
            self._add_load(full, b, 2, axis, axis.load(axis.solve(0.0, np.ones((axis.x.size, 1))))[:, 0])
            lin = full[sl, 2].real / fac                                  # force of each strip per unit cross flow (-alpha)
            se = thick.average(x[:-1], x[1:]) * np.diff(x)
            xm, area = 0.5 * (x[1:] + x[:-1]), np.pi * float(r.max()) ** 2
            both = min(abs(lin.sum()), abs(se.sum())) > 0.05 * area        # a body closed at both ends: a pure moment
            info.append(dict(name=name, linear=float(-lin.sum() / area), thick=float(se.sum() / area),
                             x_linear=float((lin * xm).sum() / lin.sum()) if both else None,
                             x_thick=thick.lift_slope()[1] if both else None,
                             changed=thick.changed))
            for c in a["axis"]:
                self.body_thickness.append(dict(body=b, comp=c, strips=sl, force=fac * (-se - lin), flow=thick,
                                                at=np.clip(np.searchsorted(x, thick.x, side="right") - 1, 0, a["ns"] - 1)))
        return info

    def _add_thickness_load(self, F, t, W):
        """Load of :meth:`set_body_thickness` for the cross flow ``W`` at the stations of the axis of the body."""
        fl, ax = t["flow"], self.axes[t["body"]]["axis"][t["comp"]]
        w = _interp_extrap(np.clip(fl.x, ax.x[0], ax.x1), ax.x, W)
        for i in range(1, len(w)):
            w[i] += fl.memory[i] * (w[i - 1] - w[i])
        n = len(t["force"])
        den = np.bincount(t["at"], weights=fl.dx, minlength=n)
        num = np.zeros((n, w.shape[1]), complex)
        np.add.at(num, t["at"], fl.dx[:, None] * w)
        F[t["strips"], t["comp"]] += t["force"][:, None] * num / np.maximum(den, 1e-300)[:, None]

    def _thick(self, A, p, rhs, k):
        """Panel pressures ``p`` of the flat wing -> thick sections."""
        ne = self.exposed.size
        F, H = (x[self.exposed][:, None] for x in self.thickness)
        if k == 0.0 or np.array_equal(F, H):
            return self._with_wing(A, p, F * p[:ne])
        if self._still is None:                                     # wing pressures of a unit condition at k = 0
            wash = [f["wash"] for f in self.free]
            A0 = self._panel_matrix(0.0)
            for f, w in zip(self.free, wash):
                f["wash"] = w
            self._still = _solve_panels(A0, np.eye(A0.shape[0], dtype=complex), ne)[:ne]
        return self._with_wing(A, p, H * p[:ne] + (F - H) * (self._still @ rhs))

    @staticmethod
    def _with_wing(A, p, pw):
        """Pressures with the wing part replaced by ``pw``; the tube follows it."""
        ne = pw.shape[0]
        pt = p[ne:]
        if pt.shape[0]:
            pt = pt - np.linalg.lstsq(A[ne:, ne:], A[ne:, :ne] @ (pw - p[:ne]), rcond=None)[0]
        return np.vstack([pw, pt])

    def wing_operator(self, k: float) -> np.ndarray:
        """Influence matrix of the wing boxes (Nw,Nw) in the presence of the bodies, for the box pressures of the
        results: the tube panels are eliminated.  Boxes inside a body: rows and columns of the unit matrix."""
        return self._wing_operator(self._panel_matrix(k)) if self.blocks else np.eye(self.nw, dtype=complex)

    def _wing_operator(self, A):
        ex, ne = self.exposed, self.exposed.size
        G = _solve_panels(A, np.eye(A.shape[0], ne, dtype=complex), ne)[:ne]     # wing pressures of a unit normalwash
        D = np.eye(self.nw, dtype=complex)
        F = 1.0 if self.thickness is None else self.thickness[0][ex]
        D[np.ix_(ex, ex)] = np.linalg.inv(G) / (self.share[ex] * F)[None, :]
        return D

    def _corrected(self, A, p, k):
        """Panel pressures ``p`` with the ``correction`` of the wing boxes; the tube follows the corrected wing."""
        ex, ne = self.exposed, self.exposed.size
        D = self._wing_operator(A)
        q = np.zeros((self.nw, p.shape[1]), complex)
        q[ex] = p[:ne] * self.share[ex][:, None]
        q = self.correction.solve(D, D @ q, k, self.modes.names)
        return self._with_wing(A, p, q[ex] / self.share[ex][:, None])

    def _axis_basis(self, f, wu):
        """Cross flow at the marching stations of a free body for unit values at the coupling stations ``f["x"]``
        (linear between them; behind the body carried by the flow)."""
        ax = self.axes[f["body"]]["axis"][f["comp"]]
        B = _interp_extrap(np.clip(ax.x, ax.x0, ax.x1), f["x"], np.eye(f["x"].size))
        return B * np.exp(-1j * wu * np.maximum(ax.x - ax.x1, 0.0))[:, None]

    def _wing_gust(self, wu):
        """Gust normalwash of the wing boxes, as the wing-alone model."""
        from types import SimpleNamespace
        from .gaf import AeroModel
        return AeroModel.gust_normalwash(SimpleNamespace(mesh=self.wing, bref=self.bref, x_gust0=self.x_gust0),
                                         wu * self.bref)

    def table(self, kvals, gust: bool = True, keep_cp: bool = True, verbose=False):
        try:
            return super().table(kvals, gust, keep_cp, verbose)
        finally:
            self.clear_cache()


def _solve_panels(A, rhs, nw: int):
    """Pressures of the wing panels (first ``nw``) and the tube panels.

    The wing conditions are met exactly.  The tube has two rows per panel: no flow through its surface and no flow inside
    it.  Both hold for the exact solution; the panels alone would leave the flow inside undetermined, and a supersonic flow
    in a closed duct is not damped: errors of the discretisation grow from ring to ring.  Least squares over both rows."""
    if A.shape[0] == A.shape[1]:
        return np.linalg.solve(A, rhs)
    X = np.linalg.solve(A[:nw, :nw], np.hstack([A[:nw, nw:], rhs[:nw]]))
    nt = A.shape[1] - nw
    pt = np.linalg.lstsq(A[nw:, nw:] - A[nw:, :nw] @ X[:, :nt], rhs[nw:] - A[nw:, :nw] @ X[:, nt:], rcond=None)[0]
    return np.vstack([X[:, nt:] - X[:, :nt] @ pt, pt])


def _interp_extrap(x, xp, V):
    """Linear interpolation of the rows of ``V`` (n, m) at ``xp``, continued linearly beyond the ends."""
    if len(xp) == 1:
        return np.repeat(V, len(x), axis=0)
    i = np.clip(np.searchsorted(xp, x) - 1, 0, len(xp) - 2)
    t = ((x - xp[i]) / (xp[i + 1] - xp[i]))[:, None]
    return (1.0 - t) * V[i] + t * V[i + 1]
