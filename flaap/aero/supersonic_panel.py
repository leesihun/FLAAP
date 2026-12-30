"""Unsteady supersonic lifting-surface method for interfering, non-coplanar surfaces (``aero_method zona7``).

Constant-pressure panel method of the ZONA51 / ZONA7 family (Appa's constant pressure method, the harmonic
gradient method of Chen & Liu, Woodward's steady constant-pressure panels): the same boxes and the same
unknowns as the doublet-lattice method - one complex ``dCp`` per box, one normalwash condition at a control
point per box - so everything downstream of the AIC (GAF table, gust column, pressures, splines, flutter, gust,
trim and loads routes) is that of the DLM.  Unlike the Mach box method (:mod:`flaap.aero.supersonic`) it needs
no diaphragm, takes any number of lifting surfaces in any planes (wing + tail, T-tail, fin, winglet, dihedral)
and works with the y = 0 image for ``symmetric`` / ``antisymmetric`` half models.

Formulation
-----------
Linearised potential flow at M > 1, harmonic motion ``e^{i w t}``, ``nu = w / U = k / b_ref``, x downstream.
A lifting surface is a doublet sheet of potential jump ``dphi`` with (``dCp = Cp_lower - Cp_upper``)

    d(dphi)/dx + i nu dphi = U dCp / 2

A box of constant ``dCp`` with its wake is therefore the difference of two semi-infinite strips that start at
its leading and at its trailing edge, each with ``dphi / U = dCp E(d) / 2``, ``E(d) = (1 - e^{-i nu d})/(i nu)``
(``E = d`` at ``nu = 0``), d = distance downstream of the edge.  The normalwash at a point P with normal n_r is

    w / U = - 1/(2 pi) (n_r . grad) (n_s . grad)  f.p. Int  dphi/U  G dS,
    G = e^{-i lam x0} cos(kap R) / R    inside the upstream Mach cone of P (R^2 > 0, x0 > 0), else 0,
    R^2 = x0^2 - beta^2 r^2,  beta^2 = M^2 - 1,  lam = nu M^2 / beta^2,  kap = nu M / beta^2,

with x0 = x_P - xi, r = distance of P from the sending point in the y-z plane.  G is the source solution of
the supersonic convected wave equation (two waves with delays x0 / (U +- a)).

The chordwise (x) integration is done FIRST and exactly, with the substitution ``x0 = a cosh(chi)``,
``a = beta r`` (the integrand loses its 1/R Mach-cone singularity), then the two cross-flow derivatives are
taken analytically.  For one edge at streamwise distance X upstream of P this gives the two edge functions

    P1(X, a) =  2 Int_0^chi_m [ N0 sech^2 - a N1 sech ] dchi
    P2(X, a) = -2 Int_0^chi_m [ a^2 N2 sech^2 - 3 a N1 sech^3 + 3 N0 sech^4 ] dchi
               - 2 a^4 cos(kap R_X) e^{-i lam X} / (X^2 R_X)
    chi_m = acosh(X / a),  R_X = sqrt(X^2 - a^2),  x' = a cosh(chi),  R' = a sinh(chi),
    N0, N1, N2 = cos(kap R') x (F, F', F''),   F(x') = E(X - x') e^{-i lam x'}

(steady: ``P1 = 2 R_X``, ``P2 = -4 R_X - 2 a^2 / R_X``; a -> 0: ``P1 = 2 E(X)``, ``P2 = -4 E(X)``), and

    D[r, s] = 1/(8 pi) [ W(leading edge of s) - W(trailing edge of s) ],
    W(edge) = f.p. Int over (edge span inside the Mach forecone of r) [ T1 P1 / r^2 + T2 P2 / r^4 ] dt

``w_r / U = sum_s D[r, s] dCp_s`` (FLAAP / DLM convention, ``dCp`` positive for lift).  t is the spanwise
coordinate of the sending point in the sender plane measured from the foot of P, ``r^2 = t^2 + zbar^2``,
``X = X0 - tan(sweep of the edge) t``, ``T1 = cos(g_r - g_s)`` (planar part) and
``T2 = zbar (zbar cos(g_r - g_s) + t sin(g_r - g_s))`` (non-planar part), the same T1 / T2 as the DLM kernel.
The order of integration matters: integrating spanwise first loses the contribution of the apex of the Mach
cone (a 2-D box would then induce no downwash on itself instead of ``w/U = -beta dCp / 4``, Ackeret).

Singularities
~~~~~~~~~~~~~
* Mach cone: the cone cuts the edge at the roots of ``X(t)^2 = beta^2 (t^2 + zbar^2)`` (a segment for a
  supersonic edge, |tan sweep| < beta, a ray for a subsonic edge).  P1 ends there like sqrt, P2 like
  1 / sqrt (integrable); the quadrature variable ``t - t_root = +- v^2`` makes both regular.
* Panel foot (t = 0): 1 / t^2 for coplanar boxes (Hadamard finite part - the self term and every box of
  the receiver's own strip) and the near-singular 1 / (t^2 + zbar^2), 1 / (t^2 + zbar^2)^2 for boxes just
  above / below.  The first two Taylor terms of P1 and P2 about t = 0 are subtracted and integrated in
  closed form (finite part); the remainder is regular (at most logarithmic).
* A control point exactly on the downstream extension of a side edge of another surface's box is a
  logarithmic singularity of every constant-pressure / doublet-lattice method (:func:`mesh_requirements`
  reports it): align the strips of surfaces lying in one plane behind each other.

Control and load points
~~~~~~~~~~~~~~~~~~~~~~~
The pressure of a box is constant, so its force acts at the box centroid; the normalwash is satisfied at the
mid-span of the box at a chord fraction ``x_c`` (:func:`panel_mesh` returns the DLM mesh with ``colloc`` /
``force_point`` moved there - the launcher does this for ``aero_method zona7`` before the splines are built,
so mode shapes, control modes, gust and nodal loads use the right points).  ``x_c`` is chosen per strip from
the edge Mach number of the strip's leading edge, ``m = beta / |tan(sweep)|`` (sweep in the plane of the
strip; m < 1: subsonic leading edge), by :func:`control_fractions`:

* m >= 1.5 (supersonic leading edge, also every unswept or mildly swept edge): ``x_c = 0.5``.  The box
  then is a mid-point rule for the chordwise pressure: second-order convergence of the unsteady 2-D
  (Garrick-Rubinow) solution, e.g. 4e-4 relative error at 32 boxes per chord, M 1.2, k 0.5, against 1.3e-2
  with ``x_c = 0.95``.
* m <= 1 (subsonic or sonic leading edge): ``x_c = 0.95``.  Behind a subsonic edge the flow is close to the
  slender-wing cross flow, where the box potential jump obeys ``S_i = (T_i - (1 - x_c) S_(i-1)) / x_c``
  down a strip: the error amplification ``-(1 - x_c) / x_c`` is -1 at mid-chord (the solution oscillates
  from box to box and does not converge) and -0.05 at 95 %.  The 95 % point is first order (C_L_alpha of a
  delta wing, m = 0.69: +9.4 / +4.5 / +2.1 % at 8x8 / 16x16 / 32x32 boxes, +1.4 % at 16x32).
* 1 < m < 1.5: linear blend in m (no jump in the results when sweep or Mach number carry an edge
  through the sonic condition).
* narrow boxes, ``r = beta x box width / box chord <= 1.05`` (largest box chord of the strip): at least
  ``x_c = 0.75``, also behind a supersonic leading edge.  The Mach cone of a mid-chord control point then
  reaches past both sides of its own box, the flow in the strip is again that of a slender wing and the
  mid-chord point is unstable: on an unswept rectangular wing with r = 0.83 the pressure alternates from box to
  box and grows about 1.4 times per box (3000 times the pressure itself after 30 boxes, a wing with 16 boxes per
  chord and a tail behind it already useless).  With 0.75 it decays for every r, and the lift of rectangular
  wings (exact: ``4 / beta (1 - 1 / (2 beta A))``) is slightly closer than with 0.5.  r >= 1.2: no change; linear
  between.

Trailing edges need no rule: the method has no Kutta condition to impose, and subsonic trailing edges
converge with either control point (reverse-flow delta wing, tests/test_supersonic_panel.py).  A raked
tip or a crank is modelled as its own surface (side edges are streamwise, as in CAERO1), and each strip
takes the rule of its own leading edge.

Limits
~~~~~~
Linear theory: no shocks, no viscosity; thickness only through the optional second/third-order local factor
of :mod:`flaap.aero.section_thickness` (``thickness_section``, :func:`zona7_gaf_table` ``thickness_factor``:
Busemann / Van Dyke 2-D relation applied box by box, simple sweep).  The shortest wave on the surface has the length
``2 pi (M - 1) / (nu M)`` (upstream-running wave), which becomes very short as M -> 1: the box chord has to
resolve it (:func:`mesh_requirements`) and the theory itself fails near M = 1 (use TSD there).  Bodies are
not modelled.

References
----------
* K. Appa, "Constant pressure panel method for supersonic unsteady airload analysis", J. Aircraft 24 (1987).
* P. C. Chen, D. D. Liu, "A harmonic gradient method for unsteady supersonic flow calculations",
  J. Aircraft 22 (1985); D. D. Liu, D. K. James, P. C. Chen, A. S. Pototzky, "Further studies of harmonic
  gradient method for supersonic aeroelastic applications", J. Aircraft 28 (1991) (ZONA51).
* F. A. Woodward, "Analysis and design of wing-body combinations at subsonic and supersonic speeds",
  J. Aircraft 5 (1968) (steady constant-pressure panels).
* R. L. Harder, W. P. Rodden, "Kernel function for nonplanar oscillating surfaces in supersonic flow",
  J. Aircraft 8 (1971); M. T. Landahl, "Kernel function for nonplanar oscillating surfaces in a subsonic
  flow", AIAA J. 5 (1967) (T1 / T2 decomposition).
* I. E. Garrick, S. I. Rubinow, NACA Rep. 846 (1946) (2-D check); MSC Nastran Aeroelastic Analysis User's
  Guide, ZONA51; ZAERO Theoretical Manual, ZONA7.
"""
from __future__ import annotations

import copy

import numpy as np

from ..geometry import AeroMesh
from .dlm import hold_plane_boxes

__all__ = ["SupersonicPanel", "panel_mesh", "control_fractions", "leading_edge_mach", "zona7_gaf_table",
           "mesh_requirements", "PANEL_CONTROL", "PANEL_FORCE"]

PANEL_CONTROL = "auto"  # control point chord fraction: "auto" (control_fractions) or one number for all boxes
CONTROL_SUPERSONIC_LE = 0.5   # x_c behind a supersonic leading edge (m >= EDGE_MACH_BLEND[1])
CONTROL_SUBSONIC_LE = 0.95    # x_c behind a subsonic / sonic leading edge (m <= EDGE_MACH_BLEND[0])
EDGE_MACH_BLEND = (1.0, 1.5)  # linear blend of x_c between these edge Mach numbers
PANEL_FORCE = 0.5       # chord fraction of the load point (constant pressure: the centroid)
BOX_PER_WAVE = 0.08     # box chord <= 0.08 x the convected wavelength 2 pi b / k (as auto_aero.BOX_PER_WAVE)
CONTROL_NARROW = 0.75         # least x_c in a strip of narrow boxes (beta x width / chord <= NARROW_BLEND[0])
NARROW_BLEND = (1.05, 1.2)    # linear blend between these box ratios
SLENDER_RATIO = 1.0     # behind a subsonic leading edge: beta x strip width / box chord <= this (median)
_PLANAR_TOL = 1e-6      # |zbar| below this x box width: coplanar (non-planar part dropped), as in dlm.py
_SMALL_A = 1e-6         # a / X below this: a -> 0 limits of the edge functions


def _gl01(n):
    x, w = np.polynomial.legendre.leggauss(n)
    return 0.5 * (x + 1.0), 0.5 * w


_GC, _WC = _gl01(8)                     # chordwise (chi) rule per segment
_N2_STEPS = np.array([1, 2, 3, 4, 6, 8, 12, 16, 24, 32, 48, 64, 96, 128, 192, 256, 384, 512, 1024, 4096])
_CHI_SEG = 2.0                          # longest chi segment
_PHASE_SEG = 4.0                        # largest phase change per segment [rad]
_CHUNK = 6e4                            # quadrature points per vectorised block (cache size, not accuracy)
_PLAN_CACHE_POINTS = 1.2e7              # keep the span quadrature plan between k values up to this many points


# ------------------------------------------------------------------ edge functions (chordwise integrals)
def _edge_functions(X, a, nu, mach):
    """P1(X, a), P2(X, a) of the module docstring for flat arrays ``X > a >= 0`` (points inside the cone)."""
    if mach == 1.0:                       # aero_method sonic: the limit M -> 1, a holds r (see _edge_plan)
        from .sonic_panel import sonic_edge_functions
        return sonic_edge_functions(X, a, nu)
    X = np.asarray(X, float)
    a = np.asarray(a, float)
    R = np.sqrt(np.maximum((X - a) * (X + a), 0.0))
    R = np.maximum(R, 1e-14 * np.abs(X) + 1e-300)
    if nu == 0.0:
        return 2.0 * R, -4.0 * R - 2.0 * a * a / R
    b2 = mach * mach - 1.0
    lam, kap = nu * mach * mach / b2, nu * mach / b2
    P1 = np.empty(X.shape, complex)
    P2 = np.empty(X.shape, complex)
    EX = -np.expm1(-1j * nu * X) / (1j * nu)
    small = a < _SMALL_A * X
    P1[small] = 2.0 * EX[small]
    P2[small] = -4.0 * EX[small]
    idx = np.flatnonzero(~small)
    if idx.size == 0:
        return P1, P2
    Xi, ai, Ri = X[idx], a[idx], R[idx]
    chim = np.log((Xi + Ri) / ai)
    n1 = np.maximum(np.ceil(chim / _CHI_SEG), 1).astype(int)
    n2 = np.maximum(np.ceil((lam + kap) * (Xi - ai) / _PHASE_SEG), 1).astype(int)
    n2 = _N2_STEPS[np.minimum(np.searchsorted(_N2_STEPS, n2), _N2_STEPS.size - 1)]
    key = n1 * 10000 + n2
    order = np.argsort(key, kind="stable")
    ks = key[order]
    cuts = np.flatnonzero(np.diff(ks)) + 1
    p1 = np.empty(idx.size, complex)
    p2 = np.empty(idx.size, complex)
    for grp in np.split(order, cuts):
        m1, m2 = int(n1[grp[0]]), int(n2[grp[0]])
        nseg = m1 + m2 - 1
        step = max(1, int(_CHUNK // (nseg * _GC.size)))
        for i0 in range(0, grp.size, step):
            g = grp[i0:i0 + step]
            x, aa, cm = Xi[g][:, None], ai[g][:, None], chim[g][:, None]
            bnd = cm * np.linspace(0.0, 1.0, m1 + 1)[None, :]
            if m2 > 1:
                xs = aa + (x - aa) * (np.arange(1, m2) / m2)[None, :]
                bnd = np.sort(np.hstack([bnd, np.log((xs + np.sqrt((xs - aa) * (xs + aa))) / aa)]), axis=1)
            d = np.diff(bnd, axis=1)
            chi = (bnd[:, :-1, None] + d[:, :, None] * _GC[None, None, :]).reshape(g.size, -1)
            wt = (d[:, :, None] * _WC[None, None, :]).reshape(g.size, -1)
            ch, sh = np.cosh(chi), np.sinh(chi)
            xp = aa * ch
            # real arithmetic (same integrand as N0, N1, N2 of the docstring, regrouped): with
            # th = nu (x - xp):  ed = e^{-i th} = (1 - q) - i st,  E = (1 - ed) / (i nu) = (st - i q) / nu,
            # q = 1 - cos th = 2 sin^2(th/2), st = sin th;  c wt = cos(kap a sinh) wt e^{-i lam xp} = C - i S
            hs = np.sin((0.5 * nu) * (x - xp))
            st = 2.0 * hs * np.cos((0.5 * nu) * (x - xp))
            q = 2.0 * hs * hs
            th2 = lam * xp
            cw = np.cos(kap * aa * sh) * wt
            C, S = np.cos(th2) * cw, np.sin(th2) * cw
            ur, ui = (C * st - S * q) / nu, -(C * q + S * st) / nu        # c wt E
            ec = 1.0 - q
            vr, vi = C * ec - S * st, -(C * st + S * ec)                   # c wt ed
            s = 1.0 / ch
            sp = np.stack([s, s * s, s * s * s, (s * s) * (s * s)], axis=-1)
            U = np.einsum("ij,ijk->ik", ur, sp) + 1j * np.einsum("ij,ijk->ik", ui, sp)
            V = np.einsum("ij,ijk->ik", vr, sp[..., :3]) + 1j * np.einsum("ij,ijk->ik", vi, sp[..., :3])
            a1 = aa[:, 0]
            # p1 = 2 Sum wt (N0 s^2 - a N1 s),  p2 = -2 Sum wt (a^2 N2 s^2 - 3 a N1 s^3 + 3 N0 s^4)
            p1[g] = 2.0 * (U[:, 1] + 1j * lam * a1 * U[:, 0] + a1 * V[:, 0])
            p2[g] = -2.0 * (-lam * lam * a1 * a1 * U[:, 1] + 3j * lam * a1 * U[:, 2] + 3.0 * U[:, 3]
                            + 1j * (2.0 * lam - nu) * a1 * a1 * V[:, 1] + 3.0 * a1 * V[:, 2])
    p2 -= 2.0 * ai ** 4 * np.cos(kap * Ri) * np.exp(-1j * lam * Xi) / (Xi * Xi * Ri)
    P1[idx] = p1
    P2[idx] = p2
    return P1, P2


# ------------------------------------------------------------------ spanwise (finite part) integration
def _cone_interval(ta, tb, X0, tau, zb, beta):
    """Part [l, u] of the edge span [ta, tb] inside the Mach forecone of the receiver, and the two roots
    of ``(X0 - tau t)^2 = beta^2 (t^2 + zb^2)`` (+-1e300 when missing)."""
    A = tau * tau - beta * beta
    p = X0 * tau
    s = beta * np.sqrt(np.maximum(X0 * X0 + A * zb * zb, 0.0))
    C = X0 * X0 - beta * beta * zb * zb
    den = np.where(p >= 0, p + s, p - s)
    with np.errstate(divide="ignore", invalid="ignore"):
        r1 = C / den
        r2 = den / A
    r1 = np.nan_to_num(r1, nan=1e300, posinf=1e300, neginf=-1e300)
    r2 = np.nan_to_num(r2, nan=1e300, posinf=1e300, neginf=-1e300)
    c1 = np.clip(np.minimum(r1, r2), ta, tb)
    c2 = np.clip(np.maximum(r1, r2), ta, tb)
    lo = np.stack([ta, c1, c2])
    hi = np.stack([c1, c2, tb])
    mid = 0.5 * (lo + hi)
    Xm = X0 - tau * mid
    ok = (Xm > 0) & (Xm * Xm - beta * beta * (mid * mid + zb * zb) > 0)
    score = np.where(ok, hi - lo, -1.0)
    j = np.argmax(score, axis=0)[None]
    return (np.take_along_axis(lo, j, 0)[0], np.take_along_axis(hi, j, 0)[0],
            np.take_along_axis(score, j, 0)[0], r1, r2)


def _edge_plan(rec, rgam, e0, e1, mach, n_near=8, n_far=6, far=True):
    """Frequency-independent part of :func:`_edge_integrals`: geometry, Mach-cone intervals, span quadrature
    points (X, a) and the closed-form finite-part integrals.  :func:`_edge_eval` adds the edge functions at
    one frequency (one call of :func:`_edge_functions` for all points)."""
    beta = np.sqrt(mach * mach - 1.0)
    rfac = beta if mach > 1.0 else 1.0           # the edge functions take a = beta r; at M = 1 (sonic_panel) r itself
    dy, dz = e1[:, 1] - e0[:, 1], e1[:, 2] - e0[:, 2]
    w = np.hypot(dy, dz)
    cg, sg = dy / w, dz / w
    tau = ((e1[:, 0] - e0[:, 0]) / w)[None, :]
    d = rec[:, None, :] - e0[None, :, :]
    ybar = d[..., 1] * cg + d[..., 2] * sg
    zbar = -d[..., 1] * sg + d[..., 2] * cg
    wb = np.broadcast_to(w[None, :], ybar.shape)
    zbar = np.where(np.abs(zbar) < _PLANAR_TOL * wb, 0.0, zbar)
    X0 = d[..., 0] - tau * ybar
    dg = rgam[:, None] - np.arctan2(dz, dy)[None, :]
    l, u, score, r1, r2 = _cone_interval(-ybar, wb - ybar, X0, np.broadcast_to(tau, ybar.shape), zbar, beta)
    act = np.flatnonzero((score > 1e-9 * wb).ravel())
    plan = {"shape": ybar.shape, "act": act, "mach": float(mach), "npts": 0}
    if act.size == 0:
        return plan
    l, u, r1, r2 = l.ravel()[act], u.ravel()[act], r1.ravel()[act], r2.ravel()[act]
    X0, zb, wa = X0.ravel()[act], zbar.ravel()[act], wb.ravel()[act]
    tau = np.broadcast_to(tau, ybar.shape).ravel()[act]
    cdg, sdg = np.cos(dg).ravel()[act], np.sin(dg).ravel()[act]
    ln = u - l
    rd = np.minimum(np.maximum(l - r1, r1 - u), np.maximum(l - r2, r2 - u))     # roots outside [l, u]: > 0
    d0 = np.maximum(np.maximum(l, -u), 0.0)                                      # t = 0 outside [l, u]: > 0
    isfar = (rd >= 1.0 * ln) & (np.hypot(d0, zb) >= 1.5 * ln) if far else np.zeros(l.size, bool)
    pts = []                                    # (X, a) blocks of the edge function evaluations

    def points(t, X0, tau, zb):
        r2_ = t * t + zb * zb
        pts.append(((X0 - tau * t).ravel(), (rfac * np.sqrt(r2_)).ravel()))
        return r2_

    f = np.flatnonzero(isfar)
    plan["far"] = None
    if f.size:
        g, gw = _gl01(n_far)
        t = l[f, None] + ln[f, None] * g[None, :]
        rr = points(t, X0[f, None], tau[f, None], zb[f, None])
        T2 = zb[f, None] * (zb[f, None] * cdg[f, None] + t * sdg[f, None])
        plan["far"] = dict(idx=f, shape=t.shape, gw=gw, rr=rr, T2=T2, cdg=cdg[f, None], ln=ln[f])
    n = np.flatnonzero(~isfar)
    plan["near"] = None
    if n.size:
        g, gw = _gl01(n_near)
        l_, u_, X_, tau_, z_, c_, s_, ln_ = l[n], u[n], X0[n], tau[n], zb[n], cdg[n], sdg[n], ln[n]
        inside = (l_ < -1e-7 * ln_) & (u_ > 1e-7 * ln_)
        sp = np.where(inside, 0.0, 0.5 * (l_ + u_))
        m1, m2 = 0.5 * (l_ + sp), 0.5 * (sp + u_)
        c0 = np.stack([l_, sp, sp, u_], 1)                       # anchors (cone root, foot or box side)
        dd = np.stack([m1, m1, m2, m2], 1) - c0
        t = (c0[:, :, None] + dd[:, :, None] * (g * g)[None, None, :]).reshape(n.size, -1)
        wt = (np.abs(dd)[:, :, None] * (2.0 * g * gw)[None, None, :]).reshape(n.size, -1)
        rr = points(t, X_[:, None], tau_[:, None], z_[:, None])
        C0 = X_ * X_ - beta * beta * z_ * z_
        sub = (X_ > 0) & (C0 > 1e-12 * X_ * X_) & (d0[n] < 0.5 * ln_) & (np.abs(z_) < 0.5 * ln_)
        k = np.flatnonzero(sub)
        nr = dict(idx=n, shape=t.shape, t=t, wt=wt, rr=rr, k=k, c_=c_)
        if k.size:
            h = 0.05 * np.minimum(np.minimum(np.abs(r1[n][k]), np.abs(r2[n][k])), ln_[k])
            tt = h[:, None] * np.array([0.0, -2.0, -1.0, 1.0, 2.0])[None, :]
            points(tt, X_[k, None], tau_[k, None], z_[k, None])
            lk, uk, zk = l_[k], u_[k], np.abs(z_[k])
            tiny = 1e-12 * ln_[k]
            pl = zk == 0.0
            la = np.where(np.abs(lk) < tiny, np.where(lk < 0, -tiny, tiny), lk)
            ua = np.where(np.abs(uk) < tiny, np.where(uk < 0, -tiny, tiny), uk)
            zs = np.where(pl, 1.0, zk)
            J0 = np.where(pl, 1.0 / la - 1.0 / ua, np.arctan2(zs * (uk - lk), zs * zs + lk * uk) / zs)
            J1 = np.where(pl, np.log(np.abs(ua / la)), 0.5 * np.log((uk * uk + zs * zs) / (lk * lk + zs * zs)))
            L0 = 0.5 * (uk / (uk * uk + zs * zs) - lk / (lk * lk + zs * zs)) / (zs * zs) + J0 / (2 * zs * zs)
            L1 = -0.5 * (1.0 / (uk * uk + zs * zs) - 1.0 / (lk * lk + zs * zs))
            L2 = J0 - zs * zs * L0
            nr.update(h=h, tshape=tt.shape, J0=J0, J1=J1, L0=L0, L1=L1, L2=L2, pl=pl, zsg=z_[k], s_k=s_[k])
        zz = z_[:, None]
        nr.update(nonpl=z_ != 0.0, T2=zz * (zz * c_[:, None] + t * s_[:, None]))
        plan["near"] = nr
    plan["X"] = np.concatenate([p[0] for p in pts])
    plan["a"] = np.concatenate([p[1] for p in pts])
    plan["npts"] = int(plan["X"].size)
    return plan


def _edge_eval(plan, nu):
    """W[r, e] of :func:`_edge_integrals` at ``nu`` from a :func:`_edge_plan`."""
    W = np.zeros(plan["shape"], complex if nu != 0.0 else float)
    act = plan["act"]
    if act.size == 0:
        return W
    P1a, P2a = _edge_functions(plan["X"], plan["a"], nu, plan["mach"])
    out = np.zeros(act.size, W.dtype)
    pos = 0

    def take(shape):
        nonlocal pos
        m = int(np.prod(shape))
        r = P1a[pos:pos + m].reshape(shape), P2a[pos:pos + m].reshape(shape)
        pos += m
        return r

    fr = plan["far"]
    if fr is not None:
        P1, P2 = take(fr["shape"])
        rr = fr["rr"]
        out[fr["idx"]] = fr["ln"] * np.sum(fr["gw"][None, :] * (fr["cdg"] * P1 / rr + fr["T2"] * P2 / (rr * rr)),
                                           axis=1)
    nr = plan["near"]
    if nr is not None:
        P1, P2 = take(nr["shape"])
        t, rr, k, c_ = nr["t"], nr["rr"], nr["k"], nr["c_"]
        nn = nr["idx"].size
        p0 = np.zeros(nn, P1.dtype)
        p1 = np.zeros(nn, P1.dtype)
        q0 = np.zeros(nn, P1.dtype)
        q1 = np.zeros(nn, P1.dtype)
        if k.size:
            A1, A2 = take(nr["tshape"])
            h = nr["h"]
            fd = np.array([0.0, 1.0, -8.0, 8.0, -1.0]) / 12.0
            p0[k], q0[k] = A1[:, 0], A2[:, 0]
            p1[k], q1[k] = (A1 @ fd) / h, (A2 @ fd) / h
        with np.errstate(divide="ignore", invalid="ignore"):
            F2 = np.where(nr["nonpl"][:, None], nr["T2"] * (P2 - q0[:, None] - q1[:, None] * t) / (rr * rr), 0.0)
        val = np.sum(nr["wt"] * (c_[:, None] * (P1 - p0[:, None] - p1[:, None] * t) / rr + F2), axis=1)
        if k.size:
            pl, zsg, J0, J1, L0, L1, L2 = nr["pl"], nr["zsg"], nr["J0"], nr["J1"], nr["L0"], nr["L1"], nr["L2"]
            an = c_[k] * (p0[k] * J0 + p1[k] * J1)
            an = an + np.where(pl, 0.0, zsg * zsg * c_[k] * (q0[k] * L0 + q1[k] * L1)
                               + zsg * nr["s_k"] * (q0[k] * L1 + q1[k] * L2))
            val[k] += an
        out[nr["idx"]] = val
    W.ravel()[act] = out
    return W


def _edge_integrals(rec, rgam, e0, e1, nu, mach, n_near=8, n_far=6, far=True):
    """W[r, e]: finite-part span integral of the edge kernel for receivers ``rec`` (normal angle ``rgam``)
    and edges from ``e0`` (inboard end) to ``e1`` (outboard end)."""
    return _edge_eval(_edge_plan(rec, rgam, e0, e1, mach, n_near=n_near, n_far=n_far, far=far), nu)


# ------------------------------------------------------------------ AIC
class SupersonicPanel:
    """Constant-pressure panel AIC generator for one mesh and one Mach number (M > 1).

    >>> spm = SupersonicPanel(panel_mesh(mesh), mach=1.3)
    >>> D = spm.aic(k=0.3, bref=0.5)        # complex (N, N):  w / U = D dCp

    The normalwash is taken at ``mesh.colloc`` (or ``receivers`` with normals at the angles
    ``receiver_gamma``); the mesh symmetry adds the image about y = 0, as in :class:`flaap.aero.dlm.DLM`.
    """
    _MACH = None                # fixed Mach number of a subclass (sonic_panel.SonicPanel: 1)

    def __init__(self, mesh: AeroMesh, mach: float, receivers=None, receiver_gamma=None,
                 n_near: int = 8, n_far: int = 6, far: bool = True):
        if not (mach > 1.0 or mach == self._MACH):
            raise ValueError("the supersonic panel method (zona7) requires M > 1")
        self.mesh = mesh
        self.mach = float(mach)
        self.rec = np.asarray(mesh.colloc if receivers is None else receivers, float)
        self.gam = np.asarray(mesh.gamma if receiver_gamma is None else receiver_gamma, float)
        self.opts = dict(n_near=int(n_near), n_far=int(n_far), far=bool(far))
        self.blocks = [(self._edges(mesh), 1.0)]
        if mesh.symmetry in ("symmetric", "antisymmetric"):
            self.blocks.append((self._edges(mesh.image()), 1.0 if mesh.symmetry == "symmetric" else -1.0))
        self._cache: dict[float, np.ndarray] = {}
        self._plans = None          # per-block frequency-independent quadrature plans (see aic)

    @staticmethod
    def _edges(snd: AeroMesh):
        """Unique leading / trailing edges of the sending boxes (chordwise neighbours share one)."""
        c = np.asarray(snd.corners, float)
        ends = np.concatenate([np.hstack([c[:, 0], c[:, 1]]), np.hstack([c[:, 3], c[:, 2]])])
        scale = float(np.ptp(c.reshape(-1, 3), axis=0).max()) or 1.0
        _, first, inv = np.unique(np.round(ends / (1e-9 * scale)), axis=0, return_index=True,
                                  return_inverse=True)
        inv = np.asarray(inv).ravel()
        return ends[first, :3], ends[first, 3:], inv[:snd.n], inv[snd.n:]

    def aic(self, k: float, bref: float) -> np.ndarray:
        """Normalwash AIC ``D(k)`` with ``k = w * bref / U``."""
        nu = float(k) / bref
        key = round(nu, 14)
        if key in self._cache:
            return self._cache[key]
        plans = self._plans
        if plans is None:
            plans = [_edge_plan(self.rec, self.gam, e0, e1, self.mach, **self.opts)
                     for (e0, e1, _, _), _ in self.blocks]
            if sum(p["npts"] for p in plans) <= _PLAN_CACHE_POINTS:    # keep for the next k (geometry reuse)
                self._plans = plans
        D = 0.0
        for ((e0, e1, ile, ite), fac), plan in zip(self.blocks, plans):
            W = _edge_eval(plan, nu)
            D = D + fac * (W[:, ile] - W[:, ite]) / (8.0 * np.pi)
        D = self._cache[key] = hold_plane_boxes(np.asarray(D, complex), self.mesh)
        return D

    def clear_cache(self):
        self._cache.clear()
        self._plans = None


def leading_edge_mach(mesh: AeroMesh, mach: float) -> np.ndarray:
    """Per box: edge Mach ratio ``m = beta / |tan(sweep)|`` of the leading edge of the box's strip (sweep of
    the leading box's front edge, measured in the plane of the strip).  ``m < 1``: subsonic leading edge;
    ``inf`` for an unswept edge."""
    beta = np.sqrt(max(float(mach) ** 2 - 1.0, 0.0))
    c = np.asarray(mesh.corners, float)
    m = np.empty(mesh.n)
    for _, idx in mesh.strips():
        le = c[idx[0], 1] - c[idx[0], 0]
        tau = abs(le[0]) / max(float(np.hypot(le[1], le[2])), 1e-300)
        m[idx] = beta / tau if tau > 1e-12 else np.inf
    return m


def control_fractions(mesh: AeroMesh, mach: float) -> np.ndarray:
    """Control point chord fraction per box (module docstring): ``CONTROL_SUBSONIC_LE`` behind a subsonic
    leading edge, ``CONTROL_SUPERSONIC_LE`` behind a supersonic one, linear in the edge Mach ratio between
    ``EDGE_MACH_BLEND``; at least ``CONTROL_NARROW`` in strips of narrow boxes (``NARROW_BLEND``)."""
    m = leading_edge_mach(mesh, mach)
    m0, m1 = EDGE_MACH_BLEND
    t = np.clip((np.minimum(m, 1e3) - m0) / (m1 - m0), 0.0, 1.0)
    xc = CONTROL_SUBSONIC_LE + t * (CONTROL_SUPERSONIC_LE - CONTROL_SUBSONIC_LE)
    beta = np.sqrt(max(float(mach) ** 2 - 1.0, 0.0))
    ratio = beta * 2.0 * np.asarray(mesh.e, float) / np.maximum(np.abs(np.asarray(mesh.chord, float)), 1e-300)
    _, strip = np.unique(mesh.strip_id, return_inverse=True)
    least = np.full(strip.max() + 1 if strip.size else 0, np.inf)
    np.minimum.at(least, strip, ratio)
    r0, r1 = NARROW_BLEND
    s = np.clip((least[strip] - r0) / (r1 - r0), 0.0, 1.0)
    return np.maximum(xc, CONTROL_NARROW + s * (CONTROL_SUPERSONIC_LE - CONTROL_NARROW))


def panel_mesh(mesh: AeroMesh, control=PANEL_CONTROL, force: float = PANEL_FORCE,
               mach: float | None = None) -> AeroMesh:
    """Copy of a (DLM) box mesh with the points of the constant-pressure panel method: control points at
    the chord fraction ``control`` (``"auto"``: :func:`control_fractions` at ``mach``; or one number, or one
    per box) and load points at ``force`` (box mid-span).  Corners, strips, controls and symmetry are shared
    with ``mesh``; build the aero modes / splines on the returned mesh.  With ``"auto"`` the points depend
    on the Mach number, so build one panel mesh per Mach number."""
    if isinstance(control, str):
        if control.strip().lower() != "auto":
            raise ValueError(f"control must be 'auto' or a chord fraction, got {control!r}")
        if mach is None:
            raise ValueError("panel_mesh(control='auto') needs the Mach number")
        xc = control_fractions(mesh, mach)
    else:
        xc = np.broadcast_to(np.asarray(control, float), (mesh.n,)).copy()
    if np.any((xc <= 0.0) | (xc > 1.0)) or not 0.0 <= force <= 1.0:
        raise ValueError("panel control / force points must be chord fractions in (0, 1]")
    m = copy.copy(mesh)
    c = np.asarray(mesh.corners, float)
    f = xc[:, None]
    m.colloc = 0.5 * (c[:, 0] + f * (c[:, 3] - c[:, 0]) + c[:, 1] + f * (c[:, 2] - c[:, 1]))
    m.force_point = 0.5 * (c[:, 0] + force * (c[:, 3] - c[:, 0]) + c[:, 1] + force * (c[:, 2] - c[:, 1]))
    m.panel_control = xc
    if getattr(mesh, "jig_slope", None) is not None:     # jig shape: mean-line slope at these control points
        from ..geometry import jig_slope_at
        m.jig_slope = jig_slope_at(mesh, xc)
    m.panel_points = (control if isinstance(control, str) else "explicit", float(force))
    m.panel_mach = None if mach is None else float(mach)
    return m


def zona7_gaf_table(mesh: AeroMesh, modes, mach: float, bref: float, kvals, gust: bool = True,
                    keep_cp: bool = True, x_gust0: float | None = None, verbose: bool = False,
                    thickness_factor=None, thickness_rate_factor=None, **options):
    """GAF table Q(k) (with the gust column) of the supersonic constant-pressure panel method.

    ``mesh`` must come from :func:`panel_mesh` and ``modes`` must be built on it (the normalwash is taken at
    the panel control points, the loads at the centroids).  ``options`` go to :class:`SupersonicPanel`.
    Same unknowns and output as :meth:`flaap.aero.gaf.AeroModel.table` (Delta Cp per box, lift positive).
    ``thickness_factor`` (N,): section thickness factor F per box
    (:func:`flaap.aero.section_thickness.zona7_thickness_factor`), ``dCp = F dCp_linear`` - applied as the
    column scaling ``D diag(1/F)`` of the AIC; None (default) leaves the linear method untouched.
    ``thickness_rate_factor`` (N,, needs ``thickness_factor``): factor H of the unsteady part
    (:func:`flaap.aero.section_thickness.zona7_rate_factor`), ``dCp = H D(k)^-1 w + (F - H) D(0)^-1 w`` - Van
    Dyke's theta-dot thickness terms; None keeps ``dCp = F D(k)^-1 w`` (quasi-steady thickness).
    """
    from .gaf import AeroModel
    if not hasattr(mesh, "panel_control"):
        raise ValueError("zona7_gaf_table needs the panel mesh: mesh = panel_mesh(mesh, mach=M), and the "
                         "aero modes built on it")
    sp = SupersonicPanel(mesh, mach, **options)
    inv = np.ones(mesh.n)

    def twin(m):                                     # the same panels with another symmetry condition
        s = SupersonicPanel(m, mach, **options)
        return lambda k: s.aic(k, bref) * inv[None, :]
    if thickness_factor is None:
        if thickness_rate_factor is not None:
            raise ValueError("zona7 thickness_rate_factor needs thickness_factor")
        model = AeroModel(mesh, modes, mach, bref, x_gust0, aic_provider=lambda k: sp.aic(k, bref), twin=twin)
    else:
        F = np.broadcast_to(np.asarray(thickness_factor, float), (mesh.n,))
        inv = 1.0 / F
        if not np.all(np.isfinite(inv) & (inv > 0.0)):
            raise ValueError("zona7 thickness factor must be finite and > 0 in every box (slope too large for the "
                             "second-order theory)")
        if thickness_rate_factor is None:
            model = AeroModel(mesh, modes, mach, bref, x_gust0,
                              aic_provider=lambda k: sp.aic(k, bref) * inv[None, :], twin=twin)
        else:
            H = np.broadcast_to(np.asarray(thickness_rate_factor, float), (mesh.n,))
            if not np.all(np.isfinite(H)):
                raise ValueError("zona7 thickness rate factor must be finite in every box")
            model = _rate_model_class()(mesh, modes, mach, bref, x_gust0,
                                        aic_provider=lambda k: sp.aic(k, bref) * inv[None, :], twin=twin)
            model.rate_weights = (H * inv, (F - H) * inv)
    return model.table(kvals, gust=gust, keep_cp=keep_cp, verbose=verbose)


_RATE_MODEL = None


def _rate_model_class():
    """AeroModel subclass of zona7 + thickness with the unsteady factor H (built once; gaf imports lazily)."""
    global _RATE_MODEL
    if _RATE_MODEL is not None:
        return _RATE_MODEL
    from scipy.linalg import lu_factor, lu_solve

    from .gaf import AeroModel

    class ThicknessRateModel(AeroModel):
        """AIC with the column scaling diag(1/F) (``D_s^-1 w = F D^-1 w``); the solution at k != 0 is
        ``(H/F) D_s(k)^-1 w + ((F - H)/F) D_s(0)^-1 w`` (:func:`zona7_gaf_table`), at k = 0 ``D_s(0)^-1 w``."""
        rate_weights = None
        _lu0 = None

        def _solve_checked(self, D, rhs, k: float):
            cp = super()._solve_checked(D, rhs, k)
            if k == 0.0:
                return cp
            if self._lu0 is None:
                D0 = self.aic(0.0)
                self._check_finite("aerodynamic influence matrix", D0, 0.0)
                super()._solve_checked(D0, np.zeros((D0.shape[0], 1)), 0.0)      # singularity check
                self._lu0 = lu_factor(D0, check_finite=False)
            cp0 = lu_solve(self._lu0, rhs, check_finite=False)
            wk, w0 = self.rate_weights
            return wk[:, None] * cp + w0[:, None] * cp0

    _RATE_MODEL = ThicknessRateModel
    return _RATE_MODEL


def mesh_requirements(mesh: AeroMesh, mach: float, kmax: float | None = None, bref: float = 1.0):
    """Mesh / Mach checks of the panel method: list of ``(level, code, message)`` with level ``'error'``,
    ``'warning'`` or ``'notice'`` (the launcher turns them into Diagnostics)."""
    out = []
    mach = float(mach)
    if not mach > 1.0:
        out.append(("error", "CFG-ZONA7-001", f"zona7 is a supersonic method; mach = {mach:g} <= 1 "
                                              "(use aero_method dlm)"))
        return out
    if mach < 1.05:
        out.append(("warning", "CFG-ZONA7-002", f"mach = {mach:g} is close to 1: linear supersonic theory "
                                                "loses accuracy (upstream waves shorten as M -> 1; TSD is the "
                                                "better model)"))
    c = np.asarray(mesh.corners, float)
    chord = np.abs(np.asarray(mesh.chord, float))
    width = 2.0 * np.asarray(mesh.e, float)
    if kmax is not None and kmax > 0.0:
        nu = float(kmax) / bref
        dx = float(chord.max())
        if dx * nu > 2.0 * np.pi * BOX_PER_WAVE:
            out.append(("warning", "CFG-ZONA7-003",
                        f"box chord {dx:.4g} resolves the convected wave at k = {kmax:g} with only "
                        f"{2 * np.pi / (dx * nu):.1f} boxes per wavelength (>= {1 / BOX_PER_WAVE:.1f} "
                        "recommended): raise nchord or lower kmax"))
        lam_up = 2.0 * np.pi * (mach - 1.0) / (nu * mach)
        if lam_up < 2.0 * dx:
            out.append(("notice", "CFG-ZONA7-004",
                        f"the upstream acoustic wave at k = {kmax:g} (length {lam_up:.3g}) is shorter than "
                        f"two box chords ({dx:.3g}); results at the highest k are mesh dependent"))
    m = leading_edge_mach(mesh, mach)
    sub = m < 1.0
    if np.any(sub):
        beta = np.sqrt(mach * mach - 1.0)
        ratio = float(np.median(beta * width[sub] / np.maximum(chord[sub], 1e-300)))
        if ratio > SLENDER_RATIO:
            out.append(("warning", "CFG-ZONA7-005",
                        f"{int(np.unique(mesh.strip_id[sub]).size)} strips lie behind a subsonic leading edge "
                        f"(edge Mach ratio down to {float(m[sub].min()):.2f}); there the error is first "
                        f"order in the strip width: beta x box width / box chord = {ratio:.2f} (median) > "
                        f"{SLENDER_RATIO:g}; use more spanwise boxes (nspan)"))
    # control points on the downstream extension of a side edge of another box (log singularity)
    side = np.concatenate([c[:, 0], c[:, 1]])
    tol = 1e-3 * float(width.min())
    rec = np.asarray(mesh.colloc, float)
    bad = 0
    for i0 in range(0, mesh.n, 256):
        r = rec[i0:i0 + 256]
        dyz = np.hypot(r[:, None, 1] - side[None, :, 1], r[:, None, 2] - side[None, :, 2])
        up = side[None, :, 0] < r[:, None, 0]
        bad += int(np.count_nonzero(np.any((dyz < tol) & up, axis=1)))
    if bad:
        out.append(("warning", "CFG-ZONA7-006",
                    f"{bad} control points lie on the downstream extension of a side edge of an upstream box "
                    "(logarithmic singularity): align the spanwise box divisions of surfaces that lie behind "
                    "each other"))
    return out
