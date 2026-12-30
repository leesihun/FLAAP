"""Stability margins of the control loops on the tabulated GAFs ``Q(ik)`` (no rational approximation).

The state-space margins of :class:`flaap.ase.ASEModel` use the rational-function fit of the GAFs.  Here the plant is
taken at every frequency line straight from the table::

    Z(s) eta = F(s) delta,      Z = s^2 M + s C + K - q Q_ss(ik),      F = -(s^2 M_c - q Q_sc(ik)),   s = i w

(``F = b (K_h + s C_h)`` for an actuator that turns its surface through a hinge spring), and sensors, controller and
actuators exactly from their state space, with the loop open at the signals ``cut``::

    delta = H_de eta + H_dc c,      o = H_oe eta + H_oc c
    T = H_oc + H_oe (Z - F H_de)^-1 F H_dc,      L = -T

Number ``P`` of unstable poles of the open loop: ``D(s) = det(Z - F H_de)`` is analytic in the right half plane apart from
the poles of the control side, so the change of ``arg D`` along the imaginary axis counts its zeros there (argument
principle; ``D ~ s^2n`` for large s, ``n`` structural coordinates, ``m`` poles in the origin)::

    P = P_control + n - (m - m_control) / 2 - [arg D(i inf) - arg D(0+)] / pi

No eigenvalue of a fitted system enters ``P``; the fitted system only gives the first frequency grid, which is then
refined, and the poles that lie on the imaginary axis for any aerodynamics (rigid-body motion, integrators).
Above the largest tabulated k the GAFs are held; :attr:`DirectLoop.w_max` is that limit.
"""
from __future__ import annotations

import numpy as np

from .ase import loop_margins, marginal_poles, mimo_margins

PHASE_STEP = 0.35          # largest change of a phase between two frequency lines [rad] before the grid is refined
MAX_PASSES = 14


def _tf(S, s):
    """``C (s I - A)^-1 B + D`` for an array of ``s``: (ns, outputs, inputs)."""
    n = S.A.shape[0]
    if not n:
        return np.broadcast_to(S.D.astype(complex), (s.size, *S.D.shape))
    X = np.linalg.solve(s[:, None, None] * np.eye(n) - S.A, np.broadcast_to(S.B.astype(complex), (s.size, *S.B.shape)))
    return S.D + S.C @ X


class DirectLoop:
    """Broken-loop frequency response of ``model`` (an :class:`flaap.ase.ASEModel`) on the GAF table ``table``."""

    def __init__(self, model, table, interp: str = "cubic"):
        self.model, self.table, self.interp = model, table, interp
        self.kmax, self.b = float(np.max(table.k)), float(table.bref)

    def w_max(self, V: float) -> float:
        """Frequency [rad/s] of the largest tabulated reduced frequency at speed ``V``."""
        return self.kmax * float(V) / self.b

    def _gaf(self, k):
        from .gust import gaf_at
        t = self.table
        k = np.minimum(k, self.kmax)
        out = np.empty((k.size, *np.shape(t.Q)[1:]), complex)
        done = np.zeros(k.size, bool)
        if self.interp == "cubic" and t.k.size > 1:            # all lines inside the table in one spline call
            done = k >= float(t.k[0])
            t.interp(float(t.k[0]))
            if done.any():
                out[done] = t._spl(k[done])
        for i in np.nonzero(~done)[0]:
            out[i] = gaf_at(t, k[i], self.interp)[0]
        return out

    def response(self, H, V: float, w):
        """``(T, arg-carrying det D)`` at the frequencies ``w``; ``H`` from ``ASEModel.control_side``."""
        m, sysm = self.model, self.model.system
        ns = sysm.ns
        w = np.asarray(w, float)
        s = 1j * w
        q = 0.5 * m.rho * V * V
        Q = self._gaf(w * self.b / V)
        s2, s1 = (s * s)[:, None, None], s[:, None, None]
        Z = s2 * sysm.M + s1 * sysm.C + sysm.K - q * Q[:, :ns, :ns]
        F = np.empty((w.size, ns, len(m.actuators)), complex)
        paths = m.load_paths()
        for j, a in enumerate(m.actuators):
            if a.name in paths:
                bh, Kh, Ch = paths[a.name]
                F[:, :, j] = (Kh + s[:, None] * Ch) * bh
            else:
                i = m.ctrl_names.index(a.name)
                F[:, :, j] = -(s[:, None] ** 2 * sysm.M_ctrl[:, i] - q * Q[:, :ns, ns + i])
        R = _tf(H, s)
        na = len(m.actuators)
        E = R[:, :, :ns] + s1 * R[:, :, ns:2 * ns] + s2 * R[:, :, 2 * ns:3 * ns]
        Hc = R[:, :, 3 * ns:]
        ZF = Z - F @ E[:, :na]
        T = Hc[:, na:] + E[:, na:] @ np.linalg.solve(ZF, F @ Hc[:, :na])
        return T, np.linalg.slogdet(ZF)[0]

    def loop(self, V: float, controller, cut, gain: float = 1.0, w=None):
        """``(w, L, poles, info)``: loop transfer matrix ``L`` on a refined grid and the open-loop poles that the
        Nyquist count needs (``P`` unstable placeholders and the poles on the imaginary axis)."""
        m = self.model
        H = m.control_side(V, controller, cut, gain)
        fit = np.linalg.eigvals(m.broken_loop(V, controller, cut, gain).A)
        P_fit, m0, imag = marginal_poles(fit)
        P_c, m0_c, _ = marginal_poles(np.linalg.eigvals(H.A)) if H.A.size else (0, 0, [])
        if w is None:
            w = m._wgrid(m.broken_loop(V, controller, cut, gain).A, 1500)
        w = np.asarray(w, float)
        T, d = self.response(H, V, w)
        marg = np.array([x[0] for x in imag])
        I = np.eye(T.shape[1])

        def jumps(T, d, w):
            f = np.linalg.det(I - T)
            big = np.abs(np.angle(d[1:] / d[:-1])) > PHASE_STEP
            ok = (f[1:] != 0) & (f[:-1] != 0)
            big |= ok & (np.abs(np.angle(np.where(ok, f[1:], 1) / np.where(ok, f[:-1], 1))) > PHASE_STEP)
            big &= np.diff(w) > 1e-9 * w[1:]
            for x in marg:                                     # a pole on the axis: its phase jump stays
                big &= ~((w[:-1] <= x) & (w[1:] >= x))
            return np.nonzero(big)[0]

        for _ in range(MAX_PASSES):
            j = jumps(T, d, w)
            if not j.size:
                break
            wn = np.sqrt(w[j] * w[j + 1])
            Tn, dn = self.response(H, V, wn)
            o = np.argsort(np.concatenate([w, wn]), kind="stable")
            w, T, d = (np.concatenate(p)[o] for p in ((w, wn), (T, Tn), (d, dn)))
        ph = np.unwrap(np.angle(d))
        cross = sum(mult for x, mult in imag if w[0] < x < w[-1])     # each zero on the axis: jump of pi, side unknown
        raw = P_c + m.system.ns - (m0 - m0_c) / 2 - (ph[-1] - ph[0]) / np.pi
        P = int(round(raw))
        sure = not cross and abs(raw - P) < 0.2 and P >= 0
        if not sure:
            P = P_fit
        poles = np.concatenate([np.ones(P), np.zeros(m0), [z for x, mult in imag for z in [1j * x] * mult]]).astype(complex)
        return w, -T, poles, {"P": P, "P_fit": P_fit, "P_from_table": sure, "phase_count": float(raw), "w_max": self.w_max(V)}

    def cut_margins(self, V, controller, cut, gain: float = 1.0, w=None):
        w, L, poles, info = self.loop(V, controller, [cut], gain, w)
        r = loop_margins(L[:, 0, 0], w, poles=poles)
        r.closed_loop_stable = bool(r.nyquist_stable)
        r.w, r.L, r.info = w, L[:, 0, 0], info
        return r

    def mimo_margins(self, V, controller, cut, gain: float = 1.0, w=None):
        w, L, poles, info = self.loop(V, controller, cut, gain, w)
        r = mimo_margins(L, w, poles, list(cut))
        r.closed_loop_stable = bool(r.nyquist_stable)
        r.info = info
        return r
