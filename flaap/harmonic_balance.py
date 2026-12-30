"""Limit cycles by harmonic balance: several harmonics, several nonlinear elements, a mean deflection.

The describing function (:func:`flaap.nonlinear.describing_function_lco`) keeps one harmonic of one element whose
law is symmetric.  This module solves the same limit-cycle problem without those limits, for any
:class:`flaap.nonlinear_fe.MultiNonlinearAeroelastic` (freeplay, bilinear, preloaded, table and cubic elements, dry
friction, a steady angle of attack).

Equations
    Every element deflection is a Fourier series with a mean value::

        delta_j(t) = a_j0 + Re sum_{n=1..N} X_jn exp(i n w t)

    The plant is linear between the elements, so harmonic ``n`` of the deflections is its response to harmonic ``n``
    of the element forces::

        X_n = G(i n w) (F_n(X) - K X_n),     G(s) = -C (s I - A_K)^-1 B,     A_K = A_free - sum_j K_j b_j c_j^T

    ``K_j`` is the outer stiffness of the element (any value gives the same solution; this one keeps ``G(0)``
    finite when the free element is a mechanism).  The force harmonics ``F_n`` come from the element laws at
    ``nt`` instants of the period (alternating frequency / time), with the exact tangent.  The unknowns are the
    Fourier coefficients and ``w``; the phase is fixed by ``Im X_p1 = 0``.  ``N = 1`` with one symmetric element is
    the describing function.

Finding and following the cycles
    One symmetric element: the describing-function cycles are the starting points.  Otherwise every oscillatory
    mode of the equivalent linear system is followed over the amplitude (:meth:`Solver.starts`); a cycle is an
    amplitude at which its growth rate changes sign.  Each start is refined to ``N`` harmonics and followed in the
    speed by pseudo-arclength continuation, through the folds of the curve, until it leaves the speed range, exceeds
    ``A_max``, or no longer reaches a corner of any law.

Stability
    Floquet multipliers of the motion linearised about the cycle.  Between the instants at which an element
    changes its slope or a friction contact its state, the linearised system has constant coefficients and is
    advanced by its matrix exponential.  One multiplier is 1 (a shift in time); the cycle is stable when all others
    lie inside the unit circle.  ``kind`` names the way in which it is unstable.

Limits
    The motion is taken as periodic with the period of the first harmonic: quasi-periodic or chaotic motions and
    cycles born by period doubling are not computed, but an unstable multiplier says where they may start.
"""
from __future__ import annotations

from collections import OrderedDict
from dataclasses import dataclass, field

import numpy as np
import scipy.linalg as sla

from .nonlinear import DFResult

__all__ = ["HBResult", "Solver", "as_multi", "harmonic_balance_lco"]

#: relative size of a multiplier outside the unit circle that still counts as neutral
STABILITY_HARMONICS = 7          # the stability is judged on a motion with at least this many harmonics
MULTIPLIER_TOL = 2e-3
DOUBT_HARMONICS = 25             # with a quadratic damper, when the growth is within the error of the multipliers


def as_multi(model):
    """The model itself, or the one-element :class:`MultiNonlinearAeroelastic` of a built-in plant."""
    from .nonlinear_fe import Element, MultiNonlinearAeroelastic
    if hasattr(model, "elements"):
        return model
    return MultiNonlinearAeroelastic(model.system, [Element("hinge", np.asarray(model.d, float), model.nl,
                                                            model.K_lin)])


@dataclass
class HBResult(DFResult):
    """:class:`flaap.nonlinear.DFResult` with ``A`` = half the peak-to-peak deflection of the first element, plus:

    * ``A1``: amplitude of its first harmonic, ``mean``: the middle of its range, as in ``lco_from_history``;
    * ``el_amplitude`` / ``el_mean`` ``(n, ne)``: the same for every element;
    * ``kind``: ``'stable'`` or how the cycle is unstable;
    * ``coef`` ``(n, ne, 2 N + 1)``: Fourier coefficients ``[mean, Re X_1, Im X_1, ...]``;
    * ``folds``: ``(V, A, w)`` of the turning points of the curves.

    A turning point belongs to both branches that meet in it, as their last point."""

    A1: np.ndarray | None = None
    mean: np.ndarray | None = None
    el_amplitude: np.ndarray | None = None
    el_mean: np.ndarray | None = None
    kind: list = field(default_factory=list)
    coef: np.ndarray | None = None
    folds: list = field(default_factory=list)
    harmonics: int = 1
    start: np.ndarray | None = None             # (n, states) state at the largest first harmonic of the first element

    def on_branch(self, idx, x, y, stable_only: bool = False) -> np.ndarray:
        """``y`` (one value per cycle) along the branch ``idx`` (see :meth:`branches`) at the speeds ``x``; ``nan``
        outside the branch and, with ``stable_only``, where the branch is unstable."""
        x, Vb, St = np.atleast_1d(np.asarray(x, float)), self.V[idx], self.stable[idx]
        tol = 1e-9 * np.abs(Vb).max()
        v = np.interp(x, Vb, np.asarray(y, float)[idx], left=np.nan, right=np.nan)
        for end in (0, -1):
            v[np.abs(x - Vb[end]) <= tol] = np.asarray(y, float)[idx[end]]
        if stable_only:
            lo = np.clip(np.searchsorted(Vb, x + tol, side="right") - 1, 0, Vb.size - 1)
            hi = np.clip(np.searchsorted(Vb, x - tol, side="left"), 0, Vb.size - 1)
            v[~(St[lo] & St[hi])] = np.nan
        return v

    def at(self, V: float, stable_only: bool = True) -> list:
        """The cycles at speed ``V``, smallest first: dicts with ``amplitude`` and ``mean`` (one value per element),
        ``omega`` [rad/s] and ``nearest``, the index of the nearest computed cycle of the same branch."""
        out = []
        for idx in self.branches():
            g = lambda y: float(self.on_branch(idx, V, y, stable_only)[0])      # noqa: B023
            if np.isfinite(g(self.omega)):
                ne = self.el_amplitude.shape[1]
                out.append(dict(amplitude=[g(self.el_amplitude[:, j]) for j in range(ne)],
                                mean=[g(self.el_mean[:, j]) for j in range(ne)], omega=g(self.omega),
                                nearest=int(idx[int(np.argmin(np.abs(self.V[idx] - V)))])))
        return sorted(out, key=lambda c: c["amplitude"][0])

    def history(self, i: int, nt: int = 256):
        """``(t, delta)`` of one period of cycle ``i``: ``delta`` is ``(nt, ne)`` [rad or m]."""
        th = 2 * np.pi * np.arange(nt) / nt
        return th / self.omega[i], _basis(th, self.harmonics) @ self.coef[i].T


def _basis(th, N: int) -> np.ndarray:
    n = np.arange(1, N + 1)
    E = np.empty((np.size(th), 2 * N + 1))
    E[:, 0] = 1.0
    E[:, 1::2] = np.cos(np.outer(th, n))
    E[:, 2::2] = -np.sin(np.outer(th, n))
    return E


def _dbasis(th, N: int) -> np.ndarray:
    n = np.arange(1, N + 1)
    D = np.zeros((np.size(th), 2 * N + 1))
    D[:, 1::2] = -n * np.sin(np.outer(th, n))
    D[:, 2::2] = -n * np.cos(np.outer(th, n))
    return D


class _Plant:
    """Linear side at one speed: ``G(s)`` and ``dG/ds`` in the scaled variables, and the laws seen there."""

    def __init__(self, sol: "Solver", V: float):
        m = sol.model
        had = set(m._cache), set(m._mcache)
        L = m.linear(V, sol.rho)
        self.els = m.preloaded_model(V, sol.rho, sol.alpha0)[0].elements if sol.alpha0 else m.elements
        for store, keys in zip((m._cache, m._mcache), had):        # the continuation visits thousands of speeds
            for k in [k for k in store if k not in keys]:
                store.pop(k)
        self.V, self.L = V, L
        self.B, self.C = L["BHs"].T, L["Cs"]
        self.AK = L["A_free"] - (self.B * sol.K) @ self.C
        self.lam, X = np.linalg.eig(self.AK)
        self.sc = np.outer(1.0 / sol.s, sol.K * sol.s)
        self.direct = np.linalg.cond(X) > 1e10
        if not self.direct:
            self.R = (self.C @ X)[:, None, :] * np.linalg.solve(X, self.B)[None, :, :].transpose(0, 2, 1)
            self.R = self.R * self.sc[:, :, None]

    def G(self, s):
        """``(G, dG/ds)``, each ``(len(s), ne, ne)``."""
        s = np.atleast_1d(np.asarray(s, complex))
        if self.direct:
            n = self.AK.shape[0]
            Y = np.array([np.linalg.solve(si * np.eye(n) - self.AK, self.B) for si in s])
            Z = np.array([np.linalg.solve(si * np.eye(n) - self.AK, y) for si, y in zip(s, Y)])
            return -(self.C @ Y) * self.sc, (self.C @ Z) * self.sc
        d = 1.0 / (s[:, None] - self.lam)
        return -np.einsum("ijk,nk->nij", self.R, d), np.einsum("ijk,nk->nij", self.R, d * d)


class Solver:
    """Harmonic balance of ``model`` with ``N`` harmonics; ``alpha0`` [rad] is a steady angle of attack.

    Internally the deflections are divided by the element scales and the forces by ``K scale``."""

    def __init__(self, model, rho: float, N: int = 7, alpha0: float = 0.0, nt: int | None = None):
        self.model = as_multi(model)
        self.rho, self.N, self.alpha0 = float(rho), int(N), float(alpha0)
        if self.N < 1:
            raise ValueError("harmonic balance needs at least one harmonic")
        els = self.model.elements
        self.ne = len(els)
        self.s = np.array([max(float(e.scale), 1e-12) for e in els])
        S = np.asarray(self.model.system.K, float)
        self.K = np.array([abs(e.K_ref) or abs(e.k_stick) or 1.0 / max(float(np.asarray(e.b, float) @ np.linalg.lstsq(
            S, np.asarray(e.b, float), rcond=None)[0]), 1e-300) for e in els])
        self.c2 = np.array([float(e.c2) for e in els])
        self.nh = 2 * self.N + 1
        self.nt = int(nt) if nt else max(1024, 64 * self.N)
        th = 2 * np.pi * np.arange(self.nt) / self.nt
        self.th = th
        self.E, self.D = _basis(th, self.N), _dbasis(th, self.N)
        self.P = self.E.T * (2.0 / self.nt)
        self.P[0] *= 0.5
        self._plants: OrderedDict = OrderedDict()
        w = np.sqrt(np.abs(np.linalg.eigvals(np.linalg.solve(self.model.system.M, self.model.system.K))))
        self.wmin = 0.05 * float(w[w > 1e-6].min())

    # ------------------------------------------------------------------
    # element forces
    # ------------------------------------------------------------------
    def plant(self, V: float) -> _Plant:
        V = float(V)
        if V not in self._plants:
            self._plants[V] = _Plant(self, V)
            while len(self._plants) > 12:
                self._plants.popitem(last=False)
        return self._plants[V]

    @staticmethod
    def _tangent(law, x):
        if law.piecewise_linear:
            return law.slopes[np.searchsorted(law.breaks, x, side="right")]
        if hasattr(law, "K3"):
            return law.K + 3 * law.K3 * x * x
        return law.stiffness(x, h=1e-6 * max(float(law.scale), 1e-12))

    def _friction(self, e, x, dE):
        """Friction force over the settled cycle ``x`` (samples of one period), its derivative to the
        coefficients (``dE``: that of ``x``), and the contact state per sample (0 stick, +-1 slip)."""
        Mf, kt, n = e.friction, e.k_stick, x.size
        xl = x.tolist()
        T, state, start, slipped = 0.0, [0] * n, [-1] * n, False
        F, r, prev = [0.0] * n, -1, xl[-1]
        for turn in range(2):                                      # the loop closes in the second turn
            for i in range(n):
                xi = xl[i]
                t = T + kt * (xi - prev)
                if t > Mf:
                    T, state[i], r, slipped = Mf, 1, i, True
                elif t < -Mf:
                    T, state[i], r, slipped = -Mf, -1, i, True
                else:
                    T, state[i] = t, 0
                F[i], start[i], prev = T, r, xi
        if not slipped or not any(state):                          # stuck all the time: a spring, unloaded at the mean
            return kt * (x - x.mean()), kt * (dE - dE.mean(0)), np.zeros(n, int)
        state, start = np.array(state), np.array(start)
        J = kt * (dE - dE[start])
        J[state != 0] = 0.0
        return np.array(F), J, state

    def force(self, pl: _Plant, q, w: float, jac: bool = True):
        """Fourier coefficients of the scaled element forces for the scaled deflections ``q (ne, nh)`` at the frequency
        ``w``, and their derivatives ``(ne, nh, nh)`` to ``q``; also whether every element stays on one straight piece
        of its law."""
        f, J, linear = np.empty_like(q), np.empty((self.ne, self.nh, self.nh)) if jac else None, True
        for j, e in enumerate(pl.els):
            x = self.s[j] * (self.E @ q[j])
            y = np.asarray(e.law.moment(x), float)
            k = self._tangent(e.law, x)
            if not e.law.piecewise_linear or np.any(np.searchsorted(e.law.breaks, x) != np.searchsorted(
                    e.law.breaks, x[0])):
                linear = False
            dy = (k * self.s[j])[:, None] * self.E if jac else None
            if e.friction > 0:
                T, dT, state = self._friction(e, x, self.s[j] * self.E)
                y = y + T
                if np.any(state):
                    linear = False
                if jac:
                    dy = dy + dT
            if e.c2 > 0:                                               # quadratic damper
                r = w * self.s[j] * (self.D @ q[j])
                y, linear = y + e.damping(r), False
                if jac:
                    dy = dy + (2 * e.c2 * np.abs(r) * w * self.s[j])[:, None] * self.D
            c = 1.0 / (self.K[j] * self.s[j])
            f[j] = c * (self.P @ y)
            if jac:
                J[j] = c * (self.P @ dy)
        return f, J, linear

    def _force_w(self, q, w):
        """Derivative of :meth:`force` to the frequency: only the quadratic dampers have one."""
        r = w * self.s[:, None] * (q @ self.D.T)
        return (self.c2 / (self.K * self.s))[:, None] * ((2 / w * r * np.abs(r)) @ self.P.T)

    # ------------------------------------------------------------------
    # residual
    # ------------------------------------------------------------------
    def _complex(self, a):
        return a[..., 1::2] + 1j * a[..., 2::2]

    def residual(self, V, q, w, sig: float = 0.0, jac: bool = True):
        """``R (ne nh)`` and ``dR/dq``, ``dR/dw``, ``dR/dsig``.  ``sig`` is a growth rate of the first harmonic."""
        pl = self.plant(V)
        ne, nh, N = self.ne, self.nh, self.N
        f, Jf, self.linear = self.force(pl, q, w, jac)
        n = np.arange(0, N + 1)
        s = 1j * n * w + sig * (n == 1)
        G, dG = pl.G(s)
        W = f - q
        R = np.empty((ne, nh))
        R[:, 0] = q[:, 0] - G[0].real @ W[:, 0]
        X, Wc = self._complex(q), self._complex(W)
        r = X - np.einsum("nij,jn->in", G[1:], Wc)
        R[:, 1::2], R[:, 2::2] = r.real, r.imag
        if not jac:
            return R.ravel()
        dW = Jf - np.eye(nh)
        J = np.zeros((ne, nh, ne, nh))
        for i in range(ne):
            J[i, :, i, :] = np.eye(nh)
        J[:, 0] -= G[0].real[:, :, None] * dW[None, :, 0, :]
        t = np.einsum("nij,jnm->injm", G[1:], dW[:, 1::2] + 1j * dW[:, 2::2])
        J[:, 1::2] -= t.real
        J[:, 2::2] -= t.imag
        dR = np.zeros((2, ne, nh))
        g = -np.einsum("nij,jn->in", dG[1:], Wc)
        gw = g * (1j * n[1:])
        if np.any(self.c2):
            fw = self._force_w(q, w)
            gw = gw - np.einsum("nij,jn->in", G[1:], self._complex(fw))
            dR[0, :, 0] = -G[0].real @ fw[:, 0]
        dR[0, :, 1::2], dR[0, :, 2::2] = gw.real, gw.imag
        dR[1, :, 1], dR[1, :, 2] = g[:, 0].real, g[:, 0].imag
        return R.ravel(), J.reshape(ne * nh, ne * nh), dR[0].ravel(), dR[1].ravel()

    def _dV(self, V, q, w):
        h = 1e-5 * abs(V)
        return (self.residual(V + h, q, w, jac=False) - self.residual(V - h, q, w, jac=False)) / (2 * h)

    # ------------------------------------------------------------------
    # Newton iterations
    # ------------------------------------------------------------------
    def rephase(self, q):
        """``(q, p)``: the same cycle started at the largest first-harmonic deflection of element ``p``, the one
        with the largest scaled amplitude."""
        X = self._complex(q)
        p = int(np.argmax(np.abs(X[:, 0])))
        ph = np.exp(-1j * np.angle(X[p, 0]) * np.arange(1, self.N + 1))
        out = q.copy()
        Y = X * ph
        out[:, 1::2], out[:, 2::2] = Y.real, Y.imag
        return out, p

    def solve(self, V, q, w, tol: float = 1e-10, maxit: int = 25):
        """Cycle at speed ``V`` from the guess ``(q, w)``; ``None`` when the iteration does not converge."""
        q, p = self.rephase(np.asarray(q, float))
        n = q.size
        ip = p * self.nh + 2
        w0 = w
        for _ in range(maxit):
            R, J, Rw, _ = self.residual(V, q, w)
            A = np.zeros((n + 1, n + 1))
            A[:n, :n], A[:n, n], A[n, ip] = J, Rw * w, 1.0
            size = float(np.linalg.norm(q))
            try:
                d = np.linalg.solve(A, -np.r_[R, q.ravel()[ip]])
            except np.linalg.LinAlgError:
                return None
            if not np.all(np.isfinite(d)):
                return None
            rel = max(float(np.linalg.norm(d[:n])) / size, abs(d[n]))
            f = min(1.0, 0.4 / rel) if rel > 0 else 1.0
            q = q + f * d[:n].reshape(q.shape)
            w = w * (1 + f * d[n])
            if not 0.2 * w0 < w < 5 * w0:
                return None
            if rel < tol:
                return (q, float(w)) if np.linalg.norm(self._complex(q)[:, 0]) > 1e-8 * size else None
        return None

    def static_points(self, V):
        """Mean deflections at which the elements are in static balance without oscillation."""
        pl = self.plant(V)
        G0 = pl.G([0.0])[0][0].real
        found = []
        for a in (0.0, 2.0, -2.0):
            q = np.full(self.ne, a)
            for _ in range(60):
                f = np.array([float(e.law.moment(self.s[j] * q[j])) / (self.K[j] * self.s[j])
                              for j, e in enumerate(pl.els)])
                k = np.array([float(self._tangent(e.law, np.array(self.s[j] * q[j]))) / self.K[j]
                              for j, e in enumerate(pl.els)])
                r = q - G0 @ (f - q)
                J = np.eye(self.ne) - G0 * (k - 1.0)
                try:
                    d = np.linalg.solve(J, -r)
                except np.linalg.LinAlgError:
                    break
                q = q + d
                if np.max(np.abs(d)) < 1e-10 * (1 + np.max(np.abs(q))):
                    if not any(np.allclose(q, x, atol=1e-6) for x in found):
                        found.append(q)
                    break
        return found

    # ------------------------------------------------------------------
    # starting points: modes of the equivalent linear system over the amplitude
    # ------------------------------------------------------------------
    def _amp_step(self, V, q, w, sig, a, free_a: bool = False, maxit: int = 14):
        """One-harmonic motion ``exp((sig + i w) t)`` of size ``a`` (root sum square of the scaled amplitudes), or,
        with ``free_a``, the size at which ``sig = 0``."""
        q, p = self.rephase(q)
        n = q.size
        ip = p * self.nh + 2
        for _ in range(maxit):
            R, J, Rw, Rs = self.residual(V, q, w, sig)
            A = np.zeros((n + 2, n + 2))
            A[:n, :n], A[:n, n], A[n, ip] = J, Rw * w, 1.0
            rhs = np.r_[R, q.ravel()[ip], 0.0]
            if free_a:
                A[n + 1, n + 1], rhs[n + 1] = 1.0, sig
            else:
                h = q.copy()
                h[:, 0] = 0.0
                size = float(np.linalg.norm(h))
                A[n + 1, :n], rhs[n + 1] = (h / size).ravel(), size - a
            A[:n, n + 1] = Rs * w
            if free_a:
                A[n + 1, n + 1] = w
            try:
                d = np.linalg.solve(A, -rhs)
            except np.linalg.LinAlgError:
                return None
            if not np.all(np.isfinite(d)):
                return None
            rel = max(float(np.linalg.norm(d[:n])) / float(np.linalg.norm(q)), abs(d[n]), abs(d[n + 1]))
            f = min(1.0, 0.5 / rel) if rel > 0 else 1.0
            q = q + f * d[:n].reshape(q.shape)
            w, sig = w * (1 + f * d[n]), sig + f * d[n + 1] * w
            if w <= 0:
                return None
            if rel < 1e-8:
                return q, float(w), float(sig)
        return None

    def _modes(self, V, kj):
        """Oscillatory eigenvalues and scaled element shapes with the element stiffness ratios ``kj``."""
        pl = self.plant(V)
        A = pl.AK - (pl.B * (self.K * (np.asarray(kj, complex) - 1.0))) @ pl.C
        lam, X = np.linalg.eig(A)
        psi = (pl.C @ X) / self.s[:, None]
        ok = np.nonzero((lam.imag > self.wmin) & (np.abs(lam.real) < 0.7 * np.abs(lam))
                        & (np.linalg.norm(psi, axis=0) > 0))[0]
        return lam[ok], psi[:, ok]

    def _ratios(self, V, q, w):
        """First-harmonic stiffness ratios (complex with friction or a damper) of the elements for the motion ``q``."""
        f, _, _ = self.force(self.plant(V), q, w, jac=False)
        x, y = self._complex(q)[:, 0], self._complex(f)[:, 0]
        return np.where(np.abs(x) > 1e-9, y / np.where(np.abs(x) > 1e-9, x, 1.0), 1.0)

    def starts(self, V, A_max: float = 500.0, A_min: float = 0.05, ratio: float = 1.18) -> list:
        """One-harmonic cycles ``(q, w)`` at speed ``V`` (this solver must have ``N = 1``)."""
        found = []

        def follow(q, w, sig, a, up):
            step, prev = ratio, None
            while (a < A_max if up else a > A_min):
                got = self._amp_step(V, q, w, sig, a)
                if got is None or (prev is not None and abs(got[1] / prev[1] - 1) > 0.2):
                    if prev is None or step < 1.002:
                        return
                    step = np.sqrt(step)
                    a = prev[3] * step if up else prev[3] / step
                    continue
                q, w, sig = got
                if prev is not None and sig * prev[2] < 0:
                    t = prev[2] / (prev[2] - sig)
                    q0 = self.rephase(prev[0])[0]
                    c = self._amp_step(V, q0 + t * (self.rephase(q)[0] - q0), prev[1] + t * (w - prev[1]), 0.0, a,
                                       free_a=True)
                    if c is not None and not self._known(c[0], c[1], found, 1e-5):
                        found.append((c[0], c[1]))
                calm = prev is not None and abs(sig) > 0.02 * w and np.hypot(sig - prev[2], w - prev[1]) < 3e-3 * w
                prev = (q, w, sig, a)
                step = min(1.6, step * 1.25) if calm else min(ratio, step ** 1.5)
                a = a * step if up else a / step
                if self.linear and not up:                         # inside one straight piece nothing changes
                    return

        # from large motions down: the outer stiffnesses, corrected for the shape of the mode
        for lam, psi in zip(*[x if i == 0 else x.T for i, x in enumerate(self._modes(V, np.ones(self.ne)))]):
            q, l1 = np.zeros((self.ne, 3)), lam
            for _ in range(6):
                psi = psi * (A_max / np.linalg.norm(psi))
                q[:, 1], q[:, 2] = psi.real, psi.imag
                ls, ps = self._modes(V, self._ratios(V, q, l1.imag))
                if not ls.size:
                    break
                i = int(np.argmin(np.abs(ls - l1)))
                l1, psi = ls[i], ps[:, i]
            follow(q, l1.imag, l1.real, A_max, False)
        # from the static balance up
        for q0 in self.static_points(V):
            k = np.array([float(self._tangent(e.law, np.array(self.s[j] * q0[j]))) / self.K[j]
                          + (e.k_stick / self.K[j] if e.friction > 0 else 0.0)
                          for j, e in enumerate(self.plant(V).els)])
            ls, ps = self._modes(V, k)
            for lam, psi in zip(ls, ps.T):
                psi = psi * (A_min / np.linalg.norm(psi))
                follow(np.c_[q0, psi.real, psi.imag], lam.imag, lam.real, A_min, True)
        return found

    def _known(self, q, w, items, tol: float) -> bool:
        a = np.abs(self._complex(q))
        size = np.linalg.norm(a)
        for it in items:
            b = np.abs(self._complex(it[0]))
            if abs(it[1] / w - 1) < tol and np.linalg.norm(a - b) < tol * size and np.max(
                    np.abs(q[:, 0] - it[0][:, 0])) < 10 * tol * max(size, 1.0):
                return True
        return False

    def raise_harmonics(self, V, q1, w):
        """The cycle with all harmonics that belongs to the cycle ``q1 (ne, 2 n + 1)`` with fewer harmonics ``n``."""
        def pad(q, nh):
            out = np.zeros((self.ne, nh))
            out[:, :q.shape[1]] = q
            return out
        got = self.solve(V, pad(q1, self.nh), w)
        if got is not None or self.N <= 3:
            return got
        q = q1
        for N in [n for n in (3, 5, 7, 11, 15, 21, 31) if q1.shape[1] // 2 < n < self.N] + [self.N]:
            sub = self if N == self.N else self._sub(N)
            got = sub.solve(V, pad(q, sub.nh), w)
            if got is None:
                return None
            q, w = got
        return got

    def _sub(self, N: int) -> "Solver":
        subs = self.__dict__.setdefault("_subs", {})
        if N not in subs:
            subs[N] = Solver(self.model, self.rho, N, self.alpha0, self.nt)
            subs[N]._plants = self._plants
        return subs[N]

    # ------------------------------------------------------------------
    # continuation in the speed
    # ------------------------------------------------------------------
    def trace(self, V0, q, w, Vs, A_max: float = 500.0, ds0: float = 0.02, ds_max: float = 0.12,
              max_steps: int = 1500):
        """Follow the cycle ``(V0, q, w)`` in both directions.  Returns ``(points, closed)``: the points in the order
        of the arc, each ``(V, q, w, on_grid)`` with the exact speeds of ``Vs`` among them."""
        Vlo, Vhi = float(Vs[0]), float(Vs[-1])
        span = max(Vhi - Vlo, 1e-9 * abs(Vhi))
        n = self.ne * self.nh

        def matrix(V, q, w, p, RV=None):
            R, J, Rw, _ = self.residual(V, q, w)
            RV = self._dV(V, q, w) if RV is None else RV
            A = np.zeros((n + 2, n + 2))
            A[:n, :n], A[:n, n], A[:n, n + 1], A[n, p * self.nh + 2] = J, Rw * w, RV * span, 1.0
            return R, A, RV

        def run(direction):
            V, y, om = V0, self.rephase(q)[0], w
            t_old, ds, pts = None, ds0, []
            for it in range(max_steps):
                y, p = self.rephase(y)
                size = float(np.linalg.norm(y))
                _, A, RV = matrix(V, y, om, p)
                D = np.r_[np.full(n, size), 1.0, 1.0]             # step in units of the cycle, w and the speed range
                M = A[:n + 1] * D
                t = np.linalg.svd(M)[2][-1]
                if t_old is None:
                    t = t if t[-1] * direction >= 0 else -t
                else:
                    ref = np.r_[self._turn(t_old[:n], q_old, y), t_old[n:]]
                    t = t if t @ ref >= 0 else -t
                ok = False
                while ds > 1e-6:
                    yn = y + (ds * t[:n] * size).reshape(y.shape)
                    on, Vn = om * (1 + ds * t[n]), V + ds * t[n + 1] * span
                    got = None
                    for k in range(8):
                        if Vn <= 0 or on <= 0:
                            break
                        R, A, _ = matrix(Vn, yn, on, p, RV)
                        A[n + 1] = np.r_[t[:n] / size, t[n], t[n + 1]]
                        dist = np.r_[(yn - y).ravel() / size, on / om - 1, (Vn - V) / span]
                        A[n + 1, n] *= on / om
                        try:
                            d = np.linalg.solve(A, -np.r_[R, yn.ravel()[p * self.nh + 2], t @ dist - ds])
                        except np.linalg.LinAlgError:
                            break
                        if not np.all(np.isfinite(d)):
                            break
                        yn = yn + d[:n].reshape(y.shape)
                        on, Vn = on * (1 + d[n]), Vn + d[n + 1] * span
                        rel = max(np.linalg.norm(d[:n]) / size, abs(d[n]), abs(d[n + 1]))
                        if rel > 5 * ds and k > 1:
                            break
                        if rel < 1e-9:
                            got = k
                            break
                    if got is not None:
                        dist = np.r_[(yn - y).ravel() / size, on / om - 1, (Vn - V) / span]
                        if t @ dist > 0.95 * np.linalg.norm(dist):
                            ok = True
                            break
                    ds *= 0.4
                if not ok:
                    break
                q_old, t_old = y, t
                linear = self.linear
                for Vg in sorted(Vs[(Vs > min(V, Vn)) & (Vs < max(V, Vn))], reverse=Vn < V):
                    f = (Vg - V) / (Vn - V)
                    c = self.solve(Vg, y + f * (yn - y), om + f * (on - om))
                    if c is not None and np.linalg.norm(self.rephase(c[0])[0] - self.rephase(y + f * (yn - y))[0]) \
                            < 0.5 * size:
                        pts.append((float(Vg), c[0], c[1], True))
                if not Vlo - 1e-9 * span <= Vn <= Vhi + 1e-9 * span:
                    break
                amp = float(np.linalg.norm(self._complex(yn)[:, 0]))
                if linear or amp > A_max or amp < 1e-3:
                    break
                V, y, om = float(Vn), yn, float(on)
                pts.append((V, y, om, bool(np.any(np.abs(Vs - V) < 1e-12 * abs(V)))))
                if it > 8 and abs(V - V0) < 0.5 * ds * span and self._known(y, om, [(q, w)], 0.5 * ds):
                    return pts, True
                ds = min(ds_max, ds * (1.6 if got <= 3 else 1.0 if got <= 5 else 0.6))
            return pts, False

        fwd, closed = run(+1)
        bwd = [] if closed else run(-1)[0]
        start = (float(V0), self.rephase(q)[0], float(w), bool(np.any(np.abs(Vs - V0) < 1e-12 * abs(V0))))
        return bwd[::-1] + [start] + fwd, closed

    def _turn(self, t, q_old, q_new):
        """The tangent ``t`` in the phase of the new point when the reference element changed (no change otherwise)."""
        a, b = self._complex(q_old)[:, 0], self._complex(q_new)[:, 0]
        ph = np.angle(np.vdot(a, b))
        if abs(ph) < 0.3:
            return t
        X = self._complex(t.reshape(self.ne, self.nh)) * np.exp(1j * ph * np.arange(1, self.N + 1))
        out = t.reshape(self.ne, self.nh).copy()
        out[:, 1::2], out[:, 2::2] = X.real, X.imag
        return out.ravel()

    # ------------------------------------------------------------------
    # stability
    # ------------------------------------------------------------------
    def multipliers(self, V, q, w, nfine: int = 240):
        """Floquet multipliers without the trivial one, sorted by size, and the error of the trivial one."""
        pl = self.plant(V)
        L, els = pl.L, pl.els
        n = L["n"]
        T = 2 * np.pi / w
        X = self.E @ q.T                                           # scaled deflections (nt, ne)
        dth = 2 * np.pi / self.nt
        ev = [0.0, 2 * np.pi]
        slips, modes = [], {}
        for j, e in enumerate(els):
            x = X[:, j]
            if e.law.piecewise_linear:
                for b in np.asarray(e.law.breaks, float) / self.s[j]:
                    g = x - b
                    i = np.nonzero(g * np.roll(g, -1) < 0)[0]
                    if i.size:
                        lo, hi, gl = self.th[i], self.th[i] + dth, g[i]
                        for _ in range(45):
                            mid = 0.5 * (lo + hi)
                            gm = _basis(mid, self.N) @ q[j] - b
                            left = gm * gl > 0
                            lo, hi = np.where(left, mid, lo), np.where(left, hi, mid)
                        ev += list(0.5 * (lo + hi))
            if e.c2 > 0 or not e.law.piecewise_linear:
                ev += list(np.linspace(0, 2 * np.pi, nfine + 1)[1:-1])
            if e.friction > 0:
                F, _, st = self._friction(e, self.s[j] * x, self.E)
                v = self.D @ q[j]
                chg = []
                for i in np.nonzero(st != np.roll(st, 1))[0]:      # state changes between sample i-1 and i
                    if st[i] == 0:                                 # sticks at the reversal
                        a, c = v[i - 1], v[i]
                        f = a / (a - c) if a * c < 0 else 1.0
                    else:                                          # breaks away where the spring reaches M_f
                        dT = e.k_stick * self.s[j] * (x[i] - x[i - 1])
                        f = (st[i] * e.friction - F[i - 1]) / dT if dT else 1.0
                    t = (self.th[i] - dth * (1 - min(max(f, 0.0), 1.0))) % (2 * np.pi)
                    chg.append((t, int(st[i])))
                    ev.append(t)
                    if st[i] != 0:
                        slips.append((t, j))
                chg.sort()
                modes[j] = chg or [(0.0, int(st[0]))]
        ev = np.unique(np.array(ev))
        ev = ev[np.r_[True, np.diff(ev) > 1e-11]]
        fr = {j: n + i for i, j in enumerate(sorted(modes))}
        m = n + len(fr)
        Phi = np.eye(m)
        mids = 0.5 * (ev[1:] + ev[:-1])
        Xm = _basis(mids, self.N) @ q.T
        Vm = w * self.s * (_dbasis(mids, self.N) @ q.T)
        for k, th in enumerate(mids):
            A = np.zeros((m, m))
            A[:n, :n] = L["A_free"]
            for j, e in enumerate(els):
                kj = float(self._tangent(e.law, np.array(self.s[j] * Xm[k, j])))
                A[:n, :n] -= kj * np.outer(L["BHs"][j], L["Cs"][j])
                if e.c2 > 0:
                    A[:n, :n] -= 2 * e.c2 * abs(Vm[k, j]) * np.outer(L["BHs"][j], L["CDs"][j])
                if j in fr:
                    A[:n, fr[j]] = -e.friction * L["BHs"][j]
                    past = [st for t, st in modes[j] if t <= th]
                    if (past[-1] if past else modes[j][-1][1]) == 0:
                        A[fr[j], :n] = L["CDs"][j] / e.breakaway
            for t, j in slips:
                if abs(t - ev[k]) < 2e-11 or (ev[k] == 0 and abs(t - 2 * np.pi) < 2e-11):
                    Phi[fr[j]] = 0.0
            Phi = sla.expm(A * (ev[k + 1] - ev[k]) / w) @ Phi
        mu, Y = np.linalg.eig(Phi)
        xd = self.state_harmonics(V, q, w)
        xd = np.real(np.sum(1j * np.arange(1, self.N + 1)[:, None] * w * xd, axis=0))
        al = np.abs(np.conj(Y[:n]).T @ xd) / (np.linalg.norm(Y[:n], axis=0) * np.linalg.norm(xd) + 1e-300)
        near = np.abs(mu - 1)
        i0 = int(np.argmin(near + 0.05 * (1 - al)))
        rest = np.delete(mu, i0)
        return rest[np.argsort(-np.abs(rest))], float(near[i0]), T

    def state_harmonics(self, V, q, w):
        """Complex harmonics ``1..N`` of the whole state ``(N, n)`` on the cycle."""
        pl = self.plant(V)
        f, _, _ = self.force(pl, q, w, jac=False)
        W = self._complex(f - q) * (self.K * self.s)[:, None]
        n = pl.AK.shape[0]
        return np.array([-np.linalg.solve(1j * k * w * np.eye(n) - pl.AK, pl.B @ W[:, k - 1])
                         for k in range(1, self.N + 1)])

    def state_mean(self, V, q, w):
        """Time average of the whole state on the cycle (measured from the steady state with ``alpha0``)."""
        pl = self.plant(V)
        f, _, _ = self.force(pl, q, w, jac=False)
        return np.linalg.lstsq(pl.AK, pl.B @ ((f - q)[:, 0] * self.K * self.s), rcond=None)[0]

    def stability(self, V, q, w):
        """``(stable, kind, number of unstable multipliers)`` of the cycle.

        The multipliers belong to the exact motion.  With one or three harmonics the times at which the path crosses a
        corner are too far off for them, so such a cycle is first refined to ``STABILITY_HARMONICS``."""
        if self.N < STABILITY_HARMONICS:
            sub = self.__dict__.get("_fine") or self.__dict__.setdefault(
                "_fine", Solver(self.model, self.rho, STABILITY_HARMONICS, self.alpha0))
            sub._plants = self._plants
            got = sub.raise_harmonics(V, q, w)
            if got is not None and np.linalg.norm(got[0][:, :self.nh] - q) < 0.3 * np.linalg.norm(q):
                return sub.stability(V, *got)
        mu, err, _ = self.multipliers(V, q, w)
        tol = max(MULTIPLIER_TOL, min(3 * err, 0.02))
        bad = mu[np.abs(mu) > 1 + tol]
        if not bad.size:
            if self.c2.any() and self.N < DOUBT_HARMONICS and np.abs(mu[0]) > 1 + MULTIPLIER_TOL:      # v |v| converges slowly
                sub = self.__dict__.get("_finest") or self.__dict__.setdefault("_finest", self._sub(DOUBT_HARMONICS))
                got = sub.raise_harmonics(V, q, w)
                if got is not None and np.linalg.norm(got[0][:, :self.nh] - q) < 0.3 * np.linalg.norm(q):
                    return sub.stability(V, *got)
            return True, "stable", 0
        m = bad[0]
        if abs(m.imag) > 1e-6 * abs(m):
            kind = "a second frequency grows"
        elif m.real > 0:
            kind = "leaves to another motion"
        else:
            kind = "period doubling"
        return False, kind, int(bad.size)


def _fold(p0, p1, p2):
    """``(t, V)`` of the vertex of the parabola of the speed through three points of the arc (t = -1, 0, 1)."""
    a, b = 0.5 * (p0 + p2) - p1, 0.5 * (p2 - p0)
    t = -b / (2 * a) if a else 0.0
    t = min(max(t, -1.0), 1.0)
    return t, p1 + b * t + a * t * t


def harmonic_balance_lco(model, rho: float, velocities, harmonics: int = 7, alpha0: float = 0.0,
                         A_max: float = 500.0, scan_speeds: int = 24, log=None) -> HBResult:
    """All limit cycles found over the speeds ``velocities`` with ``harmonics`` harmonics (:class:`HBResult`).

    ``alpha0`` [rad]: steady angle of attack.  ``A_max``: largest amplitude in units of the element scales.
    ``scan_speeds``: number of speeds at which starting points are searched (one symmetric element: every speed);
    a curve that lies wholly between two of them is missed.  ``V_f0`` and ``V_fK`` are the flutter speeds
    with the element stiffnesses at the centre of the laws and at their outer values."""
    say = log or (lambda *_: None)
    m = as_multi(model)
    els = m.elements
    Vs = np.unique(np.asarray(velocities, float))
    sol = Solver(m, rho, harmonics, alpha0)
    one = Solver(m, rho, 1, alpha0, nt=256)
    simple = len(els) == 1 and els[0].law.is_odd and not alpha0 and els[0].c2 <= 0
    starts = []
    if simple:
        if els[0].friction > 0:
            from .hinge_friction import describing_function_lco as solve_df
        else:
            from .nonlinear import describing_function_lco as solve_df
        df = solve_df(m, rho, Vs)
        for i in range(df.V.size):
            if df.A[i] / sol.s[0] <= A_max:
                starts.append((float(df.V[i]), np.array([[0.0, df.A[i] / sol.s[0], 0.0]]), float(df.omega[i])))
        Vf0, VfK = df.V_f0, df.V_fK
    else:
        pick = Vs[np.unique(np.linspace(0, Vs.size - 1, min(Vs.size, int(scan_speeds))).round().astype(int))]
        for V in pick:
            starts += [(float(V), q, w) for q, w in one.starts(V, A_max)]
        if starts:                                                 # not above the frequencies of the aerodynamic table
            keep = m.in_band(np.array([s[0] for s in starts]), np.array([s[2] for s in starts]))
            starts = [s for s, k in zip(starts, keep) if k]
        lim = (float(Vs[0]), float(Vs[-1]))
        nV = max(60, Vs.size)
        Vf0 = m.flutter_speed(rho, [e.K_gap for e in els], lim, nV)[0]
        VfK = m.flutter_speed(rho, [e.K_ref for e in els], lim, nV)[0]
    say(f"harmonic balance: {len(starts)} starting point(s) with one harmonic")

    grid: dict = {}                                                # speed -> [(q, w)] already on a curve
    curves, lost = [], 0
    for V, q1, w1 in starts:
        got = sol.raise_harmonics(V, q1, w1)
        if got is None:
            lost += 1
            continue
        if sol._known(got[0], got[1], grid.get(V, []), 1e-4):
            continue
        pts, closed = sol.trace(V, got[0], got[1], Vs, A_max)
        for p in pts:
            if p[3]:
                grid.setdefault(p[0], []).append((p[1], p[2]))
        curves.append(pts)
    if lost:
        say(f"  {lost} of them have no counterpart with {harmonics} harmonics")

    rows, folds, nb = [], [], 0                                    # row: V, q, w, branch, fold
    for pts in curves:
        v = np.array([p[0] for p in pts])
        i0 = 0
        for i in range(1, len(pts) - 1):
            if (v[i] - v[i - 1]) * (v[i + 1] - v[i]) >= 0 or i - i0 < 1:
                continue
            t, Vt = _fold(v[i - 1], v[i], v[i + 1])
            a, b = (pts[i], pts[i + 1]) if t >= 0 else (pts[i], pts[i - 1])
            qa, qb = sol.rephase(a[1])[0], sol.rephase(b[1])[0]
            f = (Vt, qa + abs(t) * (qb - qa), a[2] + abs(t) * (b[2] - a[2]))
            folds.append(f)
            rows += [(*p[:3], nb, False) for p in pts[i0:i + 1] if p[3]] + [(*f, nb, True)]
            nb += 1
            rows.append((*f, nb, True))
            i0 = i + 1
        rows += [(*p[:3], nb, False) for p in pts[i0:] if p[3]]
        nb += 1
    say(f"  {len(curves)} curve(s), {len(folds)} turning point(s), {len(rows)} cycles")

    ne, ns, nh = len(els), m.system.ns, sol.nh
    nr = len(rows)
    A, A1, mean, avg = (np.zeros((nr, ne)) for _ in range(4))
    Keq, stable, fold_type = np.zeros((nr, 2)), np.zeros(nr, bool), np.zeros(nr, bool)
    shapes, kinds, start = np.zeros((nr, ns), complex), [""] * nr, [None] * nr
    fine = _basis(2 * np.pi * np.arange(2048) / 2048, sol.N)
    dp: dict = {}
    for i, (V, q, w, _b, isf) in enumerate(rows):
        x = fine @ q.T * sol.s
        A[i], A1[i] = 0.5 * np.ptp(x, axis=0), np.abs(sol._complex(q)[:, 0]) * sol.s
        mean[i], avg[i] = 0.5 * (x.max(axis=0) + x.min(axis=0)), q[:, 0] * sol.s
        if alpha0:                                                 # the mean from the undeflected position
            if V not in dp:
                dp[V] = np.array([e.info["delta_static"] for e in m.preloaded_model(V, rho, alpha0)[0].elements])
            mean[i] += dp[V]
            avg[i] += dp[V]
        f, _, _ = sol.force(sol.plant(V), q, w, jac=False)
        k = sol.K[0] * sol._complex(f)[0, 0] / (sol._complex(q)[0, 0] or 1.0)
        Keq[i] = k.real, k.imag
        h, ph = sol.state_harmonics(V, q, w), np.angle(sol._complex(q)[0, 0])
        shapes[i] = h[0, :ns] * np.exp(-1j * ph)
        start[i] = np.real(np.exp(-1j * ph * np.arange(1, sol.N + 1)) @ h) + sol.state_mean(V, q, w)
        if not isf:
            stable[i], kinds[i], nbad = sol.stability(V, q, w)
            fold_type[i] = nbad <= 1
    branch = np.array([r[3] for r in rows], int)
    vv = np.array([r[0] for r in rows], float)
    for i, r in enumerate(rows):                                   # a turning point takes the state of its branch
        if r[4]:
            near = [k for k in range(nr) if branch[k] == branch[i] and not rows[k][4]]
            if near:
                k = min(near, key=lambda k: abs(vv[k] - vv[i]))
                stable[i], kinds[i], fold_type[i] = stable[k], kinds[k], fold_type[k]
    out = HBResult(vv, A[:, 0], Keq[:, 0], np.array([r[2] for r in rows], float), stable, branch, els[0].K_ref, Vf0, VfK,
                   fold_type, np.abs(shapes), np.angle(shapes), m.names,
                   K_loss=Keq[:, 1] if els[0].friction > 0 or els[0].c2 > 0 else None)
    out.A1, out.mean, out.el_amplitude, out.el_mean = A1[:, 0], mean[:, 0], A, mean
    out.kind, out.harmonics, out.start = kinds, sol.N, np.array(start) if nr else None
    out.coef = np.array([r[1] * sol.s[:, None] for r in rows]).reshape(nr, ne, nh)
    if alpha0:
        out.coef[:, :, 0] = avg
    out.folds = [(float(V), float(0.5 * np.ptp(fine @ q[0]) * sol.s[0]), float(w)) for V, q, w in folds]
    return out
