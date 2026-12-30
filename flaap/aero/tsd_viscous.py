"""Turbulent boundary layer and wake coupled to the transonic small-disturbance (TSD) solvers.

Each span strip carries an integral boundary layer on both surfaces and in the wake: momentum, entrainment and lag
equation of the lag-entrainment method (Green's method) in the small-disturbance form of NASA TP-3197 (Howlett 1992,
equations 6-15 and the appendix).  The layer is two-dimensional along the stream and quasi-steady.  Its displacement
thickness enters the flow through the boundary conditions of TP-3197, equations 14 and 15::

    phi_z = (surface slope) + d(delta*)/dx   on each surface,     jump(phi_z) = sum of d(delta*)/dx   in the wake

Difference from TP-3197: that code marches the layer in the direct mode and changes to an inverse method where the
shape parameter exceeds 1.5.  Here the flow and the layer are solved together by Newton's method, so the pressure is
never prescribed to the layer and one set of closure relations serves the whole chord.  The skin-friction relation goes
negative by itself at large shape parameters, which marks separated flow; there the closure is only an extrapolation of
the attached one, and the result reports the extent (:meth:`ViscousResult.separation`).

Unknowns per station: ``s = ln(theta)``, ``h = ln(Hbar - 1)``, the entrainment coefficient ``CE`` and ``p = phi_x`` at
the surface.  Lengths are in root chords ``Lref``.  Every coupling stays within neighbouring chordwise planes, so the
block-banded elimination of the TSD solver also solves the coupled system, for the steady Newton steps and for the
time-linearised (unsteady) problem.  In the latter the layer equations are linearised about the converged steady layer.
"""
from __future__ import annotations

import time
from dataclasses import dataclass, field

import numpy as np
import scipy.sparse as sp
import scipy.sparse.linalg as spla

NV = 4                      # unknowns per station: ln(theta), ln(Hbar - 1), CE, phi_x
SUTHERLAND = 110.0          # K
R_THETA_MIN = 320.0         # smallest momentum-thickness Reynolds number of a turbulent layer at its start
GAIN_STEP = 0.2             # largest step of the pressure-gradient continuation (solve_steady)
STALE_ITS = 15              # Newton steps without a gain of 10 % in the residual after which a solve is given up
CE_MIN = -0.006             # the closure has a pole at CE = -0.0075


@dataclass
class ViscousOptions:
    """reynolds: Reynolds number on ``length``; length: metres (None: root chord); transition: chord fraction where the
    turbulent layer starts (laminar flat plate ahead of it); temperature: free-stream temperature [K]."""
    reynolds: float
    length: float | None = None
    transition: float = 0.05
    temperature: float = 300.0
    prandtl_t: float = 0.9
    weight: float = 0.6               # implicit weight of the downstream station
    tol: float = 1e-8
    maxiter: int = 60

    def __post_init__(self):
        if not np.isfinite(self.reynolds) or self.reynolds <= 0:
            raise ValueError("TSD boundary layer: the Reynolds number must be finite and positive")
        if self.length is not None and (not np.isfinite(self.length) or self.length <= 0):
            raise ValueError("TSD boundary layer: the Reynolds number length must be finite and positive")
        if not 0 < self.transition < 1:
            raise ValueError("TSD boundary layer: transition must lie between 0 and 1 (chord fraction)")
        if not np.isfinite(self.temperature) or self.temperature <= 0:
            raise ValueError("TSD boundary layer: the temperature must be finite and positive")


@dataclass
class ViscousResult:
    """Boundary layer of the mean flow.  Arrays are (nsurf, nspan, nstation) over the wing nodes and the wake; the first
    ``nchord`` stations lie on the wing.  Surface 0 is the upper one; a symmetric mean flow has only that one."""
    x: np.ndarray                 # chord fraction of the stations, (nspan, nstation)
    theta: np.ndarray             # momentum thickness / root chord
    dstar: np.ndarray             # displacement thickness / root chord
    hbar: np.ndarray              # transformed shape parameter
    cf: np.ndarray                # skin friction coefficient (0 in the wake)
    ce: np.ndarray
    nchord: int
    turbulent: np.ndarray         # (nstation,) stations where the turbulent layer is solved
    converged: bool = False
    iterations: int = 0
    residuals: list = field(default_factory=list)

    def separation(self):
        """Chord fractions (first, last) of negative skin friction on the wing, (nsurf, nspan, 2); NaN where attached."""
        on = np.zeros(self.x.shape[1], bool)
        on[:self.nchord] = True
        out = np.full(self.cf.shape[:2] + (2,), np.nan)
        for a in range(self.cf.shape[0]):
            for j in range(self.cf.shape[1]):
                i = np.nonzero((self.cf[a, j] < 0) & on & self.turbulent)[0]
                if i.size:
                    out[a, j] = self.x[j, i[0]], self.x[j, i[-1]]
        return out


# ------------------------------------------------------------------ closure
class Closure:
    """Closure relations of TP-3197 (appendix).  All functions accept complex numbers (complex-step derivatives)."""

    def __init__(self, mach, reynolds, gamma=1.4, temperature=300.0, prandtl_t=0.9):
        self.M, self.Re, self.g = float(mach), float(reynolds), float(gamma)
        self.r = prandtl_t ** (1.0 / 3.0)
        self.su = SUTHERLAND / temperature

    def edge(self, p):
        """Me^2, and Reynolds number per unit length, from ``p = phi_x``."""
        M2, g1 = self.M ** 2, self.g - 1.0
        Me = self.M * (1 + (1 + 0.5 * g1 * M2) * p)
        T = 1 - g1 * M2 * p
        mu = T ** 1.5 * (1 + self.su) / (T + self.su)
        return Me * Me, (1 - M2 * p) * (1 + p) / mu * self.Re

    def shape(self, h, Me2):
        Hb = 1 + np.exp(h)
        return Hb, (Hb + 1) * (1 + 0.5 * (self.g - 1) * self.r * Me2) - 1

    def friction(self, s, h, p, wake):
        """(Cf, Cf0): local and flat-plate skin friction; both zero in the wake."""
        Me2, unit = self.edge(p)
        Fc = np.sqrt(1 + 0.5 * (self.g - 1) * self.r * Me2)
        Rt = (1 + 0.056 * Me2) * unit * np.exp(s)
        Cf0 = (0.01013 / (np.log(Rt) / np.log(10.0) - 1.02) - 0.00075) / Fc
        ratio = (1 + np.exp(h)) * (1 - 6.55 * np.sqrt(0.5 * Cf0 * (1 + 0.04 * Me2)))
        Cf = Cf0 * (0.9 / (ratio - 0.4) - 0.5)
        on = np.where(wake, 0.0, 1.0)
        return on * Cf, on * Cf0

    @staticmethod
    def _pos(x, eps=1e-6):
        """Smooth max(x, 0)."""
        return 0.5 * (x + np.sqrt(x * x + eps * eps))

    def dstar(self, s, h, p):
        return self.shape(h, self.edge(p)[0])[1] * np.exp(s)

    def rates(self, s, h, c, p, wake):
        """Coefficients (a, b), each (3, ...), of ``d(s, h, CE)/dx = a + b dp/dx``."""
        Me2, _ = self.edge(p)
        Hb, H = self.shape(h, Me2)
        e = Hb - 1
        H1 = 3.15 + 1.72 / e - 0.01 * e * e
        D = -e * e / (1.72 + 0.02 * e ** 3)                       # dHbar/dH1
        Cf, Cf0 = self.friction(s, h, p, wake)
        lam = np.where(wake, 0.5, 1.0)
        comp = 1 + 0.1 * Me2
        Ct = comp * (0.024 * c + 1.6 * c * c + 0.32 * Cf0)
        F = (0.02 * c + 1.6 / 1.2 * c * c + 0.8 * Cf0 / 3) / (0.01 + 1.6 / 1.2 * c)
        # equilibrium values without (EQO) and with (EQ) secondary influences on the turbulence
        g0 = 1.25 / H * (0.5 * Cf - (e / (6.432 * Hb)) ** 2 / (1 + 0.04 * Me2))
        c0 = H1 * (0.5 * Cf - (H + 1) * g0)
        Ct0 = comp * (0.024 * c0 + 1.6 * c0 * c0 + 0.32 * Cf0)
        C = Ct0 / comp / lam ** 2 - 0.32 * Cf0
        ceq = np.sqrt(self._pos(C / 1.6 + 1e-4)) - 0.01
        geq = (0.5 * H1 * Cf - ceq) / (H1 * (H + 1))
        it = np.exp(-s)
        a = np.stack([0.5 * Cf * it,
                      (c - 0.5 * H1 * Cf) * D / e * it,
                      F * it * (2.8 / (H + H1) * (np.sqrt(self._pos(Ct0)) - lam * np.sqrt(self._pos(Ct))) + geq)])
        b = np.stack([-(H + 2 - Me2),
                      H1 * (H + 1) * D / e,
                      -F * (1 + 0.075 * Me2 * (1 + 0.5 * (self.g - 1) * self.r * Me2) / comp)])
        return a, b

    def flat_plate(self, theta, p=0.0):
        """Equilibrium layer at constant pressure of momentum thickness ``theta``: (s, h, CE)."""
        s = np.log(theta)
        Me2, _ = self.edge(p)
        _, Cf0 = self.friction(s, np.log(0.4) + 0 * s, p, False)
        h = np.log(1 / (1 - 6.55 * np.sqrt(0.5 * Cf0 * (1 + 0.04 * Me2))) - 1)
        c = 0.5 * Cf0 * (3.15 + 1.72 / np.exp(h) - 0.01 * np.exp(2 * h))      # dHbar/dx = 0
        return s, h, c


def _derivatives(f, args, i):
    """Complex-step derivative of ``f(*args)`` with respect to ``args[i]``."""
    a = [np.asarray(v, complex) for v in args]
    a[i] = a[i] + 1e-30j
    out = f(*a)
    return tuple(v.imag / 1e-30 for v in out) if isinstance(out, tuple) else out.imag / 1e-30


# ------------------------------------------------------------------ strips
class ViscousStrips:
    """Boundary-layer strips of one TSD solver (``nsurf`` 1: symmetric mean flow, 2: upper and lower)."""

    def __init__(self, solver, options: ViscousOptions, nsurf: int):
        sv = self.solver = solver
        self.opt, self.nsurf, self.ns = options, int(nsurf), sv.nspan
        self.NU = sv.shape[0]
        self.nst = self.NU - 1 - sv.iw0                    # stations: first wing node ... last node before the outflow
        self.length = sv.Lref if options.length is None else float(options.length)
        self.cl = Closure(sv.mach, options.reynolds * sv.Lref / self.length, sv.gamma, options.temperature,
                          options.prandtl_t)
        self.iu = sv.iw0 + np.arange(self.nst)
        self.wake = np.arange(self.nst) >= sv.nchord
        self.xi = np.broadcast_to((sv.u[self.iu] - sv.u_le) * sv.gmap, (self.ns, self.nst)).copy()
        self.b = sv.b[:self.ns]                            # d(x/Lref)/du
        chord = self.b / sv.gmap
        self.turb = self.xi[0] >= options.transition       # stations with the turbulent equations
        self.first = int(np.argmax(self.turb))
        if self.first > sv.nchord - 4:
            raise ValueError("TSD boundary layer: transition leaves fewer than 4 wing nodes with a turbulent layer")
        self.shape = (self.nsurf, self.ns, self.nst, NV)
        self.n = int(np.prod(self.shape))
        # block of unknowns attached to every chordwise plane
        self.E = self.nsurf * self.ns * NV
        # laminar flat plate to transition; the turbulent layer starts there with the same momentum thickness
        Re = self.cl.Re
        xt = options.transition * chord
        th = np.maximum(0.664 * np.sqrt(xt / Re), R_THETA_MIN / Re)
        s0, h0, c0 = self.cl.flat_plate(th)
        # turbulent flat plate from the transition point to the first station
        dx = (self.xi[:, self.first] - options.transition) * chord
        for _ in range(50):
            a, _b = self.cl.rates(s0, h0, c0, 0 * s0, np.zeros(self.ns, bool))
            t1 = np.exp(s0) + a[0] * np.exp(s0) * dx / 50
            s0, h0, c0 = self.cl.flat_plate(t1)
        self.start = np.stack([s0, h0, c0, 0 * s0], -1)     # (ns, NV)
        # displacement ahead of the first station: attached growth from the leading edge
        self.lead = np.clip(self.xi / self.xi[:, self.first][:, None], 0, 1) ** 0.8
        self.lead_dstar = self.cl.dstar(s0, h0, 0 * s0)[:, None] * self.lead
        self.y = None                                       # converged unknowns, set by solve_steady
        self.result = None
        self.gain = 1.0                                     # share of the pressure gradient seen by the layer

    # ---- index helpers
    def idx(self, a, j, m, v):
        return ((a * self.ns + j) * self.nst + m) * NV + v

    def initial(self, p=None):
        """Flat-plate layer along every strip."""
        y = np.zeros(self.shape)
        cum = np.cumsum(np.r_[0.0, np.diff(self.solver.u[self.iu])])
        for j in range(self.ns):
            s, h, c, _ = self.start[j]
            for m in range(self.nst):
                if m > self.first:
                    dx = self.b[j] * (cum[m] - cum[m - 1])
                    a, _b = self.cl.rates(s, h, c, 0.0, bool(self.wake[m]))
                    s = np.log(np.exp(s) * (1 + a[0] * dx))
                    if not self.wake[m]:
                        s, h, c = self.cl.flat_plate(np.exp(s))
                    else:                                  # the wake shape factor relaxes towards 1
                        h, c = max(h - 0.3 * min(dx * 10, 1), np.log(0.05)), max(c * 0.9, 0.002)
                y[:, j, m, :3] = s, h, c
        if p is not None:
            y[..., 3] = p
        y[:, :, :self.first, 3] = 0
        return y

    # ---- residual and Jacobian of the layer equations
    def equations(self, y, jac=True):
        """Residual (shape of ``y``; the row of ``p`` is left zero) and the Jacobian blocks of stations i and i-1."""
        s, h, c, p = (y[..., v] for v in range(NV))
        wake = np.broadcast_to(self.wake, s.shape)
        args = (s, h, c, p)

        def f(s, h, c, p):
            return self.cl.rates(s, h, c, p, wake)
        a, b = f(*args)
        w = self.opt.weight
        dx = self.b[None, :, None] * np.diff(self.solver.u[self.iu])[None, None, :]
        dp = self.gain * (p[..., 1:] - p[..., :-1])
        R = np.zeros(self.shape)
        q = np.moveaxis(y[..., :3], -1, 0)
        bm = w * b[..., 1:] + (1 - w) * b[..., :-1]
        R[:, :, 1:, :3] = np.moveaxis(q[..., 1:] - q[..., :-1] - (w * a[..., 1:] + (1 - w) * a[..., :-1]) * dx - bm * dp,
                                      0, -1)
        R[:, :, :self.first + 1, :3] = (y - self.start[None, :, None, :])[:, :, :self.first + 1, :3]
        if not jac:
            return R, None, None
        here = np.zeros(self.shape + (NV,))
        prev = np.zeros(self.shape + (NV,))
        for v in range(NV):
            da, db = _derivatives(f, args, v)
            here[:, :, 1:, :3, v] = -np.moveaxis(w * (da[..., 1:] * dx + db[..., 1:] * dp), 0, -1)
            prev[:, :, 1:, :3, v] = -np.moveaxis((1 - w) * (da[..., :-1] * dx + db[..., :-1] * dp), 0, -1)
        here[:, :, 1:, :3, 3] -= self.gain * np.moveaxis(bm, 0, -1)
        prev[:, :, 1:, :3, 3] += self.gain * np.moveaxis(bm, 0, -1)
        for v in range(3):
            here[:, :, 1:, v, v] += 1
            prev[:, :, 1:, v, v] -= 1
        here[:, :, :self.first + 1, :3] = 0
        prev[:, :, :self.first + 1, :3] = 0
        for v in range(3):
            here[:, :, :self.first + 1, v, v] = 1
        return R, here, prev

    def dstar(self, y):
        """Displacement thickness at every station (fixed ahead of the first turbulent one)."""
        d = self.cl.dstar(y[..., 0], y[..., 1], y[..., 3])
        d[:, :, :self.first] = self.lead_dstar[None, :, :self.first]
        return d

    # ---- sparse operators
    def _blocks(self, here, prev):
        """COO triplets of the layer Jacobian (rows s, h, CE)."""
        a, j, m, r, v = np.nonzero(here)
        rows, cols, vals = [self.idx(a, j, m, r)], [self.idx(a, j, m, v)], [here[a, j, m, r, v]]
        a, j, m, r, v = np.nonzero(prev)
        rows.append(self.idx(a, j, m, r)); cols.append(self.idx(a, j, m - 1, v)); vals.append(prev[a, j, m, r, v])  # noqa: E702
        return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))), shape=(self.n, self.n))

    def pressure_operator(self):
        """``P``: ``p = P [U; L]`` at the stations (zero rows ahead of the first turbulent station), in the p rows."""
        sv = self.solver
        C = (sp.diags(1 / sv.b_n) @ sv.Cu).tocsr()
        a, j, m = (q.ravel() for q in np.meshgrid(np.arange(self.nsurf), np.arange(self.ns),
                                                  np.arange(self.first, self.nst), indexing="ij"))
        node = sv._node(self.iu[m], j, 0)
        S = sp.csr_matrix((np.ones(a.size), (self.idx(a, j, m, 3), a * sv.N + node)), shape=(self.n, self.nsurf * sv.N))
        return (S @ sp.block_diag([C] * self.nsurf, format="csr")).tocsr()

    def source_operator(self, nodes_on):
        """``S``: finite-volume source ``Vfac_z d(delta*)/dx`` in the flow rows from ``delta*`` at the stations; rows
        only where ``nodes_on`` (mask over the N nodes)."""
        sv = self.solver
        nd = self.nsurf * self.ns * self.nst
        rows, cols, vals = [], [], []
        a, j, m = (q.ravel() for q in np.meshgrid(np.arange(self.nsurf), np.arange(self.ns), np.arange(self.nst),
                                                  indexing="ij"))
        node = sv._node(self.iu[m], j, 0)
        keep = nodes_on[node]
        a, j, m, node = a[keep], j[keep], m[keep], node[keep]
        u = sv.u
        width = 0.5 * (u[self.iu[m] + 1] - u[self.iu[m] - 1])
        coef = sv.Vfac_z[node] / (self.b[j] * width)              # Vfac_z contains the cell length; faces at mid-points
        for shift, sg in ((1, 0.5), (-1, -0.5)):
            m2 = np.clip(m + shift, 0, self.nst - 1)
            val = sg * coef
            if shift == -1:
                val = np.where(m == 0, 0.0, val)                  # nothing ahead of the leading edge
            rows.append(a * sv.N + node); cols.append((a * self.ns + j) * self.nst + m2); vals.append(val)  # noqa: E702
        return sp.csr_matrix((np.concatenate(vals), (np.concatenate(rows), np.concatenate(cols))),
                             shape=(self.nsurf * sv.N, nd))

    def dstar_jacobian(self, y):
        """d(delta*)/d(s, h, CE, p), sparse (stations x unknowns)."""
        s, h, p = y[..., 0], y[..., 1], y[..., 3]
        d = self.cl.dstar(s, h, p)
        parts = {0: d, 1: _derivatives(self.cl.dstar, (s, h, p), 1), 3: _derivatives(self.cl.dstar, (s, h, p), 2)}
        a, j, m = (q.ravel() for q in np.meshgrid(np.arange(self.nsurf), np.arange(self.ns), np.arange(self.nst),
                                                  indexing="ij"))
        rows = (a * self.ns + j) * self.nst + m
        R, C, V = [], [], []
        for v, dv in parts.items():
            val = np.where(m < self.first, 0.0, dv[a, j, m])        # fixed ahead of the first turbulent station
            R.append(rows); C.append(self.idx(a, j, m, v)); V.append(val)  # noqa: E702
        return sp.csr_matrix((np.concatenate(V), (np.concatenate(R), np.concatenate(C))),
                             shape=(rows.size, self.n))

    # ---- coupled linear solver
    def solve(self, KXX, KXy, KyX, Kyy, rhsX, rhsy):
        """Solve the coupled system by the block elimination over the chordwise planes."""
        from .tsd import _block_solve
        sv = self.solver
        N = sv.N
        nf = KXX.shape[0] // N
        vec = rhsX.ndim == 1
        rX, ry = rhsX.reshape(nf * N, -1), rhsy.reshape(self.n, -1)
        P = sv.shape[1] * sv.shape[2]
        nm = self.nst
        pad = (self.NU - nm) * self.E                              # identity unknowns on the planes without a layer
        K = sp.bmat([[KXX, KXy, None], [KyX, Kyy, None], [None, None, sp.identity(pad)]], format="csr")
        rhs = np.concatenate([rX, ry, np.zeros((pad, rX.shape[1]))])
        if sv.linear_solver == "splu":
            x = spla.splu(K.tocsc()).solve(rhs.astype(np.result_type(K.dtype, rhs.dtype)))
        else:
            layer = np.arange(self.n).reshape(self.nsurf, self.ns, nm, NV).transpose(2, 0, 1, 3).reshape(nm, -1)
            perm, ip = [], 0
            for i in range(self.NU):
                perm += [np.arange(f * N + i * P, f * N + (i + 1) * P) for f in range(nf)]
                m = i - sv.iw0
                if 0 <= m < nm:
                    perm.append(nf * N + layer[m])
                else:
                    perm.append(nf * N + self.n + np.arange(ip, ip + self.E))
                    ip += self.E
            perm = np.concatenate(perm)
            xp = _block_solve(K[perm][:, perm], rhs[perm], nf * P + self.E, self.NU, sv.max_bytes)
            x = np.empty_like(xp)
            x[perm] = xp
        X, y = x[:nf * N], x[nf * N:nf * N + self.n]
        self.last_residual = float(np.max(np.linalg.norm(K @ x - rhs, axis=0)
                                          / np.maximum(np.linalg.norm(rhs, axis=0), 1e-300)))
        return (X[:, 0], y[:, 0]) if vec else (X, y)

    # ---- results
    def make_result(self, y, converged, iterations, residuals):
        s, h, c, p = (y[..., v] for v in range(NV))
        cf = np.real(self.cl.friction(s, h, p, np.broadcast_to(self.wake, s.shape))[0])
        th = np.exp(s)
        lam = np.arange(self.nst) < self.first
        th = np.where(lam, th * np.sqrt(self.lead), th)
        cf = np.where(lam, np.nan, cf)
        return ViscousResult(self.xi, th, self.dstar(y), 1 + np.exp(h), cf, c.copy(), self.solver.nchord,
                             self.turb.copy(), converged, iterations, residuals)


# ------------------------------------------------------------------ coupled steady flow
class _Flow:
    """Residual and Jacobian of the steady TSD flow of either solver, as functions of the stacked fields."""

    def __init__(self, solver, two):
        sv = self.sv = solver
        self.two = two
        B, fv = sv._bc_rows(0.0, antisym=False)
        self.B, self.fv = B.real.tocsr(), fv
        w = sv.wing_idx.ravel()
        self.rhsU = sv._thickness_rhs()
        if two:
            self.mk = sv._masks(fv)
            self.C = sv._continuity(0.0, self.mk)
            su, sl = sv.surface_slopes()
            lift = sv.Vfac_z[w] * (0.5 * (su + sl)).ravel()
            self.rhsL = self.rhsU.copy()
            self.rhsU[w] += lift
            self.rhsL[w] -= lift
            self.scale = np.linalg.norm(np.r_[self.rhsU, self.rhsL])
        else:
            self.scale = np.linalg.norm(fv * self.rhsU)
        self.scale = max(self.scale, 1e-300)

    def fields(self, X):
        N = self.sv.N
        return (X[:N], X[N:]) if self.two else (X,)

    def switches(self, X):
        sv = self.sv
        return tuple(((sv._node_A(f) < 0) & sv.interior).astype(float) for f in self.fields(X))

    def _balance(self, phi, mu):
        sv = self.sv
        dF, D, A = sv._flux_divergence((sv.Du @ phi) / sv.b_uf, mu)
        return sv.Vfac_u * dF + sv.Llin @ phi + sv._span_flux(phi), D, A

    def residual(self, X, mus, extra):
        """``extra``: additional finite-volume source, stacked like X."""
        N, fl = self.sv.N, self.fields(X)
        F = [self._balance(f, mu) for f, mu in zip(fl, mus)]
        if not self.two:
            return self.fv * (F[0][0] - self.rhsU - extra) + self.B @ X, [F[0][1:]]
        U, L = fl
        FU, FL = F[0][0] - self.rhsU - extra[:N], F[1][0] - self.rhsL - extra[N:]
        mk = self.mk
        jump = self.C @ (U - L)
        return (np.r_[mk.mU * FU + mk.msum * FL + self.B @ U, mk.mL * FL + mk.bL * (self.B @ L) + jump],
                [F[0][1:], F[1][1:]])

    def row_operator(self):
        """Matrix that puts a stacked finite-volume source into the residual rows."""
        dg = sp.diags
        if not self.two:
            return dg(self.fv.astype(float)).tocsr()
        mk = self.mk
        return sp.bmat([[dg(mk.mU), dg(mk.msum)], [None, dg(mk.mL)]], format="csr")

    def jacobian(self, X, lin):
        sv, dg = self.sv, sp.diags
        K = [dg(sv.Vfac_u) @ D @ dg(A / sv.b_uf) @ sv.Du + sv._linear_spatial(f)
             for f, (D, A) in zip(self.fields(X), lin)]
        if not self.two:
            return (dg(self.fv.astype(float)) @ K[0] + self.B).tocsr()
        return sv._assemble(K[0], K[1], self.B, self.C, self.mk)


def solve_steady(solver, options: ViscousOptions, X0, two: bool, verbose=False, say=None):
    """Newton solution of the coupled flow and boundary layer from the inviscid fields ``X0``.

    When the solve from the inviscid flow fails (a strong shock: the layer separates under the inviscid pressure jump),
    it is repeated with only a part of the pressure gradient acting on the layer, and that part is raised to 1 in steps,
    each from the solution of the last.  A solution is accepted at the full gradient only.

    Returns ``(X, switches, held, strips, y, converged, iterations, history)``; ``history`` holds the larger of the
    relative flow residual and the largest layer residual."""
    from .tsd import SWITCH_FREEZE_RES, _hold_limit, _switch_key
    flow = _Flow(solver, two)
    st = ViscousStrips(solver, options, 2 if two else 1)
    P = st.pressure_operator()
    raw = st.source_operator(solver.interior)
    S = flow.row_operator() @ raw
    Ip = sp.diags((np.arange(st.n) % NV == 3).astype(float))
    sc = solver.bc_scale
    X = np.array(X0, float)
    y = st.initial((P @ X).reshape(st.shape)[..., 3])
    flow.scale = max(flow.scale, np.linalg.norm(S @ st.dstar(y).ravel()))
    hist, count = [], [0]
    t0 = time.perf_counter()

    def evaluate(X, y, mus):
        RX, lin = flow.residual(X, mus, raw @ st.dstar(y).ravel())
        Ry, here, prev = st.equations(y)
        return RX, Ry.ravel() + (Ip @ y.ravel() - P @ X), lin, here, prev

    def size(cur):
        return np.linalg.norm(cur[0]) / flow.scale, np.abs(cur[1]).max()

    def newton(X, y, tol, maxiter):
        """-> (X, y, switches, held, converged)."""
        mus = flow.switches(X)
        cur = evaluate(X, y, mus)
        hist.append(max(size(cur)))
        seen, small, best, stale = set(), 0, (hist[-1], X, y, mus), 0
        for _ in range(maxiter):
            count[0] += 1
            RX, Ry, lin, here, prev = cur
            dX, dy = st.solve(flow.jacobian(X, lin), -(S @ st.dstar_jacobian(y)).tocsr(), -sc * P,
                              sc * (st._blocks(here, prev) + Ip).tocsr(), -RX, -sc * Ry)
            dy = dy.reshape(st.shape)
            lam = min([1.0] + [lim / max(np.abs(dy[..., v]).max(), 1e-30) for v, lim in enumerate((0.6, 0.6, 0.02, 0.25))])
            old = sum(size(cur))
            for _ in range(6):
                yt = y + lam * dy
                yt[..., 2] = np.maximum(yt[..., 2], CE_MIN)
                Xt = X + lam * dX
                mt = mus if hist[-1] < SWITCH_FREEZE_RES else flow.switches(Xt)
                with np.errstate(all="ignore"):
                    cur = evaluate(Xt, yt, mt)
                now = sum(size(cur))
                if np.isfinite(now) and now < 1.5 * old:
                    break
                lam *= 0.4
            X, y, mus = Xt, yt, mt
            small = small + 1 if lam < 0.1 else 0
            f, l = size(cur)
            hist.append(max(f, l))
            if verbose:
                part = "" if st.gain == 1 else f"  pressure gradient x {st.gain:.2f}"
                say(verbose, f"  TSD boundary layer it {count[0]:2d}: residual flow {f:.2e}  layer {l:.2e}  "
                             f"lam = {lam:.3f}  largest Hbar = {1 + np.exp(y[:, :, :solver.nchord, 1].max()):.2f}"
                             f"{part}  ({time.perf_counter() - t0:.1f} s)")
            stale = 0 if hist[-1] < 0.9 * best[0] else stale + 1
            if hist[-1] < best[0]:
                best = (hist[-1], X, y, mus)
            if not np.isfinite(hist[-1]) or small >= 8 or stale >= STALE_ITS:
                break
            if hist[-1] < tol:
                new = flow.switches(X)
                n = int(sum(np.abs(a - b).sum() for a, b in zip(new, mus)))
                cycle = _switch_key(*mus) in seen or _switch_key(*new) in seen
                seen.add(_switch_key(*mus))
                if n == 0 or (cycle and n <= _hold_limit(*mus)):
                    return X, y, mus, n, True
                mus = new
                cur = evaluate(X, y, mus)
                hist.append(max(size(cur)))
        hist.append(best[0])
        return best[1], best[2], best[3], 0, False

    out = newton(X, y, options.tol, options.maxiter)
    if not out[-1]:
        if verbose:
            say(verbose, "  TSD boundary layer: not converged from the inviscid flow; raising the pressure gradient on "
                         "the layer in steps")
        gain, step, good = 0.0, GAIN_STEP, (X, y)
        while gain < 1:
            st.gain = min(1.0, gain + step)
            trial = newton(*good, options.tol if st.gain == 1 else 1e-5, options.maxiter)
            if trial[-1]:
                good, gain, out, step = trial[:2], st.gain, trial, min(1.5 * step, GAIN_STEP)
                continue
            step *= 0.5
            if step < GAIN_STEP / 8:
                break
        if gain < 1:
            if verbose:
                say(verbose, f"  TSD boundary layer: NOT converged; the solution stops at {gain:.2f} of the pressure "
                             f"gradient (strong shock or large separation)")
            hist.append(max(hist[-1], 1.0 - gain))
            out = out[:4] + (False,)
        st.gain = 1.0
    X, y, mus, held, converged = out
    st.y = y
    st.result = st.make_result(y, converged, count[0], hist)
    return X, mus, held, st, y, converged, count[0], hist


# ------------------------------------------------------------------ time-linearised problem
def solve_unsteady(solver, strips: ViscousStrips, Kmat, fv, rhs, two: bool):
    """Solve the time-linearised flow operator ``Kmat`` with the (quasi-steady) layer linearised about its mean state.

    ``two``: the unknowns are the upper and lower perturbation fields.  Otherwise the perturbation is antisymmetric: the
    lower layer changes by the negative of the upper one, so the wake sources cancel and only the wing carries one."""
    if two:
        mk = solver._masks(fv)
        dg = sp.diags
        rows = sp.bmat([[dg(mk.mU), dg(mk.msum)], [None, dg(mk.mL)]], format="csr")
        on = solver.interior
    else:
        rows = sp.diags(fv.astype(float)).tocsr()
        on = solver.interior & solver.wing2d[solver._I, solver._J]
    S = rows @ strips.source_operator(on)
    _, here, prev = strips.equations(strips.y)
    Ip = sp.diags((np.arange(strips.n) % NV == 3).astype(float))
    sc = solver.bc_scale
    X, _ = strips.solve(Kmat, -(S @ strips.dstar_jacobian(strips.y)).tocsr(), -sc * strips.pressure_operator(),
                        sc * (strips._blocks(here, prev) + Ip).tocsr(), rhs,
                        np.zeros((strips.n,) + rhs.shape[1:], rhs.dtype))
    return X
