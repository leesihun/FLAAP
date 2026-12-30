"""Nonlinear (freeplay, bilinear, preloaded, cubic, table) flutter / LCO on any modal + GAF model.

:mod:`flaap.nonlinear` handles one hinge spring of a two built-in plants.  This module generalises it to the
plant the launcher builds from any structure (modal model from a Nastran deck, CalculiX, plate, beam, ...) with
the GAF / Roger RFA of :mod:`flaap.timedomain`, and to several concentrated nonlinear elements.

Element
    A scalar relative deflection ``delta_j = b_j . q`` of the structural coordinates ``q`` (hinge rotation of a
    ``hinge_dof`` control, or the difference of one DOF of two grids, or one DOF of a grid to ground) with a
    restoring force ``f_j(delta_j)``.  The linear stiffness ``K_nom`` that is already inside the modes / the
    stiffness matrix is replaced by ``f_j``::

        M_bar q'' + ... + K q + sum_j b_j (f_j(delta_j) - K_nom_j delta_j) = aero

    which is :class:`flaap.nonlinear.NonlinearAeroelastic` with the vector ``d = b_j`` (one element) or
    :class:`MultiNonlinearAeroelastic` (several).  Piecewise-linear elements (freeplay, bilinear, preloaded,
    table) are marched exactly (the state transition is one matrix exponential per combination of segments, the
    crossing of every corner is located and the state snapped onto it); cubic springs use an adaptive RK45.
    The describing function (one element) and the equivalent-linear flutter speed ``V_f(K)`` are exact.

Modal basis
    A modal basis that contains the nominal spring is stiff in the element direction, so the flexibility of the
    *free* element ``g_free = g / (1 - K_nom g)`` (``g = b^T K^-1 b``) is the quantity the truncation spoils.
    With the FE matrices (:class:`flaap.io.nastran_fe.NastranFE`) the static (residual) vector
    ``psi = K^-1 a`` of every node element is added to the modes (M-orthogonalised, Rayleigh-Ritz) so that ``g``
    is exact; without them :func:`basis_check` reports the change of ``g_free`` when the highest mode is
    dropped.

Friction
    ``Element.friction`` adds a Coulomb friction force with an elastic stick phase (hysteresis) in parallel with the
    law; its marching and describing function are in :mod:`flaap.hinge_friction`.

Damper
    ``Element.c`` is a viscous constant that the damping matrix of the plant contains (:func:`add_dampers`), as ``K_nom``
    is a stiffness it contains.  ``Element.c2`` adds the force ``c2 v |v|`` of a hydraulic damper (flow through an
    orifice), ``v`` the rate of the element.  It is marched with the adaptive integrator; its limit cycles come from
    :mod:`flaap.harmonic_balance`.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import scipy.linalg as sla
import scipy.sparse as sp
from scipy.optimize import brentq

from .nonlinear import (Bilinear, Cubic, Freeplay, HingeNonlinearity, NonlinearAeroelastic, PiecewiseLinear,
                        SimulationResult, preloaded_freeplay)

LAW_KINDS = ("freeplay", "bilinear", "preloaded", "cubic", "table", "damper")


# ======================================================================
# laws
# ======================================================================
def make_law(kind: str, K: float, gap: float = 0.0, offset: float = 0.0, preload: float = 0.0, inner: float = 0.3,
             k3: float = 0.0, scale: float | None = None, table=None) -> HingeNonlinearity:
    """Restoring-force law in SI (rad or m): ``K`` is the outer (full) stiffness.

    ``freeplay``: half-gap ``gap`` around ``offset``; ``bilinear``: stiffness ``inner K`` for ``|x| < gap``;
    ``preloaded``: freeplay centred at ``preload``; ``cubic``: ``K x + k3 x^3`` (``scale`` = typical amplitude);
    ``table``: ``(x1, f1, x2, f2, ...)`` joined by straight lines and continued with the end slopes;
    ``damper``: the straight line ``K x`` (``K`` may be 0), for an element whose force follows the rate."""
    if kind == "freeplay":
        if gap <= 0:
            return PiecewiseLinear([], [K], (0.0, K * -offset), K)   # no gap: linear spring (no corner)
        return Freeplay(K, gap, offset)
    if kind == "bilinear":
        if gap <= 0 or abs(inner - 1.0) < 1e-12:
            return PiecewiseLinear([], [K], (0.0, 0.0), K)            # no corner: linear spring
        return Bilinear(K, gap, inner * K)
    if kind == "preloaded":
        if gap <= 0:
            raise ValueError("preloaded needs a gap > 0")
        return preloaded_freeplay(K, gap, preload)
    if kind == "cubic":
        return Cubic(K, k3, scale if scale else 0.01)
    if kind == "damper":
        law = PiecewiseLinear([], [K], (0.0, 0.0), K)
        law.typical = float(scale) if scale else 0.01
        return law
    if kind == "table":
        p = np.asarray(table, float).reshape(-1, 2)
        if p.shape[0] < 2 or np.any(np.diff(p[:, 0]) <= 0):
            raise ValueError("table needs >= 2 points with strictly increasing x")
        sl = np.diff(p[:, 1]) / np.diff(p[:, 0])
        keep = np.concatenate([[True], np.abs(np.diff(sl)) > 1e-12 * max(float(np.max(np.abs(sl))), 1e-300)])
        # corners where the slope does not change are no corners (they would stall the exact marching)
        return PiecewiseLinear(p[1:-1, 0][keep[1:]], sl[keep], (p[0, 0], p[0, 1]), K if K > 0 else float(sl[-1]))
    raise ValueError(f"unknown nonlinearity {kind!r} (one of {', '.join(LAW_KINDS)})")


@dataclass
class Element:
    """One concentrated nonlinear element: ``delta = b . q`` (``b`` over the plant's structural coordinates)."""
    name: str
    b: np.ndarray
    law: HingeNonlinearity
    K_nom: float = 0.0                 # linear stiffness contained in the plant
    unit: str = "rad"                  # rad (rotation) | m (translation)
    kind: str = "control"              # control | node
    info: dict = field(default_factory=dict)
    friction: float = 0.0              # friction force / moment M_f of the slider (0: none)
    kt: float | None = None            # stiffness of the stuck contact (None: the outer stiffness)
    c: float = 0.0                     # viscous constant contained in the plant (add_dampers)
    c2: float = 0.0                    # quadratic damper: force c2 v |v|

    def damping(self, v):
        """Force of the quadratic damper at the rate ``v``."""
        return self.c2 * v * np.abs(v)

    @property
    def k_stick(self) -> float:
        return float(self.kt) if self.kt else self.K_ref

    @property
    def breakaway(self) -> float:
        """Deflection from the unloaded contact at which it starts to slip."""
        return self.friction / self.k_stick

    @property
    def scale(self) -> float:
        """Characteristic deflection: that of the law; with friction at least the breakaway deflection (a law
        without corners has no scale of its own)."""
        if self.friction <= 0:
            return float(self.law.scale)
        cornerless = self.law.piecewise_linear and not np.size(getattr(self.law, "breaks", ()))
        return self.breakaway if cornerless else max(float(self.law.scale), self.breakaway)

    @property
    def K_ref(self) -> float:
        return float(self.law.K)

    @property
    def K_gap(self) -> float:
        """Tangent stiffness at the centre of the characteristic (the 'free' stiffness inside the gap)."""
        sc = max(float(self.law.scale), 1e-12)
        k = float(self.law.stiffness(0.0, h=1e-6 * sc))
        return 0.0 if abs(k) < 1e-6 * max(abs(self.K_ref), 1e-300) else k

    @property
    def disp_factor(self) -> float:
        """Plant (rad | m) -> user unit (deg | m)."""
        return float(np.degrees(1.0)) if self.unit == "rad" else 1.0

    @property
    def unit_label(self) -> str:
        return "deg" if self.unit == "rad" else "m"


def add_dampers(C, elements) -> np.ndarray:
    """Damping matrix ``C`` with the viscous constants ``c`` of the elements."""
    C = np.array(C, float)
    for e in elements:
        b = np.asarray(e.b, float)[:C.shape[0]]
        C += e.c * np.outer(b, b)
    return C


# ======================================================================
# several elements
# ======================================================================
class MultiNonlinearAeroelastic(NonlinearAeroelastic):
    """Linear aeroelastic system (:class:`flaap.timedomain.AeroelasticSystem`) with ``len(elements)`` nonlinear
    elements.  One element is exactly :class:`NonlinearAeroelastic` (``d = b``); :meth:`stiffness_curve` scans
    ratios of the outer stiffness ``K_ref`` of every element."""

    def __init__(self, system, elements: list[Element]):
        if not elements:
            raise ValueError("no nonlinear element")
        self.elements = list(elements)
        e0 = self.elements[0]
        super().__init__(system, np.asarray(e0.b, float), e0.law, K_lin=e0.K_nom)
        self._mcache: dict = {}

    @property
    def ne(self) -> int:
        return len(self.elements)

    # ------------------------------------------------------------------
    def linear(self, V: float, rho: float, gust: bool = False, outputs: bool = False) -> dict:
        key = (float(V), float(rho), bool(gust), bool(outputs))
        if key in self._mcache:
            return self._mcache[key]
        L = dict(super().linear(V, rho, gust, outputs))
        sysm = self.system
        ns, n = L["ns"], L["n"]
        tau = sysm.bref / V
        q = 0.5 * rho * V * V
        Mbar = sysm.M - q * tau * tau * sysm.rfa.A[2][:ns, :ns]
        BH, CS, CD = [], [], []
        A_free = L["ss"].A.copy()
        for e in self.elements:
            b = np.zeros(n)
            b[ns:2 * ns] = np.linalg.solve(Mbar, np.asarray(e.b, float))
            c = np.zeros(n)
            c[:ns] = e.b
            cd = np.zeros(n)
            cd[ns:2 * ns] = e.b
            BH.append(b), CS.append(c), CD.append(cd)
            A_free += e.K_nom * np.outer(b, c)
        L.update(A_free=A_free, BHs=np.array(BH), Cs=np.array(CS), CDs=np.array(CD))
        self._mcache[key] = L
        return L

    # ------------------------------------------------------------------
    def stability_vec(self, V: float, rho: float, Kvec, wmin: float = 1e-3, k_limit: float | None = None):
        """(sigma, omega) of the least stable oscillatory root with the element stiffnesses ``Kvec`` (absolute);
        with ``k_limit`` only of the roots up to that reduced frequency."""
        L = self.linear(V, rho)
        A = L["A_free"].copy()
        for k, b, c in zip(Kvec, L["BHs"], L["Cs"]):
            A -= k * np.outer(b, c)
        lam = np.linalg.eigvals(A)
        lam = lam[lam.imag > wmin]
        if k_limit is not None:
            lam = lam[lam.imag * self.system.bref / V <= k_limit]
        if lam.size == 0:
            return -np.inf, 0.0
        j = int(np.argmax(lam.real))
        return float(lam[j].real), float(lam[j].imag)

    def stability_ratio(self, V: float, rho: float, ratios, wmin: float = 1e-3):
        """(sigma, omega) arrays for the ratio(s) ``s`` of the outer stiffnesses (element j has ``s K_ref_j``).
        :meth:`stability` (parent) keeps its meaning: absolute stiffness of element 0, the others nominal."""
        ratios = np.atleast_1d(np.asarray(ratios, float))
        Kref = np.array([e.K_ref for e in self.elements])
        sig, om = np.zeros(ratios.size), np.zeros(ratios.size)
        for i, s in enumerate(ratios):
            sig[i], om[i] = self.stability_vec(V, rho, s * Kref, wmin)
        return sig, om

    def beyond_table(self, V: float, rho: float, Kvec) -> bool:
        """The least stable root at this speed has a reduced frequency above the aerodynamic table."""
        kmax = float(getattr(self.system.rfa, "kmax", np.inf))
        return self.stability_vec(V, rho, Kvec)[1] * self.system.bref / V > kmax

    def flutter_speed(self, rho: float, Kvec, V_range, nV: int = 120):
        """First speed at which the equivalent linear system with the element stiffnesses ``Kvec`` (absolute)
        becomes unstable: ``(V_f, omega_f)`` (NaN, NaN if stable over the range or unstable at its start).
        Roots far above the largest reduced frequency of the aerodynamic table (more than ``K_BEYOND`` times) are
        left out first: they come from the rational fit outside its data.  Without a crossing among the others the
        search takes every root.  Speeds at the start of the range whose unstable root lies above the table are
        skipped for the same reason."""
        kmax = float(getattr(self.system.rfa, "kmax", np.inf))
        if np.isfinite(kmax):
            Vf, wf = self._first_crossing(rho, Kvec, V_range, nV, self.K_BEYOND * kmax)
            # a root that enters the band already growing is a jump, not a crossing
            if np.isfinite(Vf) and abs(self.stability_vec(Vf, rho, Kvec, k_limit=self.K_BEYOND * kmax)[0]) <= 1e-3 * wf:
                return Vf, wf
        return self._first_crossing(rho, Kvec, V_range, nV, None)

    def _first_crossing(self, rho, Kvec, V_range, nV, k_limit):
        Vg = np.linspace(V_range[0], V_range[1], int(nV))
        s = np.array([self.stability_vec(V, rho, Kvec, k_limit=k_limit)[0] for V in Vg])
        first = 0
        while first < Vg.size and s[first] >= 0 and self.beyond_table(Vg[first], rho, Kvec):
            first += 1
        Vg, s = Vg[first:], s[first:]
        if not s.size or s[0] >= 0:
            return np.nan, np.nan
        j = np.nonzero((s[:-1] < 0) & (s[1:] >= 0))[0]
        if not j.size:
            return np.nan, np.nan
        a, b = Vg[j[0]], Vg[j[0] + 1]
        def sigma(V):
            return max(self.stability_vec(V, rho, Kvec, k_limit=k_limit)[0], -1e6)
        Vf = brentq(sigma, a, b, xtol=1e-7 * b)
        return float(Vf), float(self.stability_vec(Vf, rho, Kvec, k_limit=k_limit)[1])

    def stiffness_curve(self, rho: float, ratios, V_range, nV: int = 120) -> dict:
        """``V_f`` for every ratio ``s`` of the outer stiffnesses (``K_j = s K_ref_j``)."""
        Kref = np.array([e.K_ref for e in self.elements])
        ratios = np.atleast_1d(np.asarray(ratios, float))
        Vf, wf = np.full(ratios.size, np.nan), np.full(ratios.size, np.nan)
        for i, s in enumerate(ratios):
            Vf[i], wf[i] = self.flutter_speed(rho, s * Kref, V_range, nV)
        return {"ratio": ratios, "V_f": Vf, "omega_f": wf}

    # ------------------------------------------------------------------
    # steady preload: a uniform angle of attack of the whole structure
    # ------------------------------------------------------------------
    def alpha_forcing(self, V: float, rho: float, alpha0: float) -> np.ndarray:
        """Constant forcing of the state equation ``x' = A x + b`` by a steady uniform angle of attack
        ``alpha0`` [rad] (positive nose-up, flow relative to the whole structure): the generalized force
        ``q Qg(k = 0) alpha0`` of the gust column of the GAF fit (a steady vertical wash ``w_g = V alpha0``),
        divided by the aerodynamic-mass matrix.  The structure sits at the angle ``alpha0`` to the flow when the
        coordinates are zero (a hinge angle is measured from there)."""
        sysm = self.system
        Ag = getattr(sysm.rfa, "gust_coef", None)
        if Ag is None:
            raise ValueError("a steady angle of attack needs the gust column of the aerodynamic table "
                             "(the GAF table was built without it)")
        L = self.linear(V, rho)
        ns, n = L["ns"], L["n"]
        q = 0.5 * rho * V * V
        tau = sysm.bref / V
        Mbar = sysm.M - q * tau * tau * sysm.rfa.A[2][:ns, :ns]
        b = np.zeros(n)
        b[ns:2 * ns] = np.linalg.solve(Mbar, q * np.real(np.asarray(Ag[0])[:ns]) * float(alpha0))
        return b

    def steady_state(self, V: float, rho: float, alpha0: float) -> np.ndarray:
        """Equilibrium state of the linear plant (nominal element stiffnesses) under :meth:`alpha_forcing`."""
        L = self.linear(V, rho)
        return -np.linalg.solve(np.asarray(L["ss"].A), self.alpha_forcing(V, rho, alpha0))

    def preloaded_model(self, V: float, rho: float, alpha0: float):
        """``(model, x_p)``: the same plant seen from the steady state ``x_p`` of :meth:`steady_state`.

        With ``x = x_p + y`` and ``A_ss x_p + b = 0`` the forcing disappears and every element law becomes
        ``y_j -> f_j(delta_p,j + y_j) - K_nom,j delta_p,j`` (``delta_p = b_j . x_p``): the corners of a freeplay
        move to ``b - delta_p``.  Piecewise-linear laws only; the model is marched exactly as any other."""
        L = self.linear(V, rho)
        xp = self.steady_state(V, rho, alpha0)
        els = []
        for e in self.elements:
            if not getattr(e.law, "piecewise_linear", False):
                raise ValueError(f"element {e.name}: a steady angle of attack needs a piecewise-linear law "
                                 "(freeplay, bilinear, preloaded, table)")
            dp = float(np.dot(e.b, xp[:L["ns"]]))
            els.append(Element(e.name, e.b, e.law.shifted(dp, -e.K_nom * dp), e.K_nom, e.unit, e.kind,
                               dict(e.info, delta_static=dp), e.friction, e.kt, e.c, e.c2))
        view = MultiNonlinearAeroelastic(self.system, els)
        view._cache, view._mcache = self._cache, self._mcache      # the linear matrices do not depend on the laws
        return view, xp

    def simulate_preloaded(self, V: float, rho: float, alpha0: float, t_end: float, dt: float, amps=None,
                           method: str | None = None, **kw) -> SimulationResult:
        """Time history under a steady angle of attack ``alpha0`` [rad] starting from the steady state plus the
        element deflections ``amps`` (default 3 x scale).  Everything in the result is absolute (steady part
        included); ``r.x_static`` and ``r.delta_static`` hold the steady state."""
        view, xp = self.preloaded_model(V, rho, alpha0)
        ns = view.linear(V, rho)["ns"]
        if amps is None:
            amps = [e.info.get("initial", 3 * e.scale) for e in self.elements]
        x0 = view.initial_amplitudes(V, rho, amps)
        r = view.simulate(V, rho, t_end, x0=x0, dt=dt, method=method, **kw)
        dp = np.array([e.info["delta_static"] for e in view.elements])
        r.x = r.x + xp
        r.eta = r.eta + xp[:ns]
        r.etad = r.etad + xp[ns:2 * ns]
        r.deltas = r.deltas + dp
        r.delta = r.deltas[:, 0]
        r.x_static, r.delta_static = xp, dp
        return r

    # ------------------------------------------------------------------
    def initial_amplitudes(self, V: float, rho: float, amps) -> np.ndarray:
        """State with ``delta_j = amps[j]`` (least-squares displacement, zero rates and lag states)."""
        L = self.linear(V, rho)
        ns = L["ns"]
        B = np.array([e.b for e in self.elements])
        q0 = B.T @ np.linalg.solve(B @ B.T, np.asarray(amps, float))
        x = np.zeros(L["n"])
        x[:ns] = q0
        return x

    def simulate(self, V, rho, t_end, x0=None, dt=None, method=None, integrator: str = "RK45",
                 **kw) -> SimulationResult:
        friction = any(e.friction > 0 for e in self.elements)
        quadratic = any(e.c2 > 0 for e in self.elements)
        if self.ne == 1 and not friction and not quadratic:
            r = super().simulate(V, rho, t_end, x0=x0, dt=dt, method=method, integrator=integrator, **kw)
            r.deltas = r.delta[:, None]
            return r
        L = self.linear(V, rho)
        n, ns = L["n"], L["ns"]
        if x0 is None:
            x0 = self.initial_amplitudes(V, rho, [3 * e.scale for e in self.elements])
        elif isinstance(x0, dict):
            x0 = self.initial_state(V, rho, **x0)
        x0 = np.asarray(x0, float)
        if x0.size != n:
            raise ValueError(f"x0 has {x0.size} entries, state has {n}")
        if dt is None:
            raise ValueError("dt is needed for several nonlinear elements, friction and dampers")
        from .nonlinear import time_grid_problem
        bad = time_grid_problem(t_end, dt)
        if bad:
            raise ValueError(bad[1])
        t = np.arange(0.0, t_end + 0.5 * dt, dt)
        allpl = all(e.law.piecewise_linear for e in self.elements)
        if method is None:
            method = "exact" if allpl and not quadratic else "smooth"
        if method == "exact":
            if not allpl:
                raise ValueError("method 'exact' needs piecewise-linear elements")
            if quadratic:
                raise ValueError("method 'exact' cannot march a quadratic damper (c2)")
        if friction:
            from .hinge_friction import march_exact, march_ivp
            X, T, nsw, stop = march_exact(self, L, t, x0) if method == "exact" else march_ivp(self, L, t, x0,
                                                                                              integrator)
            status, t_stop = "ok", None
            if stop is not None:                      # left the divergence band: keep the record up to there
                k, t_stop = stop
                t, X, T, status = t[:k + 1], X[:k + 1], T[:k + 1], "diverged"
            d = X @ L["Cs"].T
            r = SimulationResult(t, X, X[:, :ns], X[:, ns:2 * ns], d[:, 0], self.names, V, method, nsw,
                                 status=status, t_stop=t_stop)
            r.deltas, r.friction = d, T
            return r
        if method == "exact":
            X, nsw, stop = self._march_multi_exact(L, t, x0)
        else:
            X, nsw, stop = self._march_multi_ivp(L, t, x0, integrator)
        status, t_stop = "ok", None
        if stop is not None:                          # left the divergence band: keep the record up to there
            t, status, t_stop = t[:len(X)], "diverged", stop
        d = X @ L["Cs"].T
        r = SimulationResult(t, X, X[:, :ns], X[:, ns:2 * ns], d[:, 0], self.names, V, method, nsw, status=status,
                             t_stop=t_stop)
        r.deltas = d
        return r

    # ---- exact piecewise-affine marching, several elements ------------
    def _march_multi_exact(self, L, t, x0):
        """``(X, nswitch, t_stop)``; ``t_stop`` is the time at which an element left the divergence band (None when none
        did), ``X`` then ends there."""
        from .hinge_friction import _guard
        els = self.elements
        ne, n = len(els), L["n"]
        Cs, CDs, BHs, Af = L["Cs"], L["CDs"], L["BHs"], L["A_free"]
        segs = [e.law.segments() for e in els]
        tol = [1e-12 * max(float(e.law.scale), 1e-12) for e in els]
        lim, ctr = _guard(els, self.DIVERGE)
        mats: dict = {}
        phis: dict = {}
        dt = t[1] - t[0]

        def mat(seg):
            if seg not in mats:
                A = Af.copy()
                bvec = np.zeros(n)
                for j, s in enumerate(seg):
                    _, _, sl, m = segs[j][s]
                    A = A - sl * np.outer(BHs[j], Cs[j])
                    bvec = bvec - m * BHs[j]
                Aa = np.zeros((n + 1, n + 1))
                Aa[:n, :n] = A
                Aa[:n, n] = bvec
                mats[seg] = Aa
            return mats[seg]

        def phi(seg):
            if seg not in phis:
                phis[seg] = sla.expm(mat(seg) * dt)
            return phis[seg]

        def rate(j, x):
            """Element rate; when exactly zero (on a corner at rest) the element acceleration decides the side."""
            v = float(CDs[j] @ x)
            if v == 0.0:
                a = Af @ x
                for i, e in enumerate(els):
                    a = a - BHs[i] * float(e.law.moment(Cs[i] @ x))
                v = float(CDs[j] @ a)
            return v

        X = np.zeros((t.size, n))
        X[0] = x0
        xa = np.r_[x0, 1.0]
        seg = [e.law.segment_of(Cs[j] @ x0, rate(j, x0)) for j, e in enumerate(els)]
        nsw = 0
        for k in range(1, t.size):
            rem, full, ncross = dt, True, 0
            while True:
                sg = tuple(seg)
                xn = phi(sg) @ xa if full else sla.expm(mat(sg) * rem) @ xa
                dn = Cs @ xn[:n]
                viol = [j for j in range(ne) if dn[j] > segs[j][seg[j]][1] + tol[j]
                        or dn[j] < segs[j][seg[j]][0] - tol[j]]
                if not viol:
                    xa = xn
                    break
                Aa = mat(sg)
                best = None
                for j in viol:
                    bnd = segs[j][seg[j]][1] if dn[j] > segs[j][seg[j]][1] else segs[j][seg[j]][0]

                    def f(s, j=j, bnd=bnd):
                        return float(Cs[j] @ (sla.expm(Aa * s) @ xa)[:n]) - bnd
                    f0 = f(0.0)
                    v0 = float(CDs[j] @ xa[:n])
                    if f0 * (dn[j] - bnd) >= 0:                  # on this corner already (to round-off)
                        tau = 0.0
                        if v0 * (dn[j] - bnd) < 0:               # ... left it into the segment and comes back
                            tau = brentq(lambda s, f=f, f0=f0, v0=v0: (f(s) - f0) / s if s > 0 else v0, 0.0, rem,
                                         xtol=1e-14 * rem)
                    else:
                        tau = brentq(f, 0.0, rem, xtol=1e-14 * rem)
                    if best is None or tau < best[0]:
                        best = (tau, j, bnd)
                tau, j, bnd = best
                xa = sla.expm(Aa * tau) @ xa
                c = Cs[j]
                xa[:n] += (bnd - c @ xa[:n]) * c / (c @ c)           # snap onto the corner
                seg[j] = els[j].law.segment_of(bnd, rate(j, xa[:n]))
                nsw += 1
                rem -= tau
                full = False
                ncross += 1
                if rem <= 1e-14 * dt:
                    break
                if ncross > 200:
                    raise RuntimeError(f"exact time marching stalled at t = {t[k] - rem:.6g} s: {ncross} corner "
                                       f"switches of {els[j].name} inside one output step; shorten dt")
            X[k] = xa[:n]
            if not np.all(np.abs(Cs @ xa[:n] - ctr) <= lim):     # also catches nan
                last = k if np.all(np.isfinite(xa)) else k - 1
                return X[:last + 1], nsw, float(t[k])
        return X, nsw, None

    def leaves_band(self, L):
        """Terminal event of the adaptive integration: an element deflection beyond ``DIVERGE x scale`` (1e4 with a
        quadratic damper, whose equations turn stiff as the motion grows)."""
        big = 1e4 if any(e.c2 > 0 for e in self.elements) else self.DIVERGE
        lim = big * np.array([max(float(e.scale), 1e-12) for e in self.elements])

        def event(_t, x):
            return float(np.min(1.0 - np.abs(L["Cs"] @ x[:L["n"]]) / lim))
        event.terminal = True
        return event

    def _march_multi_ivp(self, L, t, x0, integrator="RK45"):
        from scipy.integrate import solve_ivp
        els = self.elements
        Cs, CDs, BHs, Af = L["Cs"], L["CDs"], L["BHs"], L["A_free"]

        def rhs(_t, x):
            dx = Af @ x
            for j, e in enumerate(els):
                dx = dx - BHs[j] * (float(e.law.moment(Cs[j] @ x)) + e.damping(CDs[j] @ x))
            return dx
        sol = solve_ivp(rhs, (t[0], t[-1]), x0, t_eval=t, method=integrator, rtol=1e-8, atol=1e-11,
                        max_step=float(t[1] - t[0]), events=self.leaves_band(L))
        if not sol.success:
            raise RuntimeError(sol.message)
        return sol.y.T, 0, (float(sol.t_events[0][0]) if sol.status == 1 else None)


# ======================================================================
# modal-basis checks
# ======================================================================
def element_flexibility(b, K, gm=None) -> float:
    """``g = b^T K^-1 b`` of the modal stiffness matrix ``K`` (diagonal or full)."""
    K = np.asarray(K, float)
    b = np.asarray(b, float)
    if K.ndim == 1:
        return float(np.sum(b * b / K))
    return float(b @ np.linalg.solve(K, b))


def basis_check(b, K, K_nom: float, g_exact: float | None = None, tol: float = 0.05) -> dict:
    """Quality of the modal basis for the element ``delta = b . q`` with the nominal spring ``K_nom`` inside.

    ``g_modal`` / ``g_free_modal`` from the modes; with the exact flexibility ``g_exact`` of the FE model the
    completeness ``g_modal / g_exact`` and the error of the free-element flexibility ``g_free``.  Without it
    the change of ``g_free`` when the stiffest mode is dropped is the convergence measure.  ``status`` is ``ok``
    or a warning text."""
    Kd = np.asarray(K, float)
    Kd = np.diag(Kd) if Kd.ndim == 2 else Kd
    b = np.asarray(b, float)
    g = float(np.sum(b * b / Kd))
    out = {"g_modal": g, "K_nom_g_modal": K_nom * g}

    def free(gg):
        return gg / (1.0 - K_nom * gg) if K_nom * gg < 1.0 else np.inf
    out["g_free_modal"] = free(g)
    msgs = []
    if g_exact is not None:
        out["g_exact"] = float(g_exact)
        out["completeness"] = g / g_exact if g_exact > 0 else np.nan
        out["g_free_exact"] = free(g_exact)
        out["g_free_error"] = out["g_free_modal"] / out["g_free_exact"] - 1.0 if np.isfinite(
            out["g_free_exact"]) else np.nan
        if abs(out["g_free_error"]) > tol:
            msgs.append(f"free-element flexibility {100 * out['g_free_error']:+.1f} % off the FE value "
                        f"(modal completeness {100 * out['completeness']:.1f} %)")
    else:
        j = int(np.argmax(Kd))
        keep = np.arange(Kd.size) != j
        if Kd.size > 1 and np.any(b[keep] != 0):
            g1 = float(np.sum(b[keep] ** 2 / Kd[keep]))
            gf, gf1 = free(g), free(g1)
            out["g_free_without_last"] = gf1
            out["convergence"] = (gf / gf1 - 1.0) if np.isfinite(gf1) and gf1 > 0 else np.nan
            if not np.isfinite(out["convergence"]) or abs(out["convergence"]) > tol:
                msgs.append(f"free-element flexibility changes {100 * out['convergence']:+.1f} % when the "
                            f"highest mode is dropped: the modes may not represent the element (more modes, or "
                            "residual vectors with the FE matrices)")
    if K_nom * g > 0.98:
        msgs.append(f"K_nom g_modal = {K_nom * g:.3f}: the nominal spring nearly saturates the modal "
                    "flexibility, the free-element flexibility is very sensitive to truncation")
    out["status"] = "ok" if not msgs else "; ".join(msgs)
    out["messages"] = msgs
    return out


# ======================================================================
# FE access: element vectors, static (residual) vectors, Ritz modal model
# ======================================================================
class ResidualUnavailable(Exception):
    """The case cannot provide the FE quantities; the message says why."""


def fe_of(case):
    fe = case.extra.get("nastran_fe")
    if fe is None:
        raise ResidualUnavailable(
            f"structure {case.values.get('structure', '?')} gives modes only (no stiffness / mass matrices of a "
            "Nastran bulk deck)")
    if not fe.info.get("modes_full"):
        raise ResidualUnavailable("the FE model keeps no full mode shapes")
    return fe


def check_scales(case):
    v = case.values
    if float(v.get("length_scale", 1.0)) != 1.0 or float(v.get("mass_scale", 1.0)) != 1.0:
        raise ResidualUnavailable("node elements on a Nastran deck need length_scale = mass_scale = 1 "
                                  "(the deck in SI units)")


def deck_modes_full(case, nstruct: int) -> np.ndarray:
    """(6 Ngrid, nm) elastic shapes of the case's structural coordinates on all grids of the deck."""
    fe = fe_of(case)
    mf = fe.info["modes_full"]
    from .io.nastran_fe import full_mode_key
    names = list(case.names[:nstruct])
    miss = [n for n in names if full_mode_key(mf, n) is None]
    if miss:
        raise ResidualUnavailable(f"coordinates {miss[:3]} are not FE modes of the deck")
    return np.column_stack([mf[full_mode_key(mf, n)].reshape(-1) for n in names])


def fe_vector(fe, g1: int, g2: int | None, comp: int) -> np.ndarray:
    """Force pattern ``a`` (6 per grid, basic axes) of the element: ``delta = a . u`` is the relative
    displacement (+1 at ``g1`` component ``comp``, -1 at ``g2``; grounded without ``g2``)."""
    lut = {int(g): i for i, g in enumerate(fe.node_ids)}
    a = np.zeros(fe.ndof)
    for g, s in ((g1, 1.0), (g2, -1.0)):
        if g is None:
            continue
        if int(g) not in lut:
            from .errors import InputError, missing_node_sentence, node_hint
            raise InputError(missing_node_sentence(g, fe.node_ids), hint=node_hint(fe.node_ids),
                             caused_by="CFG-NODE-001")
        if fe.deck.cd.get(int(g), 0) not in (0, None):
            raise ResidualUnavailable(f"grid {g} has a displacement frame (CD); node elements need basic axes")
        a[6 * lut[int(g)] + comp - 1] += s
    return a


def fe_spring(fe, eid: int) -> dict:
    """CELAS1/CELAS2 ``eid`` of the deck: grids, component, stiffness."""
    d = fe.deck
    for s in d.springs:
        if int(s["eid"]) == int(eid):
            val = d.pelas[s["pid"]] if "pid" in s else s["value"]
            if s["g1"] and s["g2"] and s["c1"] != s["c2"]:
                raise ValueError(f"CELAS {eid}: different components at its two grids")
            return dict(g1=int(s["g1"]), g2=int(s["g2"]) if s["g2"] else None, comp=int(s["c1"]), K=float(val))
    raise ValueError(f"CELAS {eid} not found in the deck")


def modal_rows(case, node, comp: int, ns: int) -> np.ndarray:
    """``u_comp`` of grid ``node`` over the first ``ns`` structural coordinates (modal model, aero axes)."""
    from .nodal_loads import node_ids
    from .transient import find_node
    i = find_node(case.modal.nodes, node_ids(case), node=node)
    return np.asarray(case.modal.shapes[i, comp - 1, :ns], float)


def residual_vectors(case, avecs: list[np.ndarray], tol: float = 1e-6):
    """Static vectors ``psi_j = K^-1 a_j`` of the element patterns ``a_j`` (full DOFs of the deck),
    M-orthogonalised against the case's modes and each other.  Returns ``(Psi (6N, np), share (ne,), kept, g_exact (ne,))``:
    ``share`` = fraction of ``psi^T K psi`` left after the orthogonalisation (dropped below ``tol``); the 4th
    value is the exact flexibility ``g = a^T K^-1 a`` of every pattern."""
    fe = fe_of(case)
    M, K = fe.M, fe.K
    Phi = deck_modes_full(case, case.modal.nmodes)
    G = Phi.T @ (M @ Phi)
    if np.abs(G - np.eye(G.shape[0])).max() > 1e-6:
        raise ResidualUnavailable("the case's modes are not unit-mass-normalised FE modes of the deck "
                                  f"(max |Phi^T M Phi - I| = {np.abs(G - np.eye(G.shape[0])).max():.1e})")
    cols, shares, kept, gex = [], [], [], []
    basis = [Phi]
    for j, a in enumerate(avecs):
        psi = np.asarray(fe.static(F=a)).reshape(-1)
        gex.append(float(a @ psi))
        k0 = float(psi @ (K @ psi))
        for Q in basis:                                   # M-orthogonalise (twice, for round-off)
            for _ in range(2):
                psi = psi - Q @ (Q.T @ (M @ psi))
        k1 = float(psi @ (K @ psi))
        m1 = float(psi @ (M @ psi))
        share = k1 / k0 if k0 > 0 else 0.0
        shares.append(share)
        if share > tol and m1 > 0:
            psi = psi / np.sqrt(m1)
            cols.append(psi)
            basis.append(psi[:, None])
            kept.append(j)
    Psi = np.column_stack(cols) if cols else np.zeros((Phi.shape[0], 0))
    return Psi, np.asarray(shares), kept, np.asarray(gex)


def ritz_modal_model(case, Psi: np.ndarray, log=print):
    """Rayleigh-Ritz modal model on ``[Phi, Psi]`` (deck FE matrices), in the case's frame and units.
    Returns the new :class:`flaap.structures.modal.ModalModel` and the full deck shapes ``(6N, nm + np)``."""
    from .structures.modal import ModalModel
    fe = fe_of(case)
    nm = case.modal.nmodes
    Phi = deck_modes_full(case, nm)
    Q = np.column_stack([Phi, Psi])
    Mh = Q.T @ (fe.M @ Q)
    Kh = Q.T @ (fe.K @ Q)
    Mh, Kh = 0.5 * (Mh + Mh.T), 0.5 * (Kh + Kh.T)
    w2, Z = sla.eigh(Kh, Mh)
    full = Q @ Z
    om = np.sqrt(np.maximum(w2, 0.0))
    # frame of the case: Q (rotation / mirror), det, translation of the structure moves; scale 1 enforced
    T = case.extra.get("transform")
    Qm = np.eye(3) if T is None else np.asarray(T.matrix, float)
    det = 1.0 if T is None else float(T.det)
    ids = np.asarray(getattr(case.modal, "node_ids", None), int)
    lut = {int(g): i for i, g in enumerate(fe.node_ids)}
    rows = np.array([lut[int(g)] for g in ids])

    def to_case(F):
        P = F.reshape(-1, 6, F.shape[1])[rows]
        S = np.empty_like(P)
        S[:, :3] = np.einsum("ij,njk->nik", Qm, P[:, :3])
        S[:, 3:] = det * np.einsum("ij,njk->nik", Qm, P[:, 3:])
        return S
    chk = to_case(Phi)
    if chk.shape != case.modal.shapes.shape:
        raise ResidualUnavailable("the modal model has a different mode set than the FE modes of the deck")
    err = float(np.abs(chk - case.modal.shapes).max() / max(np.abs(case.modal.shapes).max(), 1e-300))
    if err > 1e-6:
        raise ResidualUnavailable("frame check failed: the deck shapes at the modal nodes do not equal the "
                                  f"case's mode shapes (relative difference {err:.1e}; structure moves / "
                                  "scales are not handled)")
    zeta = float(np.mean(case.modal.damping)) if np.size(case.modal.damping) else 0.0
    labels = [f"mode{i + 1}" for i in range(om.size)]
    mm = ModalModel(case.modal.nodes, to_case(full), om, np.ones(om.size), np.full(om.size, zeta),
                    fe=case.modal.fe, name=case.modal.name, labels=labels, node_ids=case.modal.node_ids)
    log(f"  residual vectors: modal basis {nm} -> {om.size} modes (Rayleigh-Ritz); highest "
        f"{om[-1] / (2 * np.pi):.4g} Hz")
    return mm, full


def respline(case, modal, log=print):
    """Replace the modal model of ``case`` (names, aero mode columns) by ``modal`` on the same mesh / spline."""
    from .launcher.builder import elastic_aero_modes
    names = list(modal.labels)
    modes = None if case.mesh is None else elastic_aero_modes(case.extra["spline_plan"], case.mesh, modal, case.values, names, case.extra,
                               log=lambda *_: None)
    case.modal = modal
    case.modes = modes
    case.names = names
    return case
