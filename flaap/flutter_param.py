"""Flutter on flight paths, structural-damping options, mode selection, participation, parametric
variations and analytic sensitivities.

FLAAP counterpart of the ZAERO flutter options FIXMATM (fixed Mach, matched altitude sweep), FIXMACH /
FIXMDEN (fixed Mach, density or speed-density pairs), FIXHATM (fixed altitude, Mach sweep), TABDMP1 (damping
table), MLIST (mode selection), the assumed damping g_s read-off, FLTPRAM (parametric study) and the flutter
sensitivities.  The flutter methods themselves are those of :mod:`flaap.flutter` (pk, k, p, g); this module
only feeds them other matrices / densities and post-processes their results.  The route side (keys, files) is
:mod:`flaap.launcher.flutter_ext`.

Conventions: SI, ``e^{i omega t}``, ``k = omega b / V``, PK damping ``g = 2 Re(p) / |Im(p)|``.

Flutter determinant used for refinement, participation and sensitivities (all methods)::

    F(omega, V; rho) eta = [-omega^2 M + i omega C + i Kh + K - q Q(k)] eta = 0,  q = rho V^2 / 2, k = omega b / V

``Q`` is the cubic interpolant of the GAF table (pk, g, k) or the Roger RFA ``Q(ik)`` the p method uses.
On the ``g = 0`` boundary PK, g method and K method all satisfy this equation exactly (the K method with
``C = 0``: it has no viscous damping), so the boundary found by Newton iteration on ``F`` is the boundary of
each method, not an approximation of it.  Hysteretic (structural) damping ``K (1 + i g)`` enters as ``i Kh``.
"""
from __future__ import annotations

import copy as _copy
from dataclasses import dataclass, field

import numpy as np
import scipy.linalg as sla

from .atmosphere import isa, standard
from .flutter import FlutterResult, _assign, _finite_max, g_method, identify, k_method, p_method, pk_method, static_divergence

METHODS = ("pk", "k", "p", "g")
RHO0 = standard(0.0).density                 # sea-level ISA density (EAS reference)


# ----------------------------------------------------------------------------------------------------------
# structural matrices and damping
# ----------------------------------------------------------------------------------------------------------
def table_damping(freq_hz, table) -> np.ndarray:
    """Damping value at each frequency [Hz] from a table of (f [Hz], value) rows: linear interpolation,
    flat extrapolation beyond the first / last row (as ZAERO TABDMP1 / Nastran TABDMP1 do)."""
    t = np.asarray(table, float).reshape(-1, 2)
    t = t[np.argsort(t[:, 0])]
    return np.interp(np.asarray(freq_hz, float), t[:, 0], t[:, 1])


@dataclass
class Structure:
    """Generalized structural matrices with the damping kept as per-mode ratios, so that a change of a mass
    or a frequency carries its damping along (``C_ii = 2 zeta_i omega_i M_ii``, ``Kh_ii = g_i K_ii``).

    ``M``, ``K`` (n, n): structural modes first (``ns``), then hinge DOFs.  ``C0``: the damping that is not given
    as ratios (hinge damping; the scalar ``damping`` key when no ``mode_damping`` / ``damping_table`` is given,
    with ``scalar`` True).  ``kind``: type of ``values`` - ``structural`` (``g``, stiffness ``K (1 + i g)``) or
    ``viscous`` (fraction of critical ``zeta``)."""
    M: np.ndarray
    K: np.ndarray
    C0: np.ndarray
    ns: int
    kind: str = "structural"
    values: np.ndarray = None
    scalar: bool = False

    def __post_init__(self):
        self.M = np.array(self.M, float)
        self.K = np.array(self.K, float)
        self.C0 = np.array(self.C0, float)
        self.values = np.zeros(self.ns) if self.values is None else np.array(self.values, float)

    def copy(self) -> "Structure":
        return Structure(self.M.copy(), self.K.copy(), self.C0.copy(), self.ns, self.kind, self.values.copy(),
                         self.scalar)

    def omega(self) -> np.ndarray:
        """Uncoupled circular frequencies ``sqrt(K_ii / M_ii)`` of the structural modes [rad/s]."""
        d = np.diag(self.K)[:self.ns] / np.diag(self.M)[:self.ns]
        return np.sqrt(np.maximum(d, 0.0))

    def matrices(self, method: str):
        """``(M, K, C, Kh)`` of one flutter method (``Kh`` None: no hysteretic term).

        * pk, g: viscous ``C``, hysteretic ``Kh`` (pk: ``Kh / omega`` at the root's own frequency, exact at
          ``g = 0``; g method: complex stiffness ``K + i Kh``).
        * k: no viscous damping (the K method has none; ``C0`` and the scalar ``damping`` are dropped as
          before); a viscous ratio of ``mode_damping`` / ``damping_table`` enters as the equivalent structural
          ``g = 2 zeta`` (equal energy dissipation per cycle at the natural frequency).
        * p: state space, so no hysteretic term: ``g`` becomes the equivalent viscous ``C_ii = g_i K_ii /
          omega_i`` (equal at ``omega = omega_i``)."""
        n = self.M.shape[0]
        ns = self.ns
        w = self.omega()
        C = np.zeros((n, n)) if method == "k" else self.C0.copy()
        Kh = None
        # the scalar ``damping`` key keeps its old meaning: viscous zeta, which the K method leaves out
        d = np.zeros(ns) if (method == "k" and self.scalar) else self.values
        if np.any(d != 0):
            kii = np.diag(self.K)[:ns]
            mii = np.diag(self.M)[:ns]
            if self.kind == "viscous":
                if method == "k":
                    Kh = np.zeros((n, n))
                    Kh[range(ns), range(ns)] = 2.0 * d * kii
                else:
                    C[range(ns), range(ns)] += 2.0 * d * w * mii
            else:
                if method == "p":
                    ok = w > 0
                    idx = np.nonzero(ok)[0]
                    C[idx, idx] += d[ok] * kii[ok] / w[ok]
                else:
                    Kh = np.zeros((n, n))
                    Kh[range(ns), range(ns)] = d * kii
        return self.M, self.K, C, Kh


def damping_spec(freq_hz, *, mode_damping=None, table=None, kind="structural"):
    """Per-mode damping values (ns,) from ``mode_damping`` (list, one per mode, or one value for all) or a
    frequency table; None when neither is given."""
    f = np.asarray(freq_hz, float)
    if mode_damping is not None:
        d = np.atleast_1d(np.asarray(mode_damping, float))
        if d.size == 1:
            d = np.full(f.size, float(d[0]))
        if d.size != f.size:
            raise ValueError(f"mode_damping has {d.size} values for {f.size} modes")
        return d
    if table is not None:
        return table_damping(f, table)
    return None


# ----------------------------------------------------------------------------------------------------------
# mode selection
# ----------------------------------------------------------------------------------------------------------
def mode_indices(n: int, select=None, omit=None) -> list[int]:
    """0-based indices of the structural modes in use from 1-based ``select`` / ``omit`` lists."""
    if select is not None and omit is not None:
        raise ValueError("give modes_select or modes_omit, not both")
    lst = select if select is not None else omit
    nums = [int(x) for x in np.atleast_1d(lst)]
    bad = [x for x in nums if not 1 <= x <= n]
    if bad:
        raise ValueError(f"mode number(s) {bad} outside 1..{n} (the model has {n} structural modes)")
    if len(set(nums)) != len(nums):
        raise ValueError("a mode number is repeated in the mode selection")
    idx = sorted(x - 1 for x in nums) if select is not None else [i for i in range(n) if i + 1 not in nums]
    if not idx:
        raise ValueError("the mode selection leaves no structural mode")
    return idx


# ----------------------------------------------------------------------------------------------------------
# flutter determinant
# ----------------------------------------------------------------------------------------------------------
class Aero:
    """``Q(k)`` and ``dQ/dk`` of a GAF table (cubic interpolant, as the methods use it) or of a Roger RFA
    (``Q(p) = A0 + A1 p + A2 p^2 + sum A_{l+3} p / (p + beta_l)``, ``p = i k``)."""

    def __init__(self, table=None, rfa=None):
        if (table is None) == (rfa is None):
            raise ValueError("Aero needs a GAF table or an RFA")
        self.table, self.rfa = table, rfa
        self.bref = float(table.bref if table is not None else rfa.bref)
        self.kmax = float(table.k.max()) if table is not None else float(getattr(rfa, "kmax", np.inf))

    def Q(self, k: float):
        if self.table is not None:
            return self.table.interp(k)[0], self.table.derivative(k)
        A, beta = self.rfa.A, np.asarray(self.rfa.beta, float)
        p = 1j * k
        Q = A[0] + A[1] * p + A[2] * p * p
        dQ = A[1] + 2 * p * A[2]
        for l, bl in enumerate(beta):
            Q = Q + A[3 + l] * (p / (p + bl))
            dQ = dQ + A[3 + l] * (bl / (p + bl) ** 2)
        return Q, 1j * dQ

    def Q0(self) -> np.ndarray:
        """Quasi-steady real ``Q(0)`` (divergence)."""
        if self.table is not None:
            kk = np.asarray(self.table.k, float)
            return np.real(self.table.Q[int(np.argmin(np.abs(kk)))])
        return np.real(self.rfa.A[0])

    def F(self, mats, w, V, rho):
        """``F`` and its partial derivatives in ``V``, ``omega``, ``rho``."""
        M, K, C, Kh = mats
        b = self.bref
        n = M.shape[0]
        k = w * b / V
        Q, dQ = self.Q(k)
        Q, dQ = Q[:n, :n], dQ[:n, :n]
        q = 0.5 * rho * V * V
        F = -w * w * M + 1j * w * C + K - q * Q
        if Kh is not None:
            F = F + 1j * Kh
        FV = -rho * V * Q + q * (w * b / (V * V)) * dQ
        Fw = -2 * w * M + 1j * C - q * (b / V) * dQ
        Fr = -0.5 * V * V * Q
        return F, FV, Fw, Fr, Q


def _eig_zero(M, F, vprev=None):
    """Eigenvalue ``mu`` of ``M^-1 F`` nearest zero with left / right vectors: ``d(X) = dmu`` for a
    perturbation ``X`` of ``F`` (``wl^H M^-1 X v / wl^H v``; exact at ``mu = 0`` also for a perturbed ``M``)."""
    Minv = np.linalg.inv(M)
    lam, vl, vr = sla.eig(Minv @ F, left=True, right=True)
    scale = np.abs(lam)
    if vprev is not None:
        c = np.abs(vr.conj().T @ vprev) / (np.linalg.norm(vr, axis=0) * np.linalg.norm(vprev) + 1e-300)
        scale = scale / max(float(np.abs(lam).max()), 1e-300) - 0.5 * c ** 2
    i = int(np.argmin(scale))
    wl, v = vl[:, i], vr[:, i]
    den = wl.conj() @ v

    def d(X):
        return complex(wl.conj() @ (Minv @ X) @ v / den)
    return complex(lam[i]), d, v


# ----------------------------------------------------------------------------------------------------------
# flight paths
# ----------------------------------------------------------------------------------------------------------
class SpeedPath:
    """Fixed density, the parameter is the speed."""
    kind = "speed"

    def __init__(self, rho):
        self.rho = float(rho)

    def __call__(self, t):
        return float(t), self.rho, 1.0, 0.0


class AltitudePath:
    """Fixed Mach, matched altitude: ``V = M a(h)``, ``rho = rho(h)`` (ISA + ``delta_temp``); parameter h [m]."""
    kind = "altitude"

    def __init__(self, mach, delta_temp=0.0):
        self.mach, self.dT = float(mach), float(delta_temp)

    def state(self, h):
        a = isa(float(h), self.dT)
        return self.mach * a.speed_of_sound, a.density

    def __call__(self, t):
        dh = 0.5
        V, r = self.state(t)
        Vp, rp = self.state(t + dh)
        Vm, rm = self.state(t - dh)
        return V, r, (Vp - Vm) / (2 * dh), (rp - rm) / (2 * dh)


class PairPath:
    """Speed-density pairs, linear between neighbours; parameter t = 1-based pair index (fractional)."""
    kind = "pairs"

    def __init__(self, V, rho):
        self.V, self.rho = np.asarray(V, float), np.asarray(rho, float)
        self.t = np.arange(1, self.V.size + 1, dtype=float)

    def __call__(self, t):
        j = int(np.clip(np.searchsorted(self.t, t) - 1, 0, self.t.size - 2))
        dV = self.V[j + 1] - self.V[j]
        dr = self.rho[j + 1] - self.rho[j]
        s = t - self.t[j]
        return self.V[j] + s * dV, self.rho[j] + s * dr, dV, dr


def flight_columns(V, rho, mach=None, altitude=None, delta_temp=0.0, speed_of_sound=None) -> dict:
    """TAS, EAS, q, Mach, altitude, density per point.  Mach from the ISA speed of sound at the altitude
    (``altitude`` given, else the ISA altitude of the density; ``delta_temp`` offsets the temperature of either, as
    :func:`flaap.launcher.runner.flight_mach_check` does) - the flight Mach of that speed, which differs from the
    Mach of the aerodynamics on a non-matched (fixed-density) sweep.
    With a measured speed of sound, V/a uses that value. The altitude
    derived from density is then an ISA equivalent, not a tunnel height."""
    from .atmosphere import altitude_from_density

    def _alt(r):
        # the altitude is a report column only: a density outside the ISA table (e.g. the 3.85 kg/m^3 of a
        # ZAERO FIXMACH density list, i.e. below -5 km) gives NaN there instead of stopping the sweep
        if not r > 0:
            return np.nan
        try:
            return altitude_from_density(r)
        except ValueError:
            return np.nan

    V = np.asarray(V, float)
    rho = np.broadcast_to(np.asarray(rho, float), V.shape).astype(float)
    if altitude is None:
        alt = np.array([_alt(r) for r in np.atleast_1d(rho)]).reshape(V.shape)
    else:
        alt = np.broadcast_to(np.asarray(altitude, float), V.shape).astype(float)
    dT = float(delta_temp or 0.0)
    a = np.array([isa(h, dT).speed_of_sound if np.isfinite(h) else np.nan for h in np.atleast_1d(alt)]).reshape(V.shape)
    if speed_of_sound is not None:
        a = float(speed_of_sound)
        if not np.isfinite(a) or a <= 0:
            raise ValueError("speed_of_sound must be positive and finite")
    cols = {"tas": V, "eas": V * np.sqrt(rho / RHO0), "q": 0.5 * rho * V * V, "density": rho, "altitude": alt,
            "mach_flight": V / a}
    if mach is not None:
        cols["mach"] = np.broadcast_to(np.asarray(mach, float), V.shape).astype(float)
    return cols


# ----------------------------------------------------------------------------------------------------------
# solution of one method
# ----------------------------------------------------------------------------------------------------------
def _p_initial(M, K, names):
    lam, vec = np.linalg.eig(np.linalg.solve(M, K))
    order = np.argsort(lam.real)
    fr = np.sqrt(np.maximum(lam.real[order], 0))
    wts = np.abs(vec[:, order].T) ** 2 * np.diag(M)[None, :]
    lab = _assign(wts / np.maximum(wts.sum(axis=1, keepdims=True), 1e-300))
    keep = np.flatnonzero(fr > 1e-6)
    return fr[keep], [names[lab[i]] for i in keep]


def solve(method, st: Structure, table, rho, velocities, *, rfa=None, names=None, densities=None,
          sweep=None) -> FlutterResult:
    """Run ``method`` (pk, k, p, g) on ``st``.  Speed sweep at constant ``rho`` (defaults), or a flight path:
    ``densities`` per point and the strictly increasing path parameter ``sweep`` (``velocities`` are the TAS
    at the path points).  The K method has no speed grid: on a path it is solved at each point's density and its
    branches are interpolated at the point's speed (:func:`_k_path`).  The p method needs ``rfa``."""
    M, K, C, Kh = st.matrices(method)
    names = list(names if names is not None else table.names)
    if method == "pk":
        return pk_method(M, K, table, rho, velocities, C=C, densities=densities, sweep=sweep, Kh=Kh)
    if method == "g":
        return g_method(M, K, table, rho, velocities, C=C, densities=densities, sweep=sweep, Kh=Kh)
    if method == "k":
        # a singular K (free-free) is solved by k_method in the inverse form K x = mu A x (rigid branches NaN)
        if densities is None:
            return k_method(M, K, table, rho, Kh=Kh)
        return _k_path(M, K, Kh, table, velocities, densities, sweep)
    if method == "p":
        from .timedomain import AeroelasticSystem
        if rfa is None:
            raise ValueError("the p method needs the RFA of the GAF table")
        sysm = AeroelasticSystem(M, K, rfa, C=C, names=names[:M.shape[0]])
        if densities is None:
            res = sysm.flutter(velocities, rho)
            res.static_div = static_divergence(K, table, rho)
            identify(res)
            return res
        V = np.asarray(velocities, float)
        r_ = np.broadcast_to(np.asarray(densities, float), V.shape)
        tp = np.asarray(sweep, float)
        w0, nm0 = _p_initial(M, K, names)

        def build(t):
            j = int(np.argmin(np.abs(tp - t)))
            return sysm.state_space(V[j], r_[j], gust=False, outputs=False).A
        res = p_method(build, tp, rho, len(w0), rfa.bref, names=nm0, w_initial=w0,
                       k_valid=getattr(rfa, "kmax", np.inf))
        res.V = np.repeat(V[:, None], res.V.shape[1], axis=1)
        res.k = 2 * np.pi * res.freq * rfa.bref / res.V
        return res
    raise ValueError(f"unknown flutter method {method!r}")


def _k_path(M, K, Kh, table, V, densities, tp):
    """K method on a flight path: per point, the V-g branches at that density interpolated at the point's
    speed (branch-wise, over the part of the branch with finite values).  Where a branch turns back (two solutions
    at one speed) the part before the turn is taken; a crossing after the turn is reported as a diagnostic."""
    V = np.asarray(V, float)
    rhos = np.broadcast_to(np.asarray(densities, float), V.shape)
    out, late = None, {}
    for j, (Vj, rj) in enumerate(zip(V, rhos)):
        r = k_method(M, K, table, float(rj), Kh=Kh)
        if out is None:
            nb = r.nbranch
            out = {x: np.full((V.size, nb), np.nan) for x in ("g", "f", "k")}
        for b in range(r.nbranch):
            vb, ok = r.V[:, b], np.isfinite(r.V[:, b]) & np.isfinite(r.g[:, b])
            if np.count_nonzero(ok) < 2:
                continue
            xs, gb = vb[ok], r.g[ok, b]                            # along falling k
            fall = np.flatnonzero(np.diff(xs) <= 0)
            n = fall[0] + 1 if fall.size else len(xs)              # points before the first turn
            up = np.flatnonzero((gb[n - 1:-1] < 0) & (gb[n:] >= 0)) if n < len(xs) else ()
            if len(up):
                late.setdefault(b, float(xs[n - 1 + up[0]]))
            if n < 2 or not xs[0] <= Vj <= xs[n - 1]:
                continue
            o, xs = slice(0, n), xs[:n]
            out["g"][j, b] = np.interp(Vj, xs, r.g[ok, b][o])
            out["f"][j, b] = np.interp(Vj, xs, r.freq[ok, b][o])
            out["k"][j, b] = np.interp(Vj, xs, r.k[ok, b][o])
    res = FlutterResult("k-method (flight path)", np.repeat(V[:, None], out["g"].shape[1], axis=1), out["f"],
                        out["g"], out["k"], float(rhos[0]), table.bref, list(table.names[:out["g"].shape[1]]),
                        g_struct=0.0, k_valid=float(table.k.max()))
    res.diagnostics.append("k method on a flight path: at each point the V-g branches of that density are "
                           "interpolated at the point's speed (branch order of the K method's own tracking)")
    if late:
        res.diagnostics.append("k method on a flight path: " + ", ".join(
            f"branch {b + 1} becomes unstable at about {x:.4g} m/s" for b, x in late.items()) +
            " after its speed has turned back (two solutions at one speed); such a crossing is not in the results "
            "below - use the pk or g method")
    return res


def path_identify(res: FlutterResult, tp, columns: dict, g_struct=None):
    """Identify the crossings of a flight-path result in its path parameter ``tp`` (strictly increasing) and
    map them to the path: returns (points, extras) with ``points[i].velocity`` = TAS and ``.density`` of the
    crossing, ``extras[i]`` the interpolated path columns (and ``t`` = path parameter)."""
    tmp = _copy.copy(res)
    tmp.V = np.repeat(np.asarray(tp, float)[:, None], res.V.shape[1], axis=1)
    tmp.points = []
    tmp.static_div = None              # the path's speeds are replaced by its parameter: no constant-rho V_D
    pts = identify(tmp, g_struct=g_struct)
    _relabel_divergence(tmp)
    # branches already unstable where they enter the GAF table (flutter.unstable_entries), at the path's TAS
    tas = columns.get("tas")
    res.unstable_entry = [{**e, **({} if tas is None else {
        "entry_velocity": float(np.interp(e["entry_velocity"], tp, np.asarray(tas, float))),
        "onset_velocity_extrapolated": float(np.interp(e["onset_velocity_extrapolated"], tp, np.asarray(tas, float)))})}
        for e in (tmp.unstable_entry or [])]
    extras = []
    for p in pts:
        e = {"t": float(p.velocity)}
        for c, arr in columns.items():
            e[c] = float(np.interp(p.velocity, tp, np.asarray(arr, float)))
        p.velocity = e.get("tas", p.velocity)
        p.density = e.get("density", p.density)
        if "tas" in e and np.isfinite(p.freq_hz):
            p.k = 2 * np.pi * p.freq_hz * res.bref / max(e["tas"], 1e-12)
        extras.append(e)
    return pts, extras


def _relabel_divergence(res):
    if res.method.startswith(("pk", "g-", "k-method (flight")) or res.method.startswith("p-"):
        fm = max(_finite_max(res.freq), 1e-9)
        for p in res.points:
            if p.kind == "flutter" and p.freq_hz < 1e-3 * fm:
                p.kind = "divergence"


def readoff(res: FlutterResult, levels, tp=None, columns=None) -> list[dict]:
    """Assumed-damping read-off: the lowest crossing of ``g = g_s`` on the ``g``-curves of the solution
    *without* the damping ``g_s`` (as ZAERO / Nastran with an assumed structural damping).  This is a read-off
    of the existing V-g curves, not a re-solution with damping."""
    rows = []
    for gs in levels:
        tmp = _copy.copy(res)
        tmp.points = []
        if tp is None:
            identify(tmp, g_struct=float(gs))
            _relabel_divergence(tmp)
            ex = [{} for _ in tmp.points]
        else:
            tmp.points, ex = path_identify(tmp, tp, columns, g_struct=float(gs))
        if tp is None:
            c = FlutterResult.critical(tmp)
        else:                                   # first instability along the path parameter
            fl = [(e["t"], p) for p, e in zip(tmp.points, ex) if p.kind in ("flutter", "divergence",
                  "unstable-at-start")]           # weak crossings only without a hard one (FlutterResult.critical)
            fl = fl or [(e["t"], p) for p, e in zip(tmp.points, ex) if p.kind == "weak-crossing" and p.g_slope >= 0]
            c = min(fl, key=lambda x: x[0])[1] if fl else None
        row = {"g_s": float(gs), "kind": None if c is None else c.kind,
               "velocity": np.nan if c is None else float(c.velocity),
               "freq_hz": np.nan if c is None else float(c.freq_hz),
               "mode": 0 if c is None else int(c.branch) + 1,
               "density": np.nan if c is None else float(c.density)}
        if c is not None and ex:
            e = ex[tmp.points.index(c)]
            for key in ("altitude", "mach", "eas", "q"):
                if key in e:
                    row[key] = e[key]
        rows.append(row)
    return rows


# ----------------------------------------------------------------------------------------------------------
# refinement (Newton on the flutter determinant)
# ----------------------------------------------------------------------------------------------------------
@dataclass
class Boundary:
    kind: str                 # flutter | divergence
    t: float                  # path parameter (speed for a speed path)
    V: float
    rho: float
    omega: float
    k: float
    vector: np.ndarray
    converged: bool
    iterations: int
    residual: float
    mats: tuple = field(repr=False, default=None)
    path: object = field(repr=False, default=None)

    @property
    def freq_hz(self):
        return self.omega / (2 * np.pi)

    @property
    def q(self):
        return 0.5 * self.rho * self.V ** 2


def refine_flutter(aero: Aero, mats, path, t0, w0, vec0=None, maxit=60, tol=1e-10) -> Boundary:
    """Newton iteration on ``mu(t, omega) = 0`` (``mu``: eigenvalue of ``M^-1 F`` nearest zero) along ``path``
    from the seed (``t0``, ``omega0``): the exact ``g = 0`` crossing of the method's own equation."""
    t, w = float(t0), float(w0)
    v = vec0
    conv, it, mu = False, 0, np.nan
    M = mats[0]
    for it in range(1, maxit + 1):
        V, rho, dV, dr = path(t)
        F, FV, Fw, Fr, _ = aero.F(mats, w, V, rho)
        mu, d, v = _eig_zero(M, F, v)
        mt, mw = d(FV * dV + Fr * dr), d(Fw)
        J = np.array([[mt.real, mw.real], [mt.imag, mw.imag]])
        try:
            dx = np.linalg.solve(J, [-mu.real, -mu.imag])
        except np.linalg.LinAlgError:
            break
        s = 1.0
        lim_t = 0.25 * max(abs(t), 1.0)
        if abs(dx[0]) > lim_t:
            s = min(s, lim_t / abs(dx[0]))
        if abs(dx[1]) > 0.25 * max(w, 1e-6):
            s = min(s, 0.25 * max(w, 1e-6) / abs(dx[1]))
        t += s * dx[0]
        w += s * dx[1]
        if s == 1.0 and abs(dx[0]) <= tol * max(abs(t), 1.0) and abs(dx[1]) <= tol * max(w, 1.0):
            conv = True
            break
        if not np.isfinite(t) or not np.isfinite(w) or w <= 0:
            break
    V, rho, _, _ = path(t)
    F, *_ = aero.F(mats, w, V, rho)
    mu, _, v = _eig_zero(M, F, v)
    v = np.asarray(v, complex)
    v = v / v[int(np.argmax(np.abs(v)))]
    return Boundary("flutter", t, V, rho, w, w * aero.bref / V, v, conv, it, float(abs(mu) / max(w * w, 1e-30)),
                    mats, path)


def refine_divergence(aero: Aero, mats, rho, V0) -> Boundary | None:
    """Static divergence ``det(K - q Re Q(0)) = 0`` nearest ``q0 = rho V0^2 / 2`` (hysteretic damping is not
    defined at ``omega = 0`` and is left out)."""
    M, K = mats[0], mats[1]
    n = M.shape[0]
    Q0 = aero.Q0()[:n, :n]
    lam, vl, vr = sla.eig(K, Q0, left=True, right=True)
    ok = np.isfinite(lam) & (np.abs(lam.imag) <= 1e-8 * np.maximum(np.abs(lam), 1e-30)) & (lam.real > 0)
    if not ok.any():
        return None
    q0 = 0.5 * rho * V0 * V0
    i = np.nonzero(ok)[0][np.argmin(np.abs(lam.real[ok] - q0))]
    q = float(lam[i].real)
    v = vr[:, i] / vr[int(np.argmax(np.abs(vr[:, i]))), i]
    V = float(np.sqrt(2 * q / rho))
    b = Boundary("divergence", V, V, rho, 0.0, 0.0, v.astype(complex), True, 1, 0.0, mats, SpeedPath(rho))
    b._div = (vl[:, i], vr[:, i], Q0)
    return b


def participation(M, q) -> dict:
    """Modal participation of a complex flutter vector ``q`` (any normalisation):
    ``e_i = Re(conj(q_i) (M q)_i) / (q^H M q)`` - mode i's share of the kinetic-energy norm ``q^H M q`` of the
    flutter motion.  The factors sum to one (exactly) and do not depend on the scaling or phase of ``q``; with a
    diagonal generalized mass they are ``m_i |q_i|^2 / sum m_j |q_j|^2`` (>= 0).  An off-diagonal mass (hinge
    coupling) can make a factor slightly negative.  Amplitudes are ``|q_i|`` with the largest = 1 and phases
    relative to that component."""
    q = np.asarray(q, complex)
    M = np.asarray(M, float)
    j = int(np.argmax(np.abs(q)))
    qn = q / q[j]
    e = np.real(qn.conj() * (M @ qn)) / np.real(qn.conj() @ M @ qn)
    return {"amplitude": np.abs(qn), "phase_deg": np.degrees(np.angle(qn)), "factor": e,
            "pair": [int(i) for i in np.argsort(-e)[:2]]}


# ----------------------------------------------------------------------------------------------------------
# parameters (sensitivities, variations)
# ----------------------------------------------------------------------------------------------------------
@dataclass
class Param:
    """A scalar design parameter acting on (Structure, rho): ``apply(st, rho, value) -> (st', rho')``."""
    name: str
    label: str
    value: float              # baseline value
    unit: str
    apply: object = field(repr=False)
    relative: bool = True     # elasticity (1 % change) meaningful; else per ``step_abs`` units
    step_abs: float = 0.01


def point_mass_matrix(modal, xyz, ns_idx=None):
    """``Phi_p^T Phi_p`` (nm, nm) of a unit point mass at ``xyz``: the translation ``u = u_n + theta_n x r`` of
    the nearest structural node ``n`` (rigid offset ``r = xyz - x_n``), the mass matrix of a point mass on the
    retained modes (no rotary inertia; the modes are not re-computed, so the result is a Rayleigh-Ritz
    approximation that degrades as the mass grows).  Returns ``(D, node index, |r|)``."""
    nodes = np.asarray(modal.nodes, float)
    xyz = np.asarray(xyz, float)
    i = int(np.argmin(np.linalg.norm(nodes - xyz, axis=1)))
    r = xyz - nodes[i]
    sh = np.asarray(modal.shapes, float)[i]            # (6, nm)
    if ns_idx is not None:
        sh = sh[:, ns_idx]
    u = sh[:3] + np.cross(sh[3:].T, r).T
    return u.T @ u, i, float(np.linalg.norm(r))


def standard_params(st: Structure, rho, names, rigid_tol=1e-3) -> list[Param]:
    """Generalized mass (``M_ii``, ``K_ii`` held: the frequency moves), frequency (``f_i`` [Hz], ``M_ii``
    held) and damping (``g_i`` or ``zeta_i``) of every structural mode, and the density.  Damping ratios are
    held when a mass or frequency changes.  Rigid modes (``f`` below ``rigid_tol`` of the highest) get no
    frequency or damping parameter."""
    ps = []
    w = st.omega()
    wmax = max(float(w.max()), 1e-12)
    for i in range(st.ns):
        nm = names[i] if i < len(names) else f"mode {i + 1}"
        nm = "" if nm == f"mode {i + 1}" else f" ({nm})"

        def am(s, r, x, i=i):
            s = s.copy()
            s.M[i, i] = x
            return s, r
        ps.append(Param(f"mass_{i + 1}", f"generalized mass of mode {i + 1}{nm}", float(st.M[i, i]), "kg m^2",
                        am))
        if w[i] <= rigid_tol * wmax:
            continue

        def af(s, r, x, i=i):
            s = s.copy()
            s.K[i, i] = s.M[i, i] * (2 * np.pi * x) ** 2
            return s, r
        ps.append(Param(f"freq_{i + 1}", f"frequency of mode {i + 1}{nm}", float(w[i] / (2 * np.pi)), "Hz", af))

        def ad(s, r, x, i=i):
            s = s.copy()
            s.values[i] = x
            return s, r
        dname = "g" if st.kind == "structural" else "zeta"
        ps.append(Param(f"damping_{i + 1}", f"damping {dname} of mode {i + 1}{nm}", float(st.values[i]), "-",
                        ad, relative=bool(st.values[i] != 0)))
    ps.append(Param("density", "air density", float(rho), "kg/m^3", lambda s, r, x: (s, x)))
    return ps


def _assembled_derivative(param: Param, st: Structure, rho, method):
    """d(M, K, C, Kh, rho)/dp by central differences of the assembly (algebraic, so the step error is tiny)."""
    x0 = param.value
    h = 1e-6 * abs(x0) if x0 != 0 else 1e-6
    sp, rp = param.apply(st, rho, x0 + h)
    sm, rm = param.apply(st, rho, x0 - h)
    P, Mn = sp.matrices(method), sm.matrices(method)
    out = []
    for a, b_ in zip(P, Mn):
        if a is None and b_ is None:
            out.append(None)
        else:
            a = 0 if a is None else a
            b_ = 0 if b_ is None else b_
            out.append((np.asarray(a) - np.asarray(b_)) / (2 * h))
    return out, (rp - rm) / (2 * h)


def sensitivity(aero: Aero, bnd: Boundary, st: Structure, rho, method, params) -> list[dict]:
    """Analytic ``dV_f/dp`` and ``domega_f/dp`` at a refined boundary (speed path), from the left / right
    eigenvectors of ``M^-1 F``: ``[Re, Im](mu_V dV + mu_w dw + mu_p) = 0``.  Divergence:
    ``dq_D/dp = wl^H (dK - q dQ0) v / (wl^H Q0 v)``, ``V_D = sqrt(2 q_D / rho)``."""
    rows = []
    mats = st.matrices(method)
    if bnd.kind == "divergence":
        wl, vr, Q0 = bnd._div
        den = wl.conj() @ Q0 @ vr
        for p in params:
            dm, drho = _assembled_derivative(p, st, rho, method)
            dq = float(np.real(wl.conj() @ dm[1] @ vr / den))
            dV = dq / (rho * bnd.V) - bnd.V * drho / (2 * rho)
            rows.append(_sens_row(p, dV, 0.0, bnd))
        return rows
    w, V = bnd.omega, bnd.V
    F, FV, Fw, Fr, Q = aero.F(mats, w, V, rho)
    mu, d, _ = _eig_zero(mats[0], F, bnd.vector)
    mV, mw = d(FV), d(Fw)
    J = np.array([[mV.real, mw.real], [mV.imag, mw.imag]])
    for p in params:
        (dM, dK, dC, dKh), drho = _assembled_derivative(p, st, rho, method)
        Fp = -w * w * dM + dK - 0.5 * V * V * drho * Q
        if dC is not None:
            Fp = Fp + 1j * w * dC
        if dKh is not None:
            Fp = Fp + 1j * dKh
        mp = d(Fp)
        dV, dw = np.linalg.solve(J, [-mp.real, -mp.imag])
        rows.append(_sens_row(p, float(dV), float(dw), bnd))
    return rows


def _sens_row(p: Param, dV, dw, bnd):
    row = {"name": p.name, "label": p.label, "value": p.value, "unit": p.unit, "dV_dp": dV,
           "dfreq_dp": dw / (2 * np.pi)}
    if p.relative and p.value != 0:
        row["dV_pct_per_pct"] = dV * p.value / bnd.V            # % change of V_f per 1 % change of p
        row["df_pct_per_pct"] = (dw * p.value / bnd.omega) if bnd.omega > 0 else np.nan
        row["dV_per_step"] = np.nan
    else:
        row["dV_pct_per_pct"] = np.nan
        row["df_pct_per_pct"] = np.nan
        row["dV_per_step"] = dV * p.step_abs                     # m/s per +step_abs (zero baseline)
    return row


def resolve_boundary(aero, st, rho, method, seed: Boundary):
    """Re-solve the boundary of ``st`` / ``rho`` by Newton from ``seed`` (full re-solution of the flutter
    equation with the perturbed matrices)."""
    mats = st.matrices(method)
    if seed.kind == "divergence":
        return refine_divergence(aero, mats, rho, seed.V)
    return refine_flutter(aero, mats, SpeedPath(rho), seed.V, seed.omega, seed.vector)


def sensitivity_fd(aero, bnd, st, rho, method, params, rel=1e-3) -> list[dict]:
    """Central finite differences of the re-solved boundary (Newton re-solution per perturbed parameter)."""
    rows = []
    for p in params:
        h = rel * abs(p.value) if p.value != 0 else rel * 10 * p.step_abs
        res = []
        for x in (p.value + h, p.value - h):
            s2, r2 = p.apply(st, rho, x)
            res.append(resolve_boundary(aero, s2, r2, method, bnd))
        if any(r is None or not r.converged for r in res):
            rows.append({"name": p.name, "dV_dp_fd": np.nan, "dfreq_dp_fd": np.nan})
            continue
        rows.append({"name": p.name, "dV_dp_fd": (res[0].V - res[1].V) / (2 * h),
                     "dfreq_dp_fd": (res[0].freq_hz - res[1].freq_hz) / (2 * h)})
    return rows


# ----------------------------------------------------------------------------------------------------------
# variations
# ----------------------------------------------------------------------------------------------------------
def variation_param(spec, st: Structure, rho, modal=None, ns_idx=None, mode_numbers=None):
    """``Param`` and value list of one ``variationN`` entry (tokens already split)::

        mode_frequency, MODE, hz|factor, v1, v2, ...   frequency of MODE [Hz] or factor on it (M_ii held)
        mode_mass, MODE, f1, f2, ...                   factor on the generalized mass of MODE (K_ii held)
        point_mass, x, y, z, m1, m2, ...               point mass [kg] at (x, y, z), Phi^T m Phi on the modes
        damping, g|zeta, v1, v2, ...                   uniform damping of all structural modes (type g / zeta)
        density, rho1, rho2, ...                       air density [kg/m^3]

    ``MODE`` is the 1-based number in the full mode list (as ``modes_select``); ``mode_numbers`` maps the modes
    in use to those numbers.  Returns ``(Param, values, description)``."""
    kind = str(spec[0]).lower()
    nums = list(mode_numbers) if mode_numbers is not None else list(range(1, st.ns + 1))

    def mode_index(x):
        m = int(float(x))
        if m not in nums:
            raise ValueError(f"{kind}: mode {m} is not in use (modes in use: {nums})")
        return nums.index(m)
    if kind == "mode_frequency":
        i = mode_index(spec[1])
        how = str(spec[2]).lower()
        vals = [float(x) for x in spec[3:]]
        f0 = float(st.omega()[i] / (2 * np.pi))
        if how not in ("hz", "factor"):
            raise ValueError("mode_frequency: give hz or factor after the mode number")
        if f0 <= 0:
            raise ValueError(f"mode_frequency: mode {spec[1]} is a rigid (zero-frequency) mode")

        def af(s, r, x, i=i):
            s = s.copy()
            s.K[i, i] = s.M[i, i] * (2 * np.pi * x) ** 2
            return s, r
        fv = vals if how == "hz" else [f0 * x for x in vals]
        return (Param(f"mode_frequency_{nums[i]}", f"frequency of mode {nums[i]}", f0, "Hz", af), fv,
                f"frequency of mode {nums[i]} [Hz]")
    if kind == "mode_mass":
        i = mode_index(spec[1])
        vals = [float(x) for x in spec[2:]]
        m0 = float(st.M[i, i])

        def am(s, r, x, i=i):
            s = s.copy()
            s.M[i, i] = x
            return s, r
        return (Param(f"mode_mass_{nums[i]}", f"generalized mass of mode {nums[i]}", m0, "kg m^2", am),
                [m0 * x for x in vals], f"generalized mass factor of mode {nums[i]}")
    if kind == "point_mass":
        if modal is None or not hasattr(modal, "shapes"):
            raise ValueError("point_mass needs mode shapes at the structural nodes")
        xyz = [float(x) for x in spec[1:4]]
        vals = [float(x) for x in spec[4:]]
        D, node, dist = point_mass_matrix(modal, xyz, ns_idx)
        ns = st.ns

        def ap(s, r, x, D=D):
            s = s.copy()
            s.M[:ns, :ns] += x * D
            return s, r
        p = Param(f"point_mass_{xyz[0]:g}_{xyz[1]:g}_{xyz[2]:g}", f"point mass at ({xyz[0]:g}, {xyz[1]:g}, "
                  f"{xyz[2]:g}) m", 0.0, "kg", ap, relative=False, step_abs=1.0)
        p.node, p.offset = node, dist
        return p, vals, f"point mass at ({xyz[0]:g}, {xyz[1]:g}, {xyz[2]:g}) [kg]"
    if kind == "damping":
        dk = str(spec[1]).lower()
        if dk not in ("g", "zeta"):
            raise ValueError("damping variation: give g or zeta after 'damping'")
        vals = [float(x) for x in spec[2:]]
        dkind = "structural" if dk == "g" else "viscous"

        def ad(s, r, x):
            s = s.copy()
            s.kind = dkind
            s.scalar = False
            s.values = np.full(s.ns, x)
            return s, r
        return (Param(f"damping_{dk}", f"uniform damping {dk} of all modes", 0.0, "-", ad, relative=False),
                vals, f"damping {dk} (all modes)")
    if kind == "density":
        vals = [float(x) for x in spec[1:]]
        return Param("density", "air density", float(rho), "kg/m^3", lambda s, r, x: (s, x)), vals, \
            "density [kg/m^3]"
    raise ValueError(f"unknown variation kind {kind!r} (mode_frequency, mode_mass, point_mass, damping, density)")
