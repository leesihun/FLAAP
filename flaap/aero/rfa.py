"""Rational function approximation of GAFs (port of ``generalizedforce.f90``
/ ``generate_A_matrices`` and the Roger least-squares in ``calculation.f90``).

Roger (1977)::

    Q(p) ~ A0 + A1 p + A2 p^2 + sum_l A_{l+2} p / (p + beta_l),   p = i k

with lag roots ``beta_l = 1.7 k_max (l / (n_lag + 1))^2`` (the Fortran
default).  Least squares is done element-wise on the real/imag parts
of all tabulated ``k`` (the Fortran ``C``/``ANG`` arrays).  Options:

* ``constrain_k0``: force exact match at ``k = 0`` (steady GAF),
* gust column with ``A2 = 0`` (no gust acceleration term),
* Karpel minimum-state approximation (:class:`MinimumStateRFA`).

Time-domain realisation (``s`` Laplace variable, ``p = s b / U``)::

    q Q(p) eta = q [A0 + A1 (b/U) s + A2 (b/U)^2 s^2] eta + q sum_l x_l
    x_l' = A_{l+2} eta' - (U/b) beta_l x_l
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .gaf import GAFTable


def default_lags(kmax: float, nlag: int) -> np.ndarray:
    return np.array([1.7 * kmax * (l / (nlag + 1)) ** 2 for l in range(1, nlag + 1)])


def table_lags(table, nlag: int) -> np.ndarray:
    """Lag roots for a table: :func:`default_lags`, or for a table of two-dimensional sections (``sectional``) roots
    spaced evenly in log k over 0.03 .. 1.  Theodorsen's C(k) goes like k ln k at small k whatever the largest k of the
    table is, which needs small roots; two roots are those of R. T. Jones' approximation of C(k), 0.0455 and 0.3."""
    if not getattr(table, "sectional", False) or nlag < 1:
        return default_lags(float(np.max(table.k)), nlag)
    return np.array([0.15]) if nlag == 1 else np.array([0.0455, 0.3]) if nlag == 2 else np.geomspace(0.03, 1.0, nlag)


# A table whose smallest |k| is below K0_REL * kmax is treated as starting at k = 0 for the
# constrain_k0 / constrain_slope options (e.g. k_list 0.0001, 0.03, ...; Re Q differs from Q(0) by O(k^2)).
K0_REL = 1e-3
# Gust column: the delay factor exp(-i k x_s / b) of surfaces far behind the gust reference (a tail)
# oscillates in k and needs more real lag roots than the motion columns.  fit_roger(nlag_gust="auto")
# raises the gust lag count through GUST_NLAG_STEPS until the relative gust fit error is <= GUST_FIT_TOL.
GUST_FIT_TOL = 0.05
GUST_NLAG_STEPS = (8, 12, 16, 20, 24)
# per-column / per-element relative errors use max(norm, FLOOR * largest norm) as the denominator
# so that (near-)zero entries (cross couplings, antisymmetric modes) do not dominate
REL_ERR_FLOOR = 0.01


def _k0_index(k):
    """Index of the k ~ 0 point of a table, or None (|k|min >= max(1e-9, K0_REL kmax))."""
    ak = np.abs(np.asarray(k, float))
    i0 = int(np.argmin(ak))
    return i0 if ak[i0] < max(1e-9, K0_REL * ak.max()) else None


def rel_errors(fit, data, axis_k=0):
    """``(global, per-entry)`` relative errors of a fit over the k axis: global Frobenius
    ``|fit - data| / |data|``; per entry ``|fit_e - data_e|_k / max(|data_e|_k, REL_ERR_FLOOR max_e |data_e|_k)``."""
    d = np.moveaxis(np.asarray(data), axis_k, 0)
    e = np.moveaxis(np.asarray(fit), axis_k, 0) - d
    glob = float(np.linalg.norm(e) / max(np.linalg.norm(d), 1e-30))
    nd = np.sqrt(np.sum(np.abs(d) ** 2, axis=0))
    ne = np.sqrt(np.sum(np.abs(e) ** 2, axis=0))
    den = np.maximum(nd, REL_ERR_FLOOR * max(float(nd.max()) if nd.size else 0.0, 1e-30))
    return glob, ne / den


@dataclass
class RogerRFA:
    A: np.ndarray            # (3+nlag, nm, nm)
    beta: np.ndarray         # (nlag,)
    Ag: np.ndarray | None    # (3+nlag, nm)  gust columns (Ag[2] = 0) on the motion lags beta
    bref: float
    mach: float
    names: list[str]
    fit_error: float = 0.0
    kmax: float = np.inf        # highest tabulated reduced frequency of the fit
    # gust column on its own lag roots (fit_roger nlag_gust); None -> the time domain uses Ag on beta
    beta_g: np.ndarray | None = None      # (nlag_gust,)
    Ag_g: np.ndarray | None = None        # (3+nlag_gust, nm)
    fit_error_gust: float = np.nan        # relative Frobenius error of the gust column used in the time domain
    fit_error_gust_modes: np.ndarray | None = None   # per mode (REL_ERR_FLOOR applied)
    fit_error_element: float = np.nan     # worst per-element relative error of Q (REL_ERR_FLOOR applied)
    fit_error_element_at: tuple = ()      # (row, column) of that element
    sectional: bool = False               # fitted without the slope condition at k = 0 (GAFTable.sectional)

    @property
    def nlag(self) -> int:
        return self.beta.size

    @property
    def gust_beta(self) -> np.ndarray:
        """Lag roots of the gust states (``beta_g`` if a separate gust fit exists, else ``beta``)."""
        return self.beta if self.beta_g is None else self.beta_g

    @property
    def gust_coef(self) -> np.ndarray | None:
        """Roger coefficients of the gust column on :attr:`gust_beta`."""
        return self.Ag if self.beta_g is None else self.Ag_g

    def evaluate(self, k) -> tuple[np.ndarray, np.ndarray | None]:
        """``Q(k)`` and the gust column as realised in the time domain (on :attr:`gust_beta`)."""
        p = 1j * np.asarray(k, float)
        p = p if p.ndim else p[None]
        terms = [np.ones_like(p), p, p * p] + [p / (p + b) for b in self.beta]
        Q = np.einsum("tk,tij->kij", np.array(terms), self.A)
        Agc = self.gust_coef
        Qg = None
        if Agc is not None:
            tg = [np.ones_like(p), p, p * p] + [p / (p + b) for b in self.gust_beta]
            Qg = np.einsum("tk,ti->ki", np.array(tg), Agc)
        return Q, Qg


def _basis(k, beta, with_acc=True):
    p = 1j * k
    cols = [np.ones_like(p), p] + ([p * p] if with_acc else []) + [p / (p + b) for b in beta]
    return np.array(cols).T   # (nk, nterm)


def _lsq(k, data, beta, with_acc, constrain_k0, weights=None, constrain_slope=False):
    """Solve for real coefficient vectors so that sum_t c_t B_t(k) ~ data(k).

    ``constrain_k0``: ``A0 = Re Q(0)`` exactly.  ``constrain_slope``
    (requires ``constrain_k0``): also match the low-frequency slope
    ``dQ/dp(0) = A1 + sum_l A_l / beta_l`` to ``Im Q(k1) / k1`` at the
    smallest positive tabulated ``k1`` - this pins the quasi-steady
    damping / rate derivatives (rigid-body dynamics, short period).
    Returns coefficients in the order [A0, A1, (A2), A_lag...].
    """
    if weights is not None and np.ndim(weights) == 2:
        # per-column weights: independent least-squares problems
        cols = [_lsq(k, data[:, [j]], beta, with_acc, constrain_k0, weights[:, j], constrain_slope)
                for j in range(data.shape[1])]
        return np.hstack(cols)
    B = _basis(k, beta, with_acc)
    w = np.ones(k.size) if weights is None else np.asarray(weights, float)
    W = w[:, None]
    if not constrain_k0:
        Ar = np.vstack([(B.real * W), (B.imag * W)])
        dr = np.vstack([(data.real * W), (data.imag * W)])
        sol, *_ = np.linalg.lstsq(Ar, dr, rcond=None)
        return sol
    i0 = int(np.argmin(np.abs(k)))
    a0 = data[i0].real
    res = data - a0[None, :]
    if constrain_slope:
        pos = np.where(k > max(1e-12, abs(k[i0])))[0]      # first point above the k ~ 0 one
        i1 = pos[np.argmin(k[pos])]
        slope = res[i1].imag / k[i1]
        p = 1j * k
        res = res - p[:, None] * slope[None, :]
        # remaining basis: (A2 p^2), lag_l: p/(p+b) - p/b
        cols = ([p * p] if with_acc else []) + [p / (p + b) - p / b for b in beta]
        Bc = np.array(cols).T
        Ar = np.vstack([Bc.real * W, Bc.imag * W])
        dr = np.vstack([res.real * W, res.imag * W])
        sol, *_ = np.linalg.lstsq(Ar, dr, rcond=None)
        lag = sol[(1 if with_acc else 0):]
        a1 = slope - np.sum(lag / beta[:, None], axis=0)
        return np.vstack([a0[None, :], a1[None, :], sol])
    Ar = np.vstack([B.real[:, 1:] * W, B.imag[:, 1:] * W])
    dr = np.vstack([res.real * W, res.imag * W])
    sol, *_ = np.linalg.lstsq(Ar, dr, rcond=None)
    return np.vstack([a0[None, :], sol])


def auto_weights(k, data, k_w: float = 0.1, floor: float = 0.1) -> np.ndarray:
    """Per-element weights ``1 / ((1 + k/k_w) (|Q_e(k)| + floor max|Q_e|))``.

    Makes the fit approximately *relative* for every element (small
    cross-coupling terms are not swamped by large ones) and emphasises the
    low reduced frequencies that govern rigid-body / short-period dynamics
    and gust response.  Flutter-relevant frequencies are still fitted well
    (the Goland flutter speed changes by < 1 %).
    """
    k = np.asarray(k, float)
    d = np.abs(np.asarray(data).reshape(k.size, -1))
    scale = d.max(axis=0)
    scale[scale == 0] = 1.0
    return 1.0 / ((1.0 + k / k_w)[:, None] * (d + floor * scale[None, :]))


def _weights(weights, k, data):
    if isinstance(weights, str):
        if weights != "auto":
            raise ValueError(f"unknown weighting {weights!r}")
        return auto_weights(k, data)
    return weights


def _check_finite_table(table: GAFTable):
    bad = [nm for nm, a in (("Q", table.Q), ("Qg", table.Qg)) if a is not None and not np.all(np.isfinite(a))]
    if bad or not np.all(np.isfinite(table.k)):
        ks = [float(x) for x, q in zip(table.k, table.Q) if not np.all(np.isfinite(q))]
        raise ValueError(f"RFA fit: the GAF table has non-finite {', '.join(bad) or 'k'} values"
                         + (f" at k = {ks}" if ks else "") + " (check the aerodynamic mesh / GAF file)")


def gust_lag_counts(nlag: int, nk_pos: int, nlag_gust="auto") -> list[int]:
    """Gust lag counts tried by :func:`fit_roger`: ``[nlag_gust]`` or, for ``"auto"``, ``nlag``
    followed by the GUST_NLAG_STEPS above it, capped at ``2 nk_pos - 2`` (equations per column)."""
    if nlag_gust is not None and not (isinstance(nlag_gust, str) and nlag_gust == "auto"):
        return [int(nlag_gust)]
    cap = max(nlag, min(GUST_NLAG_STEPS[-1], 2 * nk_pos - 2))
    return [nlag] + [n for n in GUST_NLAG_STEPS if nlag < n <= cap]


def _fit_gust(k, Qg, beta, c0, weights, cs):
    solg = _lsq(k, Qg, beta, False, c0, _weights(weights, k, Qg), cs)
    Ag = np.zeros((3 + beta.size, Qg.shape[1]))
    Ag[:2] = solg[:2]
    Ag[3:] = solg[2:]
    return Ag


def fit_roger(table: GAFTable, nlag: int = 4, beta: np.ndarray | None = None,
              constrain_k0: bool = True, weights="auto", constrain_slope: bool = True,
              nlag_gust="auto") -> RogerRFA:
    """Roger RFA of a GAF table.

    By default ``Q(0)`` and the low-frequency slope ``dQ/dp(0)`` are
    matched exactly (see :func:`_lsq`); this is essential for rigid-body
    modes (flight dynamics, maneuvers, gust response with free aircraft).
    A table starting at ``|k| < K0_REL kmax`` (e.g. 1e-4) counts as starting at 0.  A table of two-dimensional
    sections (``table.sectional``) has no finite slope there (k ln k): only ``Q(0)`` is matched, on :func:`table_lags`.
    ``weights``: ``"auto"`` (default, :func:`auto_weights`), ``None``
    (uniform), an array (nk,) per frequency or (nk, nm*nm) per element.

    Gust column: ``Ag`` is always fitted on the motion lags ``beta``.  ``nlag_gust`` ("auto" or an
    int) fits it again on its own lags ``beta_g = default_lags(kmax, nlag_gust)`` when that is needed:
    "auto" keeps ``beta`` if the gust error is <= GUST_FIT_TOL and otherwise tries GUST_NLAG_STEPS
    (first count that meets the tolerance, else the smallest error).  The gust lag states are scalar,
    input-driven and decoupled from the motion (their only eigenvalues are ``-beta_g V / b``), so the
    aeroelastic eigenvalues do not depend on the choice.  ``fit_error_gust`` /
    ``fit_error_gust_modes`` describe the gust column actually used (:attr:`RogerRFA.gust_coef`).
    """
    _check_finite_table(table)
    k = table.k
    kmax = float(k.max())
    beta = table_lags(table, nlag) if beta is None else np.asarray(beta, float)
    sectional = bool(getattr(table, "sectional", False))
    constrain_slope = constrain_slope and not sectional
    nk, nm, _ = table.Q.shape
    data = table.Q.reshape(nk, nm * nm)
    i0 = _k0_index(k)
    c0 = bool(constrain_k0) and i0 is not None
    cs = constrain_slope and c0 and np.sum(k > max(1e-12, abs(k[i0]))) > 0
    sol = _lsq(k, data, beta, True, c0, _weights(weights, k, data), cs)
    A = sol.reshape(3 + beta.size, nm, nm)
    Ag = None
    if table.Qg is not None:
        Ag = _fit_gust(k, table.Qg, beta, c0, weights, cs)
    rfa = RogerRFA(A, beta, Ag, table.bref, table.mach, list(table.names), kmax=kmax, sectional=sectional)
    Qf, Qgf = rfa.evaluate(k)
    rfa.fit_error = float(np.linalg.norm(Qf - table.Q) / max(np.linalg.norm(table.Q), 1e-30))
    _, el = rel_errors(Qf, table.Q)
    j = np.unravel_index(int(np.argmax(el)), el.shape)
    rfa.fit_error_element, rfa.fit_error_element_at = float(el[j]), tuple(int(x) for x in j)
    if Ag is not None:
        eg, egm = rel_errors(Qgf, table.Qg)
        best = (eg, egm, None, None)
        npos = int(np.sum(np.abs(k) > 1e-12))
        for ng in gust_lag_counts(beta.size, npos, nlag_gust):
            if ng == beta.size:                      # the motion lags themselves (fit above)
                if eg <= GUST_FIT_TOL:
                    break
                continue
            bg = default_lags(kmax, ng)
            Agg = _fit_gust(k, table.Qg, bg, c0, weights, cs)
            rfa.beta_g, rfa.Ag_g = bg, Agg
            e1, e1m = rel_errors(rfa.evaluate(k)[1], table.Qg)
            rfa.beta_g = rfa.Ag_g = None
            if e1 < best[0] or nlag_gust != "auto":
                best = (e1, e1m, bg, Agg)
            if e1 <= GUST_FIT_TOL and nlag_gust == "auto":
                break
        rfa.fit_error_gust, rfa.fit_error_gust_modes, rfa.beta_g, rfa.Ag_g = best
    return rfa


def fit_rows(k, data, beta, constrain_k0: bool = True, with_acc: bool = True,
             weights="auto", constrain_slope: bool = True) -> np.ndarray:
    """Roger fit of arbitrary tabulated transfer rows with given lag roots.

    ``data`` has shape (nk, ...); returns coefficients of shape
    (3 + nlag, ...) with the acceleration term zero if ``with_acc`` is False.
    Used for gust columns and for aerodynamic load / pressure outputs
    that must share the lag states of the GAF RFA.
    """
    k = np.asarray(k, float)
    beta = np.asarray(beta, float)
    data = np.asarray(data)
    shp = data.shape[1:]
    flat = data.reshape(k.size, -1)
    if not np.all(np.isfinite(flat)):
        raise ValueError("RFA fit of output rows: non-finite tabulated values")
    i0 = _k0_index(k)
    c0 = bool(constrain_k0) and i0 is not None
    cs = constrain_slope and c0 and np.sum(k > max(1e-12, abs(k[i0]))) > 0
    sol = _lsq(k, flat, beta, with_acc, c0, _weights(weights, k, flat), cs)
    out = np.zeros((3 + beta.size, flat.shape[1]))
    if with_acc:
        out[:] = sol
    else:
        out[:2] = sol[:2]
        out[3:] = sol[2:]
    return out.reshape((3 + beta.size,) + shp)


def evaluate_rows(coef, beta, k) -> np.ndarray:
    """Evaluate Roger rows ``coef`` (3+nlag, ...) at reduced frequencies k."""
    p = 1j * np.atleast_1d(np.asarray(k, float))
    terms = np.array([np.ones_like(p), p, p * p] + [p / (p + b) for b in beta])
    return np.tensordot(terms.T, coef, axes=(1, 0))


@dataclass
class MinimumStateRFA:
    """Karpel minimum-state RFA  Q(p) = A0 + A1 p + A2 p^2 + D (pI - R)^-1 E p."""

    A: np.ndarray       # (3, nm, nm)
    D: np.ndarray       # (nm, nlag)
    E: np.ndarray       # (nlag, nm)
    R: np.ndarray       # (nlag,) negative real roots (diag)
    bref: float
    mach: float
    names: list[str]
    fit_error: float = 0.0

    def evaluate(self, k):
        p = 1j * np.atleast_1d(np.asarray(k, float))
        out = []
        for pp in p:
            lag = self.D @ np.diag(1.0 / (pp - self.R)) @ self.E * pp
            out.append(self.A[0] + self.A[1] * pp + self.A[2] * pp * pp + lag)
        return np.array(out), None


def fit_minimum_state(table: GAFTable, nlag: int = 4, iterations: int = 30,
                      R: np.ndarray | None = None) -> MinimumStateRFA:
    """Karpel (1982) minimum-state fit by alternating least squares on D, E."""
    _check_finite_table(table)
    k = table.k
    nk, nm, _ = table.Q.shape
    R = -table_lags(table, nlag) if R is None else np.asarray(R, float)
    p = 1j * k
    # initial E: Roger-like (identity-ish blocks)
    rng = np.random.default_rng(0)
    E = rng.standard_normal((nlag, nm)) * 0.1 + np.eye(nlag, nm)
    i0 = int(np.argmin(np.abs(k)))
    A0 = table.Q[i0].real

    def solve_D(E):
        # unknowns: A1, A2, D (A0 fixed) per row of Q
        cols = []
        for n in range(nk):
            lag = (np.diag(p[n] / (p[n] - R)) @ E)            # (nlag, nm)
            # Q_row = A1 p + A2 p^2 + D lag  -> for each output row i: x = [A1_i, A2_i, D_i]
            Phi = np.vstack([p[n] * np.eye(nm), p[n] ** 2 * np.eye(nm), lag])   # (2nm+nlag, nm)
            cols.append(Phi)
        Phi = np.array(cols)                                     # (nk, 2nm+nlag, nm)
        Mr = np.concatenate([Phi.real.transpose(0, 2, 1).reshape(-1, Phi.shape[1]),
                             Phi.imag.transpose(0, 2, 1).reshape(-1, Phi.shape[1])])
        Y = table.Q - A0[None]
        Yr = np.concatenate([Y.real.transpose(0, 2, 1).reshape(-1, nm),
                             Y.imag.transpose(0, 2, 1).reshape(-1, nm)])
        X, *_ = np.linalg.lstsq(Mr, Yr, rcond=None)              # (2nm+nlag, nm) -> rows i
        A1 = X[:nm].T
        A2 = X[nm:2 * nm].T
        D = X[2 * nm:].T
        return A1, A2, D

    def solve_E(A1, A2, D):
        # Q - A0 - A1 p - A2 p^2 = D diag(p/(p-R)) E  -> linear in E (column-wise)
        blocks, rhs = [], []
        for n in range(nk):
            G = D @ np.diag(p[n] / (p[n] - R))                  # (nm, nlag)
            Y = table.Q[n] - A0 - A1 * p[n] - A2 * p[n] ** 2
            blocks.append(G)
            rhs.append(Y)
        G = np.concatenate(blocks)
        Y = np.concatenate(rhs)
        Gr = np.concatenate([G.real, G.imag])
        Yr = np.concatenate([Y.real, Y.imag])
        E, *_ = np.linalg.lstsq(Gr, Yr, rcond=None)
        return E

    for _ in range(iterations):
        A1, A2, D = solve_D(E)
        E = solve_E(A1, A2, D)
    A1, A2, D = solve_D(E)
    ms = MinimumStateRFA(np.array([A0, A1, A2]), D, E, R, table.bref, table.mach, list(table.names))
    Qf, _ = ms.evaluate(k)
    ms.fit_error = float(np.linalg.norm(Qf - table.Q) / max(np.linalg.norm(table.Q), 1e-30))
    return ms


# ----------------------------------------------------------------------------------------------------------
# fit quality per k and lag-root optimisation (additive; fit_roger itself is unchanged)
# ----------------------------------------------------------------------------------------------------------
def fit_error_per_k(rfa, table: GAFTable) -> np.ndarray:
    """Relative fit error at every tabulated k: ``|Q_rfa(k) - Q(k)|_F / |Q(k)|_F`` (Frobenius over the matrix;
    the denominator is floored at REL_ERR_FLOOR times the largest |Q(k)| of the table)."""
    Qf, _ = rfa.evaluate(table.k)
    Q = np.asarray(table.Q)
    num = np.linalg.norm((Qf - Q).reshape(Q.shape[0], -1), axis=1)
    den = np.linalg.norm(Q.reshape(Q.shape[0], -1), axis=1)
    return num / np.maximum(den, REL_ERR_FLOOR * max(float(den.max()), 1e-30))


LAG_SEPARATION = 1.2     # optimise_lags: neighbouring lag roots differ at least by this ratio


def optimise_lags(table: GAFTable, nlag: int = 4, maxiter: int = 400, **fit_kw) -> RogerRFA:
    """Roger RFA with lag roots that minimise the global fit error ``|Q_rfa - Q| / |Q|`` (Nelder-Mead on
    ``log beta``, started from :func:`default_lags`, beta kept in [1e-3, 5] kmax and at least LAG_SEPARATION apart
    as a ratio, so no two lag states nearly coincide).  The coefficient fit for given
    lags is :func:`fit_roger` with the same options (``fit_kw``: constrain_k0, weights, constrain_slope,
    nlag_gust).  The gust column (if any) is then refitted on the optimised lags; the result is never worse
    than the default lags (``optimised_from`` records the default error)."""
    from scipy.optimize import minimize
    _check_finite_table(table)
    kmax = float(np.max(table.k))
    b0 = table_lags(table, nlag)
    motion = table.motion_only()
    kw = {k: v for k, v in fit_kw.items() if k != "nlag_gust"}
    lo, hi = np.log(1e-3 * kmax), np.log(5.0 * kmax)

    def err(x):
        b = np.exp(np.clip(np.sort(x), lo, hi))
        if np.any(b[1:] < LAG_SEPARATION * b[:-1]):
            return 1e3
        try:
            return fit_roger(motion, nlag, beta=b, **kw).fit_error
        except (np.linalg.LinAlgError, ValueError):
            return 1e3

    e0 = err(np.log(b0))
    r = minimize(err, np.log(b0), method="Nelder-Mead",
                 options={"maxiter": maxiter, "xatol": 1e-4, "fatol": 1e-7})
    best = np.exp(np.clip(np.sort(r.x), lo, hi)) if r.fun < e0 else b0
    rfa = fit_roger(table, nlag, beta=best, **fit_kw)
    rfa.optimised_from = float(e0)
    return rfa
