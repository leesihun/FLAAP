"""Frequency response of a flexible vehicle to harmonic excitation, on the tabulated GAFs.

The equation of the modal coordinates ``eta`` (structural modes, rigid-body modes included) at the angular
frequency ``w`` for the harmonic time dependence ``exp(i w t)`` is::

    [ -w^2 M + i w C + (1 + i g) K - q Q(k) ] eta  =  P(w)  +  q Q_c(k) delta  +  w^2 M_c delta  -  B^T lam
                                                          B eta = X(w)                       (enforced motion)

``q = rho V^2 / 2``, ``k = w b / V`` (``b`` = the table's reference semichord), ``Q(k)`` the tabulated generalized
aerodynamic forces interpolated in ``k`` (:func:`flaap.gust.gaf_at`, cubic or linear; ``k`` above the last tabulated
value holds the last one), ``g`` the hysteretic structural damping (complex stiffness, Nastran PARAM G / TABDMP1 type
G) next to the viscous matrix ``C``.  Three kinds of excitation act together (superposition):

``P``      applied nodal forces and moments, as generalized forces ``Phi_node^T f``;
``delta``  rotations of control surfaces (the control columns of ``Q``: the aerodynamic force of the prescribed
           control motion; ``M_c`` the inertial coupling of the control acceleration to the modes, as in
           :func:`flaap.launcher.ase_routes.control_inertia`);
``X``      prescribed motion of structural degrees of freedom (``B`` = mode shapes at those DOF): a Lagrange
           multiplier ``lam`` in the modal equations, the method of Nastran's EPOINT + DMIG ENFORCE (large-mass
           and partitioning give the same answer when the modal basis is complete).  ``-lam`` is the force /
           moment that the prescribed motion exerts on the structure (an actuator hinge moment).

The solve returns the complex ``eta`` (amplitudes of the harmonic motion, per the units of the excitation) and the
physical outputs follow from it (:func:`group_response`).  Linear and time-invariant: nothing here depends on the
amplitude.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .gust import gaf_at

#: reciprocal condition number below which the system at one frequency counts as singular (e.g. omega = 0 with
#: rigid-body modes: a free aircraft has no static response to a net load)
RCOND_SINGULAR = 1e-13


@dataclass
class FreqResult:
    omega: np.ndarray                       # (nw,) rad/s
    eta: np.ndarray                         # (nw, ns) complex
    lam: np.ndarray | None                  # (nw, ne) multipliers of the enforced rows
    delta: np.ndarray | None                # (nw, nc) control rotations [rad]
    singular: np.ndarray                    # (nw,) bool: no solution at this frequency (the row is NaN)
    k: np.ndarray                           # (nw,) reduced frequencies used (before the clamp to the table)
    k_clamped: np.ndarray                   # (nw,) bool: k above the last tabulated value
    info: dict = field(default_factory=dict)


def _rcond(A) -> float:
    """Reciprocal 1-norm condition number of ``A`` after row / column equilibration (the generalized masses of a
    free-flying model and of its elastic modes differ by orders of magnitude, which says nothing about singularity)."""
    A = np.array(A, complex)
    for _ in range(4):
        r = np.abs(A).max(axis=1)
        A = A / np.sqrt(np.where(r > 0, r, 1.0))[:, None]
        c = np.abs(A).max(axis=0)
        A = A / np.sqrt(np.where(c > 0, c, 1.0))[None, :]
    try:
        return 1.0 / np.linalg.cond(A, 1)
    except np.linalg.LinAlgError:
        return 0.0


def hysteretic(K, g: float):
    """``K (1 + i g)``."""
    return K * (1.0 + 1j * float(g)) if g else K


def solve(M, K, C, omega, *, table=None, V: float = 0.0, rho: float = 0.0, g: float = 0.0, interp: str = "cubic",
          P=None, delta=None, ctrl_cols=None, M_ctrl=None, B=None, X=None) -> FreqResult:
    """Modal frequency response at the angular frequencies ``omega`` [rad/s].

    ``P`` (nw, ns) complex generalized forces; ``delta`` (nw, nc) complex control rotations [rad] with ``ctrl_cols``
    (nc,) their columns in the table's mode set (``ns + c``) and ``M_ctrl`` (ns, nc); ``B`` (ne, ns) and ``X``
    (nw, ne) the enforced-motion rows and values.  ``table`` None (or ``V`` / ``rho`` 0): in vacuo.  Frequencies
    where the system is singular give NaN rows and ``singular`` True (never an exception).
    """
    M = np.atleast_2d(np.asarray(M, float))
    K = np.atleast_2d(np.asarray(K, float))
    ns = M.shape[0]
    C = np.zeros((ns, ns)) if C is None else np.atleast_2d(np.asarray(C, float))
    omega = np.atleast_1d(np.asarray(omega, float))
    nw = omega.size
    vac = table is None or not (V > 0 and rho > 0)
    q = 0.0 if vac else 0.5 * rho * V * V
    Kc = hysteretic(K, g)
    P = np.zeros((nw, ns), complex) if P is None else np.asarray(P, complex).reshape(nw, ns)
    nc = 0 if delta is None else np.atleast_2d(np.asarray(delta, complex)).shape[1]
    if nc:
        delta = np.asarray(delta, complex).reshape(nw, nc)
        ctrl_cols = np.asarray(ctrl_cols, int)
        M_ctrl = np.zeros((ns, nc)) if M_ctrl is None else np.asarray(M_ctrl, float).reshape(ns, nc)
        if not vac and ctrl_cols.max(initial=-1) >= table.Q.shape[1]:
            raise ValueError("the GAF table has no column for the control rotation (build the case with controls)")
    ne = 0 if B is None else np.atleast_2d(np.asarray(B, float)).shape[0]
    if ne:
        B = np.atleast_2d(np.asarray(B, float)).reshape(ne, ns)
        X = np.asarray(X, complex).reshape(nw, ne)
    eta = np.full((nw, ns), np.nan, complex)
    lam = np.full((nw, ne), np.nan, complex) if ne else None
    sing = np.zeros(nw, bool)
    kk = np.zeros(nw)
    clamp = np.zeros(nw, bool)
    b = 0.0 if vac else float(table.bref)
    kmax = 0.0 if vac else float(table.k.max())
    for i, w in enumerate(omega):
        Z = -w * w * M + 1j * w * C + Kc
        rhs = P[i].astype(complex)
        if not vac:
            kk[i] = w * b / V
            clamp[i] = kk[i] > kmax * (1 + 1e-9)
            Q, _ = gaf_at(table, min(kk[i], kmax), interp)
            Z = Z - q * Q[:ns, :ns]
            if nc:
                rhs = rhs + q * (Q[:ns, ctrl_cols] @ delta[i])
        if nc:
            rhs = rhs + w * w * (M_ctrl @ delta[i])
        if ne:
            A = np.zeros((ns + ne, ns + ne), complex)
            A[:ns, :ns] = Z
            A[:ns, ns:] = B.T
            A[ns:, :ns] = B
            rhs = np.concatenate([rhs, X[i]])
        else:
            A = Z
        if not np.all(np.isfinite(A)) or not np.all(np.isfinite(rhs)):
            sing[i] = True
            continue
        rc = _rcond(A)
        if not rc > RCOND_SINGULAR:
            sing[i] = True
            continue
        sol = np.linalg.solve(A, rhs)
        eta[i] = sol[:ns]
        if ne:
            # [Z B^T; B 0][eta; lam] = [rhs; X], i.e. Z eta = rhs - B^T lam: the prescribed motion exerts the
            # force -lam on the structure (generalized force -B^T lam)
            lam[i] = sol[ns:]
    return FreqResult(omega, eta, lam, delta if nc else None, sing, kk, clamp,
                      {"vacuum": vac, "q": q, "ns": ns, "ne": ne, "nc": nc, "kmax": kmax})


def group_response(grp, res: FreqResult, *, V: float, rho: float, g: float, interp: str, bref: float = 1.0,
                   mach: float = 0.0, ctrl_cols=None, kind: str = "force") -> np.ndarray:
    """Complex outputs (nw, nr) of an :class:`flaap.timedomain.OutputGroup` (station loads, constraint forces,
    ...): ``q R(k) xi + inertia (-w^2 eta) + (1 + i g) stiffness eta``.

    ``kind`` 'force': the stiffness rows are elastic forces, which carry the hysteretic factor; 'disp': they are
    displacement rows (mode shape at a node), no factor.  The aerodynamic rows come from the group's own table
    (``grp.tab = (k, rows, rows_g)``, interpolated like Q); a group that has only the rational fit is refused
    (this module does not use the RFA).  ``xi`` holds the control rotations after the structural modes."""
    from .aero.gaf import GAFTable
    nw, ns = res.eta.shape
    nr = len(grp.labels)
    y = np.zeros((nw, nr), complex)
    q = res.info["q"]
    tb = getattr(grp, "tab", None)
    tab = None
    if tb is not None and q > 0:
        tab = GAFTable(np.asarray(tb[0], float), np.asarray(tb[1]), None if tb[2] is None else np.asarray(tb[2]),
                       mach, bref, [])
    elif getattr(grp, "R", None) is not None and q > 0:
        raise ValueError("an output group with only a rational fit (no tabulated rows) cannot be evaluated on the "
                         "tabulated GAFs")
    for i, w in enumerate(res.omega):
        eta = res.eta[i]
        if not np.all(np.isfinite(eta)):
            y[i] = np.nan
            continue
        v = np.zeros(nr, complex)
        if tab is not None:
            R, _ = gaf_at(tab, min(res.k[i], float(tab.k.max())), interp)
            xi = np.zeros(R.shape[1], complex)
            xi[:ns] = eta
            if res.delta is not None:
                cc = np.asarray(ctrl_cols, int)
                ok = cc < R.shape[1]
                xi[cc[ok]] = res.delta[i][ok]
            v = v + q * (R @ xi)
        if getattr(grp, "inertia", None) is not None:
            J = np.asarray(grp.inertia)
            v = v + J[:, :ns] @ (-w * w * eta)
            if res.delta is not None and J.shape[1] == ns + res.delta.shape[1]:
                v = v + J[:, ns:] @ (-w * w * res.delta[i])
        if getattr(grp, "stiffness", None) is not None:
            S = np.asarray(grp.stiffness)[:, :ns] @ eta
            v = v + ((1.0 + 1j * g) * S if (kind == "force" and g) else S)
        y[i] = v
    return y


class RowSink:
    """Stands in for :class:`flaap.timedomain.AeroelasticSystem` where output groups are attached
    (:func:`flaap.loads.station_output_group`): keeps the tabulated aerodynamic rows, no rational fit."""

    def __init__(self, ns: int, nc: int = 0):
        self.ns, self.nc = ns, nc
        self.groups: list = []

    def add_output(self, group):
        self.groups.append(group)
        return group

    def add_aero_output(self, labels, k, rows, rows_g=None, constrain_k0=True, inertia=None, stiffness=None):
        from .timedomain import OutputGroup
        return self.add_output(OutputGroup(list(labels), None, None, inertia, stiffness,
                                           tab=(np.asarray(k, float), np.asarray(rows), rows_g)))


def phase_deg(z) -> np.ndarray:
    """Phase of the complex amplitude in degrees, in the range 0 .. 360 (as the Nastran listings; NaN stays NaN)."""
    a = np.degrees(np.angle(np.asarray(z, complex)))
    return np.where(a < 0, a + 360.0, a)
