"""TSD mean flow on the statically deformed wing.

The wing bends and twists under its own steady lift.  At transonic speed that
changes the local incidence, so it moves the shocks about which the flutter
problem is linearised.  :func:`deformed_mean_flow` finds the static
equilibrium of the modal model with the nonlinear lifting TSD flow

    K eta = q F(eta),        F_i = int int h_i dCp dA   (half wing)

at a given dynamic pressure ``q``.  The shape given to the solver (planform,
twist, camber) is the unloaded (jig) shape, and only the aerodynamic load
acts: no gravity and no inertia relief.  The deformation is a combination of
the elastic modes of the model, so the modes must be clamped and enough of
them kept for the static shape.

Iteration: with ``Q0`` the time-linearised generalised forces at ``k = 0``
about the current mean flow, ``dF/deta = Q0`` and Newton's method is

    (K/q - Q0) deta = F(eta) - K eta / q.

``Q0`` is kept while the steps shrink fast and recomputed when they do not.
The dynamic pressures of static divergence are the inverses of the real
positive eigenvalues of ``K^-1 Q0``; above the lowest one the equilibrium is
unstable, and the solve stops with :class:`StaticDivergence`.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from ..notices import say
from .tsd_planform import span_breaks

__all__ = ["StaticDivergence", "StaticShape", "deformed_mean_flow", "divergence_q"]

MAX_STEP = np.radians(2.0)       # largest change of the local incidence in one iteration
REFRESH = 0.2                    # recompute Q0 when a step is not at least this much smaller than the last one


class StaticDivergence(ValueError):
    """The dynamic pressure is at or above static divergence (``q_divergence``)."""

    def __init__(self, q, q_divergence):
        self.q, self.q_divergence = float(q), float(q_divergence)
        super().__init__(f"The wing diverges statically at a dynamic pressure of {q_divergence:.5g} Pa, below the "
                         f"requested {q:.5g} Pa: it has no stable deformed shape there.")


@dataclass
class StaticShape:
    """Static equilibrium; the arrays run along the span, root side first, the last station at the tip."""
    q: float
    eta: np.ndarray                    # modal deflections
    y: np.ndarray
    deflection: np.ndarray             # z of the mid chord [m], up positive
    twist_deg: np.ndarray              # change of the streamwise incidence (LE to TE), nose up positive
    iterations: int
    converged: bool
    q_divergence: float                # lowest static divergence pressure about the final flow [Pa], inf: none
    CL_undeformed: float
    CL: float
    history: list = field(default_factory=list)      # largest change of the local incidence per iteration [rad]


def divergence_q(K, Q0) -> float:
    """Lowest positive ``q`` with ``det(K - q Q0) = 0`` (inf: none)."""
    lam = np.linalg.eigvals(np.linalg.solve(np.asarray(K, float), np.asarray(Q0, float)))
    real = lam.real[(np.abs(lam.imag) <= 1e-9 * np.abs(lam).max(initial=0.0)) & (lam.real > 0)]
    return float(1.0 / real.max()) if real.size else float("inf")


def _shape(solver, funcs, eta):
    br = span_breaks(solver.surface)                       # rows y, x_LE, chord
    y = np.r_[solver.wing_y, br[-1, 0]]
    le, c = np.interp(y, br[:, 0], br[:, 1]), np.interp(y, br[:, 0], br[:, 2])
    zl, zm, zt = (solver._eval_modes(funcs, le + f * c, y)[0] @ eta for f in (0.0, 0.5, 1.0))
    return y, zm, np.degrees((zl - zt) / c)


def deformed_mean_flow(solver, funcs, K, q: float, *, bref: float = 1.0, eta0=None, tol: float = 1e-5,
                       maxiter: int = 30, steady_options: dict | None = None, verbose=None) -> StaticShape:
    """Solve ``K eta = q F(eta)`` and leave ``solver`` with the mean flow on the deformed wing.

    ``solver`` is a :class:`~flaap.aero.tsd_lifting.LiftingTSDSolver`, ``funcs`` its mode functions
    ``h(x, y) -> (h, dh/dx)`` and ``K`` the modal stiffness in the same order.  ``eta0`` starts from an earlier
    deformation (incidence sweeps).  Converged when the local incidence changes by less than ``tol`` times its
    largest elastic part (at least 1e-8 rad).  A mean flow that does not converge raises like
    ``require_converged_mean_flow``.
    """
    if not getattr(solver, "lifting", False):
        raise ValueError("The deformed mean flow needs the lifting TSD solver")
    q = float(q)
    if not np.isfinite(q) or q <= 0:
        raise ValueError("The dynamic pressure of the deformed mean flow must be positive")
    funcs = list(funcs)
    K = np.asarray(K, float)
    if K.shape != (len(funcs),) * 2 or not np.isfinite(K).all():
        raise ValueError("The modal stiffness does not match the mode functions")
    if np.linalg.eigvalsh(0.5 * (K + K.T)).min() <= 0:
        raise ValueError("The deformed mean flow needs clamped elastic modes (positive modal stiffness)")
    verbose = solver.verbose if verbose is None else verbose
    opts = dict(steady_options or {})
    HX = solver._eval_modes(funcs, solver.wing_x, solver.wing_y[:, None] * np.ones(solver.nchord))[1]

    def flow(eta, warm):
        solver.set_deformation(funcs, eta)
        if not solver.trivial:                             # no thickness, camber or incidence: nothing to solve
            solver.steady(warm_start=warm, **opts)
            solver.require_converged_mean_flow()
        return solver.steady_forces(funcs)

    def tangent():
        Q0 = solver.generalized_forces(0.0, bref, funcs)[0].real
        qd = divergence_q(K, Q0)
        if q >= qd:
            raise StaticDivergence(q, qd)
        return Q0, qd

    F = flow(np.zeros(len(funcs)), False)
    CL_rigid = float(solver.mean_flow.CL)
    eta = np.zeros(len(funcs))
    Q0, qd = tangent()
    if eta0 is not None and np.any(eta0):
        eta = np.array(eta0, float)
        F = flow(eta, True)
    hist, converged = [], False
    for it in range(1, maxiter + 1):
        step = np.linalg.solve(K / q - Q0, F - K @ eta / q)
        size = float(np.abs(HX @ step).max(initial=0.0))
        cut = min(1.0, MAX_STEP / size) if size > 0 else 1.0
        eta = eta + cut * step
        total = float(np.abs(HX @ eta).max(initial=0.0))
        hist.append(size)
        done = cut == 1.0 and size <= max(tol * total, 1e-8)
        F = flow(eta, True)
        say(verbose, f"  TSD static shape: iteration {it}, largest change of the local incidence "
                     f"{np.degrees(size):.3g} deg, CL = {solver.mean_flow.CL:.4f}")
        if done:
            converged = True
            break
        slow = len(hist) > 1 and size > REFRESH * hist[-2]
        if cut < 1.0 or slow:
            Q0, qd = tangent()
    if converged and np.any(eta):
        qd = tangent()[1]                                  # about the final flow: is the equilibrium stable?
    y, z, tw = _shape(solver, funcs, eta)
    return StaticShape(q, eta, y, z, tw, len(hist), converged, qd, CL_rigid, float(solver.mean_flow.CL), hist)
