"""Dynamic control-law synthesis on a FLAAP state space: LQR, Kalman filter, LQG and H-infinity state feedback.

Headless and additive: no route, no config key, no file output.  Every function takes a
:class:`flaap.timedomain.StateSpace` (for example ``ASEModel.plant(V, gust=False)``) and returns plain
numbers, matrices or a :class:`StateSpace` that plugs into :func:`flaap.ase.feedback` / :func:`flaap.ase.connect`.

Plant and conventions
---------------------
The plant is ``x' = A x + B u + ...``, ``y = C x + D u`` with named inputs / outputs.  ``control_inputs`` (names)
selects the columns of ``B`` (and ``D``) that the law drives; ``None`` means every input.  The other inputs
(gust, external commands) are left to the caller.  ``outputs`` (names) selects the measured rows of ``C``.

* Control law ``u = -K x`` (state feedback).  The minus sign is part of the definition of ``K``: the closed loop
  is ``x' = (A - B K) x``.  The controllers returned by :func:`lqg` already contain the minus sign, so
  :func:`flaap.ase.feedback` (positive interconnection, "the sign is in the controller") closes the loop as it is.
* The loop is broken at the plant input (the actuator command): the loop transfer is ``L(s) = -K_c(s) G(s)``
  with ``G`` from ``u`` to ``y`` and ``K_c`` the controller, exactly as in :mod:`flaap.ase`.
* Time dependence is ``e^{st}``; stable means ``Re(s) < 0``.  Units are those of the plant: weights ``Q``
  and ``R`` carry the units of ``x'x`` and ``u'u`` of the cost ``J = int (x'Qx + 2 x'N u + u'Ru) dt``.

LQR
---
``lqr(plant, Q, R, N)`` solves ``A'P + PA - (PB + N) R^-1 (B'P + N') + Q = 0`` (``scipy.linalg.solve_continuous_are``)
and returns ``K = R^-1 (B'P + N')``.  Needs ``R > 0``, ``[[Q, N], [N', R]] >= 0`` and ``(A, B)`` stabilizable;
an unobservable mode of ``Q`` on the imaginary axis makes the stabilising solution not exist.  An unstable
plant is fine (the gain stabilises it).

Kalman filter and LQG
---------------------
Process noise enters as ``x' = A x + B u + G w`` with ``E[w w'] = W`` (``G`` is the identity when
``noise_inputs`` is ``None``, else the selected columns of ``B``, so ``W`` is then n_w x n_w) and measurement
noise ``y = C x + D u + v`` with ``E[v v'] = V > 0``.  The estimator is
``xh' = A xh + B u + L (y - C xh - D u)`` with ``L = P C' V^-1`` and ``P`` from the dual Riccati equation;
needs ``(C, A)`` detectable.  :func:`lqg` returns the controller ``u = -K xh`` as a StateSpace with
``A_c = A - B K - L C + L D K``, ``B_c = L``, ``C_c = -K``, ``D_c = 0`` (inputs = measured outputs, outputs =
control inputs, states ``est:<state>``).  Separation principle: closed-loop poles = eig(A - BK) U eig(A - LC).

H-infinity state feedback
-------------------------
Plant ``x' = A x + Bw w + B u``, ``z = Cz x + Dzu u`` (full information, static ``u = -K x``).
Assumptions (checked, refused with an :class:`flaap.errors.InputError` that names the field):

* ``D_zw = 0`` (no direct disturbance-to-performance term, "D11 = 0");
* ``Dzu`` of full column rank, so ``R = Dzu' Dzu > 0`` (the control must be penalised in ``z``: add rows
  ``[0, rho I]``); the general cross term ``Dzu' Cz != 0`` is handled explicitly, no normalisation is needed;
* ``(A, B)`` stabilizable; no unobservable mode of ``(Cz_bar, A_bar)`` on the imaginary axis
  (with ``A_bar = A - B R^-1 Dzu' Cz``, ``Cz_bar'Cz_bar = Cz'(I - Dzu R^-1 Dzu')Cz``), else no finite gamma exists;
* ``Bw`` not zero.

For a level ``gamma`` the Riccati equation
``A_bar' X + X A_bar - X (B R^-1 B' - Bw Bw'/gamma^2) X + Cz'(I - Dzu R^-1 Dzu') Cz = 0``
is solved by the stable invariant subspace of its Hamiltonian; ``gamma`` is feasible if the stabilising ``X``
exists, ``X >= 0`` and ``A - B K`` is stable, with ``K = R^-1 (B' X + Dzu' Cz)``.  Then
``||T_zw||_inf < gamma`` (Doyle-Glover-Khargonekar-Francis).  Static state feedback attains the optimal level of
the full-information problem.  ``gamma=None`` bisects (log scale) to ``gamma_opt`` within ``tol`` (relative,
default 0.5 %) and returns the feasible upper end of the bracket, so ``gamma_opt <= gamma <= (1 + tol) gamma_opt``;
for an unstable plant the optimum is an infimum that the gain only approaches (``K`` grows without bound as
``gamma -> gamma_opt``), so pass ``gamma = 1.05 gamma_opt`` or so for a usable gain; the reported ``norm`` is an independent evaluation of ``||T_zw||_inf`` by :func:`hinf_norm` on the closed loop.

No experimental or other-code reference exists for this module in the repository; it is checked against analytic
identities and internal consistency only (``validation/90_control_synthesis``).
"""
from __future__ import annotations

from dataclasses import dataclass
from typing import NamedTuple

import numpy as np
import scipy.linalg as sla

from .errors import InputError
from .timedomain import StateSpace

__all__ = [
    "LQRResult", "KalmanResult", "LQGDesign", "HinfResult",
    "lqr", "kalman", "lqg", "lqg_design", "hinf_state_feedback",
    "closed_loop_poles", "hinf_norm", "output_weight", "is_stabilizable", "is_detectable",
]


# ======================================================================
# validation helpers
# ======================================================================
def _err(msg: str, field: str, hint: str | None = None) -> InputError:
    return InputError(msg, field_name=field, hint=hint)


def _check_plant(plant, field: str = "plant"):
    if not isinstance(plant, StateSpace):
        raise _err(f"{field} must be a flaap StateSpace, got {type(plant).__name__}", field,
                   "Build it with flaap.ase.ss(...) or ASEModel.plant(V)")
    if plant.n == 0:
        raise _err("the plant has no states; nothing to synthesise", field)
    for nm in ("A", "B", "C", "D"):
        if not np.all(np.isfinite(getattr(plant, nm))):
            raise _err(f"plant matrix {nm} holds a NaN or infinity", field)


def _names_idx(plant: StateSpace, names, kind: str, field: str) -> list:
    avail = list(plant.inputs if kind == "inputs" else plant.outputs)
    if names is None:
        return list(range(len(avail)))
    names = [names] if isinstance(names, str) else list(names)
    if not names:
        raise _err(f"{field} is empty", field, f"Choose from {avail}")
    bad = [n for n in names if n not in avail]
    if bad:
        raise _err(f"{field}: {bad} is not a plant {kind[:-1]} (the plant has {avail})", field,
                   f"{field}=[{', '.join(repr(a) for a in avail[:3])}]")
    if len(set(names)) != len(names):
        raise _err(f"{field} lists a name twice: {names}", field)
    return [avail.index(n) for n in names]


def _square(M, n: int, name: str, sym: bool = True) -> np.ndarray:
    M = np.asarray(M, float)
    if M.ndim == 0:
        M = M * np.eye(n)
    elif M.ndim == 1:
        if M.size != n:
            raise _err(f"{name} has {M.size} entries, expected {n} (a diagonal)", name)
        M = np.diag(M)
    if M.shape != (n, n):
        raise _err(f"{name} must be {n} x {n}, got {M.shape[0]} x {M.shape[1] if M.ndim > 1 else 1}", name)
    if not np.all(np.isfinite(M)):
        raise _err(f"{name} holds a NaN or infinity", name)
    if sym:
        if np.max(np.abs(M - M.T)) > 1e-9 * max(1.0, np.max(np.abs(M))):
            raise _err(f"{name} is not symmetric", name, "Use 0.5 (M + M.T)")
        M = 0.5 * (M + M.T)
    return M


def _psd(M, name: str, strict: bool, tol: float = 1e-10) -> None:
    ev = np.linalg.eigvalsh(M)
    scale = max(1.0, float(np.max(np.abs(ev))))
    lim = tol * scale
    if strict and ev.min() <= lim:
        raise _err(f"{name} must be positive definite (smallest eigenvalue {ev.min():.3g})", name,
                   "Give every input / measurement a positive weight")
    if not strict and ev.min() < -lim:
        raise _err(f"{name} must be positive semi-definite (smallest eigenvalue {ev.min():.3g})", name)


def _marginal_or_unstable(lam, tol: float = 1e-9):
    return [l for l in lam if l.real >= -tol * max(1.0, abs(l))]


def is_stabilizable(A, B, tol: float = 1e-9) -> bool:
    """Stabilizability by the PBH test on the unstable subspace.

    A unitary Schur form puts the eigenvalues with ``Re >= 0`` (up to ``tol``) in the leading block ``T11``;
    ``(A, B)`` is stabilizable iff ``rank [lambda I - T11, B1] = k`` for each of them, with ``B1`` the matching rows
    of ``Z' B``.  Working on that block only keeps the test independent of the scaling of the stable states
    (aerodynamic lag states, actuator states)."""
    A, B = np.atleast_2d(np.asarray(A, float)), np.atleast_2d(np.asarray(B, float))
    T, Z, k = sla.schur(A.astype(complex), output="complex",
                        sort=lambda x: x.real >= -tol * max(1.0, abs(x)))
    if k == 0:
        return True
    T11, B1 = T[:k, :k], (Z.conj().T @ B)[:k]
    scale = np.linalg.norm(T11, 2) + np.linalg.norm(B1, 2) + 1e-300
    for lam in np.diag(T11):
        sv = np.linalg.svd(np.hstack([lam * np.eye(k) - T11, B1]), compute_uv=False)
        if sv[-1] < 1e-8 * scale:
            return False
    return True


def is_detectable(A, C, tol: float = 1e-9) -> bool:
    """Detectability: stabilizability of ``(A', C')`` (see :func:`is_stabilizable`)."""
    return is_stabilizable(np.asarray(A, float).T, np.asarray(C, float).T, tol)


def output_weight(plant: StateSpace, weights, outputs=None) -> np.ndarray:
    """State weight ``Q = C_s' W C_s`` that penalises plant outputs ``y_s`` (names ``outputs``) with the weights
    ``W`` (scalar, vector = diagonal, or matrix); only valid for ``D = 0`` on those rows."""
    _check_plant(plant)
    io = _names_idx(plant, outputs, "outputs", "outputs")
    Cs = plant.C[io]
    W = _square(weights, len(io), "weights")
    return Cs.T @ W @ Cs


# ======================================================================
# LQR / Kalman
# ======================================================================
class LQRResult(NamedTuple):
    """``u = -K x``; ``P`` the Riccati solution (cost-to-go ``x'Px``); ``poles`` = eig(A - B K)."""
    K: np.ndarray
    P: np.ndarray
    poles: np.ndarray


class KalmanResult(NamedTuple):
    """Estimator ``xh' = A xh + B u + L (y - C xh - D u)``; ``P`` the error covariance; ``poles`` = eig(A - L C)."""
    L: np.ndarray
    P: np.ndarray
    poles: np.ndarray


def _are(A, B, Q, R, S, who: str, field: str) -> np.ndarray:
    try:
        P = sla.solve_continuous_are(A, B, Q, R, s=S)
    except (np.linalg.LinAlgError, ValueError) as exc:
        raise _err(f"{who}: the Riccati equation has no stabilising solution ({exc}); typically a mode on the "
                   "imaginary axis that the weight does not see, or the pair is not stabilizable / detectable",
                   field, "Weight the marginal state (add it to Q or W) or add control / measurement") from exc
    if not np.all(np.isfinite(P)):
        raise _err(f"{who}: the Riccati solution is not finite", field)
    return 0.5 * (P + P.T)


def lqr(plant: StateSpace, Q, R, N=None, control_inputs=None) -> LQRResult:
    """Continuous LQR for ``J = int (x'Qx + 2 x'Nu + u'Ru) dt``; ``u = -K x`` with ``K = R^-1 (B'P + N')``.

    ``Q`` n x n (or scalar / diagonal vector), ``R`` m x m (or scalar / vector), ``N`` n x m or ``None``.
    Returns ``(K, P, poles)`` with the closed-loop poles ``eig(A - B K)``.  Raises
    :class:`~flaap.errors.InputError` for non-stabilizable ``(A, B)``, ``R <= 0`` or ``Q`` not >= 0."""
    _check_plant(plant)
    ic = _names_idx(plant, control_inputs, "inputs", "control_inputs")
    A, B = plant.A, plant.B[:, ic]
    n, m = A.shape[0], B.shape[1]
    Qm, Rm = _square(Q, n, "Q"), _square(R, m, "R")
    _psd(Rm, "R", strict=True)
    if N is None:
        Nm = np.zeros((n, m))
        _psd(Qm, "Q", strict=False)
    else:
        Nm = np.asarray(N, float)
        if Nm.shape != (n, m):
            raise _err(f"N must be {n} x {m}, got {Nm.shape}", "N")
        _psd(np.block([[Qm, Nm], [Nm.T, Rm]]), "[[Q, N], [N', R]]", strict=False)
    if not is_stabilizable(A, B):
        raise _err("(A, B) is not stabilizable: an unstable or marginal mode cannot be reached by the control "
                   "inputs", "control_inputs", "Add a control input that acts on the unstable mode")
    P = _are(A, B, Qm, Rm, Nm, "lqr", "Q")
    K = np.linalg.solve(Rm, B.T @ P + Nm.T)
    return LQRResult(K, P, np.linalg.eigvals(A - B @ K))


def kalman(plant: StateSpace, W, V, noise_inputs=None, control_inputs=None, outputs=None) -> KalmanResult:
    """Steady-state Kalman filter gain ``L = P C' V^-1`` (see the module docstring for ``W``, ``V``).

    ``noise_inputs`` (names) are the plant inputs that carry process noise (``G = B[:, noise_inputs]``);
    ``None`` means ``G = I`` and ``W`` n x n.  ``outputs`` are the measured outputs.  ``control_inputs`` only
    matters for the controller built by :func:`lqg` (the known input ``u`` does not change ``L``)."""
    _check_plant(plant)
    io = _names_idx(plant, outputs, "outputs", "outputs")
    A, C = plant.A, plant.C[io]
    n, p = A.shape[0], C.shape[0]
    if noise_inputs is None:
        G = np.eye(n)
    else:
        G = plant.B[:, _names_idx(plant, noise_inputs, "inputs", "noise_inputs")]
    Wm, Vm = _square(W, G.shape[1], "W"), _square(V, p, "V")
    _psd(Wm, "W", strict=False)
    _psd(Vm, "V", strict=True)
    if not is_detectable(A, C):
        raise _err("(C, A) is not detectable: an unstable or marginal mode is not seen by the measured outputs",
                   "outputs", "Measure an output that depends on the unstable mode")
    P = _are(A.T, C.T, G @ Wm @ G.T, Vm, np.zeros((n, p)), "kalman", "W")
    L = np.linalg.solve(Vm, C @ P).T
    return KalmanResult(L, P, np.linalg.eigvals(A - L @ C))


@dataclass
class LQGDesign:
    """Result of :func:`lqg_design`: ``controller`` (StateSpace), gains and Riccati solutions."""
    controller: StateSpace
    K: np.ndarray
    L: np.ndarray
    P_lqr: np.ndarray
    P_kalman: np.ndarray
    lqr_poles: np.ndarray
    kalman_poles: np.ndarray


def lqg_design(plant: StateSpace, Q, R, W, V, control_inputs=None, noise_inputs=None, outputs=None,
               N=None) -> LQGDesign:
    """LQR + Kalman filter combined into an output-feedback controller (see the module docstring)."""
    _check_plant(plant)
    ic = _names_idx(plant, control_inputs, "inputs", "control_inputs")
    io = _names_idx(plant, outputs, "outputs", "outputs")
    lq = lqr(plant, Q, R, N, control_inputs)
    kf = kalman(plant, W, V, noise_inputs, control_inputs, outputs)
    A, B, C, Du = plant.A, plant.B[:, ic], plant.C[io], plant.D[io][:, ic]
    K, L = lq.K, kf.L
    Ac = A - B @ K - L @ C + L @ Du @ K
    ctrl = StateSpace(Ac, L.copy(), -K.copy(), np.zeros((len(ic), len(io))),
                      [f"est:{s}" for s in plant.states] if len(plant.states) == plant.n
                      else [f"est:x{i + 1}" for i in range(plant.n)],
                      [plant.outputs[i] for i in io], [plant.inputs[i] for i in ic])
    return LQGDesign(ctrl, K, L, lq.P, kf.P, lq.poles, kf.poles)


def lqg(plant: StateSpace, Q, R, W, V, control_inputs=None, noise_inputs=None, outputs=None, N=None) -> StateSpace:
    """LQG output-feedback controller as a StateSpace: inputs = measured outputs, outputs = control inputs.

    ``u = -K xh`` is inside the controller, so ``flaap.ase.feedback(plant, controller)`` closes the loop.  Use
    :func:`lqg_design` to get ``K``, ``L`` and the Riccati solutions as well."""
    return lqg_design(plant, Q, R, W, V, control_inputs, noise_inputs, outputs, N).controller


def closed_loop_poles(plant: StateSpace, controller: StateSpace | None = None, K=None,
                      control_inputs=None) -> np.ndarray:
    """Eigenvalues of the closed loop: a dynamic ``controller`` closed by signal names
    (:func:`flaap.ase.feedback`), or a static state-feedback gain ``K`` (``u = -K x``, ``eig(A - B K)``).
    Sorted by real part (largest first)."""
    _check_plant(plant)
    if (controller is None) == (K is None):
        raise _err("give exactly one of controller and K", "controller")
    if K is not None:
        ic = _names_idx(plant, control_inputs, "inputs", "control_inputs")
        K = np.atleast_2d(np.asarray(K, float))
        if K.shape != (len(ic), plant.n):
            raise _err(f"K must be {len(ic)} x {plant.n}, got {K.shape}", "K")
        lam = np.linalg.eigvals(plant.A - plant.B[:, ic] @ K)
    else:
        from .ase import feedback
        try:
            lam = np.linalg.eigvals(feedback(plant, controller).A)
        except ValueError as exc:
            raise _err(f"cannot close the loop: {exc}", "controller",
                       "The controller inputs / outputs must carry plant output / input names") from exc
    return lam[np.argsort(-lam.real)]


# ======================================================================
# H-infinity norm
# ======================================================================
def _sigma_max(sys: StateSpace, w, io, ii) -> np.ndarray:
    H = sys.freq_response(w, inputs=[sys.inputs[i] for i in ii], outputs=[sys.outputs[i] for i in io])
    return np.linalg.svd(H, compute_uv=False)[:, 0]


def _hamiltonian_has_imag(A, B, C, D, gamma: float, tol: float = 1e-8) -> bool:
    """``gamma <= ||G||_inf`` iff the Hamiltonian of the bounded-real lemma has an imaginary-axis eigenvalue."""
    m = B.shape[1]
    R = gamma ** 2 * np.eye(m) - D.T @ D
    if np.linalg.eigvalsh(R).min() <= 0:
        return True
    Ri = np.linalg.inv(R)
    Ah = A + B @ Ri @ D.T @ C
    H = np.block([[Ah, B @ Ri @ B.T], [-C.T @ (np.eye(C.shape[0]) + D @ Ri @ D.T) @ C, -Ah.T]])
    lam = np.linalg.eigvals(H)
    return bool(np.any(np.abs(lam.real) < tol * np.maximum(1.0, np.abs(lam))))


def hinf_norm(sys: StateSpace, inputs=None, outputs=None, method: str = "grid", tol: float = 1e-8):
    """``(norm, omega_peak)``: H-infinity norm ``sup_w sigma_max(G(iw))`` of a stable ``sys`` (selected named
    ``inputs`` / ``outputs``; default all).  ``inf`` for a system with a pole on or right of the imaginary axis.

    ``method='grid'`` (default): sigma_max on a log grid refined round the lightly damped poles
    (:func:`flaap.ase.frequency_grid`), plus w = 0 and the high-frequency ``sigma_max(D)``; the three largest local
    peaks are polished by golden-section search (relative tolerance ``tol`` in w).
    ``method='hamiltonian'``: bisection on the bounded-real Hamiltonian (independent of any frequency grid),
    bracketed from the grid value; relative tolerance ``tol``."""
    if not isinstance(sys, StateSpace):
        raise _err("hinf_norm needs a StateSpace", "sys")
    io = _names_idx(sys, outputs, "outputs", "outputs")
    ii = _names_idx(sys, inputs, "inputs", "inputs")
    A, B, C, D = sys.A, sys.B[:, ii], sys.C[io], sys.D[io][:, ii]
    sig_d = float(np.linalg.svd(D, compute_uv=False)[0]) if D.size else 0.0
    if sys.n == 0:
        return sig_d, np.inf
    lam = np.linalg.eigvals(A)
    if np.any(lam.real >= -1e-12 * np.maximum(1.0, np.abs(lam))):
        return np.inf, float(np.abs(lam[np.argmax(lam.real)].imag))
    sub = StateSpace(A, B, C, D, sys.states, [sys.inputs[i] for i in ii], [sys.outputs[i] for i in io])
    mag = np.abs(lam)
    from .ase import frequency_grid
    wmin, wmax = 1e-3 * mag.min(), 1e3 * mag.max()
    w = np.unique(np.r_[0.0, frequency_grid(A, wmin, wmax, n=1500, dense=300)])
    s = _sigma_max(sub, w, range(len(io)), range(len(ii)))
    best, wbest = float(s.max()), float(w[int(np.argmax(s))])
    pk = [j for j in range(1, len(w) - 1) if s[j] >= s[j - 1] and s[j] >= s[j + 1]]
    if s[0] >= s[1]:
        pk.append(0)
    pk = sorted(pk, key=lambda j: -s[j])[:3]
    gr = (np.sqrt(5.0) - 1.0) / 2.0
    f = lambda x: float(_sigma_max(sub, np.array([x]), range(len(io)), range(len(ii)))[0])  # noqa: E731
    for j in pk:
        a, b = w[max(j - 1, 0)], w[min(j + 1, len(w) - 1)]
        if b <= a:
            continue
        c, d = b - gr * (b - a), a + gr * (b - a)
        fc, fd = f(c), f(d)
        for _ in range(200):
            if (b - a) <= tol * max(abs(a) + abs(b), 1e-30):
                break
            if fc > fd:
                b, d, fd = d, c, fc
                c = b - gr * (b - a)
                fc = f(c)
            else:
                a, c, fc = c, d, fd
                d = a + gr * (b - a)
                fd = f(d)
        x = 0.5 * (a + b)
        fx = f(x)
        if fx > best:
            best, wbest = fx, float(x)
    best = max(best, sig_d)
    if method == "grid":
        return best, wbest
    if method != "hamiltonian":
        raise _err(f"method must be 'grid' or 'hamiltonian', got {method!r}", "method")
    lo, hi = best * (1.0 - 1e-9), best * 1.05 + 1e-30
    while _hamiltonian_has_imag(A, B, C, D, hi):
        hi *= 1.5
        if hi > 1e12 * max(best, 1e-30):
            break
    for _ in range(200):
        if hi - lo <= tol * hi:
            break
        mid = 0.5 * (lo + hi)
        if _hamiltonian_has_imag(A, B, C, D, mid):
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi), wbest


# ======================================================================
# H-infinity state feedback
# ======================================================================
class HinfResult(NamedTuple):
    """H-infinity state feedback ``u = -K x``.

    ``gamma``: the level used (feasible; within ``tol`` above ``gamma_opt`` when it was searched);
    ``gamma_lower``: an infeasible level just below it (``gamma_opt`` lies in ``(gamma_lower, gamma]``);
    ``X``: Riccati solution; ``poles`` = eig(A - B K); ``norm``: ``||T_zw||_inf`` of the closed loop measured
    by :func:`hinf_norm` (independent of the Riccati equation); ``w_peak`` its frequency;
    ``closed_loop``: StateSpace w -> z of the closed loop."""
    gamma: float
    gamma_lower: float
    K: np.ndarray
    X: np.ndarray
    poles: np.ndarray
    norm: float
    w_peak: float
    closed_loop: StateSpace


def _hinf_riccati(Abar, B, Bw, R, Qbar, gamma: float):
    """Stabilising ``X`` of ``Abar'X + X Abar - X S X + Qbar = 0``, ``S = B R^-1 B' - Bw Bw'/gamma^2``, or
    ``None`` when it does not exist (Hamiltonian eigenvalue on the axis, singular ``U1``, ``X`` not PSD)."""
    n = Abar.shape[0]
    S = B @ np.linalg.solve(R, B.T) - Bw @ Bw.T / gamma ** 2
    H = np.block([[Abar, -S], [-Qbar, -Abar.T]])
    lam = np.linalg.eigvals(H)
    if np.any(np.abs(lam.real) < 1e-9 * np.maximum(1.0, np.abs(lam))):
        return None
    T, Z, sdim = sla.schur(H, output="real", sort="lhp")
    if sdim != n:
        return None
    U1, U2 = Z[:n, :n], Z[n:, :n]
    if np.linalg.cond(U1) > 1e13:
        return None
    X = np.linalg.solve(U1.T, U2.T).T
    if np.max(np.abs(X - X.T)) > 1e-6 * max(1.0, np.max(np.abs(X))):
        return None
    X = 0.5 * (X + X.T)
    if np.linalg.eigvalsh(X).min() < -1e-9 * max(1.0, np.max(np.abs(X))):
        return None
    return X


def hinf_state_feedback(plant: StateSpace, Bw, Cz, Dzu=None, gamma: float | None = None,
                        control_inputs=None, tol: float = 5e-3, gamma_max: float = 1e9) -> HinfResult:
    """Full-information H-infinity state feedback ``u = -K x`` (assumptions in the module docstring).

    ``plant.A`` and ``plant.B[:, control_inputs]`` give ``A`` and ``B``.  ``Bw`` is n x n_w, or a list of plant
    input names whose columns of ``B`` are the disturbance directions (they must not be control inputs).
    ``Cz`` is n_z x n and ``Dzu`` n_z x m (``D_zw = 0``).  ``gamma=None`` finds ``gamma_opt`` to ``tol`` by
    bisection; a given ``gamma`` must be feasible (the error then reports ``gamma_opt``)."""
    _check_plant(plant)
    ic = _names_idx(plant, control_inputs, "inputs", "control_inputs")
    A, B = plant.A, plant.B[:, ic]
    n, m = A.shape[0], B.shape[1]
    if isinstance(Bw, (list, tuple)) and Bw and all(isinstance(x, str) for x in Bw) or isinstance(Bw, str):
        iw = _names_idx(plant, Bw, "inputs", "Bw")
        if set(iw) & set(ic):
            raise _err("Bw names a control input; disturbance and control inputs must differ", "Bw")
        Bw = plant.B[:, iw]
    Bw = np.asarray(Bw, float)
    if Bw.ndim == 1:
        Bw = Bw.reshape(n, 1)
    if Bw.ndim != 2 or Bw.shape[0] != n:
        raise _err(f"Bw must have {n} rows, got shape {Bw.shape}", "Bw")
    if not np.all(np.isfinite(Bw)) or np.linalg.norm(Bw) == 0.0:
        raise _err("Bw is zero or not finite: there is no disturbance to attenuate (gamma_opt = 0)", "Bw")
    Cz = np.atleast_2d(np.asarray(Cz, float))
    if Cz.ndim != 2 or Cz.shape[1] != n:
        raise _err(f"Cz must have {n} columns, got shape {Cz.shape}", "Cz")
    nz = Cz.shape[0]
    if Dzu is None:
        raise _err("Dzu is required: the control must be penalised in z (Dzu of full column rank), otherwise the "
                   "problem is singular", "Dzu", "Add rows [0, rho*I] to Cz / Dzu")
    Dzu = np.asarray(Dzu, float).reshape(nz, m) if np.size(Dzu) == nz * m else None
    if Dzu is None:
        raise _err(f"Dzu must be {nz} x {m}", "Dzu")
    if not np.all(np.isfinite(Cz)) or not np.all(np.isfinite(Dzu)):
        raise _err("Cz or Dzu holds a NaN or infinity", "Cz")
    R = Dzu.T @ Dzu
    if np.linalg.eigvalsh(R).min() <= 1e-12 * max(1.0, np.linalg.eigvalsh(R).max()):
        raise _err("Dzu does not have full column rank (Dzu'Dzu is singular): the problem is singular (control not "
                   "penalised in z)", "Dzu", "Append rows [0, rho*I] to Cz / Dzu so that every control is penalised")
    if not is_stabilizable(A, B):
        raise _err("(A, B) is not stabilizable: an unstable or marginal mode cannot be reached by the control "
                   "inputs, so no finite H-infinity gain exists", "control_inputs",
                   "Add a control input that acts on the unstable mode")
    Ri = np.linalg.inv(R)
    Abar = A - B @ Ri @ Dzu.T @ Cz
    Qbar = Cz.T @ (np.eye(nz) - Dzu @ Ri @ Dzu.T) @ Cz
    Qbar = 0.5 * (Qbar + Qbar.T)

    def solve(g):
        return _hinf_riccati(Abar, B, Bw, R, Qbar, g)

    # bracket gamma_opt
    hi = 1.0
    while solve(hi) is None:
        hi *= 2.0
        if hi > gamma_max:
            raise _err(f"no finite gamma up to {gamma_max:g} makes the Riccati equation solvable: a mode of "
                       "(Cz, A) on the imaginary axis is not observable from z (add its state to Cz), or the "
                       "problem is ill-scaled", "Cz", "Penalise the marginal state in Cz")
    lo = hi
    for _ in range(80):
        lo = 0.5 * lo
        if solve(lo) is None:
            break
    else:
        lo = 0.0                         # feasible down to ~1e-24: the disturbance is rejected completely
    if gamma is not None:
        gamma = float(gamma)
        if not np.isfinite(gamma) or gamma <= 0:
            raise _err("gamma must be positive and finite", "gamma")
        if solve(gamma) is None:
            for _ in range(200):          # tighten the estimate of gamma_opt for the message
                if hi - lo <= tol * hi:
                    break
                mid = np.sqrt(hi * lo) if lo > 0 else 0.5 * hi
                if solve(mid) is None:
                    lo = mid
                else:
                    hi = mid
            raise _err(f"gamma = {gamma:g} is not achievable by state feedback: gamma_opt is about {hi:.6g}", "gamma",
                       f"Use gamma >= {hi:.6g} or leave gamma out to use the optimum")
        g_hi, g_lo = gamma, float('nan')
    else:
        for _ in range(300):
            if hi - lo <= tol * hi:
                break
            mid = np.sqrt(hi * lo) if lo > 0 else 0.5 * hi
            if solve(mid) is None:
                lo = mid
            else:
                hi = mid
        g_hi, g_lo = hi, lo
    X = solve(g_hi)
    K = Ri @ (B.T @ X + Dzu.T @ Cz)
    Acl = A - B @ K
    poles = np.linalg.eigvals(Acl)
    if np.any(poles.real >= 0):
        raise _err("internal check failed: the H-infinity gain does not stabilise the loop (ill-conditioned "
                   "Riccati solution)", "gamma", "Raise gamma by a few percent")
    cl = StateSpace(Acl, Bw, Cz - Dzu @ K, np.zeros((nz, Bw.shape[1])), list(plant.states),
                    [f"w{i + 1}" for i in range(Bw.shape[1])], [f"z{i + 1}" for i in range(nz)])
    nrm, wpk = hinf_norm(cl)
    return HinfResult(float(g_hi), float(g_lo), K, X, poles, float(nrm), float(wpk), cl)
