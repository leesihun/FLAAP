"""Time-domain maneuver loads of a flexible aircraft.

The structural model combines rigid-body modes (plunge, pitch, roll) with
elastic modes through the *full* FE mass matrix (fixed-root elastic modes
+ rigid modes is the classical "attached-modes" model; free-free elastic
modes are handled the same way, the rigid/elastic mass coupling simply
vanishes).  Aerodynamics: the RFA state-space model of
:mod:`flaap.timedomain` with the control surfaces as prescribed inputs.

Linear perturbation about 1-g level flight:

* plunge ``z`` (up) and pitch ``theta`` (nose up) are inertial
  displacements; the angle of attack follows from the normalwash of the
  pitch mode (``alpha = theta - z'/V``) - short-period dynamics,
* the incremental load factor is ``dn_z = z'' / g`` of the centre of gravity,
* station loads are incremental (add the 1-g trim loads from
  :mod:`flaap.trim` for totals).

Pitch maneuvers of 14 CFR 25.331(c) / CS 25.331(c):

``(c)(1)`` abrupt (unchecked) pitch control displacement at V_A (route mode ``abrupt``: a step input),
``(c)(2)`` checked maneuver between V_A and V_D (:func:`checked_pitch_maneuver`): the sinusoidal input of
(c)(2)(i), scaled down by (ii), the held input of (iii) when the limit is not reached at the maximum
available deflection, the time window of (v), nose-up to the positive limit and nose-down to 0 g.
Paragraph (c)(2)(iv) (system inputs such as a stick pusher) is not modelled.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from .errors import InputError
from .structures.modal import rigid_body_shapes
from .timedomain import cg_translation
from .trim import G0


@dataclass
class FlexibleAircraft:
    """Generalized structural matrices of rigid + elastic modes."""

    M: np.ndarray
    K: np.ndarray
    C: np.ndarray
    shapes: np.ndarray           # (Nn, 6, ns)
    names: list[str]
    nodes: np.ndarray
    fe: object = None
    n_rigid: int = 0
    extra: dict = field(default_factory=dict)
    node_ids: np.ndarray | None = None   # original grid ids (Nastran import), for spline sets

    @property
    def ns(self) -> int:
        return self.M.shape[0]

    def dof_vectors(self):
        return self.shapes.reshape(-1, self.ns)

    def select(self, idx) -> "FlexibleAircraft":
        """The model restricted to the motions ``idx`` (0-based; body motions first)."""
        idx = [int(i) for i in np.atleast_1d(idx)]
        cut, extra, body = np.ix_(idx, idx), dict(self.extra), [i for i in idx if i < self.n_rigid]
        ax = extra.get("body_axes")
        if ax:
            extra["body_axes"] = dict(ax, kinds=[ax["kinds"][i] for i in body],
                                      body_mass=np.asarray(ax["body_mass"], float)[np.ix_(body, body)].tolist())
        return FlexibleAircraft(self.M[cut], self.K[cut], self.C[cut], self.shapes[:, :, idx],
                                [self.names[i] for i in idx], self.nodes, self.fe, len(body), extra, self.node_ids)


# body-axis motions: index into [ux, uy, uz, rx, ry, rz] of a rigid displacement about the reference point
BODY_MOTIONS = {"surge": 0, "lateral": 1, "plunge": 2, "roll": 3, "pitch": 4, "yaw": 5}


def rigid_transform(nodes, ref) -> np.ndarray:
    """(Nn, 6, 6) nodal DOFs of the six unit rigid motions [ux, uy, uz, rx, ry, rz] about ``ref``
    (``u = t + theta x (r - ref)``; ``ry`` > 0 = nose up, ``rx`` > 0 = right wing up)."""
    d = np.asarray(nodes, float) - np.asarray(ref, float)
    T = np.zeros((d.shape[0], 6, 6))
    T[:, [0, 1, 2, 3, 4, 5], [0, 1, 2, 3, 4, 5]] = 1.0
    x, y, z = d.T
    T[:, 0, 4], T[:, 0, 5] = z, -y
    T[:, 1, 3], T[:, 1, 5] = -z, x
    T[:, 2, 3], T[:, 2, 4] = y, -x
    return T


def body_axes_model(modal, kinds=("plunge", "pitch"), ref=None, rigid_hz: float = 0.5,
                    shapes: str = "ideal", log=print) -> FlexibleAircraft:
    """Free-free modal model (rigid + elastic modes, e.g. Nastran SOL 103 with ``rigid_modes``) ->
    body-axis rigid DOFs + elastic modes.

    The rigid-body modes (``f < rigid_hz``) are fitted, node by node, with the six rigid motions about
    ``ref`` (least squares, ``Phi_r = T R``); the rigid-body mass matrix about ``ref`` follows from their
    generalized masses, ``M6 = R^-T diag(m_r) R^-1`` (mass, CG and inertia are logged - a check of the
    imported model).  Each body DOF in ``kinds`` (plunge, pitch, roll, surge, lateral, yaw) is the
    combination ``c`` of rigid modes with ``R c = e_kind``; its mass is ``c^T diag(m_r) c`` (exact, as
    the rigid modes are mass-orthonormal to the elastic ones).  ``shapes``: ``ideal`` uses the exact
    rigid motion ``T e`` as the mode shape (default; immune to non-rigid noise in imported rigid modes),
    ``modes`` the combination ``Phi_r c`` of the imported shapes.  ``ref`` defaults to the CG found from
    the rigid modes (needs all six).  The result feeds the maneuver / trim / gust routes like the demo
    aircraft (``alpha = theta - z'/V``, ``n_z = 1 + z''/g`` at ``ref``).
    """
    if isinstance(modal, FlexibleAircraft):
        raise InputError(f"this structure is a free aircraft already ({', '.join(modal.names[:modal.n_rigid])}); its motions "
                         "cannot be chosen.", field_name="rigid_body_axes",
                         hint="Remove the rigid_body_axes line, or use a structure file with rigid-body modes.")
    f = np.asarray(modal.freq_hz, float)
    ir, ie = np.where(f < rigid_hz)[0], np.where(f >= rigid_hz)[0]
    if ir.size == 0:
        raise InputError(f"the model has no rigid-body modes (none of its {f.size} modes is below {rigid_hz:g} Hz), "
                         "so it cannot move as a free aircraft.", field_name="rigid_body_axes",
                         hint="Remove the rigid_body_axes line for a clamped model, or use a free-free model "
                              "(rigid-body modes in the file; the limit is rigid_hz).",
                         caused_by="CFG-STRUCT-006")
    kinds = [str(k) for k in kinds]
    bad = [k for k in kinds if k not in BODY_MOTIONS]
    if bad:
        raise InputError(f"unknown rigid-body motion {', '.join(bad)}; use {', '.join(BODY_MOTIONS)}.",
                         field_name="rigid_body_axes", hint="rigid_body_axes plunge, pitch",
                         caused_by="CFG-VALUE-001")
    nodes = np.asarray(modal.nodes, float)
    Phi = modal.shapes[:, :, ir].reshape(-1, ir.size)
    mr = np.asarray(modal.gen_mass, float)[ir]

    # DOFs that no mode moves at all (constrained or not carried by the structural model, e.g. the rotations of
    # the wing grids of a GENEL / flexibility model, which only has T3 there) say nothing about the rigid motion:
    # they are left out of the fit, otherwise a rigid roll of such a model never fits (rx = 1 against 0).
    live = np.abs(modal.shapes).reshape(-1, modal.shapes.shape[2]).max(axis=1) > 0.0
    if live.all():
        live = np.ones(live.size, bool)

    def fit(p):
        A = rigid_transform(nodes, p).reshape(-1, 6)
        R = np.linalg.lstsq(A[live], Phi[live], rcond=None)[0]
        return A, R, float(np.linalg.norm(A[live] @ R - Phi[live]) / np.linalg.norm(Phi[live]))

    def mass6(R):
        """Rigid-body mass matrix about the fit point on the motions spanned by the rigid modes."""
        Cs = np.linalg.lstsq(R, np.eye(6), rcond=None)[0]
        span = np.linalg.norm(R @ Cs - np.eye(6), axis=0) < 1e-3
        return Cs.T @ np.diag(mr) @ Cs, span

    p0 = nodes.mean(0) if ref is None else np.asarray(ref, float)
    A, R, res = fit(p0)
    info = {"n_rigid_modes": int(ir.size), "rigid_fit_residual": res}
    M6, span = mass6(R)
    tr = [i for i in range(3) if span[i]]
    if tr:
        m = float(M6[tr[0], tr[0]])
        # translation-rotation coupling -m [c x]: (row, col, sign) pairs giving each CG component
        pairs = {0: ((1, 5, 1), (2, 4, -1)), 1: ((2, 3, 1), (0, 5, -1)), 2: ((0, 4, 1), (1, 3, -1))}
        cg = p0.copy()
        known = np.zeros(3, bool)
        for c, cand in pairs.items():
            for i, j, s in cand:
                if span[i] and span[j]:
                    cg[c] = p0[c] + s * M6[i, j] / m
                    known[c] = True
                    break
        if ref is None:
            # A CG component the rigid modes cannot fix (y of a half model: no surge / plunge with roll) goes on
            # the symmetry plane, not on the mean of the nodes: a roll axis off y = 0 is not a motion of a half
            # model (it would need plunge), and rotations about the other axes do not depend on it.  x stays at the
            # mean of the nodes: on a straight beam without twist a pitch about another x is a plunge as well.
            cg[1:][~known[1:]] = 0.0
            p0 = cg
            A, R, res = fit(p0)
            info["rigid_fit_residual"] = res
            M6, span = mass6(R)
        rot = {3: "Ixx", 4: "Iyy", 5: "Izz"}
        inert = {nm_: float(M6[i, i]) for i, nm_ in rot.items() if span[i]}
        if span[3] and span[5]:
            inert["Ixz"] = float(-M6[3, 5])
        info.update(mass=m, cg=cg.tolist(), cg_known=known.tolist(), spanned=[k for k, i in BODY_MOTIONS.items()
                                                                              if span[i]], **inert)
        about = "CG" if ref is None else f"ref {np.round(p0, 5).tolist()}"
        log(f"  rigid-body properties from {ir.size} rigid modes: mass {m:.6g}, CG "
            f"{[round(float(x), 5) if k else None for x, k in zip(cg, known)]}, inertia about {about}: "
            + ", ".join(f"{k} {x:.5g}" for k, x in inert.items()))
    elif ref is None:
        raise InputError("rigid_body_axes: the rigid modes contain no translation - give rigid_body_ref",
                         field_name="rigid_body_ref", hint="rigid_body_ref x, y, z")
    log(f"  rigid modes vs exact rigid motion about {np.round(p0, 5).tolist()}: relative residual {res:.2e}")
    E = np.zeros((6, len(kinds)))
    for j, k in enumerate(kinds):
        E[BODY_MOTIONS[k], j] = 1.0
    Cc = np.linalg.lstsq(R, E, rcond=None)[0]                      # (nr, nk)
    miss = np.linalg.norm(R @ Cc - E, axis=0)
    for k, e in zip(kinds, miss):
        if e > 1e-3:
            have = [n for n, i in BODY_MOTIONS.items() if span[i]]
            why = ("the supports of the structure hold it along x: release x there (SPC set of a Nastran deck) to use the "
                   "force equation along the flight path" if k == "surge" else
                   "a half model has only the symmetric (or antisymmetric) rigid motions")
            raise InputError(f"rigid_body_axes: motion {k!r} is not spanned by the rigid modes (error {e:.2e}); {why}",
                             field_name="rigid_body_axes",
                             hint=("rigid_body_axes " + ", ".join(have)) if have else
                             "the structure has no rigid modes that fit; check rigid_modes / SUPORT")
    Mb = Cc.T @ np.diag(mr) @ Cc
    if shapes == "ideal":
        Sb = (rigid_transform(nodes, p0) @ E)                      # (Nn, 6, nk)
    elif shapes == "modes":
        Sb = (Phi @ Cc).reshape(nodes.shape[0], 6, -1)
    else:
        raise ValueError(f"rigid_body_shapes {shapes!r}: use ideal or modes")
    me, we = np.asarray(modal.gen_mass, float)[ie], np.asarray(modal.omega, float)[ie]
    ze = np.asarray(modal.damping, float)[ie]
    nb, n = len(kinds), len(kinds) + ie.size
    M, K, C = np.zeros((n, n)), np.zeros((n, n)), np.zeros((n, n))
    M[:nb, :nb] = Mb
    M[nb:, nb:] = np.diag(me)
    K[nb:, nb:] = np.diag(me * we ** 2)
    C[nb:, nb:] = np.diag(2 * ze * we * me)
    vis = getattr(modal, "viscous", None)                         # physical dampers of the deck (B_hh)
    if vis is not None:
        C[nb:, nb:] += vis[np.ix_(ie, ie)]
        C[:nb, :nb] += Cc.T @ vis[np.ix_(ir, ir)] @ Cc            # body DOF = rigid modes combined by Cc
        C[:nb, nb:] += Cc.T @ vis[np.ix_(ir, ie)]
        C[nb:, :nb] += vis[np.ix_(ie, ir)] @ Cc
    lab = list(modal.labels) if modal.labels else [f"mode {i + 1}" for i in range(f.size)]
    names = kinds + [lab[i] for i in ie]
    info.update(ref=p0.tolist(), body_mass=Mb.tolist(), kinds=kinds, shapes=shapes)
    return FlexibleAircraft(M, K, C, np.concatenate([Sb, modal.shapes[:, :, ie]], axis=2), names, nodes,
                            None, nb, {"body_axes": info}, getattr(modal, "node_ids", None))


def body_mass_matrix(body_mass: dict, ref) -> np.ndarray:
    """6 x 6 rigid-body mass about ``ref`` on ``[ux, uy, uz, rx, ry, rz]`` of a lumped body
    ``{'m', 'x', 'y', 'z', 'Ixx', 'Iyy', 'Izz', 'Ixz'}`` (see :func:`flexible_aircraft`)."""
    ref = np.asarray(ref, float)
    m = float(body_mass.get("m", 0.0))
    r = np.array([float(body_mass.get(c, ref[i])) for i, c in enumerate("xyz")])
    T = rigid_transform(r[None, :], ref)[0]                      # u = T q at the body cg
    M6 = m * T[:3].T @ T[:3]
    Ixz = float(body_mass.get("Ixz", 0.0))
    M6[3:, 3:] += np.array([[body_mass.get("Ixx", 0.0), 0.0, -Ixz],
                            [0.0, body_mass.get("Iyy", 0.0), 0.0],
                            [-Ixz, 0.0, body_mass.get("Izz", 0.0)]], float)
    return M6


def flexible_aircraft(elastic, ref, kinds=("plunge", "pitch"), body_mass: dict | None = None,
                      damping: float | None = None) -> FlexibleAircraft:
    """Combine rigid modes about ``ref`` with the elastic modes of ``elastic``.

    ``body_mass``: lumped rigid-body mass added to the rigid modes,
    ``{'m': kg, 'x': cg x, 'y': cg y, 'z': cg z, 'Ixx', 'Iyy', 'Izz', 'Ixz': inertia about its own cg}``
    (for a half model give half values; a missing coordinate defaults to the reference point, a missing
    inertia to 0).  The body is a rigid point mass at ``r`` = (x, y, z) plus its own inertia, so about ``ref``
    with ``d = r - ref`` its 6 x 6 mass on ``[ux, uy, uz, rx, ry, rz]`` is
    ``m T^T T + diag(0, I_cg)`` with ``u = T q = t + theta x d`` (:func:`rigid_transform`): e.g. pitch inertia
    ``Iyy + m (dx^2 + dz^2)``, plunge-pitch ``-m dx``, surge-pitch ``+m dz``, plunge-roll ``+m dy``; the
    entries of the motions in ``kinds`` are added.
    """
    fe = elastic.fe
    if fe is None:
        raise ValueError("elastic ModalModel must carry its FE model")
    ref = np.asarray(ref, float)
    R = rigid_body_shapes(fe.nodes, ref, kinds).reshape(-1, len(kinds))
    E = elastic.dof_vectors()
    Phi = np.hstack([R, E])
    M = np.asarray(Phi.T @ (fe.M @ Phi))
    K = np.asarray(Phi.T @ (fe.K @ Phi))
    nr = len(kinds)
    K[:nr, :] = 0.0
    K[:, :nr] = 0.0
    if body_mass:
        M6 = body_mass_matrix(body_mass, ref)
        ix = [BODY_MOTIONS[k] for k in kinds]
        M[:nr, :nr] += M6[np.ix_(ix, ix)]
    C = np.zeros_like(M)
    zeta = elastic.damping if damping is None else np.full(elastic.nmodes, damping)
    C[nr:, nr:] = np.diag(2 * zeta * elastic.omega * elastic.gen_mass)
    names = list(kinds) + (list(elastic.labels) if elastic.labels else
                           [f"mode{i + 1}" for i in range(elastic.nmodes)])
    shapes = Phi.reshape(fe.nodes.shape[0], 6, -1)
    ids = getattr(elastic, "node_ids", None)           # deck ids, when the modal model has the same nodes as the FE
    if ids is not None and not (len(ids) == fe.nodes.shape[0] and np.allclose(np.asarray(elastic.nodes), fe.nodes)):
        ids = None
    return FlexibleAircraft(M, K, C, shapes, names, fe.nodes, fe, nr, {}, ids)


# ----------------------------------------------------------------------
# control inputs
# ----------------------------------------------------------------------
def checked_times(omega: float, hold: float | None = None):
    """``(t1, t2, t_max)`` of the checked input: ``t1 = pi / (2 w)``, ``t2 = t1 + hold``,
    ``t_max = t2 + pi / w`` (= ``3 pi / (2 w)`` without hold, 25.331(c)(2)(i) and (iii))."""
    t1 = 0.5 * np.pi / omega
    t2 = t1 + (float(hold) if hold else 0.0)
    return t1, t2, t2 + np.pi / omega


def checked_pitch_input(t, omega: float, amp: float = 1.0, return_to_neutral: bool = True,
                        hold: float | None = None, reverse_limit: float | None = None):
    """25.331(c)(2) checked control input and its two derivatives.

    ``amp`` = delta_1 (signed: its sign is the initial direction).  Without ``hold``:
    ``delta = amp sin(w t)`` for ``0 <= t <= t_max = 3 pi / (2 w)`` ((c)(2)(i)); with ``hold`` = Delta t the
    input of (c)(2)(iii): ``amp sin(w t)`` to ``t1 = pi / (2 w)``, ``amp`` to ``t2 = t1 + Delta t``, then
    ``amp sin(w (t + t1 - t2))`` to ``t_max = t2 + pi / w``.  ``reverse_limit`` (>= 0): the deflection in the
    reverse direction is truncated at this magnitude (the maximum available displacement there).  After
    ``t_max`` the input returns linearly to neutral in ``pi / (2 w)`` (``return_to_neutral``) or is held;
    25.331(c)(2)(v)(C) does not count loads after ``t_max``.
    """
    t = np.asarray(t, float)
    t1, t2, tmax = checked_times(omega, hold)
    ph = np.where(t <= t1, t, np.where(t <= t2, t1, t + t1 - t2))      # phase time of the sine
    on = t <= tmax
    d = amp * np.sin(omega * ph)
    dd = np.where((t > t1) & (t <= t2), 0.0, amp * omega * np.cos(omega * ph))
    if reverse_limit is not None and amp != 0.0:
        s = np.sign(amp)
        cut = s * d < -abs(reverse_limit)
        d = np.where(cut, -s * abs(reverse_limit), d)
        dd = np.where(cut, 0.0, dd)
    d_end = float(amp * np.sin(omega * (tmax + t1 - t2)))
    if reverse_limit is not None and amp != 0.0 and np.sign(amp) * d_end < -abs(reverse_limit):
        d_end = -np.sign(amp) * abs(reverse_limit)
    d = np.where(on, d, d_end)
    dd = np.where(on, dd, 0.0)
    if return_to_neutral:
        tr = 0.5 * np.pi / omega
        ret = (t > tmax) & (t <= tmax + tr)
        d = np.where(ret, d_end * (1 - (t - tmax) / tr), np.where(t > tmax + tr, 0.0, d))
        dd = np.where(ret, -d_end / tr, dd)
    ddd = np.gradient(dd, t)
    return d, dd, ddd


def abrupt_input(t, amp: float = 1.0, t_ramp: float = 0.1, t_hold: float | None = None):
    """Unchecked (c)(1) control input: ramp to ``amp`` in ``t_ramp`` and hold."""
    t = np.asarray(t, float)
    d = amp * np.clip(t / t_ramp, 0, 1)
    if t_hold is not None:
        d = np.where(t > t_ramp + t_hold, amp * np.clip(1 - (t - t_ramp - t_hold) / t_ramp, 0, 1), d)
    dd = np.gradient(d, t)
    ddd = np.gradient(dd, t)
    return d, dd, ddd


def command_input(t, table, actuator=None):
    """Control deflection from a piecewise-linear command ``table`` [(t_i, delta_i), ...] (held at the
    last value; zero before the first point), optionally through the actuator
    ``a0 / (s^3 + a2 s^2 + a1 s + a0)`` given as ``actuator = (a0, a1, a2)`` (ZAERO ACTU convention).

    Returns ``(delta, delta', delta'')``: with an actuator they are its states (smooth), without one the
    command and its finite-difference derivatives.
    """
    t = np.asarray(t, float)
    tab = np.asarray(table, float).reshape(-1, 2)
    if np.any(np.diff(tab[:, 0]) < 0):
        raise ValueError("command_table: times must not decrease")
    c = np.interp(t, tab[:, 0], tab[:, 1], left=0.0 if tab[0, 0] > t[0] else tab[0, 1], right=tab[-1, 1])
    return sampled_input(t, np.where(t < tab[0, 0], 0.0, c), actuator)


def sampled_input(t, c, actuator=None):
    """``(delta, delta', delta'')`` of a control that follows the command ``c`` [rad] sampled at the times ``t``, through
    ``actuator`` as in :func:`command_input`."""
    if actuator is None:
        dd = np.gradient(c, t)
        return c, dd, np.gradient(dd, t)
    from scipy.signal import lsim
    a0, a1, a2 = (float(a) for a in actuator)
    A = np.array([[0.0, 1.0, 0.0], [0.0, 0.0, 1.0], [-a0, -a1, -a2]])
    B = np.array([[0.0], [0.0], [a0]])
    _, _, x = lsim((A, B, np.eye(3), np.zeros((3, 1))), c, t)
    return x[:, 0], x[:, 1], x[:, 2]


def cg_acceleration(system, outputs, mode: str = "plunge") -> np.ndarray | None:
    """Weights of the outputs ``etadd:<mode>`` in the acceleration of the centre of gravity along the free translation
    ``mode`` (:func:`flaap.timedomain.cg_translation`); None when the model has no such mode."""
    outputs = list(outputs)
    if f"etadd:{mode}" not in outputs:
        return None
    names = list(system.names[:len(system.M)])
    c = np.zeros(len(outputs))
    for n, x in zip(names, cg_translation(system.M, names.index(mode))):
        if x and f"etadd:{n}" in outputs:
            c[outputs.index(f"etadd:{n}")] = x
    return c


def flight_states(r: "ManeuverResult", V: float, system=None) -> dict:
    """Rigid-body flight states of a body-axis maneuver result (all incremental about the trim), signs of the rigid
    modes: ``alpha = theta - z'/V`` [rad], pitch rate ``q`` [rad/s], pitch attitude ``theta`` [rad] (nose up); bank angle
    ``phi`` [rad] and roll rate ``p`` (right wing up); yaw angle ``psi`` and yaw rate ``r`` (nose left); sideslip
    ``beta = psi + y'/V`` (wind from the right); ``n_y`` side acceleration / g (to the right), as an accelerometer measures it: at the
    centre of gravity with ``system`` (its mass matrix), else at the reference point."""
    out = {}
    if "eta:pitch" in r.labels:
        th = r.series("eta:pitch")
        out["theta"] = th
        out["q"] = r.series("etad:pitch")
        out["alpha"] = th - (r.series("etad:plunge") / V if "etad:plunge" in r.labels else 0.0)
    if "eta:roll" in r.labels:
        # roll: bank angle phi (rad, right wing up positive, as the rigid mode) and roll rate p = dphi/dt (rad/s)
        out["phi"] = r.series("eta:roll")
        out["p"] = r.series("etad:roll")
    if "eta:yaw" in r.labels:
        out["psi"] = r.series("eta:yaw")
        out["r"] = r.series("etad:yaw")
    if "eta:yaw" in r.labels or "etad:lateral" in r.labels:
        out["beta"] = (out["psi"] if "psi" in out else 0.0) + (r.series("etad:lateral") / V if "etad:lateral" in r.labels
                                                               else 0.0)
    if "etadd:lateral" in r.labels:
        out["n_y"] = (r.series("etadd:lateral") if system is None
                      else r.y @ cg_acceleration(system, r.labels, "lateral")) / G0
    return out


def short_period(system, V: float, rho: float):
    """Short-period root ``(wn, zeta, lambda)`` of the state space.

    Among the oscillatory roots, the one whose displacement eigenvector
    is dominated by the rigid-body modes (largest rigid fraction of
    ``|eta|``; ties broken by pitch participation) - the elastic and
    aerodynamic-lag roots have little rigid content.
    """
    ss = system.state_space(V, rho, gust=False, outputs=False)
    lam, vec = np.linalg.eig(ss.A)
    ns = system.ns
    nr = getattr(system, "n_rigid", None)
    if nr is None:
        nr = sum(1 for n in system.names[:ns] if n in ("plunge", "pitch", "roll", "yaw", "lateral", "surge"))
    ip = system.names.index("pitch")
    best, score = None, -1.0
    for l, v in zip(lam, vec.T):
        if l.imag <= 1e-6:
            continue
        eta = v[:ns]
        nrm = np.linalg.norm(eta)
        if nrm == 0:
            continue
        rigid = np.linalg.norm(eta[:max(nr, ip + 1)]) / nrm
        sc = rigid + 1e-3 * abs(eta[ip]) / nrm
        if sc > score:
            best, score = l, sc
    lam0 = best if best is not None else lam[np.argmax(lam.real)]
    wn = abs(lam0)
    return wn, -lam0.real / wn, lam0


@dataclass
class ManeuverResult:
    t: np.ndarray
    y: np.ndarray
    labels: list[str]
    delta: np.ndarray
    nz: np.ndarray
    scale: float = 1.0
    info: dict = field(default_factory=dict)
    deltas: dict = field(default_factory=dict)               # {control: rotation [rad]}, ``delta`` is the first

    def series(self, name):
        return self.y[:, self.labels.index(name)]

    def peak(self, name):
        s = self.series(name)
        return float(s.max()), float(s.min())


def start_state(ss, i: int, d0: float, dd0: float) -> np.ndarray:
    """State just after a control motion that starts from rest with the deflection ``d0`` and the rate ``dd0`` at its first
    sample.  The jump of the rate is an impulse ``dd0`` of the acceleration input (control inertia and apparent mass); a jump
    of the deflection is an impulse of the rate and a doublet of the acceleration.  Samples of the inputs cannot hold them,
    so they go into the initial state (their feed-through at the instant t = 0 is not part of the response)."""
    B = ss.B
    return B[:, i + 2] * dd0 + (B[:, i + 1] + ss.A @ B[:, i + 2]) * d0


def simulate_control(system, V: float, rho: float, control: str, d, dd, ddd, t,
                     g: float = G0) -> ManeuverResult:
    """Response to the motion ``d, dd, ddd`` (rotation [rad], rate, acceleration at the times ``t``) of one control."""
    return simulate_controls(system, V, rho, {control: (d, dd, ddd)}, t, g)


def simulate_controls(system, V: float, rho: float, motions: dict, t, g: float = G0) -> ManeuverResult:
    """Response to several control motions at once: ``motions`` = {control: (delta, delta', delta'')}."""
    ss = system.state_space(V, rho, gust=False)
    u = np.zeros((t.size, len(ss.inputs)))
    x0 = np.zeros(ss.A.shape[0])
    for control, (d, dd, ddd) in motions.items():
        i = ss.inputs.index(control)
        u[:, i], u[:, i + 1], u[:, i + 2] = d, dd, ddd
        x0 = x0 + start_state(ss, i, float(d[0]), float(dd[0]))
    y, _ = ss.simulate(t, u, x0=x0)
    # restrained (clamped) structure: no rigid plunge, so no load factor; n_z stays 1
    up = cg_acceleration(system, ss.outputs)
    nz = np.ones(np.asarray(t).size) if up is None else 1.0 + y @ up / g
    deltas = {c: m[0] for c, m in motions.items()}
    return ManeuverResult(t, y, list(ss.outputs), next(iter(deltas.values())), nz, deltas=deltas)


class DirectManeuver:
    """Response to a given control motion on the tabulated GAFs by the discrete Fourier transform: no rational
    approximation of the aerodynamic forces.

    ``[-w^2 M + i w C + K - q Q(k)] eta = [q Q_c(k) + w^2 M_c] delta`` (:func:`flaap.freqresp.solve`) on the lines
    ``2 pi / T``.  The control motion goes back to zero smoothly after the record and the period ``T`` is long enough for
    the slowest decaying root to fall to ``DECAY`` before the motion repeats.  Rigid-body displacements and rates (unbounded
    at 0 Hz) are integrated from their accelerations.  The upper third of the lines is faded out (a kinked control motion has
    acceleration impulses, which no finite set of lines resolves).  The rational state space ``ss`` only sizes the period, the
    window and the step.  Needs an aircraft that is stable at this speed; rigid-body integrators are fine.
    ``control`` is one name or a list of names (:meth:`run` then takes {name: motion})."""

    DECAY = 1e-4
    T_MAX = 240.0

    def __init__(self, system, V: float, rho: float, table, control, t_end: float, *, dt: float = 0.005,
                 interp: str = "cubic"):
        self.system, self.V, self.rho, self.table = system, float(V), float(rho), table
        self.controls = [control] if isinstance(control, str) else list(control)
        self.interp, self.t_end, self.dt_out = interp, float(t_end), float(dt)
        ss = system.state_space(V, rho, gust=False)
        self.outputs = list(ss.outputs)
        first = list(self.outputs)
        lam = ss.eig()
        unst = lam[(lam.real > 1e-6 * np.maximum(np.abs(lam), 1.0))
                   & ((np.abs(lam.imag) > 1e-3) | (lam.real * self.t_end > 0.1))]
        if unst.size:
            raise ValueError(f"The aircraft is unstable at V = {V:g} m/s (root {unst[0]:.4g} 1/s), so the Fourier "
                             "transform of its response does not exist.")
        osc = lam[np.abs(lam.imag) > 1e-3]
        sig = float(np.min(-osc.real)) if osc.size else np.inf
        need = np.log(1.0 / self.DECAY) / sig if sig > 0 else np.inf
        self.t_back = 0.8 * self.t_end                       # length of the return to zero after the record
        room = self.t_end + self.t_back
        self.T = room + min(max(need, room), max(self.T_MAX - room, room))
        self.note = "" if need <= self.T - room else (
            f"the slowest root decays by exp(-{sig * (self.T - room):.3g}) only before the motion repeats "
            f"(period {self.T:.4g} s)")
        wmax = max(float(np.max(np.abs(lam.imag))) if lam.size else 1.0, 1e-3)
        self.sub = max(1, int(np.ceil(self.dt_out * 2.0 * wmax / np.pi)))      # the lines reach twice the highest root
        self.dt = self.dt_out / self.sub
        self.n = int(np.ceil(self.T / self.dt))
        self.n += self.n % 2
        self.T = self.n * self.dt
        self.om = 2 * np.pi / self.T * np.arange(self.n // 2 + 1)
        self.H = {}
        for c in self.controls:
            self.outputs = list(first)
            self.H[c] = self._frf(ss.inputs.index(c) // 3)

    def _frf(self, ic: int):
        from .freqresp import group_response, solve
        sy = self.system
        ns = sy.ns
        names = list(sy.names[:ns])
        K = np.atleast_2d(np.asarray(sy.K, float))
        self.rigid = [m for j, m in enumerate(names) if abs(K[j, j]) < 1e-9 * max(abs(np.diag(K)).max(), 1e-30)]
        om = self.om.copy()
        om[0] = 1e-3 * om[1]                                 # limit of the 0 Hz line
        nc = max(int(sy.nc), 1)
        d = np.zeros((om.size, nc), complex)
        d[:, ic] = 1.0
        cols = ns + np.arange(nc)
        bank, Ks = sy.bank_pair(), np.array(sy.K, float)
        if bank:                                             # weight along the wing of the banked aircraft
            Ks[:, bank[1]] += sy.bank_gravity * np.asarray(sy.M, float)[:, bank[0]]
        res = solve(sy.M, Ks, sy.C, om, table=self.table, V=self.V, rho=self.rho, interp=self.interp, delta=d,
                    ctrl_cols=cols, M_ctrl=sy.M_ctrl)
        if res.singular.any():
            raise ValueError(f"The frequency response is singular at {om[np.argmax(res.singular)] / (2 * np.pi):.4g} Hz.")
        self.k_max_line = float(res.k.max())
        col = {}
        for j, m in enumerate(names):
            e = res.eta[:, j]
            col[f"eta:{m}"], col[f"etad:{m}"], col[f"etadd:{m}"] = e, 1j * om * e, -om * om * e
        side = 0.0
        if bank:
            side = sy.bank_gravity * res.eta[:, bank[1]]
            col["etadd:lateral"] = col["etadd:lateral"] + side
        for grp in sy.groups:
            y = group_response(grp, res, V=self.V, rho=self.rho, g=0.0, interp=self.interp, bref=float(self.table.bref),
                               mach=float(self.table.mach), ctrl_cols=cols,
                               kind="force" if getattr(grp, "elastic", True) else "disp")
            if bank and getattr(grp, "inertia", None) is not None:
                y = y + side[:, None] * np.asarray(grp.inertia)[None, :, bank[0]]
            col.update({lab: y[:, r] for r, lab in enumerate(grp.labels)})
        self.outputs = [x for x in self.outputs if x in col]
        H = np.stack([col[x] for x in self.outputs], axis=1)
        H[0] = H[0].real
        top = om[-1]
        fade = np.where(om > top * 2 / 3, 0.5 * (1 + np.cos(np.pi * (om - top * 2 / 3) / (top / 3))), 1.0)
        return H * fade[:, None]

    def run(self, motion, g: float = G0) -> ManeuverResult:
        """``motion(t)`` gives the control rotation [rad] (first item when it returns a tuple) at the times ``t``; several
        controls: {name: motion}."""
        from scipy.integrate import cumulative_trapezoid as cum
        t = np.arange(self.n) * self.dt
        s = np.clip((t - self.t_end) / self.t_back, 0.0, 1.0)
        deltas, Y = {}, 0.0
        for c, m in (motion if isinstance(motion, dict) else {self.controls[0]: motion}).items():
            d = m(t)
            deltas[c] = d = np.asarray(d[0] if isinstance(d, tuple) else d, float)
            Y = Y + self.H[c] * np.fft.rfft(d * 0.5 * (1 + np.cos(np.pi * s)))[:, None]
        y = np.fft.irfft(Y, self.n, axis=0)
        bank = self.system.bank_pair() and "eta:roll" in self.outputs
        for r in sorted(self.rigid, key=lambda r: r == "lateral"):       # from rest; the side motion needs the bank angle
            a = f"etadd:{r}"
            if a in self.outputs:
                acc = y[:, self.outputs.index(a)]
                if bank and r == "lateral":                              # y'' = a - g phi
                    acc = acc - self.system.bank_gravity * y[:, self.outputs.index("eta:roll")]
                vel = cum(acc, t, initial=0.0)
                for lab, x in ((f"etad:{r}", vel), (f"eta:{r}", cum(vel, t, initial=0.0))):
                    if lab in self.outputs:
                        y[:, self.outputs.index(lab)] = x
        k = np.arange(0, int(round(self.t_end / self.dt_out)) + 1) * self.sub
        t, y, deltas = t[k], y[k], {c: x[k] for c, x in deltas.items()}
        up = cg_acceleration(self.system, self.outputs)
        nz = np.ones(t.size) if up is None else 1.0 + y @ up / g
        return ManeuverResult(t, y, list(self.outputs), next(iter(deltas.values())), nz, deltas=deltas)


# 14 CFR 25.331(c)(2), quoted from https://www.law.cornell.edu/cfr/text/14/25.331 (amended through
# Amdt. 25-141, 79 FR 73466, Dec. 11, 2014; fetched 2026-12-05).  EASA CS 25.331(c)(2) (Easy Access Rules for
# Large Aeroplanes (CS-25), revision from January 2023, ED Decision 2016/010/R,
# https://www.easa.europa.eu/en/document-library/easy-access-rules/online-publications/easy-access-rules-large-aeroplanes-cs-25?page=15)
# has the same paragraphs with "cockpit" for "flight deck", "a limit load factor of 0" for "of 0g",
# "scaled down in amplitude to the extent just necessary" in (ii), and the same formulas.
CFR_25_331_C2 = """\
(2) Checked maneuver between V A and V D. Nose-up checked pitching maneuvers must be analyzed in which the
positive limit load factor prescribed in § 25.337 is achieved. As a separate condition, nose-down checked pitching
maneuvers must be analyzed in which a limit load factor of 0g is achieved. In defining the airplane loads, the
flight deck pitch control motions described in paragraphs (c)(2)(i) through (iv) of this section must be used:
(i) The airplane is assumed to be flying in steady level flight at any speed between V A and V D and the flight
deck pitch control is moved in accordance with the following formula:
delta(t) = delta1 sin(omega t) for 0 <= t <= tmax
Where- delta1 = the maximum available displacement of the flight deck pitch control in the initial direction, as
limited by the control system stops, control surface stops, or by pilot effort in accordance with § 25.397(b);
delta(t) = the displacement of the flight deck pitch control as a function of time. In the initial direction,
delta(t) is limited to delta1. In the reverse direction, delta(t) may be truncated at the maximum available
displacement of the flight deck pitch control as limited by the control system stops, control surface stops, or
by pilot effort in accordance with 25.397(b); tmax = 3 pi / 2 omega; omega = the circular frequency
(radians/second) of the control deflection taken equal to the undamped natural frequency of the short period
rigid mode of the airplane, with active control system effects included where appropriate; but not less than:
omega = pi V / (2 V A) radians per second; Where V = the speed of the airplane at entry to the maneuver.
V A = the design maneuvering speed prescribed in § 25.335(c).
(ii) For nose-up pitching maneuvers, the complete flight deck pitch control displacement history may be scaled
down in amplitude to the extent necessary to ensure that the positive limit load factor prescribed in § 25.337
is not exceeded. For nose-down pitching maneuvers, the complete flight deck control displacement history may be
scaled down in amplitude to the extent necessary to ensure that the normal acceleration at the center of
gravity does not go below 0g.
(iii) In addition, for cases where the airplane response to the specified flight deck pitch control motion does
not achieve the prescribed limit load factors, then the following flight deck pitch control motion must be used:
delta(t) = delta1 sin(omega t) for 0 <= t <= t1
delta(t) = delta1 for t1 <= t <= t2
delta(t) = delta1 sin(omega [t + t1 - t2]) for t2 <= t <= tmax
Where- t1 = pi / 2 omega; t2 = t1 + Delta t; tmax = t2 + pi / omega; Delta t = the minimum period of time
necessary to allow the prescribed limit load factor to be achieved in the initial direction, but it need not
exceed five seconds
(iv) In cases where the flight deck pitch control motion may be affected by inputs from systems (for example, by
a stick pusher that can operate at high load factor as well as at 1g), then the effects of those systems shall
be taken into account.
(v) Airplane loads that occur beyond the following times need not be considered:
(A) For the nose-up pitching maneuver, the time at which the normal acceleration at the center of gravity goes
below 0g;
(B) For the nose-down pitching maneuver, the time at which the normal acceleration at the center of gravity goes
above the positive limit load factor prescribed in § 25.337;
(C) tmax."""

CHECKED_CASES = {
    "scaled_down": "25.331(c)(2)(ii): delta1 sin(w t) reaches the limit; amplitude scaled down to just reach it",
    "held_input": "25.331(c)(2)(iii): delta1 sin(w t) does not reach the limit; delta1 held for the minimum "
                  "Delta t that reaches it",
    "held_input_not_reached": "25.331(c)(2)(iii): the limit is not reached even with delta1 held for the "
                              "maximum Delta t (5 s); result is the response to that input",
    "scaled_no_delta_max": "no maximum control deflection given: the sine was scaled (up or down) to reach the "
                           "limit; delta1 and (iii) not checked",
}


def _march(Phi, G1, G2, u, dt, x0=None):
    """First-order-hold march from ``x0`` (default rest) with a cached discretisation (as :meth:`StateSpace.simulate`)."""
    x = np.zeros((u.shape[0], Phi.shape[0]))
    if x0 is not None:
        x[0] = x0
    du = np.diff(u, axis=0) / dt
    for k in range(u.shape[0] - 1):
        x[k + 1] = Phi @ x[k] + G1 @ u[k] + G2 @ du[k]
    return x


def checked_pitch_maneuver(system, V: float, rho: float, control: str, nz_limit: float = 2.5,
                           omega: float | None = None, V_A: float | None = None, dt: float | None = None,
                           g: float = G0, direction: str = "nose_up", delta_limits=None,
                           hold_max: float = 5.0) -> ManeuverResult:
    """Checked pitch maneuver of 14 CFR 25.331(c)(2) / CS 25.331(c)(2); the rule text is quoted in
    ``CFR_25_331_C2`` (source URLs above it).

    ``direction``: ``nose_up`` (to the positive limit load factor ``nz_limit``) or ``nose_down`` (to 0 g).
    The initial direction of a nose-up input is the control sign that gives a positive mean pitch rate over
    the first half sine.  ``omega`` defaults to the undamped natural frequency of the short-period root
    (:func:`short_period`) but not less than ``pi V / (2 V_A)`` (25.331(c)(2)(i)) when the design maneuvering
    speed ``V_A`` is given (same speed convention and density as ``V``, i.e. true airspeed); without ``V_A``
    the bound is not applied and a FlaapWarning says so.

    ``delta_limits = (min, max)`` [rad] are the available control deflections (stops): delta1 is the one in the
    initial direction, the other truncates the reverse direction.  Then

    * ``scaled_down`` ((ii)): the response to ``delta1 sin(w t)`` reaches the limit; the amplitude is scaled
      down until the peak load factor in the counted window equals it (when the (v) cut ends the window
      before the peak at delta1, the largest smaller amplitude that reaches the limit is used);
    * ``held_input`` ((iii)): it does not; delta1 is held for the smallest ``Delta t <= hold_max`` (5 s) that
      reaches the limit (scan with step <= 0.1 s, then bisection);
    * ``held_input_not_reached``: even ``hold_max`` does not reach it (FlaapWarning).

    Without ``delta_limits`` the amplitude is scaled up or down to reach the limit (``scaled_no_delta_max``,
    FlaapWarning).  Loads count until the first of ((v)): n_z below 0 g (nose-up), n_z above ``nz_limit``
    (nose-down), ``t_max``; the returned time history ends there.  ``result.info`` holds the case, omega and
    its bound, ``t1``, ``t2``, ``hold``, ``t_max``, ``t_cut`` and ``cut_reason`` (end of the window),
    ``t_peak`` / ``nz_peak`` of the governing load factor, delta1, the reverse limit and the amplitude used
    [rad].  ``result.scale`` = amplitude [rad].  25.331(c)(2)(iv) (inputs from systems such as a stick pusher)
    is not modelled.
    """
    from scipy.optimize import brentq
    from .notices import warn
    if direction not in ("nose_up", "nose_down"):
        raise ValueError(f"checked maneuver direction {direction!r}: use nose_up or nose_down")
    ss = system.state_space(V, rho, gust=False)
    if "etadd:plunge" not in ss.outputs:
        raise ValueError("checked maneuver: needs a free-flying aircraft (rigid plunge) for the load factor")
    w_sp = float(short_period(system, V, rho)[0])
    w_min = None if V_A is None else float(np.pi * V / (2.0 * V_A))
    if omega is None:
        omega = w_sp if w_min is None else max(w_sp, w_min)
        w_src = "short period" if (w_min is None or w_sp >= w_min) else "pi V / (2 V_A)"
    else:
        w_src = "given"
    omega = float(omega)
    if V_A is None:
        warn("Without the design maneuvering speed V_A the control moves at the short-period frequency of the "
             "aircraft; the lowest frequency allowed by CS-25.331(c)(2)(i), pi V / (2 V_A), was not checked.")
    dt = float(dt or min(0.005, 2 * np.pi / omega / 200))
    ic = ss.inputs.index(control)
    up = cg_acceleration(system, ss.outputs)
    Cz, Dz = up @ ss.C, up @ ss.D                       # acceleration of the centre of gravity
    Phi, G1, G2 = ss.discretize(dt)
    sdir = 1.0 if direction == "nose_up" else -1.0
    target = (nz_limit - 1.0) if direction == "nose_up" else 1.0          # nose-down: from 1 g to 0 g
    nz_bad = 0.0 if direction == "nose_up" else nz_limit

    def run(amp, hold, rev):
        tmax = checked_times(omega, hold)[2]
        t = np.arange(0.0, tmax + 0.5 * dt, dt)
        d, dd, ddd = checked_pitch_input(t, omega, amp, return_to_neutral=False, hold=hold, reverse_limit=rev)
        u = np.zeros((t.size, ss.B.shape[1]))
        u[:, ic], u[:, ic + 1], u[:, ic + 2] = d, dd, ddd
        return t, _march(Phi, G1, G2, u, dt, start_state(ss, ic, d[0], dd[0])), u, d

    def window(t, nz):
        """(samples counted by 25.331(c)(2)(v), end time, reason)."""
        bad = nz < nz_bad if direction == "nose_up" else nz > nz_bad
        if not bad.any():
            return t.size, float(t[-1]), "t_max"
        k = int(np.argmax(bad))
        why = "n_z below 0 g" if direction == "nose_up" else "n_z above the positive limit"
        if k == 0:                           # already beyond at t = 0 (feed-through of the input rate)
            return 1, float(t[0]), why
        tc = t[k - 1] + (t[k] - t[k - 1]) * (nz_bad - nz[k - 1]) / (nz[k] - nz[k - 1])
        return k, float(tc), why

    def peak(amp, hold=None, rev=None, full=False, cut=False):
        t, x, u, _ = run(amp, hold, rev)
        nz = 1.0 + (x @ Cz + u @ Dz) / g
        k, _, why = (t.size, None, "t_max") if full else window(t, nz)
        p = float(np.max(sdir * (nz[:k] - 1.0)))
        return (p, why != "t_max") if cut else p

    # initial direction of a nose-up input: positive mean pitch rate over the first half sine
    t, x, u, _ = run(1.0, None, None)
    if "etad:pitch" in ss.outputs:
        iq = ss.outputs.index("etad:pitch")
        h = t <= np.pi / omega + 1e-12
        q = x[h] @ ss.C[iq] + u[h] @ ss.D[iq]
        s_up = 1.0 if float(np.sum(0.5 * (q[1:] + q[:-1]) * np.diff(t[h]))) > 0 else -1.0
    else:
        dn = x @ Cz + u @ Dz
        s_up = float(np.sign(dn[np.argmax(np.abs(dn))])) or 1.0
    sgn = s_up if direction == "nose_up" else -s_up
    p1 = peak(sgn, full=True)
    if p1 <= 0:
        raise ValueError(f"checked maneuver {direction}: the {control} input gives no {direction} load factor")

    def solve_amp(a_hi, rev):
        """Amplitude a (<= a_hi) whose windowed peak equals the target; None if not reachable."""
        f = lambda a: peak(sgn * a, None, rev) - target
        a0 = target / p1 if a_hi is None else min(target / p1, a_hi)
        f0 = f(a0)
        if abs(f0) <= 1e-10 * target:
            return a0
        if f0 > 0:
            return brentq(f, 0.0, a0, xtol=1e-12 * a0, rtol=1e-12)
        hi = a0
        while True:                          # the window cut or the truncation lowered the peak: widen
            if (a_hi is not None and hi >= a_hi) or hi > 1e3 * a0:
                return None
            lo, hi = hi, (1.25 * hi if a_hi is None else min(1.25 * hi, a_hi))
            if f(hi) >= 0:
                return brentq(f, lo, hi, xtol=1e-12 * hi, rtol=1e-12)

    def is_root(a, rev):
        """The (v) cut makes the windowed peak jump with the amplitude: bisection may stop on such a jump,
        which is not a root (|f| stays large there)."""
        return a is not None and abs(peak(sgn * a, None, rev) - target) <= 1e-6 * target

    def largest_root(a_top, rev):
        """Largest amplitude <= a_top whose windowed peak equals the target (scan down, then bisection)."""
        f = lambda a_: peak(sgn * a_, None, rev) - target
        prev, f_prev = a_top, f(a_top)
        for a_try in a_top * np.geomspace(1.0, 1e-3, 61)[1:]:
            f_try = f(a_try)
            if (f_try >= 0) != (f_prev >= 0):
                r_ = brentq(f, a_try, prev, xtol=1e-12 * prev, rtol=1e-12)
                if is_root(r_, rev):
                    return r_
            prev, f_prev = a_try, f_try
        return None

    hold, rev, d1 = None, None, None
    if delta_limits is None:
        case = "scaled_no_delta_max"
        a = solve_amp(None, None)
        if not is_root(a, None):
            a = largest_root(10.0 * target / p1, None)
        if a is None:
            raise ValueError(f"checked maneuver {direction}: the limit load factor cannot be reached")
        warn(f"checked maneuver {direction}: no maximum control deflection (control_limits {control}, min, max) - "
             "the input was scaled up or down to reach the limit load factor; delta1 of 25.331(c)(2)(i) and the "
             "held input of (iii) were not checked")
    else:
        lo_l, hi_l = (float(v) for v in delta_limits)
        d1 = hi_l if sgn > 0 else -lo_l
        rev = max(-lo_l if sgn > 0 else hi_l, 0.0)
        if d1 <= 0:
            raise ValueError(f"checked maneuver {direction}: control_limits allow no {control} deflection in the "
                             f"initial direction ({'positive' if sgn > 0 else 'negative'})")
        p_d1, was_cut = peak(sgn * d1, None, rev, cut=True)
        a = None
        if p_d1 >= target and not was_cut:
            a = solve_amp(d1, rev)
            a = a if is_root(a, rev) else None
        if a is None and (was_cut or p_d1 >= target):
            # (v) ended the window at delta1: a smaller amplitude keeps a longer window and may still reach
            # the limit ((ii)); take the largest such amplitude
            a = largest_root(d1, rev)
        if a is not None:
            case = "scaled_down"
        else:
            a = d1
            fh = lambda h_: peak(sgn * d1, h_, rev) - target
            step = min(0.1, 0.25 * np.pi / omega)
            grid = np.linspace(0.0, hold_max, int(min(400, max(10, np.ceil(hold_max / step)))) + 1)
            hold, case = float(hold_max), "held_input_not_reached"
            for h0, h1 in zip(grid[:-1], grid[1:]):
                if fh(h1) >= 0:
                    hold, case = float(brentq(fh, h0, h1, xtol=1e-6)), "held_input"
                    break
    t, x, u, d = run(sgn * a, hold, rev)
    y = x @ ss.C.T + u @ ss.D.T
    nz = 1.0 + y @ up / g
    k, t_cut, why = window(t, nz)
    j = int(np.argmax(sdir * (nz[:k] - 1.0)))
    t1, t2, tmax = checked_times(omega, hold)
    t_cut = min(t_cut, tmax)
    if case == "held_input_not_reached":
        warn(f"checked maneuver {direction}: the limit load factor is not reached even with delta1 held for "
             f"{hold_max:g} s (25.331(c)(2)(iii)): peak n_z {nz[j]:.4g} instead of "
             f"{nz_limit if direction == 'nose_up' else 0.0:g}")
    info = {"direction": direction, "case": case, "rule": CHECKED_CASES[case],
            "omega": omega, "omega_source": w_src, "omega_short_period": w_sp, "omega_min": w_min,
            "V": float(V), "V_A": None if V_A is None else float(V_A),
            "frequency_bound": "applied" if V_A is not None else "not applied (no v_a)",
            "t1": float(t1), "t2": float(t2), "hold": float(hold or 0.0), "t_max": float(tmax),
            "t_cut": t_cut, "cut_reason": why, "t_peak": float(t[j]), "nz_peak": float(nz[j]),
            "nz_peak_kind": "max" if sdir > 0 else "min",
            "nz_peak_note": ("nz_peak = n_z at the governing extreme of this maneuver, t_peak = its time: the "
                             + ("maximum" if sdir > 0 else "minimum (the nose-down case aims at nz_target)")
                             + " of n_z over the loads window; the maximum / minimum over the window of the "
                             "other direction is peak_nz / min_nz of the result"),
            "nz_target": float(nz_limit if direction == "nose_up" else 0.0),
            "amplitude": float(sgn * a), "delta1": None if d1 is None else float(sgn * d1),
            "reverse_limit": None if rev is None else float(-sgn * rev),
            "reverse_truncated": bool(rev is not None and a > rev and np.any(sgn * d[:k] <= -rev * (1 - 1e-12))),
            "nose_up_sign": s_up, "dt": dt}
    return ManeuverResult(t[:k], y[:k], list(ss.outputs), d[:k], nz[:k], float(sgn * a), info, {control: d[:k]})
