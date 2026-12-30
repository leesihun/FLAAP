"""Transient aeroelastic response to prescribed nodal forces, and store-ejection loads.

Counterpart of ZAERO ELOADS and of MSC Nastran SOL 146 with DAREA / TLOAD: the flexible vehicle in
flight (or in vacuo) is loaded by force / moment time histories at structural nodes.

Equations (modal coordinates ``eta``, structural + rigid-body modes ``Phi``)::

    M eta'' + C eta' + K eta - q [A0 eta + (b/V) A1 eta' + (b/V)^2 A2 eta'' + sum_l A_(l+3) y_l]
        = Phi^T F(t) = sum_j (Phi_j^T d_j) f_j(t)

``q = rho V^2 / 2``; the aerodynamic part is the Roger RFA state space of
:class:`flaap.timedomain.AeroelasticSystem` (the construction is reused: each load is one more input
column ``Phi_j^T d_j`` of ``state_space(..., forces=)``).  ``d_j`` is the 6-component force / moment
pattern at node ``j`` and ``f_j(t)`` its history (:class:`LoadHistory`).  ``q = 0`` (``rfa=None`` or
``V = 0`` / ``rho = 0``) is the structural transient in vacuo.  On a symmetric half model the same
load acts on both halves.

Integration: the exact first-order-hold discretisation :meth:`flaap.timedomain.StateSpace.discretize`
(matrix exponential; the integrator of the gust and maneuver routes), applied segment by segment
between the breakpoints of the loads (starts, ends, kinks, table points) and the release times.  At
a breakpoint the step uses the right limit of the input at its start and the left limit at its end,
so steps, rectangular pulses, ramps, triangles and tables are integrated *exactly* at any ``dt``
(``dt`` only sets the output sampling); half-sine and 1-cos pulses are replaced by their chords
between the samples (error O(dt^2)).

Store release (:class:`Store`; several stores, each with its own release time).  A store is a rigid
mass ``M_s`` (6 x 6 at its c.g.: mass, inertia) carried at an attachment node; ``Phi_cg = R Phi_node``
is the mode-shape matrix transferred to the store c.g. (``u_cg = u + theta x r``).  The generalized
mass is piecewise constant::

    in_model = True  (the modal model contains the store):   M(t >= t_rel) = M - Phi_cg^T M_s Phi_cg
    in_model = False (clean modal model, store added):       M(t <  t_rel) = M + Phi_cg^T M_s Phi_cg

and at ``t_rel`` the store weight leaves the structure: a step force ``+ n_z g m_s`` along +z at the
store c.g. is added to the generalized forces (the response is the increment to the trimmed n_z
flight; z is taken as the vertical).  Each phase is integrated with its own state matrices.  Across
a release ``eta``, ``eta'`` and the aerodynamic lag states are continuous (displacement and velocity
continuity; no impulsive force acts): the generalized momentum ``M eta'`` drops by exactly
``Phi_cg^T M_s Phi_cg eta'`` -- the momentum the store carries away with the velocity it had on the
pylon -- so momentum is conserved for aircraft + store.  The ejector force is an ordinary load at
the pylon node(s) (the reaction on the aircraft), which should start at the release time: before
it the force is internal to aircraft + store.

Assumptions of the store model: the *pre-release mode basis* is kept after the release (a
structural-modification / Ritz approximation: exact for the rigid-body modes, converging with the
number of retained elastic modes; :meth:`TransientAnalysis.store_check` compares the modal
frequencies of the modified system with a basis-truncation estimate and, when the FE matrices are
available, with the re-solved FE model); the structural damping matrix and the aerodynamics are
unchanged (no store aerodynamics, no change of the GAFs); gravity acts along -z.  Post-release
modes can be supplied instead: build a second :class:`TransientAnalysis` on the modal model without
the store and use :func:`run_with_post_release` (state transfer by the mass-weighted projection
``eta_2 = (Phi_2^T M_fe Phi_2)^-1 Phi_2^T M_fe Phi_1 eta_1`` of displacement, velocity and lag states).

A release may also leave a mode with next to no mass, far above the reduced frequencies of the GAF table; when
the rational fit then gives a growing root there, the motion in such modes acts on the air quasi-statically in
that phase (:meth:`TransientAnalysis.quasi_static_modes`).

Outputs: ``eta``, ``eta'``, ``eta''``; nodal displacement / velocity / acceleration (mode
displacement, ``Phi_node eta''`` also at the loaded nodes); the incremental load factor at the c.g.
of a free-flying model; monitor-station loads by summation of forces (aerodynamic + inertia +
applied external forces outboard of the cut + store inertia) and by mode displacement
(``T K Phi eta``), with :class:`flaap.loads.MonitorStation`; peak values with their times.  All
outputs are increments to the trimmed steady state.

Flight control system (:class:`ControlLoop`, optional): the control surfaces are further modes of the
RFA, driven by their actuators; the sensors read the modal response (also ``eta''``, so an
accelerometer sees the applied force) or the station loads, and the control law closes the loop in
every phase of the run.  A store release changes the plant only; the actuator and controller states
are continuous.  Without a control law the controls stay at zero and the response is the one of the
analysis without :class:`ControlLoop`.
"""
from __future__ import annotations

import copy
import math
from dataclasses import dataclass, field, replace
from types import SimpleNamespace

import numpy as np

from .aero.rfa import RogerRFA, fit_rows
from .timedomain import AeroelasticSystem, OutputGroup, cg_translation

G0 = 9.80665
FORCE_DOFS = ("fx", "fy", "fz", "mx", "my", "mz")
MOTION_DOFS = ("ux", "uy", "uz", "rx", "ry", "rz")
SHAPE_ALIASES = {"step": "step", "pulse": "pulse", "rect": "pulse", "rectangular": "pulse",
                 "half_sine": "half_sine", "halfsine": "half_sine", "sine": "half_sine",
                 "triangle": "triangle", "triangular": "triangle",
                 "one_minus_cos": "one_minus_cos", "1-cos": "one_minus_cos", "1_cos": "one_minus_cos",
                 "cosine": "one_minus_cos", "ramp": "ramp", "table": "table"}
SHAPES = ("step", "pulse", "half_sine", "triangle", "one_minus_cos", "ramp", "table")
NEEDS_DURATION = ("pulse", "half_sine", "triangle", "one_minus_cos", "ramp")


# ----------------------------------------------------------------------
# load histories
# ----------------------------------------------------------------------
@dataclass
class LoadHistory:
    """Scalar time history ``f(t)``.

    ``shape``: ``step`` (amp for t >= t0), ``pulse`` (rectangular, amp on [t0, t0 + dur)),
    ``half_sine`` (amp sin(pi (t - t0) / dur)), ``triangle`` (peak amp at t0 + dur / 2),
    ``one_minus_cos`` (amp / 2 (1 - cos(2 pi (t - t0) / dur)), peak amp at mid-duration),
    ``ramp`` (linear rise to amp over dur, then held) or ``table`` (``table`` (n, 2) of t, f:
    piecewise linear, zero before the first point, held after the last; ``amp`` scales the values and
    ``t0`` shifts the times; a repeated time is a jump).
    """
    shape: str = "step"
    amp: float = 1.0
    t0: float = 0.0
    dur: float = 0.0
    table: np.ndarray | None = None

    def __post_init__(self):
        key = str(self.shape).lower()
        if key not in SHAPE_ALIASES:
            raise ValueError(f"unknown load shape {self.shape!r}; use {', '.join(SHAPES)}")
        self.shape = SHAPE_ALIASES[key]
        self.amp, self.t0, self.dur = float(self.amp), float(self.t0), float(self.dur)
        if self.shape in NEEDS_DURATION and not self.dur > 0:
            raise ValueError(f"load shape {self.shape} needs a positive duration (got {self.dur})")
        if self.shape == "table":
            if self.table is None:
                raise ValueError("load shape table needs the table (t, f)")
            tb = np.atleast_2d(np.asarray(self.table, float))
            if tb.shape[1] != 2 or tb.shape[0] < 2:
                raise ValueError("load table needs at least two rows of t, f")
            if np.any(np.diff(tb[:, 0]) < 0):
                raise ValueError("load table times must not decrease")
            self.table = tb
        self._st, self._fn = self._pieces()

    @property
    def curved(self) -> bool:
        """True when the first-order hold is an approximation (not piecewise linear)."""
        return self.shape in ("half_sine", "one_minus_cos")

    def _pieces(self):
        a, t0, d = self.amp, self.t0, self.dur
        zero = lambda t: np.zeros_like(t)                                  # noqa: E731
        if self.shape == "step":
            return np.array([t0]), [lambda t: np.full_like(t, a)]
        if self.shape == "pulse":
            return np.array([t0, t0 + d]), [lambda t: np.full_like(t, a), zero]
        if self.shape == "half_sine":
            return np.array([t0, t0 + d]), [lambda t: a * np.sin(np.pi * (t - t0) / d), zero]
        if self.shape == "one_minus_cos":
            return np.array([t0, t0 + d]), [lambda t: 0.5 * a * (1.0 - np.cos(2 * np.pi * (t - t0) / d)), zero]
        if self.shape == "triangle":
            h = 0.5 * d
            return np.array([t0, t0 + h, t0 + d]), [lambda t: a * (t - t0) / h,
                                                    lambda t: a * (t0 + d - t) / h, zero]
        if self.shape == "ramp":
            return np.array([t0, t0 + d]), [lambda t: a * (t - t0) / d, lambda t: np.full_like(t, a)]
        tt, ff = self.table[:, 0] + t0, self.table[:, 1] * a
        fn = []
        for i in range(tt.size - 1):
            dt = tt[i + 1] - tt[i]
            if dt > 0:
                fn.append(lambda t, i=i, dt=dt: ff[i] + (ff[i + 1] - ff[i]) * (t - tt[i]) / dt)
            else:
                fn.append(lambda t, i=i: np.full_like(t, ff[i + 1]))
        fn.append(lambda t: np.full_like(t, ff[-1]))
        return tt.copy(), fn

    def breakpoints(self) -> np.ndarray:
        """Times where the history has a jump or a kink (segment boundaries of the integration)."""
        return np.unique(self._st)

    @property
    def t_last(self) -> float:
        return float(self._st[-1])

    @property
    def final(self) -> float:
        """Value held after the last breakpoint (0 for a finite pulse)."""
        return float(self._fn[-1](np.array([self.t_last + 1.0]))[0])

    def __call__(self, t, side: int = 1):
        """Value at ``t``; at a jump ``side`` > 0 gives the right limit, < 0 the left limit."""
        t = np.asarray(t, float)
        tt = np.atleast_1d(t)
        idx = np.searchsorted(self._st, tt, "right" if side > 0 else "left") - 1
        out = np.zeros(tt.shape)
        for i in np.unique(idx[idx >= 0]):
            m = idx == i
            out[m] = self._fn[i](tt[m])
        return out.reshape(t.shape) if t.ndim else float(out[0])

    def impulse(self):
        """Time integral of a finite pulse (None for step / ramp / a table that ends non-zero)."""
        a, d = self.amp, self.dur
        if self.shape == "pulse":
            return a * d
        if self.shape == "half_sine":
            return 2.0 * a * d / math.pi
        if self.shape in ("triangle", "one_minus_cos"):
            return 0.5 * a * d
        if self.shape == "table" and self.table[-1, 1] == 0.0:
            tb = self.table
            return float(a * np.sum(0.5 * (tb[1:, 1] + tb[:-1, 1]) * np.diff(tb[:, 0])))
        return None

    @property
    def peak(self) -> float:
        return float(np.abs(self.table[:, 1]).max() * abs(self.amp)) if self.shape == "table" else abs(self.amp)


def read_load_table(path, col: int = 1) -> np.ndarray:
    """(n, 2) table t, f from a text file with the columns ``t f1 [f2 ...]`` (blank, comma or
    semicolon separated; lines starting with %, #, ! or letters are skipped).  ``col`` = 1 is the
    first force column."""
    rows = []
    with open(path, encoding="utf-8-sig") as fh:
        for line in fh:
            s = line.replace(",", " ").replace(";", " ").split()
            if not s or s[0][0] in "%#!$*":
                continue
            try:
                rows.append([float(x) for x in s])
            except ValueError:
                continue                                                # header line
    if len(rows) < 2:
        raise ValueError(f"{path}: fewer than two numeric rows (t, f)")
    ncol = min(len(r) for r in rows)
    if not 1 <= col < ncol:
        raise ValueError(f"{path}: column {col} requested, the file has {ncol - 1} force column(s)")
    a = np.array([r[:ncol] for r in rows])
    return a[:, [0, col]]


def direction_vector(dof=None, direction=None, moment=None) -> np.ndarray:
    """6-component pattern [Fx, Fy, Fz, Mx, My, Mz] per unit amplitude from a DOF name
    (fx .. mz), a force direction (3) and / or a moment axis (3).  Directions are normalised."""
    d = np.zeros(6)
    if dof is not None:
        key = str(dof).lower()
        if key not in FORCE_DOFS:
            raise ValueError(f"load dof {dof!r}: use one of {', '.join(FORCE_DOFS)}")
        d[FORCE_DOFS.index(key)] = 1.0
    for vec, sl, what in ((direction, slice(0, 3), "dir"), (moment, slice(3, 6), "mdir")):
        if vec is not None:
            vec = np.asarray(vec, float).ravel()
            if vec.size != 3 or not np.linalg.norm(vec) > 0:
                raise ValueError(f"load {what} needs three components, not all zero")
            d[sl] = vec / np.linalg.norm(vec)
    if not np.any(d):
        raise ValueError("load needs a dof (fx .. mz), a force direction or a moment axis")
    return d


def find_node(nodes, node_ids=None, node=None, at=None) -> int:
    """Index of a structural node from its id (``node_ids``, else 1-based position) or of the node
    nearest to the point ``at``."""
    nodes = np.asarray(nodes, float)
    if node is not None:
        ids = np.arange(1, nodes.shape[0] + 1) if node_ids is None else np.asarray(node_ids, int)
        hit = np.flatnonzero(ids == int(node))
        if hit.size == 0:
            from .errors import InputError, missing_node_sentence, node_hint
            raise InputError(missing_node_sentence(node, ids), hint=node_hint(ids), caused_by="CFG-NODE-001")
        return int(hit[0])
    if at is None:
        raise ValueError("give a node id or a point")
    at = np.asarray(at, float).ravel()
    if at.size != 3:
        raise ValueError("a node position needs three coordinates x, y, z")
    return int(np.argmin(np.linalg.norm(nodes - at, axis=1)))


def cg_transfer(r) -> np.ndarray:
    """6 x 6 rigid transfer ``R`` from node DOFs to a point at offset ``r``: ``u_p = u + theta x r``.
    ``R^T`` maps a force / moment at the point to the equivalent force / moment at the node."""
    x, y, z = np.asarray(r, float)
    R = np.eye(6)
    R[0:3, 3:6] = -np.array([[0.0, -z, y], [z, 0.0, -x], [-y, x, 0.0]])
    return R


@dataclass
class NodalLoad:
    node: int                       # node index
    pattern: np.ndarray             # (6,) force / moment per unit of the history
    history: LoadHistory
    name: str = "load"


@dataclass
class Store:
    """Rigid store at a structural node (see the module docstring)."""
    node: int                       # node index of the attachment (pylon) node
    mass: float
    t_release: float = math.inf     # inf: never released (a carried mass)
    cg: np.ndarray = field(default_factory=lambda: np.zeros(3))     # c.g. offset from the node
    inertia: np.ndarray | None = None                                # (3, 3) about the store c.g.
    in_model: bool = True
    name: str = "store"

    def __post_init__(self):
        self.mass = float(self.mass)
        self.cg = np.asarray(self.cg, float).ravel()
        if self.cg.size != 3:
            raise ValueError("store c.g. offset needs three components")
        if self.inertia is not None:
            I = np.asarray(self.inertia, float).ravel()
            if I.size == 3:                                               # Ixx, Iyy, Izz
                I = np.diag(I)
            elif I.size == 6:                                             # + Ixy, Ixz, Iyz (products of inertia)
                I = np.array([[I[0], -I[3], -I[4]], [-I[3], I[1], -I[5]], [-I[4], -I[5], I[2]]])
            elif I.size != 9:
                raise ValueError("store inertia: Ixx, Iyy, Izz [, Ixy, Ixz, Iyz] or a 3 x 3 matrix")
            self.inertia = I.reshape(3, 3)

    def mass_matrix(self) -> np.ndarray:
        """6 x 6 mass matrix at the store c.g."""
        Ms = np.zeros((6, 6))
        Ms[:3, :3] = self.mass * np.eye(3)
        if self.inertia is not None:
            Ms[3:, 3:] = self.inertia
        return Ms

    def node_mass(self) -> np.ndarray:
        """6 x 6 mass matrix referred to the attachment-node DOFs (``R^T M_s R``)."""
        R = cg_transfer(self.cg)
        return R.T @ self.mass_matrix() @ R

    def sign(self, t: float) -> int:
        """+1: attached and added to the model mass, -1: released and removed from it, 0: no change."""
        attached = t < self.t_release
        if attached:
            return 0 if self.in_model else 1
        return -1 if self.in_model else 0


def store_not_in_model_sentence(t: float) -> str:
    """Store ejection with ``store_in_model`` true on a modal model that does not hold the store: more mass is
    removed at the release than the model has there (the label is that of ``store_in_model`` in the form)."""
    return (f"Store included in the modes is Yes, but removing the store mass at the release (t = {t:g} s) leaves a "
            "generalized mass that is not positive definite: the modal model does not contain the store. "
            "Choose No for Store included in the modes.")


@dataclass
class TransientResult:
    t: np.ndarray                   # (nt,)
    y: np.ndarray                   # (nt, nout) right limits at jumps
    labels: list[str]
    y_left: np.ndarray              # (nt, nout) left limits (= y away from jumps / releases)
    x: np.ndarray                   # (nt, nstate)
    u: np.ndarray                   # (nt, nin) inputs (right limits)
    inputs: list[str]
    info: dict = field(default_factory=dict)

    def series(self, name: str) -> np.ndarray:
        return self.y[:, self.labels.index(name)]

    def peak(self, name: str):
        """(value of largest magnitude, its time); left limits at jumps are included."""
        j = self.labels.index(name)
        a, b = self.y[:, j], self.y_left[:, j]
        ia, ib = int(np.argmax(np.abs(a))), int(np.argmax(np.abs(b)))
        if abs(b[ib]) > abs(a[ia]):
            return float(b[ib]), float(self.t[ib])
        return float(a[ia]), float(self.t[ia])

    def extremes(self, name: str):
        j = self.labels.index(name)
        return (float(max(self.y[:, j].max(), self.y_left[:, j].max())),
                float(min(self.y[:, j].min(), self.y_left[:, j].min())))


class _Shim:
    def __init__(self, fe, phi):
        self.fe, self._phi = fe, phi

    def dof_vectors(self):
        return self._phi


# ----------------------------------------------------------------------
# analysis
# ----------------------------------------------------------------------
def static_share(fe, n_rigid: int, K, patterns, Fg, nm=None):
    """Per load: fraction of the static FE deflection energy ``p^T K^-1 p`` under its nodal loads (``patterns``: one list of
    ``(node index, p (6,))`` per load) that the retained modes reproduce (``p^T Phi K_gen^-1 Phi^T p``, ``Fg``: the columns
    ``Phi^T p``); 1 = the mode displacement solution is statically complete at the load point.  ``nm``
    (:class:`flaap.loads_net.NodalMass`) gives the static solution of a model without ``fe`` (a deck).  None without a
    restrained FE model (or above 30000 DOFs)."""
    import scipy.sparse as sp
    if fe is None and nm is not None and nm.solver is not None and not n_rigid and nm.mass_factor == 1.0:
        try:
            Xm = np.linalg.solve(K, Fg)
            out = []
            for c, rows in enumerate(patterns):
                F = np.zeros(6 * nm.nn)
                for j, p in rows:
                    i = 6 * int(nm.case_rows[j])
                    F[i:i + 6] += p
                F = nm.zero(F)
                full, modal = float(F @ nm.solver(F)), float(Fg[:, c] @ Xm[:, c])
                out.append(modal / full if full > 0 else None)
            return out
        except (ValueError, RuntimeError, np.linalg.LinAlgError):      # no static solution of this model
            return None
    if fe is None or n_rigid or not hasattr(fe, "free_dofs") or fe.ndof > 30000:
        return None
    if not patterns:
        return []
    free = fe.free_dofs()
    Kff = fe.K.tocsc()[free][:, free] if sp.issparse(fe.K) else np.asarray(fe.K)[np.ix_(free, free)]
    P = np.zeros((fe.ndof, len(patterns)))
    for c, rows in enumerate(patterns):
        for j, p in rows:
            P[6 * j:6 * j + 6, c] += p
    Pf = P[free]
    try:
        if sp.issparse(Kff):
            import scipy.sparse.linalg as spla
            X = spla.splu(Kff.tocsc()).solve(Pf)
        else:
            X = np.linalg.solve(Kff, Pf)
        Xm = np.linalg.solve(K, Fg)
    except Exception:                                                       # noqa: BLE001 - singular K
        return None
    full = np.einsum("ic,ic->c", Pf, X)
    modal = np.einsum("ic,ic->c", Fg, Xm)
    with np.errstate(divide="ignore", invalid="ignore"):
        return [float(m / f) if f > 0 else None for m, f in zip(modal, full)]


@dataclass
class ControlLoop:
    """Controls of a :class:`TransientAnalysis`: ``names`` of the control modes (they follow the
    structural modes in the RFA), ``actuators`` (:class:`flaap.ase.Actuator`, one per control),
    ``sensors`` (:class:`flaap.ase.Sensor` / ``SignalSensor``), ``controller`` (a state space whose
    outputs are the actuator commands, an object with ``at(V, rho)``, or None: controls fixed) and
    ``M_ctrl`` (ns, nc), the inertial coupling of the control acceleration.  ``limit`` [rad] and ``rate``
    [rad/s], one value per actuator: the largest command and command rate (None: linear actuators).
    ``hinges``: actuators that turn their surface through a hinge spring (:class:`flaap.ase.ASEModel`); they are not in
    ``names``, the surface rotation is one of the structural modes.  ``effectors``: actuators that apply a force
    (``{name: flaap.ase.ForceEffector}``), not in ``names`` either; limits in the unit of each actuator.
    ``commands``: pilot commands ``(input name, actuator name, LoadHistory)`` in the unit of the actuator (rad for a
    surface), added to what the control law asks of that actuator."""
    names: list
    actuators: list
    sensors: list = field(default_factory=list)
    controller: object = None
    M_ctrl: np.ndarray | None = None
    limit: object = None
    rate: object = None
    hinges: dict = field(default_factory=dict)
    effectors: dict = field(default_factory=dict)
    commands: list = field(default_factory=list)

    @property
    def limited(self) -> bool:
        return (self.controller is not None or bool(self.commands)) and (self.limit is not None or self.rate is not None)

    @property
    def held(self):
        """Signals at which the loop is open when :attr:`limited`: the commands and the nonlinear elements of the law."""
        from .law_nonlinear import Held
        return Held([a.cmd for a in self.actuators], self.limit, self.rate, getattr(self.controller, "nonlinear", ()))

    def signals(self) -> list:
        """Outputs added to the ones of the aircraft: sensors, control rotations and their rates."""
        return ([s.name for s in self.sensors] + [a.name for a in self.actuators]
                + [f"{a.name}_dot" for a in self.actuators])

    def close(self, plant, struct_names, V: float, rho: float, inputs):
        """``plant`` (inputs: rotation, rate and acceleration of every control, then ``inputs``) with the
        actuators, the sensors and the control law.  The outputs of ``plant`` come first, in their order.
        With limits the loop is open at the commands: more inputs ``<cmd>__in`` (what reaches the actuator) and
        outputs ``<cmd>__out`` (what the control law asks for), both last, and at the nonlinear elements of the law
        (without limits these act with their linear gain)."""
        from .ase import check_actuator_ddot, connect, gain_zero, rename, sumblk
        blocks = [plant] + [a.state_space() for a in self.actuators]
        blocks += [s.block(list(struct_names), list(self.names)) for s in self.sensors]
        check_actuator_ddot(self.actuators, blocks)
        ctl = self.controller
        held = self.held
        if self.limited and held.law:
            ctl = ctl.cut(float(V), float(rho))
        elif hasattr(ctl, "at"):
            ctl = ctl.at(float(V), float(rho))
        made = set()
        if ctl is not None:
            blocks.append(rename(ctl, prefix="K:"))
            made = set(ctl.outputs)
        unit = {a.name: a.cmd for a in self.actuators}
        for c in dict.fromkeys(unit[a] for _, a, _ in self.commands):         # pilot + control law
            ext = [n for n, a, _ in self.commands if unit[a] == c]
            if c in made:
                blocks = [rename(b, outputs={c: f"{c}__law"}) if c in b.outputs else b for b in blocks]
                ext = [f"{c}__law"] + ext
            blocks.append(sumblk(c, ext))
            made.add(c)
        inputs = list(inputs) + [n for n, _, _ in self.commands]
        blocks += [gain_zero(a.cmd) for a in self.actuators if a.cmd not in made]
        outs = list(plant.outputs) + self.signals()
        if self.limited:
            cmd = [a.cmd for a in self.actuators]
            blocks = [rename(b, inputs={s: f"{s}__in" for s in cmd if s in b.inputs},
                             outputs={s: f"{s}__out" for s in cmd if s in b.outputs}) for b in blocks]
            return connect(blocks, list(inputs) + held.inputs, outs + held.outputs)
        return connect(blocks, list(inputs), outs)


class TransientAnalysis:
    """Modal model (+ Roger RFA at one flight point) with nodal loads, stores and requested outputs.

    ``M, K, C`` (ns, ns) generalized matrices, ``shapes`` (Nn, 6, ns), ``nodes`` (Nn, 3);
    ``rfa`` a :class:`~flaap.aero.rfa.RogerRFA` of the same ns modes (None, ``V = 0`` or
    ``rho = 0``: in vacuo).  ``n_rigid`` > 0 with ``names`` containing ``plunge`` (body-axis rigid
    DOFs first) adds the incremental load factor at the c.g.  ``nz`` is the trim load factor of the
    store weight, ``fe`` the FE model behind the modes (station loads by FSM / MDM, checks).
    With ``control`` (:class:`ControlLoop`) the RFA covers the ns modes followed by the control modes.
    """

    def __init__(self, M, K, C, shapes, nodes, *, rfa: RogerRFA | None = None, V: float = 0.0,
                 rho: float = 0.0, names=None, node_ids=None, fe=None, n_rigid: int = 0,
                 nz: float = 1.0, g: float = G0, control: ControlLoop | None = None):
        self.bank_gravity = 0.0                                # see AeroelasticSystem.bank_pair
        self.M = np.atleast_2d(np.asarray(M, float))
        self.K = np.atleast_2d(np.asarray(K, float))
        ns = self.ns = self.M.shape[0]
        self.C = np.zeros((ns, ns)) if C is None else np.atleast_2d(np.asarray(C, float))
        self.nodes = np.asarray(nodes, float)
        shapes = np.asarray(shapes, float)
        if shapes.shape[2] < ns:                              # e.g. hinge DOFs without structural shape
            shapes = np.concatenate([shapes, np.zeros(shapes.shape[:2] + (ns - shapes.shape[2],))], axis=2)
        self.shapes = shapes[:, :, :ns]
        self.node_ids = None if node_ids is None else np.asarray(node_ids, int)
        self.names = list(names) if names is not None else [f"mode {i + 1}" for i in range(ns)]
        self.fe = fe
        self.n_rigid = int(n_rigid)
        self.nz, self.g = float(nz), float(g)
        self.control = control
        ctrl = [] if control is None else list(control.names)
        nc = self.nc = len(ctrl)
        if sorted(ctrl) != sorted([] if control is None else [a.name for a in control.actuators
                                                              if a.name not in control.hinges
                                                              and a.name not in control.effectors]):
            raise ValueError(f"ControlLoop: one actuator per control is needed (controls {', '.join(ctrl)})")
        self.vacuum = rfa is None or not V > 0 or not rho > 0
        if self.vacuum:
            nm = ns + nc
            self.rfa = RogerRFA(np.zeros((3, nm, nm)), np.zeros(0), None, 1.0, 0.0, list(self.names) + ctrl)
            self.V, self.rho = 1.0, 0.0
        else:
            if rfa.A.shape[1] != ns + nc:
                raise ValueError(f"RFA has {rfa.A.shape[1]} modes, the structural model {ns}"
                                 + (f" and {nc} control(s)" if nc else ""))
            self.rfa, self.V, self.rho = rfa, float(V), float(rho)
        self.loads: list[NodalLoad] = []
        self.stores: list[Store] = []
        self.responses: list[tuple[int, str]] = []
        self.stations: list = []
        self._st = None
        self._mam = None
        self.nodal_mass = None                                # flaap.loads_net.NodalMass of a model without ``fe``
        self._pressures = None                                # OutputGroup of the box pressures, see with_pressures
        self.warnings: list[str] = []
        self._aero_cache: dict = {}                           # see _phase_aero
        self.elements: list = []                              # flaap.nonlinear_fe.Element, see with_elements
        self.steady: list = []
        self.dt_frequency: float | None = None                # [rad/s] sets the time step (None: omega_max)

    @classmethod
    def from_modal(cls, modal, rfa=None, V: float = 0.0, rho: float = 0.0, **kw):
        """From a :class:`~flaap.structures.modal.ModalModel` or a
        :class:`~flaap.maneuver.FlexibleAircraft`."""
        C = modal.C
        C = C() if callable(C) else C
        kw.setdefault("names", getattr(modal, "names", None) or getattr(modal, "labels", None))
        kw.setdefault("node_ids", getattr(modal, "node_ids", None))
        kw.setdefault("fe", getattr(modal, "fe", None))
        kw.setdefault("n_rigid", getattr(modal, "n_rigid", 0))
        return cls(modal.M, modal.K, C, modal.shapes, modal.nodes, rfa=rfa, V=V, rho=rho, **kw)

    def with_controller(self, controller) -> "TransientAnalysis":
        """The same analysis with another control law (None: controls fixed)."""
        if self.control is None:
            raise ValueError("this analysis has no controls (control=ControlLoop(...))")
        new = copy.copy(self)
        new.control = replace(self.control, controller=controller)
        new.warnings = []
        return new

    def with_limits(self, limit=None, rate=None) -> "TransientAnalysis":
        """The same analysis with a largest command [rad] and command rate [rad/s] of the actuators (one value, or
        one per actuator; None: no limit)."""
        if self.control is None or (self.control.controller is None and not self.control.commands):
            raise ValueError("actuator limits need a control law or a command")
        new = copy.copy(self)
        new.control = replace(self.control, limit=limit, rate=rate)
        new.warnings = []
        return new

    def with_elements(self, elements, steady=None) -> "TransientAnalysis":
        """The same analysis with concentrated nonlinear elements (:class:`flaap.nonlinear_fe.Element`; an empty list:
        the linear model with their nominal stiffness).  ``steady``: load each carries in trimmed flight.  :meth:`run`
        then marches with :class:`flaap.nonlinear_response.NonlinearResponse`; more outputs ``nl:<name>`` (deflection)
        and ``nlm:<name>`` (force / moment), and no station loads that take the internal load from the nominal
        stiffness (``.mdm``, ``.mam``)."""
        new = copy.copy(self)
        new.elements = list(elements)
        new.steady = [0.0] * len(new.elements) if steady is None else list(steady)
        new.warnings = []
        if new.elements and self._st is not None and self._st["method"] == "mdm":
            raise ValueError("station loads by mode displacement use the nominal stiffness of the nonlinear elements: "
                             "take the summation of forces (method fsm)")
        return new

    def with_stiffness(self, K, hinges=None) -> "TransientAnalysis":
        """The same analysis with another generalized stiffness matrix (nonlinear elements as linear springs) and, with
        a control loop, the ``hinges`` that go with it."""
        new = copy.copy(self)
        new.K = np.array(K, float)
        if hinges is not None and self.control is not None:
            new.control = replace(self.control, hinges=dict(hinges))
        new.warnings = []
        return new

    # ------------------------------------------------------------------ definition
    @property
    def q(self) -> float:
        return 0.5 * self.rho * self.V * self.V

    def node_index(self, node=None, at=None) -> int:
        return find_node(self.nodes, self.node_ids, node, at)

    def node_label(self, j: int) -> str:
        return f"n{j + 1 if self.node_ids is None else int(self.node_ids[j])}"

    def add_load(self, history: LoadHistory, *, node=None, at=None, index=None, dof=None, direction=None,
                 moment=None, pattern=None, name=None) -> NodalLoad:
        """Load ``pattern * history(t)`` at a node (id ``node``, nearest to ``at`` or node ``index``)."""
        j = int(index) if index is not None else self.node_index(node, at)
        p = np.asarray(pattern, float).ravel() if pattern is not None else direction_vector(dof, direction, moment)
        ld = NodalLoad(j, p, history, name or f"load{len(self.loads) + 1}")
        self.loads.append(ld)
        return ld

    def add_store(self, mass: float, t_release: float = math.inf, *, node=None, at=None, index=None,
                  cg=(0.0, 0.0, 0.0), inertia=None, in_model: bool = True, name=None) -> Store:
        j = int(index) if index is not None else self.node_index(node, at)
        st = Store(j, mass, float(t_release), np.asarray(cg, float), inertia, bool(in_model),
                   name or f"store{len(self.stores) + 1}")
        self.stores.append(st)
        return st

    def add_response(self, *, node=None, at=None, index=None, dofs=("uz",)):
        """Request displacement / velocity / acceleration histories of a node."""
        j = int(index) if index is not None else self.node_index(node, at)
        for d in ([dofs] if isinstance(dofs, str) else dofs):
            d = str(d).lower()
            if d not in MOTION_DOFS:
                raise ValueError(f"response dof {d!r}: use one of {', '.join(MOTION_DOFS)}")
            if (j, d) not in self.responses:
                self.responses.append((j, d))

    def add_stations(self, stations, table=None, mesh=None, method: str | None = None,
                     aero_part: bool = False, mass=None):
        """Monitor-station loads.  ``method``: ``both`` (summation of forces ``.fsm`` and mode
        displacement ``.mdm``; needs ``fe``), ``fsm``, ``mdm`` or ``aero`` (aerodynamic part only,
        without FE matrices); default ``both`` with an FE model, else ``aero``.  ``table`` (a GAF
        table with box pressures) and ``mesh`` give the aerodynamic part; without them (or in
        vacuo) FSM is inertia + applied forces.  ``aero_part``: also the aerodynamic part ``.aero``
        next to FSM / MDM (for a load sensor of that kind).  ``mass``: the nodal mass and stiffness of a model
        without ``fe`` (:class:`flaap.loads_net.NodalMass`, e.g. of a Nastran deck)."""
        from .loads import (COMPONENTS, aero_load_table, modal_load_matrices, nodal_load_matrix, pad_columns,
                            with_hinge_inertia)
        stations = list(stations)
        if not stations:
            return
        method = method or ("both" if self.fe is not None or mass is not None else "aero")
        if method != "aero" and self.fe is None and mass is None:
            raise ValueError("station loads by FSM / MDM need the FE model (fe); use method aero")
        labels = sum((s.labels for s in stations), [])
        R = None
        if table is not None and mesh is not None and not self.vacuum:
            _, rows, _ = aero_load_table(table, mesh, stations)
            R = fit_rows(table.k, rows[:, :, :self.ns + self.nc], self.rfa.beta, True, True,
                         constrain_slope=not getattr(self.rfa, "sectional", False))
        st = {"labels": labels, "method": method, "R": R, "Ti": None, "Tk": None, "Tn": None,
              "aero_part": bool(aero_part) and R is not None and method != "aero"}
        if method != "aero" and self.fe is None:
            from .loads_net import station_ops
            Ti, Tk = [], []
            for s in stations:
                ops, r = station_ops(mass, s, False), [COMPONENTS.index(c) for c in s.components]
                Ti.append(ops.Ti[r])
                Tk.append(ops.Tk[r])
            st["Ti"] = with_hinge_inertia(np.vstack(Ti), self.ns, mesh, stations, self.nc)
            st["Tk"] = pad_columns(np.vstack(Tk), self.ns)
            st["Tn"] = np.vstack([nodal_load_matrix(self.nodes, s) for s in stations])     # (nr, 6 Nn)
        elif method != "aero":
            shim = _Shim(self.fe, self.shapes.reshape(-1, self.ns))
            mats = [modal_load_matrices(shim, s) for s in stations]
            st["Ti"] = np.vstack([m[0] for m in mats])
            nh = len(getattr(mesh, "hinge_inertia", None) or ())            # hinge rotations: last coordinates
            if nh or self.nc:
                st["Ti"] = with_hinge_inertia(st["Ti"][:, :self.ns - nh], self.ns, mesh, stations, self.nc)
            st["Tk"] = np.vstack([m[1] for m in mats])
            st["Tn"] = np.vstack([nodal_load_matrix(self.nodes, s) for s in stations])     # (nr, 6 Nn)
        elif R is None:
            raise ValueError("station loads without FE matrices need the GAF table with box pressures")
        self.stations, self._st = stations, st

    def with_pressures(self, table, case) -> "TransientAnalysis":
        """The same analysis with the box pressures ``dp:<i>`` (``body_dp:<i>``) [Pa] among the outputs."""
        from .loads_net import add_pressure_outputs
        new = copy.copy(self)
        new.warnings = []
        if self.vacuum:
            return new
        n = self.ns + self.nc

        def add(labels, k, cp, _cg):
            if cp.shape[2] < n:
                raise ValueError("the box pressures have no columns for the controls")
            new._pressures = OutputGroup(labels, fit_rows(
                k, cp[:, :, :n], self.rfa.beta, True, True, constrain_slope=not getattr(self.rfa, "sectional", False)))
        add_pressure_outputs(SimpleNamespace(add_aero_output=add), table, case)
        return new

    def add_stations_mam(self, terms: dict, k=None):
        """Mode-acceleration station loads ``.mam`` (:func:`flaap.loads_net.mam_terms`): the output
        ``W (F_aero + F_applied - M Phi eta'' - store inertia)`` of the stations given to
        :meth:`add_stations` (same components).  ``k`` the reduced frequencies of ``terms['rows']``."""
        if not self.stations:
            raise ValueError("add_stations first")
        if terms["labels"] != self._st["labels"]:
            raise ValueError("mode-acceleration stations differ from the monitor stations")
        R = None
        if terms.get("rows") is not None and k is not None and not self.vacuum:
            rows = np.asarray(terms["rows"])[:, :, :self.ns + self.nc]
            if rows.shape[2] < self.ns + self.nc:
                raise ValueError("mode-acceleration loads: the GAF rows have no columns for the controls")
            R = fit_rows(k, rows, self.rfa.beta, True, True,
                         constrain_slope=not getattr(self.rfa, "sectional", False))
        Wi = np.zeros((len(terms["labels"]), self.ns))
        n = min(self.ns, terms["Wi"].shape[1])
        Wi[:, :n] = terms["Wi"][:, :n]
        if self.nc and terms["Wi"].shape[1] == self.ns + self.nc:           # control accelerations
            Wi = np.array(terms["Wi"], float)
        self._mam = {"labels": list(terms["labels"]), "R": R, "Wi": Wi, "Wc": np.asarray(terms["Wc"], float)}

    # ------------------------------------------------------------------ inputs / phases
    def _inputs(self):
        """Input columns: the loads, then the weight release of each released store.
        Returns (names, histories, P (nin, node, 6) as a list of (node, pattern))."""
        names, hist, pat = [], [], []
        for ld in self.loads:
            names.append(ld.name)
            hist.append(ld.history)
            pat.append((ld.node, ld.pattern))
        for s in self.stores:
            w = self.nz * self.g * s.mass
            if math.isfinite(s.t_release) and w != 0.0:
                names.append(f"{s.name}.weight")
                hist.append(LoadHistory("step", w, s.t_release))
                pat.append((s.node, cg_transfer(s.cg).T @ np.array([0.0, 0.0, 1.0, 0.0, 0.0, 0.0])))
        return names, hist, pat

    def _all_inputs(self):
        """(names, histories) of every input: :meth:`_inputs`, then the pilot commands of the controls."""
        names, hist, _ = self._inputs()
        cmd = [] if self.control is None else self.control.commands
        return names + [n for n, _, _ in cmd], hist + [h for _, _, h in cmd]

    def generalized_forces(self) -> np.ndarray:
        """(ns, nin) columns ``Phi_node^T pattern`` of the inputs."""
        _, _, pat = self._inputs()
        if not pat:
            return np.zeros((self.ns, 0))
        return np.stack([self.shapes[j].T @ p for j, p in pat], axis=1)

    def store_modal_mass(self, s: Store) -> np.ndarray:
        Pn = self.shapes[s.node]                                           # (6, ns)
        return Pn.T @ s.node_mass() @ Pn

    def phase_times(self, t_start: float = 0.0, t_end: float = math.inf) -> list[float]:
        return [t_start] + sorted({s.t_release for s in self.stores if t_start < s.t_release < t_end})

    def phase_mass(self, t: float) -> np.ndarray:
        """Generalized mass of the phase that contains time ``t``."""
        M = self.M.copy()
        for s in self.stores:
            sg = s.sign(t)
            if sg:
                M += sg * self.store_modal_mass(s)
        M = 0.5 * (M + M.T)
        w = np.linalg.eigvalsh(M)
        if w.min() <= 1e-10 * max(w.max(), 1e-300):
            from .errors import InputError
            raise InputError(store_not_in_model_sentence(t), field_name="store_in_model",
                             hint="store_in_model false   # the modal model was built without the store: its mass "
                                  "is carried until the release")
        return M

    def _groups(self, t: float) -> list[OutputGroup]:
        groups = []
        st = self._st
        if st is not None:
            lab, both = st["labels"], st["method"] == "both"
            if st["method"] == "aero":
                groups.append(OutputGroup([l + ".aero" for l in lab], st["R"]))
            if st["method"] in ("fsm", "both"):
                Ti = st["Ti"].copy()
                for s in self.stores:                                      # inertia of a store outside the FE mass
                    sg = s.sign(t)
                    if sg:
                        b = 6 * s.node
                        Ti[:, :self.ns] -= sg * st["Tn"][:, b:b + 6] @ (s.node_mass() @ self.shapes[s.node])
                groups.append(OutputGroup([l + (".fsm" if both else "") for l in lab], st["R"], inertia=Ti))
            if st["method"] in ("mdm", "both") and not self.elements:
                groups.append(OutputGroup([l + (".mdm" if both else "") for l in lab], stiffness=st["Tk"]))
        mam = None if self.elements else self._mam
        if mam is not None:
            Wi = mam["Wi"].copy()
            for s in self.stores:                                          # inertia of a store outside the FE mass
                sg = s.sign(t)
                if sg:
                    b = 6 * s.node
                    Wi[:, :self.ns] -= sg * mam["Wc"][:, b:b + 6] @ (s.node_mass() @ self.shapes[s.node])
            groups.append(OutputGroup([l + ".mam" for l in mam["labels"]], mam["R"], inertia=Wi))
        ip = self._plunge()
        if ip is not None:
            row = cg_translation(self.phase_mass(t), ip)[None, :self.ns] / self.g      # the c.g. of this mass phase
            groups.append(OutputGroup(["dnz"], inertia=row))
        if st is not None and st["aero_part"]:
            groups.append(OutputGroup([l + ".aero" for l in st["labels"]], st["R"]))
        if self._pressures is not None:
            groups.append(self._pressures)
        return groups

    def quasi_static_modes(self, t: float) -> np.ndarray | None:
        """Frequencies [Hz] of the modes of the phase at ``t`` whose motion acts on the air without lag, apparent
        mass or damping (see :meth:`_phase_aero`); None: every mode has the full unsteady aerodynamics."""
        return self._phase_aero(t)[1]

    def _phase_aero(self, t: float):
        """Aerodynamics of the phase that contains ``t``: ``(P, freq_hz)``, or ``(None, None)`` for the GAF fit as it is.

        A release can leave a part of the structure with next to no mass.  The modes of that part then lie far above
        the reduced frequencies of the GAF table, where the rational fit has no data, and its apparent mass exceeds
        their own: the state matrix gets a fast growing root that the aircraft does not have.  In such a phase the
        unsteady terms (velocity, acceleration, lag) of the motion in the modes above the table are dropped;
        ``P = Phi_low Phi_low^T M`` is the projector on the other modes.  The steady term stays for every mode."""
        if self.vacuum or not any(math.isfinite(s.t_release) for s in self.stores):
            return None, None
        M = self.phase_mass(t)
        key = (M.tobytes(), self.K.tobytes(), self.V, self.rho)
        if key not in self._aero_cache:
            import scipy.linalg as sla
            res = (None, None)
            sysm, k = AeroelasticSystem(M, self.K, self.rfa, C=self.C, n_ctrl=self.nc), self.rfa.bref / self.V
            art = sysm.fit_artefact([self.V], self.rho) is not None
            if not art:                          # apparent mass above the mass left: a real root faster than the table
                lam = np.linalg.eigvals(sysm.state_space(self.V, self.rho, gust=False, outputs=False).A)
                art = bool((lam.real * k > self.rfa.kmax).any())
            if art:
                w2, F = sla.eigh(0.5 * (self.K + self.K.T), M)
                w = np.sqrt(np.maximum(w2, 0.0))
                high = w * k > self.rfa.kmax
                if high.any():
                    P = np.eye(self.ns + self.nc)
                    P[:self.ns, :self.ns] -= F[:, high] @ F[:, high].T @ M
                    res = (P, w[high] / (2 * np.pi))
            self._aero_cache[key] = res
        return self._aero_cache[key]

    @staticmethod
    def _without_fast_motion(R, P):
        """Roger coefficients (3+nlag, rows, modes) with the unsteady terms behind the projector ``P``."""
        R = np.array(R, float)
        R[1:] = R[1:] @ P
        return R

    def _plunge(self):
        names = [str(n).lower() for n in self.names[:self.n_rigid]]
        return names.index("plunge") if "plunge" in names else None

    def state_space(self, t: float = 0.0):
        """State space of the phase that contains ``t`` (inputs: the loads and weight releases)."""
        ctl, nc = self.control, self.nc
        P = self._phase_aero(t)[0]
        rfa = self.rfa if P is None else replace(self.rfa, A=self._without_fast_motion(self.rfa.A, P))
        sysm = AeroelasticSystem(self.phase_mass(t), self.K, rfa, C=self.C, n_ctrl=nc,
                                 M_ctrl=None if ctl is None else ctl.M_ctrl,
                                 names=self.names + ([] if ctl is None else list(ctl.names)))
        sysm.bank_gravity = self.bank_gravity
        hinges = {} if ctl is None else ctl.hinges
        effs = {} if ctl is None else ctl.effectors
        off = 3 * nc + 2 * len(hinges) + len(effs)                       # delta, delta', delta'' of the controls
        for g in self._groups(t):
            sysm.add_output(g if P is None or g.R is None else replace(g, R=self._without_fast_motion(g.R, P)))
        if self.elements or hinges or effs:                              # inputs nl_in:<name>, outputs nl:<name>, last
            from .ase import hinge_plant
            ss = hinge_plant(sysm, self.V, self.rho, False, hinges, self.elements, self.generalized_forces(),
                             {c: replace(f, feed={}) for c, f in effs.items()})
        else:
            ss = sysm.state_space(self.V, self.rho, gust=False, forces=self.generalized_forces())
        nl = list(ss.inputs[len(ss.inputs) - len(self.elements):])
        st = self._st
        # (input column, node, load) of the applied loads and of the force effectors
        pat = [(off + c, j, p) for c, (j, p) in enumerate(self._inputs()[2])]
        pat += [(off - len(effs) + c, j, p) for c, f in enumerate(effs.values()) for j, p in f.nodal]
        if st is not None and st["method"] in ("fsm", "both"):           # applied forces outboard of the cuts
            lab = st["labels"][0] + (".fsm" if st["method"] == "both" else "")
            i0 = ss.outputs.index(lab)
            nr = len(st["labels"])
            for c, j, p in pat:
                ss.D[i0:i0 + nr, c] += st["Tn"][:, 6 * j:6 * j + 6] @ p
        if self._mam is not None and not self.elements:                  # applied forces through W
            i0 = ss.outputs.index(self._mam["labels"][0] + ".mam")
            nr = len(self._mam["labels"])
            for c, j, p in pat:
                ss.D[i0:i0 + nr, c] += self._mam["Wc"][:, 6 * j:6 * j + 6] @ p
        names = list(self._inputs()[0])
        if ctl is not None:
            own = [f"force:{i}" for i in range(len(names))] + nl         # a load may have the name of a signal
            ss.inputs = list(ss.inputs[:off]) + own
            ss = ctl.close(ss, self.names, self.V, self.rho, own)
            nc_ = len(ctl.commands)
            if nl and nc_:                                               # loads, pilot commands, element forces
                j = [*range(len(names)), *range(len(own), len(own) + nc_), *range(len(names), len(own)),
                     *range(len(own) + nc_, len(ss.inputs))]
                ss.B, ss.D, ss.inputs = ss.B[:, j], ss.D[:, j], [ss.inputs[i] for i in j]
            nl += list(ss.inputs[len(own) + nc_:])                       # commands behind the limiters
            names += [n for n, _, _ in ctl.commands]
        ss.inputs = names + nl
        return ss

    # ------------------------------------------------------------------ checks
    def modal_frequencies(self, t: float = 0.0, nkeep: int | None = None) -> np.ndarray:
        """Undamped in-vacuo frequencies [Hz] of the phase at ``t`` in the retained basis
        (``nkeep``: only the first nkeep modes of the basis)."""
        import scipy.linalg as sla
        n = self.ns if nkeep is None else int(nkeep)
        w2 = sla.eigh(self.K[:n, :n], self.phase_mass(t)[:n, :n], eigvals_only=True)
        return np.sqrt(np.maximum(w2, 0.0)) / (2 * np.pi)

    def fe_frequencies(self, t: float, n: int | None = None):
        """Frequencies [Hz] of the FE model re-solved with the store masses of the phase at ``t``
        (None without an FE model of at most 30000 DOFs, or with body-axis rigid DOFs)."""
        import scipy.sparse as sp
        from .structures.modal import FEModel
        fe = self.fe
        if fe is None or self.n_rigid or not hasattr(fe, "modes") or fe.ndof > 30000:
            return None
        M = fe.M.tolil(copy=True) if sp.issparse(fe.M) else np.array(fe.M, float)
        for s in self.stores:
            sg = s.sign(t)
            if sg:
                d = np.arange(6 * s.node, 6 * s.node + 6)
                M[np.ix_(d, d)] = M[np.ix_(d, d)] + sg * s.node_mass()
        try:
            mm = FEModel(fe.nodes, fe.K, M.tocsr() if sp.issparse(fe.M) else M, fe.fixed).modes(n or self.ns)
        except Exception:                                                   # noqa: BLE001 - indefinite mass etc.
            return None
        return mm.freq_hz

    def store_check(self, tol: float = 0.02) -> dict:
        """Convergence of the pre-release mode basis for the store mass change.

        For each phase: frequencies of the modified modal system; ``basis_change`` = largest relative
        change of the lower half of the elastic frequencies when the upper quarter of the basis is
        dropped (a truncation estimate available without FE matrices); with an FE model also
        ``fe_error`` = largest relative error of the lower half against the re-solved FE model."""
        out = {"phases": [], "converged": True, "tol": tol}
        nk = max(1, self.ns - max(1, self.ns // 4))
        for t in self.phase_times():
            f = self.modal_frequencies(t)
            el = np.flatnonzero(f > 1e-6)
            low = el[:max(1, (el.size + 1) // 2)] if el.size else el
            ph = {"t": float(t), "freq_hz": f.tolist(), "basis_change": None, "fe_error": None, "fe_freq_hz": None}
            if nk < self.ns and low.size and low.max() < nk:
                fk = self.modal_frequencies(t, nk)
                ph["basis_change"] = float(np.max(np.abs(fk[low] - f[low]) / f[low]))
            fx = self.fe_frequencies(t)
            if fx is not None and low.size:
                ph["fe_freq_hz"] = np.asarray(fx).tolist()
                ph["fe_error"] = float(np.max(np.abs(f[low] - fx[low]) / np.maximum(fx[low], 1e-12)))
            worst = max(x for x in (ph["fe_error"] if ph["fe_error"] is not None else ph["basis_change"], 0.0)
                        if x is not None)
            if worst > tol:
                out["converged"] = False
            out["phases"].append(ph)
        return out

    def static_completeness(self):
        """Per input: :func:`static_share` of its load pattern."""
        return static_share(self.fe, self.n_rigid, self.K, [[x] for x in self._inputs()[2]], self.generalized_forces(),
                            self.nodal_mass)

    # ------------------------------------------------------------------ time step
    def omega_max(self) -> float:
        return float(max(2 * np.pi * self.modal_frequencies(t).max() for t in self.phase_times()))

    def omega_min(self) -> float:
        f = np.concatenate([self.modal_frequencies(t) for t in self.phase_times()])
        f = f[f > 1e-6]
        return float(2 * np.pi * f.min()) if f.size else 0.0

    def default_t_end(self) -> float:
        _, hist = self._all_inputs()
        last = max([h.t_last for h in hist] + [0.0])
        w = self.omega_min()
        return last + (5.0 * 2 * np.pi / w if w > 0 else 2.0)

    def default_dt(self, t_end: float, max_steps: int = 200000) -> float:
        """min(T_highest retained mode / 20, shortest pulse / 50), limited to ``max_steps`` steps."""
        _, hist = self._all_inputs()
        cand = [t_end / 200.0]
        wm = self.dt_frequency or self.omega_max()
        if wm > 0:
            cand.append(2 * np.pi / wm / 20.0)
        cand += [h.dur / 50.0 for h in hist if h.dur > 0]
        return max(min(cand), t_end / max_steps)

    def dt_warnings(self, dt: float) -> list[str]:
        out = []
        wm = self.dt_frequency or self.omega_max()
        if wm > 0 and dt > 2 * np.pi / wm / 8.0:
            out.append(f"dt {dt:.3g} s gives fewer than 8 samples per period of the highest retained mode "
                       f"({wm / (2 * np.pi):.4g} Hz): the response is still integrated exactly for piecewise-linear "
                       "loads, but sampled peaks (accelerations) can be clipped")
        for name, h in zip(*self._all_inputs()):
            if h.dur > 0 and dt > h.dur / (20.0 if h.curved else 2.0):
                out.append(f"dt {dt:.3g} s is coarse for {name} ({h.shape}, duration {h.dur:.3g} s)"
                           + (": a curved pulse is replaced by its chords between the samples" if h.curved else ""))
        return out

    # ------------------------------------------------------------------ run
    def run(self, t_end: float | None = None, dt: float | None = None, t_start: float = 0.0,
            x0=None) -> TransientResult:
        """Integrate from the trimmed steady state (``x0`` = 0) to ``t_end``."""
        names, hist = self._all_inputs()
        t_end = float(self.default_t_end() if t_end is None else t_end)
        if not t_end > t_start:
            raise ValueError("t_end must be larger than the start time")
        dt = float(self.default_dt(t_end - t_start) if dt is None else dt)
        if not dt > 0:
            raise ValueError("dt must be positive")
        self.warnings = self.dt_warnings(dt)
        pt = self.phase_times(t_start, t_end)
        brk = {t_start, t_end, *pt}
        for h in hist:
            brk.update(float(b) for b in h.breakpoints() if t_start < b < t_end)
        brk = np.array(sorted(brk))
        brk = brk[np.concatenate([[True], np.diff(brk) > 1e-13 * max(1.0, abs(t_end))])]
        brk[-1] = t_end
        tt, hh = [], []
        for a, b in zip(brk[:-1], brk[1:]):
            n = max(1, int(math.ceil((b - a) / dt - 1e-9)))
            tt.append(a + (b - a) * np.arange(n) / n)
            hh.append(np.full(n, (b - a) / n))
        t = np.concatenate(tt + [[t_end]])
        h = np.concatenate(hh)
        nt = t.size
        ph = np.searchsorted(np.array(pt), t[:-1] + 0.5 * h, "right") - 1          # phase of each step
        systems = [self.state_space(0.5 * (a + b)) for a, b in zip(pt, pt[1:] + [max(t_end, pt[-1] + 1.0)])]
        nin = len(hist)
        up = np.stack([hk(t, 1) for hk in hist], axis=1) if nin else np.zeros((nt, 0))
        um = np.stack([hk(t, -1) for hk in hist], axis=1) if nin else np.zeros((nt, 0))
        n = systems[0].n
        if self.elements:
            return self._run_nonlinear(systems, ph, h, t, um, up, pt, dt, x0)
        x = np.zeros((nt, n))
        if x0 is not None:
            x[0] = np.asarray(x0, float)
        cache = {}

        def discrete(k):
            key = (int(ph[k]), float(f"{h[k]:.12e}"))
            if key not in cache:
                cache[key] = systems[key[0]].discretize(h[k])
            return cache[key]
        use = None
        if self.control is not None and self.control.limited:
            um, up, use = self._run_limited(systems, ph, h, x, um, up, discrete)
        else:
            for k in range(nt - 1):
                Phi, G1, G2 = discrete(k)
                x[k + 1] = Phi @ x[k] + G1 @ up[k] + G2 @ ((um[k + 1] - up[k]) / h[k])
        ss0 = systems[0]
        y = np.zeros((nt, len(ss0.outputs)))
        yl = np.zeros_like(y)
        phr = np.concatenate([ph, ph[-1:]])                    # phase to the right of each sample
        phl = np.concatenate([ph[:1], ph])                     # ... to the left
        for i, ss in enumerate(systems):
            m = phr == i
            y[m] = x[m] @ ss.C.T + up[m] @ ss.D.T
            m = phl == i
            yl[m] = x[m] @ ss.C.T + um[m] @ ss.D.T
        yl[0] = y[0]
        labels = list(ss0.outputs)
        if use is not None:                                    # the demands and commands go to info["limits"]
            keep = len(labels) - len(self.control.held.outputs)
            y, yl, labels, up = y[:, :keep], yl[:, :keep], labels[:keep], up[:, :nin]
        info = self._info(dt, t, pt)
        if use is not None:
            info["limits"] = use
        return self._result(t, x, y, yl, labels, up, names, info)

    def _info(self, dt, t, pt) -> dict:
        return {"dt": dt, "t_end": float(t[-1]), "steps": int(t.size - 1), "phase_times": [float(a) for a in pt],
                "warnings": list(self.warnings), "q": self.q, "vacuum": self.vacuum}

    def _result(self, t, x, y, yl, labels, up, names, info) -> TransientResult:
        """The outputs ``y`` / ``yl`` with the nodal responses (mode displacement) appended."""
        ns = self.ns
        cols, colsl, lab = [], [], []
        for j, d in self.responses:
            phi = self.shapes[j, MOTION_DOFS.index(d)]
            for pre, sl in (("disp", slice(0, ns)), ("vel", slice(ns, 2 * ns)), ("acc", slice(2 * ns, 3 * ns))):
                cols.append(y[:, sl] @ phi)
                colsl.append(yl[:, sl] @ phi)
                lab.append(f"{pre}:{self.node_label(j)}.{d}")
        if cols:
            y = np.hstack([y, np.stack(cols, axis=1)])
            yl = np.hstack([yl, np.stack(colsl, axis=1)])
            labels = labels + lab
        return TransientResult(t, y, labels, yl, x, up, names, info)

    def _run_nonlinear(self, systems, ph, h, t, um, up, pt, dt, x0) -> TransientResult:
        """:meth:`run` with nonlinear elements; ``info`` also gets ``deflection``, ``force`` and ``events``."""
        from .nonlinear_response import NonlinearResponse
        lim = self.control is not None and self.control.limited
        nr = NonlinearResponse(systems, self.elements, self.steady,
                               [a.cmd for a in self.control.actuators] if lim else (),
                               self.control.limit if lim else None, self.control.rate if lim else None,
                               law=self.control.held.law if lim else ())
        r = nr.march(h, um, up, ph, x0, float(t[0]))
        info = self._info(dt, t, pt)
        info.update({k: r[k] for k in ("deflection", "force", "events", "limits") if k in r})
        return self._result(t, r["x"], r["y"], r["y_left"], list(nr.outputs), up, self._all_inputs()[0], info)

    def _run_limited(self, systems, ph, h, x, um, up, discrete):
        """Steps of :meth:`run` with the commands held within the actuator limits and the nonlinear elements of the
        control law (:class:`flaap.law_nonlinear.Held`); fills ``x``.  Between the samples a command is linear.  Where a load jumps or a store leaves, the demand can
        jump: the command follows at once without a rate limit and stays where it is with one.  Returns the inputs with
        the commands appended (left and right limits) and the use of the actuators."""
        held = self.control.held
        nc, nd, ne, nt = held.n, len(held.outputs), um.shape[1], x.shape[0]
        lim, rt = held.limit, held.rate
        parts = [(ss.C[-nd:], ss.D[-nd:, ne:], ss.D[-nd:, :ne]) for ss in systems]
        fast = ~np.isfinite(rt)
        um, up = (np.hstack([a, np.zeros((nt, nc))]) for a in (um, up))
        dem, sat = np.zeros((nt, nc)), np.zeros((nt, nc), bool)

        def right(k, w, i):                                               # just after t[k], in phase i
            C, Dc, De = parts[i]
            return held.solve(C @ x[k] + De @ up[k, :ne], Dc, np.where(fast, -lim, w), np.where(fast, lim, w))
        up[0, ne:], dem[0], sat[0] = right(0, np.zeros(nc), int(ph[0]))
        um[0] = up[0]
        for k in range(nt - 1):
            i = int(ph[k])
            C, Dc, De = parts[i]
            Phi, G1, G2 = discrete(k)
            w0, Gc = up[k, ne:], G2[:, ne:] / h[k]
            xp = Phi @ x[k] + G1 @ up[k] + G2[:, :ne] @ ((um[k + 1, :ne] - up[k, :ne]) / h[k]) - Gc @ w0
            w, dem[k + 1], sat[k + 1] = held.solve(
                C @ xp + De @ um[k + 1, :ne], Dc + C @ Gc, np.maximum(-lim, w0 - rt * h[k]), np.minimum(lim, w0 + rt * h[k]))
            x[k + 1] = xp + Gc @ w
            if not np.all(np.abs(x[k + 1]) < 1e12):
                raise ValueError(f"the response grows without bound (stopped {float(np.sum(h[:k + 1])):.4g} s after the "
                                 "start): within its deflection and rate limits the control cannot hold the aircraft. "
                                 "Raise the actuator limits, reduce the load, or end the run earlier")
            um[k + 1, ne:] = up[k + 1, ne:] = w
            j = int(ph[min(k + 1, nt - 2)])
            if j != i or np.any(um[k + 1, :ne] != up[k + 1, :ne]):
                up[k + 1, ne:], d, s = right(k + 1, w, j)
                dem[k + 1] = np.where(np.abs(d) > np.abs(dem[k + 1]), d, dem[k + 1])
                sat[k + 1] |= s & fast
        share = np.r_[0.0, h] @ sat / np.sum(h)
        return um, up, {"demand": dem, "command": up[:, ne:], "saturated": sat, "time_share": share}

    def static_solution(self, amplitudes=None) -> dict:
        """Steady state under constant inputs (default: the value each load history holds at the end,
        i.e. the step / ramp amplitudes and the released store weights; finite pulses give 0),
        ``(K - q A0) eta = Phi^T F`` -- the static aeroelastic deflection.
        Returns ``label -> value`` for all outputs of the last phase (restrained models only)."""
        if self.elements:
            raise ValueError("the static solution is that of the linear model: take with_elements([])")
        names, hist = self._all_inputs()
        u = np.array([h.final for h in hist] if amplitudes is None else amplitudes, float)
        ss = self.state_space(self.phase_times()[-1] + 1.0)
        try:
            xs = -np.linalg.solve(ss.A, ss.B @ u)
        except np.linalg.LinAlgError as exc:
            raise ValueError("no static solution: the system has rigid-body (zero) roots") from exc
        ys = ss.C @ xs + ss.D @ u
        out = dict(zip(ss.outputs, ys.tolist()))
        eta = xs[:self.ns]
        for j, d in self.responses:
            out[f"disp:{self.node_label(j)}.{d}"] = float(self.shapes[j, MOTION_DOFS.index(d)] @ eta)
        return out


# ----------------------------------------------------------------------
# post-release modes
# ----------------------------------------------------------------------
def transfer_state(pre: TransientAnalysis, post: TransientAnalysis, x) -> np.ndarray:
    """State of ``pre`` -> state of ``post`` (another mode basis on the same nodes): mass-weighted
    least-squares projection ``T = (Phi_2^T W Phi_2)^-1 Phi_2^T W Phi_1`` of the displacement,
    velocity and each aerodynamic lag block (``W`` = FE mass of ``post``, else the identity)."""
    if pre.nc or post.nc:
        raise ValueError("post-release modes are not available together with a control loop")
    P1 = pre.shapes.reshape(-1, pre.ns)
    P2 = post.shapes.reshape(-1, post.ns)
    if P1.shape[0] != P2.shape[0]:
        raise ValueError("both analyses must use the same structural nodes")
    W2 = post.fe.M @ P2 if post.fe is not None and not post.n_rigid else P2
    T = np.linalg.solve(P2.T @ W2, W2.T @ P1)
    L1, L2 = pre.rfa.beta.size, post.rfa.beta.size
    if L1 != L2:
        raise ValueError("both analyses need the same number of aerodynamic lag states")
    x = np.asarray(x, float)
    blocks = [T @ x[i * pre.ns:(i + 1) * pre.ns] for i in range(2 + L1)]
    return np.concatenate(blocks)


def run_with_post_release(pre: TransientAnalysis, post: TransientAnalysis, t_release: float, t_end: float,
                          dt: float | None = None) -> TransientResult:
    """Run ``pre`` (the model with the store) to ``t_release`` and continue with ``post`` (the modal
    model re-solved without the store, with its own loads incl. the store weight step) from the
    transferred state.  Both must request the same outputs."""
    if pre.elements or post.elements:
        raise ValueError("post-release modes are not available together with nonlinear elements")
    if pre.control is not None or post.control is not None:
        raise ValueError("post-release modes are not available together with controls (control law or pilot command)")
    r1 = pre.run(t_release, dt)
    r2 = post.run(t_end, dt if dt is not None else r1.info["dt"], t_start=t_release,
                  x0=transfer_state(pre, post, r1.x[-1]))
    if r1.labels != r2.labels:
        raise ValueError("the two analyses give different outputs: " + ", ".join(sorted(set(r1.labels) ^ set(r2.labels))))
    yl = np.vstack([r1.y_left, r2.y_left[1:]])
    yl[r1.t.size - 1] = r1.y_left[-1]
    y = np.vstack([r1.y[:-1], r2.y])
    info = dict(r2.info, steps=r1.info["steps"] + r2.info["steps"], phase_times=[0.0, float(t_release)],
                warnings=r1.info["warnings"] + r2.info["warnings"], post_release_modes=True)
    return TransientResult(np.concatenate([r1.t[:-1], r2.t]), y, r1.labels, yl, r2.x,
                           np.zeros((y.shape[0], 0)), [], info)
