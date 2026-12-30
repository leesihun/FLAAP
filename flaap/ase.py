"""Aeroservoelasticity (ASE): actuators, sensors, controllers and closed-loop analysis.

The aeroelastic plant is the RFA state space of
:class:`flaap.timedomain.AeroelasticSystem` with control-surface modes.
Its inputs are ``[w_g, w_g', delta, delta', delta'']`` per control
surface, and its outputs are ``eta``, ``eta'``, ``eta''`` (labels
``eta:x``, ``etad:x``, ``etadd:x``) plus any registered output groups,
such as loads from :func:`flaap.loads.station_output_group`.  This module
closes the loop around it::

           w_g, w_g'                                     loads ...
              |                                             ^
   u_cmd  +----------+  delta, delta',  +-----------+  eta, eta', eta''  +---------+  y
 -------->| actuator |----------------->| aeroelastic|------------------>| sensors |------+
   ^      +----------+  delta''         +-----------+                    +---------+      |
   |                                                                                      |
   +-------------------------------------- controller K(s) <------------------------------+

Signals and blocks
------------------
Every block is a :class:`flaap.timedomain.StateSpace` with named inputs
and outputs.  :func:`connect` joins any set of blocks by signal name, in
the manner of MATLAB's ``connect``: an input is fed by the output of the
same name.  Algebraic loops through feed-through terms are solved
exactly: with block outputs ``y = C x + D u`` and interconnection
``u = F y + E w``, ``y = (I - D F)^{-1} (C x + D E w)``.  Such loops
arise from acceleration sensors, which see ``delta''``, combined with a
proper controller.

Actuator
--------
:class:`Actuator` is a strictly proper transfer function
``delta / u_cmd = N(s) / D(s)``, realised in controllable companion form
``x' = A x + B u``, ``delta = C x``.  Its three outputs are consistent
derivatives of the actuator state::

    delta   = C x
    delta'  = C A x + C B u           (C B = 0 for relative degree >= 2)
    delta'' = C A^2 x + C A B u       (exact for relative degree >= 2)

Predefined forms (unit DC gain):

* first order ``1 / (tau s + 1)``. Relative degree 1, so ``delta''``
  contains ``C B u'``, which a proper state space cannot carry: the
  ``delta''`` output of :meth:`Actuator.state_space` lacks that term, and
  :class:`ASEModel` raises when a plant or sensor actually reads
  ``delta''`` of such an actuator (control inertia, apparent-mass
  aerodynamics, acceleration sensors on the control).  Use a
  second-order or higher actuator there;
* second order ``w^2 / (s^2 + 2 zeta w s + w^2)``;
* third order, the second-order form times ``1 / (tau s + 1)``.

Sensors
-------
:class:`Sensor` gives the vertical displacement, rate or acceleration
of a structural point: ``y = phi . eta (+ phi_c . delta)``, and the
same with ``eta'``/``eta''`` and ``delta'``/``delta''``.
:func:`section_sensor` covers the typical section and
:func:`beam_sensor` a point on a beam-modal wing.  A sensor can also
read a single generalised coordinate (``phi = e_j``).

Controllers
-----------
:func:`gain`, :func:`tf`, :func:`pid` (with a derivative filter),
:func:`lead_lag`, :func:`lead_compensator`, :func:`lowpass`,
:func:`washout`, :func:`notch`, :func:`sumblk`, :func:`series`,
:func:`parallel`, :func:`append` and :func:`feedback`.

Sign convention: the controller output is the actuator command
``u_cmd = K(s) y``, so the sign of the feedback is part of ``K``.  The
loop transfer function, broken at the actuator command, is
``L(s) = -K(s) G(s)``, where ``G`` is the transfer from ``u_cmd`` to
``y``.  The closed loop is then the standard negative-feedback loop
``1 + L``.

Analyses (:class:`ASEModel`)
----------------------------
* ``flutter(velocities, controller)``: eigenvalues of the closed-loop
  state matrix versus ``V`` (p-method tracking of the structural
  roots).  ``controller=None`` gives the open loop, with the actuator
  holding ``delta = 0``.
* ``loop(V, controller)`` / ``margins(V, controller)``: ``L(i w)``, gain
  and phase margins, and the Nyquist encirclement count ``N`` compared
  with the number ``P`` of unstable open-loop poles (stable iff
  ``N_ccw = P``).
* ``gust_response(V, H, Uds, controller)``: 1-cos gust time history.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np
import scipy.linalg as sla

from .timedomain import StateSpace

#: flutter_onset: a growing root with |lambda| <= SLOW_ROOT * V / SLOW_L is slow (a rigid-body drift with a time to
#: double of minutes, below the band of the aeroelastic roots); the same rule as the turbulence loads
#: (flaap.launcher.ase_routes.turbulence_stability), with the von Karman scale length 762 m when none is given
SLOW_ROOT, SLOW_L = 0.1, 762.0
#: a root with |Re| <= NEUTRAL_RTOL |lambda| is neutral (its real part is rounding noise of either sign)
NEUTRAL_RTOL = 1e-9

__all__ = [
    "ss", "gain", "tf", "pid", "lead_lag", "lead_compensator", "lowpass", "washout", "notch",
    "sumblk", "connect", "series", "parallel", "append", "feedback", "rename",
    "Actuator", "Sensor", "section_sensor", "beam_sensor", "ASEModel", "Margins",
    "loop_margins", "nyquist_encirclements", "bode_data",
    "check_actuator_ddot", "marginal_poles", "frequency_grid", "gain_zero",
    "pade_delay", "load_state_space", "SignalSensor", "Schedule", "ControlLaw", "feedthrough_cycles",
    "MimoMargins", "mimo_margins", "margin_scan", "MinStateSystem",
]


# ======================================================================
# elementary LTI blocks
# ======================================================================
def _names(x):
    return [x] if isinstance(x, str) else list(x)


def ss(A, B, C, D, inputs, outputs, states=None, prefix: str = "x") -> StateSpace:
    """:class:`StateSpace` with named inputs/outputs (arrays promoted to 2-D)."""
    inputs, outputs = _names(inputs), _names(outputs)
    A = np.atleast_2d(np.asarray(A, float)) if np.size(A) else np.zeros((0, 0))
    n = A.shape[0]
    B = np.asarray(B, float).reshape(n, len(inputs))
    C = np.asarray(C, float).reshape(len(outputs), n)
    D = np.asarray(D, float).reshape(len(outputs), len(inputs))
    states = list(states) if states is not None else [f"{prefix}{i + 1}" for i in range(n)]
    return StateSpace(A, B, C, D, states, inputs, outputs)


def gain(K, inputs, outputs) -> StateSpace:
    """Static gain ``y = K u`` (``K`` scalar or (nout, nin))."""
    inputs, outputs = _names(inputs), _names(outputs)
    K = np.broadcast_to(np.asarray(K, float), (len(outputs), len(inputs))) if np.ndim(K) == 0 \
        else np.asarray(K, float).reshape(len(outputs), len(inputs))
    return ss(np.zeros((0, 0)), np.zeros((0, len(inputs))), np.zeros((len(outputs), 0)), K, inputs, outputs)


def tf(num, den, input: str = "u", output: str = "y", prefix: str | None = None) -> StateSpace:
    """SISO transfer function ``num(s)/den(s)`` (coefficients in descending
    powers; proper) in controllable canonical form."""
    num = np.atleast_1d(np.asarray(num, float))
    den = np.atleast_1d(np.asarray(den, float))
    den = np.trim_zeros(den, "f")
    num = np.trim_zeros(num, "f") if np.any(num) else np.zeros(1)
    if num.size > den.size:
        raise ValueError("improper transfer function")
    a0 = den[0]
    den = den / a0
    num = np.r_[np.zeros(den.size - num.size), num / a0]
    n = den.size - 1
    D = num[0]
    r = num[1:] - D * den[1:]           # strictly proper remainder (descending, length n)
    if n == 0:
        return gain(D, input, output)
    A = np.zeros((n, n))
    A[0, :] = -den[1:]
    A[1:, :-1] = np.eye(n - 1)
    B = np.zeros((n, 1))
    B[0, 0] = 1.0
    C = r[None, :]
    pre = prefix or f"{output}.x"
    return ss(A, B, C, [[D]], input, output, [f"{pre}{i + 1}" for i in range(n)])


def tf_eval(num, den, s):
    """Evaluate ``num(s)/den(s)``."""
    return np.polyval(num, s) / np.polyval(den, s)


def pid(kp: float, ki: float = 0.0, kd: float = 0.0, tau_d: float | None = None,
        input: str = "e", output: str = "u") -> StateSpace:
    """``kp + ki/s + kd s/(tau_d s + 1)``. The derivative filter
    ``tau_d`` defaults to ``kd / kp / 10``, or 1e-3 s."""
    terms_num = [np.array([kp])]
    terms_den = [np.array([1.0])]
    if ki:
        terms_num.append(np.array([ki]))
        terms_den.append(np.array([1.0, 0.0]))
    if kd:
        td = tau_d if tau_d is not None else (abs(kd / kp) / 10 if kp else 1e-3)
        terms_num.append(np.array([kd, 0.0]))
        terms_den.append(np.array([td, 1.0]))
    num, den = np.array([0.0]), np.array([1.0])
    for n_, d_ in zip(terms_num, terms_den):
        num = np.polyadd(np.polymul(num, d_), np.polymul(n_, den))
        den = np.polymul(den, d_)
    return tf(num, den, input, output)


def lead_lag(k: float, w_zero: float, w_pole: float, input: str = "u", output: str = "y") -> StateSpace:
    """``k (s/w_zero + 1) / (s/w_pole + 1)``. This is a lead for
    ``w_pole > w_zero`` and a lag otherwise."""
    return tf([k / w_zero, k], [1.0 / w_pole, 1.0], input, output)


def lead_compensator(phase_deg: float, w_center: float, k: float = 1.0, input: str = "u",
                     output: str = "y") -> StateSpace:
    """Lead (``phase_deg > 0``) or lag (``< 0``) network with its maximum
    phase ``phase_deg`` at ``w_center`` and gain ``k`` at that frequency."""
    s = np.sin(np.radians(abs(phase_deg)))
    a = (1 + s) / (1 - s)
    wz, wp = (w_center / np.sqrt(a), w_center * np.sqrt(a))
    if phase_deg < 0:
        wz, wp = wp, wz
    g = abs(tf_eval([1 / wz, 1], [1 / wp, 1], 1j * w_center))
    return lead_lag(k / g, wz, wp, input, output)


def lowpass(w: float, order: int = 2, zeta: float = 0.7071, input: str = "u", output: str = "y") -> StateSpace:
    """Unit-DC-gain low-pass filter: first order ``w/(s+w)`` or second order
    ``w^2/(s^2 + 2 zeta w s + w^2)``."""
    if order == 1:
        return tf([w], [1.0, w], input, output)
    if order == 2:
        return tf([w * w], [1.0, 2 * zeta * w, w * w], input, output)
    raise ValueError("order must be 1 or 2")


def washout(w: float, input: str = "u", output: str = "y") -> StateSpace:
    """High-pass (washout) filter ``s / (s + w)``."""
    return tf([1.0, 0.0], [1.0, w], input, output)


def notch(w0: float, zeta_num: float = 0.02, zeta_den: float = 0.5, input: str = "u",
          output: str = "y") -> StateSpace:
    """Notch ``(s^2 + 2 zn w0 s + w0^2) / (s^2 + 2 zd w0 s + w0^2)``."""
    return tf([1.0, 2 * zeta_num * w0, w0 * w0], [1.0, 2 * zeta_den * w0, w0 * w0], input, output)


def sumblk(output: str, inputs, signs=None) -> StateSpace:
    """Summing junction ``output = sum(sign_i * input_i)``."""
    inputs = _names(inputs)
    signs = np.ones(len(inputs)) if signs is None else np.asarray(signs, float)
    return gain(signs[None, :], inputs, output)


def rename(sys: StateSpace, inputs: dict | None = None, outputs: dict | None = None,
           prefix: str | None = None) -> StateSpace:
    """Copy of ``sys`` with renamed signals (and optionally prefixed states)."""
    ins = [(inputs or {}).get(n, n) for n in sys.inputs]
    outs = [(outputs or {}).get(n, n) for n in sys.outputs]
    st = [f"{prefix}{s}" for s in sys.states] if prefix else list(sys.states)
    return StateSpace(sys.A.copy(), sys.B.copy(), sys.C.copy(), sys.D.copy(), st, ins, outs)


def connect(blocks, inputs, outputs, check: bool = True) -> StateSpace:
    """Interconnect named blocks.

    Every block input whose name matches an output of some block is fed
    by that signal.  Any remaining input must be one of the external
    ``inputs`` (otherwise it is set to zero, and ``check`` raises).
    ``outputs`` may list any internal signal or external input.
    Algebraic loops are solved exactly (an error is raised if
    ``I - D F`` is singular, i.e. the loop is ill-posed).
    """
    blocks = list(blocks)
    inputs, outputs = _names(inputs), _names(outputs)
    A = sla.block_diag(*[b.A for b in blocks]) if blocks else np.zeros((0, 0))
    A = np.atleast_2d(A) if A.size else np.zeros((sum(b.A.shape[0] for b in blocks),) * 2)
    n = A.shape[0]
    nu = sum(len(b.inputs) for b in blocks)
    ny = sum(len(b.outputs) for b in blocks)
    B = np.zeros((n, nu))
    C = np.zeros((ny, n))
    D = np.zeros((ny, nu))
    states, uin, yout = [], [], []
    i0 = j0 = k0 = 0
    for b in blocks:
        nb, mb, pb = b.A.shape[0], len(b.inputs), len(b.outputs)
        B[i0:i0 + nb, j0:j0 + mb] = b.B
        C[k0:k0 + pb, i0:i0 + nb] = b.C
        D[k0:k0 + pb, j0:j0 + mb] = b.D
        states += list(b.states)
        uin += list(b.inputs)
        yout += list(b.outputs)
        i0, j0, k0 = i0 + nb, j0 + mb, k0 + pb
    if len(set(yout)) != len(yout):
        dup = sorted({y for y in yout if yout.count(y) > 1})
        raise ValueError(f"duplicate output signals: {dup}")
    yidx = {y: i for i, y in enumerate(yout)}
    F = np.zeros((nu, ny))
    E = np.zeros((nu, len(inputs)))
    missing = []
    for j, name in enumerate(uin):
        if name in yidx:
            F[j, yidx[name]] = 1.0
        elif name in inputs:
            E[j, inputs.index(name)] = 1.0
        else:
            missing.append(name)
    if check and missing:
        raise ValueError(f"unconnected inputs: {sorted(set(missing))}")
    IDF = np.eye(ny) - D @ F
    Mi = np.linalg.solve(IDF, np.hstack([C, D @ E]))
    Cy, Dy = Mi[:, :n], Mi[:, n:]
    Acl = A + B @ F @ Cy
    Bcl = B @ (F @ Dy + E)
    rows_C, rows_D = [], []
    for o in outputs:
        if o in yidx:
            rows_C.append(Cy[yidx[o]])
            rows_D.append(Dy[yidx[o]])
        elif o in inputs:
            rows_C.append(np.zeros(n))
            e = np.zeros(len(inputs))
            e[inputs.index(o)] = 1.0
            rows_D.append(e)
        else:
            raise ValueError(f"unknown output signal '{o}'")
    Cc = np.array(rows_C).reshape(len(outputs), n)
    Dc = np.array(rows_D).reshape(len(outputs), len(inputs))
    return StateSpace(Acl, Bcl, Cc, Dc, states, inputs, outputs)


def series(*blocks) -> StateSpace:
    """Cascade ``blocks[0] -> blocks[1] -> ...``.  Signals are matched by
    name where possible; otherwise outputs of block ``i`` feed the
    inputs of block ``i+1`` in order (the inputs are renamed)."""
    blocks = list(blocks)
    out = [blocks[0]]
    for b in blocks[1:]:
        prev = out[-1]
        if not set(b.inputs) & set(prev.outputs):
            if len(b.inputs) != len(prev.outputs):
                raise ValueError("cannot match signals by order")
            b = rename(b, inputs=dict(zip(b.inputs, prev.outputs)))
        out.append(b)
    ext = [u for u in blocks[0].inputs]
    return connect(out, ext, out[-1].outputs)


def parallel(*blocks, output: str | None = None) -> StateSpace:
    """Sum of blocks with identical inputs and single (or same) outputs."""
    out_name = output or blocks[0].outputs[0]
    rb = [rename(b, outputs={b.outputs[0]: f"__par{i}"}, prefix=f"p{i}.") for i, b in enumerate(blocks)]
    s = sumblk(out_name, [f"__par{i}" for i in range(len(blocks))])
    return connect(rb + [s], list(blocks[0].inputs), [out_name])


def append(*blocks) -> StateSpace:
    """Block-diagonal stacking (no connections)."""
    ins = sum((list(b.inputs) for b in blocks), [])
    outs = sum((list(b.outputs) for b in blocks), [])
    return connect(blocks, ins, outs, check=False)


def feedback(plant: StateSpace, controller: StateSpace, inputs=None, outputs=None) -> StateSpace:
    """Close ``controller`` around ``plant`` by signal names: controller
    inputs are plant outputs and controller outputs are plant inputs.
    The sign is in the controller (positive interconnection)."""
    ext = [u for u in plant.inputs if u not in controller.outputs] if inputs is None else _names(inputs)
    outs = list(plant.outputs) if outputs is None else _names(outputs)
    return connect([plant, controller], ext, outs)


# ======================================================================
# actuator and sensors
# ======================================================================
@dataclass
class Actuator:
    """Actuator ``delta / u_cmd = num(s) / den(s)`` (strictly proper) of a control surface or a force effector.

    ``name`` is the control-surface name of the aeroelastic plant (its
    inputs are ``name``, ``name_dot`` and ``name_ddot``) or that of a :class:`ForceEffector`.  The command
    input is ``name_cmd``.  ``unit``: that of the output, ``rad`` for a surface.
    """

    name: str
    num: np.ndarray
    den: np.ndarray
    unit: str = "rad"

    @classmethod
    def first_order(cls, name: str, tau: float) -> "Actuator":
        return cls(name, np.array([1.0]), np.array([tau, 1.0]))

    @classmethod
    def second_order(cls, name: str, wn: float, zeta: float = 0.7) -> "Actuator":
        return cls(name, np.array([wn * wn]), np.array([1.0, 2 * zeta * wn, wn * wn]))

    @classmethod
    def third_order(cls, name: str, wn: float, zeta: float = 0.7, tau: float = 0.0) -> "Actuator":
        den = np.polymul([1.0, 2 * zeta * wn, wn * wn], [tau, 1.0])
        return cls(name, np.array([wn * wn]), den)

    @property
    def order(self) -> int:
        return int(np.trim_zeros(np.asarray(self.den, float), "f").size - 1)

    @property
    def relative_degree(self) -> int:
        return self.order - int(np.trim_zeros(np.asarray(self.num, float), "f").size - 1)

    @property
    def cmd(self) -> str:
        return f"{self.name}_cmd"

    def response(self, w):
        return tf_eval(self.num, self.den, 1j * np.asarray(w, float))

    def state_space(self) -> StateSpace:
        """``u_cmd -> [delta, delta', delta'']`` (see module docstring).  For relative degree 1 the
        ``delta''`` output omits the ``C B u'`` term; :class:`ASEModel` refuses such an actuator
        wherever ``delta''`` is consumed (:func:`check_actuator_ddot`)."""
        if self.relative_degree < 1:
            raise ValueError("actuator transfer function must be strictly proper")
        base = tf(self.num, self.den, self.cmd, self.name, prefix=f"act:{self.name}.")
        A, B, C = base.A, base.B, base.C
        Cf = np.vstack([C, C @ A, C @ A @ A])
        Df = np.vstack([np.zeros((1, 1)), C @ B, C @ A @ B])
        if self.relative_degree >= 2:
            Df[1] = 0.0
        return StateSpace(A, B, Cf, Df, list(base.states), [self.cmd],
                          [self.name, f"{self.name}_dot", f"{self.name}_ddot"])


def limited_command(c, D, lo, hi):
    """``w = clip(c + D w, lo, hi)`` by active sets: the commands ``w`` behind their limiters, the demands ``c + D w``
    and which of them are held at a bound."""
    nc = len(c)
    side = np.zeros(nc, int)
    w = np.clip(c, lo, hi)
    for _ in range(4 * nc + 8):
        f = side == 0
        w = np.where(side > 0, hi, np.where(side < 0, lo, 0.0))
        if f.any():
            w[f] = np.linalg.solve(np.eye(int(f.sum())) - D[np.ix_(f, f)], (c + D[:, ~f] @ w[~f])[f])
        d = np.where(f, w, c + D @ w)
        new = np.where(d > hi, 1, np.where(d < lo, -1, 0))
        if np.array_equal(new, side):
            return w, d, side != 0
        side = new
    w = np.clip(w, lo, hi)                                # no consistent set (loop gain above 1 through D): last iterate
    return w, c + D @ w, side != 0


def simulate_limited(sys: StateSpace, t, u, commands, limit=None, rate=None, law=()) -> dict:
    """Response of a loop broken at the actuator ``commands`` and closed through limiters: the command that reaches
    each actuator follows the demand within ``|u| <= limit`` [rad] and ``|du/dt| <= rate`` [rad/s] (``None`` / ``inf``:
    no limit; one value per command).  ``sys`` reads ``<cmd>__in`` and gives ``<cmd>__out`` (the demand); ``u`` holds
    its other inputs in order.  Without saturation this is the linear closed loop: the command is first-order held and
    the direct feed-through of the loop is solved at every step.  ``law``: nonlinear elements of the control law
    (:class:`flaap.law_nonlinear.LawElement`), at which ``sys`` is broken as well (:meth:`ControlLaw.cut`).

    Returns ``t``, ``y``, ``outputs``, ``demand``, ``command`` and ``saturated`` (bool), each (nt, n_cmd + n_law)."""
    from .law_nonlinear import Held
    t, u = np.asarray(t, float), np.asarray(u, float).reshape(len(t), -1)
    held = Held(commands, limit, rate, law)
    nc, lim, rt = held.n, held.limit, held.rate
    ci = [sys.inputs.index(n) for n in held.inputs]
    ei = [i for i in range(len(sys.inputs)) if i not in ci]
    oi = [sys.outputs.index(n) for n in held.outputs]
    dt = t[1] - t[0]
    Phi, G1, G2 = sys.discretize(dt)
    Co = np.atleast_2d(sys.C[oi])
    Doc, Doe = sys.D[np.ix_(oi, ci)], sys.D[np.ix_(oi, ei)]
    De = Doc + Co @ G2[:, ci] / dt                        # demand(k+1) per command(k+1)

    nt = t.size
    U = np.zeros((nt, len(sys.inputs)))
    U[:, ei] = u
    dem, sat = np.zeros((nt, nc)), np.zeros((nt, nc), bool)
    x = np.zeros((nt, sys.n))
    start = np.where(np.isfinite(rt), 0.0, lim)
    U[0, ci], dem[0], sat[0] = held.solve(Doe @ u[0], Doc, -start, start)
    for k in range(nt - 1):
        w0 = U[k, ci]
        xp = Phi @ x[k] + G1 @ U[k]
        xp += G2[:, ei] @ (u[k + 1] - u[k]) / dt - G2[:, ci] @ w0 / dt
        lo, hi = np.maximum(-lim, w0 - rt * dt), np.minimum(lim, w0 + rt * dt)
        w, dem[k + 1], sat[k + 1] = held.solve(Co @ xp + Doe @ u[k + 1], De, lo, hi)
        U[k + 1, ci] = w
        x[k + 1] = xp + G2[:, ci] @ w / dt
        if not np.all(np.abs(x[k + 1]) < 1e12):
            raise ValueError(f"the response with the {'limited actuators' if not law else 'nonlinear control law'} "
                             f"diverges (t = {t[k + 1]:.3g} s)")
    return {"t": t, "y": x @ sys.C.T + U @ sys.D.T, "outputs": list(sys.outputs), "demand": dem,
            "command": U[:, ci], "saturated": sat}


def check_actuator_ddot(actuators, blocks) -> None:
    """Raise when a relative-degree-1 actuator's ``delta''`` is read with a non-zero coefficient by any
    of ``blocks`` (its ``delta''`` would miss the impulsive ``C B u_cmd'`` term)."""
    for a in actuators:
        if a.relative_degree >= 2:
            continue
        sig = f"{a.name}_ddot"
        for b in blocks:
            if sig in b.inputs:
                j = b.inputs.index(sig)
                if np.any(np.asarray(b.B)[:, j] != 0) or np.any(np.asarray(b.D)[:, j] != 0):
                    raise ValueError(
                        f"actuator '{a.name}' has relative degree {a.relative_degree}: its delta'' contains "
                        f"u_cmd' (C B u'), which a proper state space cannot carry, but '{sig}' is used "
                        f"(control inertia, apparent-mass aerodynamics or an acceleration sensor on the "
                        f"control).  Use a second- or higher-order actuator.")


@dataclass
class Sensor:
    """Point (or generalised-coordinate) sensor.

    ``y = phi . eta + phi_c . delta`` for ``kind='disp'``, and the first
    or second derivatives for ``'rate'`` and ``'acc'``.  ``phi`` has
    length ``ns`` (structural DOFs) and ``phi_c`` length ``n_ctrl``.
    ``gain`` scales the output (sensor sensitivity).
    """

    name: str
    phi: np.ndarray
    kind: str = "acc"
    phi_c: np.ndarray | None = None
    gain: float = 1.0

    def block(self, struct_names, ctrl_names) -> StateSpace:
        tag = {"disp": ("eta", ""), "rate": ("etad", "_dot"), "acc": ("etadd", "_ddot")}[self.kind]
        ins = [f"{tag[0]}:{s}" for s in struct_names]
        K = [np.asarray(self.phi, float) * self.gain]
        if ctrl_names and self.phi_c is not None:
            ins += [f"{c}{tag[1]}" for c in ctrl_names]
            K.append(np.asarray(self.phi_c, float) * self.gain)
        return gain(np.concatenate(K)[None, :], ins, self.name)


def section_sensor(sec, x: float, kind: str = "acc", name: str | None = None,
                   flap_dof: bool | str = "ctrl") -> Sensor:
    """Vertical motion (up) of chord point ``x`` (m aft of mid-chord) of a
    :class:`~flaap.models.typical_section.TypicalSection`::

        z = h - (x - a b) alpha - (x - c b) beta [x > c b]

    ``flap_dof='ctrl'``: the flap is a control input (2 structural DOFs);
    ``'struct'``: the flap is the third structural DOF.
    """
    b = sec.b
    xa, xc = sec.a * b, sec.c * b
    pf = -(x - xc) if x > xc else 0.0
    name = name or f"{kind}@{x:+.3f}"
    if flap_dof == "struct":
        return Sensor(name, np.array([1.0, -(x - xa), pf]), kind)
    return Sensor(name, np.array([1.0, -(x - xa)]), kind, np.array([pf]))


def beam_sensor(modal, x: float, y: float, x_ea: float, kind: str = "acc", name: str | None = None,
                flap: tuple | None = None, nstruct: int | None = None) -> Sensor:
    """Vertical motion of point ``(x, y)`` of a beam-modal wing,
    ``z = w(y) - (x - x_ea) ry(y)`` (``ry`` nose up), interpolated
    linearly between the beam nodes.  ``flap = (x_h, y0, y1)`` adds
    the flap rotation ``-(x - x_h)`` when the point lies on the flap.
    """
    ny = modal.nodes[:, 1]
    o = np.argsort(ny)
    phi = np.array([np.interp(y, ny[o], modal.shapes[o, 2, i]) - (x - x_ea) * np.interp(y, ny[o], modal.shapes[o, 4, i])
                    for i in range(modal.nmodes)])
    if nstruct is not None:
        phi = np.r_[phi, np.zeros(nstruct - phi.size)]
    pc = None
    if flap is not None:
        x_h, y0, y1 = flap
        pc = np.array([-(x - x_h) if (x > x_h and y0 <= y <= y1) else 0.0])
    return Sensor(name or f"{kind}@({x:.2f},{y:.2f})", phi, kind, pc)


# ======================================================================
# loop analysis helpers
# ======================================================================
@dataclass
class Margins:
    """Stability margins of a SISO loop ``L(i w)`` (negative feedback ``1 + L``)."""

    gain_margins: list            # (factor, dB, w) at phase crossovers (L real negative)
    phase_margins: list           # (deg, w) at gain crossovers (|L| = 1)
    gm_upper: float               # smallest factor > 1 that destabilises (inf if none)
    gm_lower: float               # largest factor < 1 that destabilises (0 if none)
    pm: float                     # smallest |phase margin| [deg] (inf if no crossover)
    w_pm: float
    w_gm: float                   # frequency of the upper gain margin
    P: int                        # unstable open-loop poles
    N_ccw: int                    # counter-clockwise encirclements of -1
    nyquist_stable: bool
    closed_loop_stable: bool | None = None

    @property
    def gm_upper_db(self):
        return 20 * np.log10(self.gm_upper) if np.isfinite(self.gm_upper) else np.inf

    @property
    def gm_lower_db(self):
        return 20 * np.log10(self.gm_lower) if self.gm_lower > 0 else -np.inf

    def summary(self) -> str:
        s = [f"P = {self.P} unstable open-loop poles, N_ccw = {self.N_ccw} -> "
             f"{'stable' if self.nyquist_stable else 'UNSTABLE'} (Nyquist)"]
        if self.closed_loop_stable is not None:
            s[-1] += f", eigenvalues: {'stable' if self.closed_loop_stable else 'UNSTABLE'}"
        s.append(f"gain margins: upper {self.gm_upper_db:+.2f} dB @ {self.w_gm:.2f} rad/s, "
                 f"lower {self.gm_lower_db:+.2f} dB")
        s.append(f"phase margin: {self.pm:.2f} deg @ {self.w_pm:.2f} rad/s")
        return "\n".join(s)


def frequency_grid(A, wmin: float, wmax: float, n: int = 3000, dense: int = 400) -> np.ndarray:
    """Log grid refined around the lightly damped poles of ``A``."""
    w = list(np.geomspace(wmin, wmax, n))
    for lam in np.linalg.eigvals(A):
        if lam.imag > wmin and lam.imag < wmax:
            bw = max(abs(lam.real), 1e-4 * lam.imag)
            w += list(lam.imag + bw * np.sinh(np.linspace(-6, 6, dense)) / 10)
    w = np.array(w)
    return np.unique(w[(w >= wmin) & (w <= wmax)])


def marginal_poles(poles, tol: float = 1e-7):
    """Split open-loop poles: ``(P, m0, [(w0, m), ...])`` = number with ``Re > tol (1 + |p|)``, the
    multiplicity of poles at the origin, and the multiplicities of the marginal poles on the positive
    imaginary axis (``|Re| <= tol (1 + |p|)``), merged when closer than ``1e-6 (1 + w0)``."""
    p = np.asarray(poles, complex).ravel()
    t = tol * (1.0 + np.abs(p))
    P = int(np.sum(p.real > t))
    marg = p[np.abs(p.real) <= t]
    m0 = int(np.sum(np.abs(marg) <= 1e3 * tol * 1.0))
    ws = np.sort(marg.imag[marg.imag > 1e3 * tol])
    groups = []
    for x in ws:
        if groups and abs(x - groups[-1][0]) <= 1e-6 * (1.0 + x):
            groups[-1][1] += 1
        else:
            groups.append([float(x), 1])
    return P, m0, [tuple(g) for g in groups]


def _origin_order(L, w) -> int:
    """Number of integrators guessed from the low-frequency slope of ``|L|`` (used only when the
    open-loop poles are not given)."""
    if w.size < 2 or abs(L[0]) < 10.0 or w[0] <= 0:
        return 0
    slope = -(np.log(abs(L[1])) - np.log(abs(L[0]))) / (np.log(w[1]) - np.log(w[0]))
    return max(int(round(slope)), 0)


def nyquist_encirclements(L, w=None, poles=None, tol: float = 1e-7) -> int:
    """Counter-clockwise encirclements of -1 by ``L(s)`` along the Nyquist contour, from samples on
    ``s = i w``, ``w > 0`` ascending and ending where ``|L| << 1``.

    The count is ``Delta arg(1 + L) / 2 pi`` along the contour (up the imaginary axis, closed by the
    large right half-circle), using conjugate symmetry for ``w < 0``.  Open-loop poles on the
    imaginary axis (integrators, rigid-body modes, undamped modes) are passed round on small
    semicircles to their right, so they count as *stable* poles (not in ``P``).  Across such a
    semicircle ``|L| -> inf`` and ``arg L`` turns by ``-m pi`` for a pole of multiplicity ``m``; the
    sampled ``arg(1 + L)`` on both sides fixes the jump up to ``2 pi n``, and ``n`` is chosen so the
    jump is the one nearest ``-m pi`` (with ``m = 0`` this is the plain passage through ``w = 0``).

    ``poles`` (open-loop eigenvalues, optional) locates the marginal poles; without it only
    integrators at the origin are detected, from the low-frequency slope of ``|L|``.  Without ``w``
    (old call form) the samples are taken as continuous and no indentation is applied beyond the
    passage through ``w = 0``.
    """
    L = np.asarray(L, complex)
    f = 1.0 + L
    th = np.angle(f)
    if w is None:
        th = np.unwrap(th)
        return int(np.round(2 * (th[-1] - th[0]) / (2 * np.pi)))
    w = np.asarray(w, float)
    if poles is not None:
        _, m0, imag = marginal_poles(poles, tol)
    else:
        m0, imag = _origin_order(L, w), []

    def branch(d, m):
        return d + 2 * np.pi * np.round((-m * np.pi - d) / (2 * np.pi))

    # split at the marginal pole frequencies inside the grid
    cuts = [(w0, m) for w0, m in imag if w[0] < w0 < w[-1]]
    edges = [0] + [int(np.searchsorted(w, w0)) for w0, _ in cuts] + [w.size]
    total = 0.0
    for a, b in zip(edges[:-1], edges[1:]):
        if b - a >= 2:
            seg = np.unwrap(th[a:b])
            total += seg[-1] - seg[0]
    for (w0, m), e in zip(cuts, edges[1:-1]):
        if 0 < e < w.size:
            total += branch(th[e] - th[e - 1], m)
    # w < 0 by symmetry, plus the passage / indentation through w = 0
    total = 2 * total + branch(2 * th[0], m0)
    return int(np.round(total / (2 * np.pi)))


def loop_margins(L, w, P: int = 0, poles=None, tol: float = 1e-7) -> Margins:
    """Gain/phase margins and the Nyquist count from samples ``L(i w)``.

    ``poles`` (the open-loop eigenvalues, optional) lets the Nyquist count indent round poles on the
    imaginary axis (see :func:`nyquist_encirclements`); ``P`` is then recounted from them as the poles
    with ``Re > tol (1 + |p|)``.  Phase crossovers are searched between grid points (intervals that
    straddle a marginal pole are skipped) and at ``w -> 0``: when ``L`` has no integrator and its
    lowest-frequency sample is real and negative (phase within 0.5 deg of -180 deg), ``L(0)`` gives
    the gain factor ``-1 / L(0)`` reported at ``w = 0``.
    """
    L = np.asarray(L)
    w = np.asarray(w, float)
    m0, imag = 0, []
    if poles is not None:
        P, m0, imag = marginal_poles(poles, tol)
    else:
        m0 = _origin_order(L, w)
    skip = np.zeros(max(w.size - 1, 0), bool)
    for w0, _ in imag:
        j = int(np.searchsorted(w, w0))
        if 0 < j < w.size:
            skip[j - 1] = True
    gms = []
    if m0 == 0 and w.size and L[0].real < 0 and abs(L[0].imag) <= np.tan(np.radians(0.5)) * abs(L[0].real):
        g = -1.0 / L[0].real
        gms.append((g, 20 * np.log10(g), 0.0))
    im = L.imag
    for j in np.nonzero((np.sign(im[:-1]) * np.sign(im[1:]) < 0) & ~skip)[0]:
        f = im[j] / (im[j] - im[j + 1])
        Lr = L[j].real + f * (L[j + 1].real - L[j].real)
        wj = w[j] + f * (w[j + 1] - w[j])
        if Lr < 0:
            g = -1.0 / Lr
            gms.append((g, 20 * np.log10(g), wj))
    pms = []
    mag = np.abs(L)
    for j in np.nonzero((np.sign(mag[:-1] - 1) * np.sign(mag[1:] - 1) < 0) & ~skip)[0]:
        f = (1 - mag[j]) / (mag[j + 1] - mag[j])
        Lc = L[j] + f * (L[j + 1] - L[j])
        wj = w[j] + f * (w[j + 1] - w[j])
        pm = (np.degrees(np.angle(Lc)) + 180.0 + 180.0) % 360.0 - 180.0
        pms.append((pm, wj))
    up = [g for g in gms if g[0] > 1]
    lo = [g for g in gms if g[0] < 1]
    gmu = min(up, key=lambda g: g[0]) if up else (np.inf, np.inf, np.nan)
    gml = max(lo, key=lambda g: g[0]) if lo else (0.0, -np.inf, np.nan)
    pm = min(pms, key=lambda p: abs(p[0])) if pms else (np.inf, np.nan)
    N = nyquist_encirclements(L, w, poles, tol)
    return Margins(gms, pms, gmu[0], gml[0], abs(pm[0]), pm[1], gmu[2], P, N, N == P)


def bode_data(L, w) -> dict:
    """Magnitude (dB) and unwrapped phase (deg) of ``L(i w)``."""
    L = np.asarray(L)
    return {"w": np.asarray(w), "mag_db": 20 * np.log10(np.abs(L) + 1e-300),
            "phase_deg": np.degrees(np.unwrap(np.angle(L)))}


# ======================================================================
# ASE model
# ======================================================================
@dataclass
class ForceEffector:
    """Force, moment or generalized load on the structure that an actuator drives (jet, shaker, reaction wheel, piezo patch).

    ``b`` (ns,): generalized force per unit of the actuator output, ``sum_r Phi(node_r)^T p_r`` for the nodal loads
    ``nodal = [(node index, p (6,)), ...]``.  It acts on the structure only: no air load and no inertia of its own.
    ``feed``: ``{plant output: load per unit output}``, the direct part of station loads by summation of forces
    (nodes beyond the cut)."""
    b: np.ndarray
    nodal: list = field(default_factory=list)
    unit: str = "N"
    feed: dict = field(default_factory=dict)

    def __post_init__(self):
        self.b = np.asarray(self.b, float).ravel()


def hinge_plant(system, V: float, rho: float, gust: bool = True, hinges=None, elements=(), forces=None,
                effectors=None) -> StateSpace:
    """State space of ``system`` with the actuator side of the ``hinges`` (:class:`ASEModel`) and the input
    ``nl_in:<name>`` (force) and the output ``nl:<name>`` (deflection) of every nonlinear element.

    More inputs, after those of ``system``: ``<name>, <name>_dot`` (actuator output and its rate) per hinge, ``<name>``
    per force effector (``effectors``: ``{name: ForceEffector}``), then ``force1...`` per column of ``forces``.  An element that is one of those hinges sees the rotation of the surface
    relative to the actuator."""
    hinges, effectors = hinges or {}, effectors or {}
    own = [np.zeros((system.ns, 0)) if forces is None else np.asarray(forces, float).reshape(system.ns, -1)]
    cols = [np.c_[b[:system.ns] * K, b[:system.ns] * C] for b, K, C in hinges.values()]
    cols += [f.b[:system.ns, None] for f in effectors.values()]
    F = np.hstack(cols + own)
    if elements:
        from .nonlinear_response import element_plant
        P = element_plant(system, elements, V, rho, gust=gust, forces=F)
    elif F.shape[1]:
        P = system.state_space(V, rho, gust=gust, outputs=True, forces=F)
    else:
        return system.state_space(V, rho, gust=gust, outputs=True)
    n0 = P.inputs.index("force1") if F.shape[1] else 0
    names = [f"{c}{d}" for c in hinges for d in ("", "_dot")] + list(effectors) + [f"force{j + 1}" for j in range(own[0].shape[1])]
    P.inputs = P.inputs[:n0] + names + P.inputs[n0 + len(names):] if names else P.inputs
    D = np.array(P.D, float)
    for e in elements:
        c = hinge_of(e, hinges)
        if c is not None:
            D[P.outputs.index(f"nl:{e.name}"), P.inputs.index(c)] -= 1.0
    for c, f in effectors.items():
        for lab, x in f.feed.items():
            if lab in P.outputs:
                D[P.outputs.index(lab), P.inputs.index(c)] += x
    P.D = D
    return P


def hinge_of(element, hinges):
    """Name of the hinge in ``hinges`` whose spring ``element`` is, or None."""
    for c, (b, _, _) in (hinges or {}).items():
        e = np.asarray(element.b, float)
        n = min(e.size, b.size)
        if np.allclose(e[:n], b[:n], rtol=1e-12, atol=1e-14):
            return c
    return None


class ASEModel:
    """Closed-loop aeroservoelastic model.

    Parameters
    ----------
    system : AeroelasticSystem
        Plant with ``n_ctrl`` control surfaces.
    actuators : list of Actuator
        One per control surface (``Actuator.name`` must match the
        control-mode name), hinge or force effector.
    sensors : list of Sensor
    rho : float
        Air density.
    hinges : dict, optional
        ``{actuator name: (b, K, C)}``: actuators that turn their surface through a hinge spring.  The surface rotation
        is then a structural coordinate of the plant (``b``: its rotation per unit coordinate), not a control mode; the
        actuator output ``d`` is the moving end of the spring ``K`` (damping ``C``) and loads the structure with
        ``b (K d + C d')``.
    effectors : dict, optional
        ``{actuator name: ForceEffector}``: actuators whose output is a force (moment, generalized load) on the structure.
    elements, steady : optional
        Nonlinear elements (:class:`flaap.nonlinear_fe.Element`) and the load each carries in trimmed flight.  Only the
        time responses use them; ``flutter``, the margins and the transfer functions are those of ``system``.
    """

    def __init__(self, system, actuators, sensors, rho: float, hinges=None, elements=(), steady=None,
                 effectors=None):
        self.system = system
        self.effectors = dict(effectors or {})
        self.hinges = {k: (np.asarray(b, float).ravel(), float(K), float(C)) for k, (b, K, C) in (hinges or {}).items()}
        self.elements = list(elements or ())
        self.steady = None if steady is None else list(steady)
        self.actuators = list(actuators)
        self.sensors = list(sensors)
        self.rho = float(rho)
        self.direct = None               # flaap.ase_direct.DirectLoop: margins on the tabulated GAFs instead of the fit
        ns = system.ns
        self.struct_names = list(system.names[:ns])
        self.ctrl_names = list(system.names[ns:])
        for a in self.actuators:
            if a.name in self.hinges:
                if a.relative_degree < 2:
                    raise ValueError(f"actuator '{a.name}' turns its surface through a hinge spring; its transfer "
                                     "function then needs a denominator at least two orders above the numerator")
            elif a.name not in self.ctrl_names and a.name not in self.effectors:
                raise ValueError(f"actuator '{a.name}' is not a control mode {self.ctrl_names}")

    def load_paths(self) -> dict:
        """``{actuator name: (b, K, C)}`` of the actuators that load the structure with ``b (K d + C d')`` and are no
        control modes: hinge springs and force effectors."""
        return {**self.hinges, **{c: (f.b, 1.0, 0.0) for c, f in self.effectors.items()}}

    @property
    def nl_names(self):
        """Outputs of the plant that belong to the nonlinear elements (their deflections)."""
        return [f"nl:{e.name}" for e in self.elements]

    @property
    def nl_inputs(self):
        """Inputs of the plant that belong to the nonlinear elements (their forces)."""
        return [f"nl_in:{e.name}" for e in self.elements]

    def marcher(self, S: StateSpace, limit=None, rate=None, law=()):
        """``S`` ready for ``simulate``: itself, or with the nonlinear elements (and the limits of the commands
        ``<cmd>__in`` it then still has as inputs)."""
        if not self.elements:
            return S
        from .nonlinear_response import NonlinearResponse
        cut = [c for c in self.commands if f"{c}__in" in S.inputs]
        return NonlinearResponse(S, self.elements, self.steady, cut, limit if cut else None, rate if cut else None,
                                 law=law)

    @property
    def commands(self):
        return [a.cmd for a in self.actuators]

    def _resolve(self, controller, V):
        """A gain-scheduled controller (``at(V, rho)``) -> its state space at ``V``."""
        return controller.at(float(V), self.rho) if hasattr(controller, "at") else controller

    @property
    def sensor_names(self):
        return [s.name for s in self.sensors]

    # ------------------------------------------------------------------
    def plant(self, V: float, gust: bool = True, extra_outputs=None) -> StateSpace:
        """Open-loop plant (actuators + aeroelastic system + sensors).

        Inputs: ``[w_g, w_g'] + commands``.  Outputs: sensor signals,
        control deflections ``delta, delta', delta''``, then
        ``extra_outputs`` (default: all aeroelastic outputs).
        """
        P = hinge_plant(self.system, V, self.rho, gust, self.hinges, self.elements, effectors=self.effectors)
        gust = "wg" in P.inputs
        blocks = [P] + [a.state_space() for a in self.actuators]
        blocks += [s.block(self.struct_names, self.ctrl_names) for s in self.sensors]
        check_actuator_ddot(self.actuators, blocks)
        ext = (["wg", "wg_dot"] if gust else []) + self.commands
        defl = sum(([a.name, f"{a.name}_dot", f"{a.name}_ddot"] for a in self.actuators), [])
        extra = list(P.outputs) if extra_outputs is None else _names(extra_outputs)
        nl = self.nl_names
        return connect(blocks, ext + self.nl_inputs, self.sensor_names + defl + [o for o in extra if o not in nl] + nl)

    def closed_loop(self, V: float, controller: StateSpace | None = None, gain: float = 1.0,
                    gust: bool = True, extra_outputs=None, external_commands: bool = False) -> StateSpace:
        """Closed loop with ``u_cmd = gain * K(s) y``.

        ``external_commands=True`` adds an external input
        ``<cmd>_ext`` summed into each command (for loop breaking or
        reference commands).  ``controller=None`` or ``gain = 0`` gives
        the open loop.  A scheduled controller (an object with ``at(V, rho)``,
        e.g. :class:`ControlLaw`) is evaluated at ``V`` first.
        """
        controller = self._resolve(controller, V)
        Pl = self.plant(V, gust, extra_outputs)
        ext = [u for u in Pl.inputs if u not in self.commands]
        blocks = [Pl]
        if controller is not None and gain != 0.0:
            Kc = rename(controller, outputs={c: f"{c}__k" for c in self.commands}, prefix="K:")
            Kc = StateSpace(Kc.A, Kc.B, gain * Kc.C, gain * Kc.D, Kc.states, Kc.inputs, Kc.outputs)
            blocks.append(Kc)
            for c in self.commands:
                if f"{c}__k" in Kc.outputs:
                    sig = [f"{c}__k"] + ([f"{c}_ext"] if external_commands else [])
                    blocks.append(sumblk(c, sig))
                elif external_commands:
                    blocks.append(sumblk(c, [f"{c}_ext"]))
                else:
                    blocks.append(gain_zero(c))
        else:
            for c in self.commands:
                blocks.append(sumblk(c, [f"{c}_ext"]) if external_commands else gain_zero(c))
        if external_commands:
            ext = ext + [f"{c}_ext" for c in self.commands]
        return connect(blocks, ext, list(Pl.outputs))

    # ------------------------------------------------------------------
    def flutter(self, velocities, controller: StateSpace | None = None, gain: float = 1.0,
                w_initial=None):
        """Closed-loop flutter analysis (p-method on the closed-loop state matrix)."""
        from .flutter import p_method
        sysm = self.system
        if w_initial is None:
            w = np.sqrt(np.maximum(np.real(np.linalg.eigvals(np.linalg.solve(sysm.M, sysm.K))), 0))
            w_initial = np.sort(w[w > 1e-6])
        build = lambda V: self.closed_loop(V, controller, gain, gust=False, extra_outputs=[]).A
        return p_method(build, velocities, self.rho, len(w_initial), sysm.bref,
                        names=self.struct_names, w_initial=w_initial,
                        k_valid=getattr(sysm.rfa, "kmax", np.inf))

    def flutter_speed(self, V_range, controller=None, gain: float = 1.0, n: int = 80,
                      slow_L: float = SLOW_L) -> float:
        """Lowest speed with an unstable closed-loop eigenvalue (scan plus bisection), the first speed of
        ``V_range`` when the loop is already unstable there, or ``nan``: :meth:`flutter_onset` without its note."""
        return self.flutter_onset(V_range, controller, gain, n, slow_L)[0]

    def flutter_onset(self, V_range, controller=None, gain: float = 1.0, n: int = 80,
                      slow_L: float = SLOW_L) -> tuple[float, str]:
        """``(V, at_start)`` of the lowest speed in ``V_range`` with a closed-loop root of non-negative real part.

        * stable at the first speed: the first sign change of the largest real part on ``n`` speeds, bisected;
          ``(nan, "")`` when there is none;
        * already unstable at the first speed by a root that is not slow: ``(V_range[0], "at_start")`` - the onset
          lies below the range (not "no instability");
        * unstable there only by slow roots (``|lambda| <= SLOW_ROOT V / slow_L``: a free aircraft drifting off its
          trimmed state, the roots :func:`flaap.launcher.ase_routes.turbulence_stability` leaves out) or by neutral
          roots (real part rounding noise): those roots are left out of the whole scan and the note is
          ``"slow_roots"``.  Leaving them out at every speed (and not only at the first) keeps a later flutter
          from being hidden by a slow root that never turns stable."""
        Vs = np.linspace(V_range[0], V_range[1], n)

        def roots(V):
            return np.linalg.eigvals(self.closed_loop(V, controller, gain, gust=False, extra_outputs=[]).A)

        f = lambda V: float(np.max(roots(V).real))                      # noqa: E731
        s0 = roots(Vs[0])
        if np.max(s0.real) < 0:
            s = np.array([np.max(s0.real)] + [f(V) for V in Vs[1:]])
            how = ""
        else:
            thr = SLOW_ROOT * Vs[0] / slow_L
            tol = NEUTRAL_RTOL * np.maximum(np.abs(s0), 1.0)
            fast = s0[(s0.real > tol) & (np.abs(s0) > thr)]
            if fast.size:
                return float(Vs[0]), "at_start"

            def f(V):                                                   # noqa: F811 - slow / neutral roots out
                lam = roots(V)
                tol = NEUTRAL_RTOL * np.maximum(np.abs(lam), 1.0)
                keep = (np.abs(lam) > SLOW_ROOT * V / slow_L) & ~(np.abs(lam.real) <= tol)
                return float(np.max(lam.real[keep])) if keep.any() else -np.inf
            s = np.array([f(V) for V in Vs])
            how = "slow_roots"
        j = np.nonzero((s[:-1] < 0) & (s[1:] >= 0))[0]
        if not j.size:
            return np.nan, how
        from scipy.optimize import brentq
        g = lambda V: max(f(V), -1e6)                                   # noqa: E731 - finite for brentq
        return float(brentq(g, Vs[j[0]], Vs[j[0] + 1], xtol=1e-6 * Vs[j[0] + 1])), how

    def add_state_space_onset(self, res, V_onset: float, controller=None, gain: float = 1.0,
                              rel_tol: float = 0.02, at_start: bool = False, slow_L: float = SLOW_L) -> bool:
        """One instability criterion for a closed-loop flutter table.

        :meth:`flutter_speed` (and so ``V_f_closed``) is the lowest speed at which any root of the closed-loop
        state matrix (structure, actuator, controller and aerodynamic lag states) has a non-negative real part;
        the branch tracking of :func:`flaap.flutter.p_method` follows the structural roots only and loses the
        crossing when a real root leaves the tracked pair (a divergence of the closed loop: the "frequency jump"
        warning).  If ``res`` has no instability point at or below ``V_onset * (1 + rel_tol)``, one is added
        at ``V_onset`` from the state-space root (``source 'state-space'``, kind ``divergence`` for a real root,
        ``flutter`` for an oscillatory one) so the table, the summary and the log name the same speed.
        ``at_start`` (:meth:`flutter_onset` found the loop unstable at the first speed): the point is an
        ``unstable-at-start`` one, the onset lies below the sweep.  Slow and neutral roots are not the point's root.
        Returns True when a point was added."""
        if not np.isfinite(V_onset):
            return False
        c = res.critical()
        if c is not None and c.velocity <= V_onset * (1.0 + rel_tol):
            return False
        from .flutter import FlutterPoint
        V = float(V_onset) * (1.0 + 1e-6)
        ev = np.linalg.eigvals(self.closed_loop(V, controller, gain, gust=False, extra_outputs=[]).A)
        fast = ev[(np.abs(ev) > SLOW_ROOT * V / slow_L) & ~(np.abs(ev.real) <= NEUTRAL_RTOL * np.maximum(np.abs(ev), 1.0))]
        ev = fast if fast.size else ev
        lam = ev[int(np.argmax(ev.real))]
        w = abs(lam)
        static = abs(lam.imag) < 1e-3 * max(w, 1.0)
        f = 0.0 if static else abs(lam.imag) / (2.0 * np.pi)
        Vr = np.asarray(res.V, float)
        j = int(np.argmax(Vr[:, 0] >= V_onset)) if Vr.size and np.any(Vr[:, 0] >= V_onset) else Vr.shape[0] - 1
        b = int(np.argmax(np.asarray(res.g, float)[j])) if Vr.size else 0
        kind = "unstable-at-start" if at_start else "divergence" if static else "flutter"
        res.points.append(FlutterPoint(kind, b, float(V_onset), float(f),
                                       float(2 * np.pi * f * res.bref / max(V_onset, 1e-12)), res.density,
                                       0.0, "state-space"))
        return True

    def loop_system(self, V: float, controller: StateSpace) -> StateSpace:
        """Open loop broken at the (single) actuator command:
        ``<cmd>_ext -> controller output``, so that ``L = -T``."""
        controller = self._resolve(controller, V)
        if len(self.commands) != 1:
            raise ValueError("loop analysis needs a single control loop")
        c = self.commands[0]
        Pl = self.plant(V, gust=False, extra_outputs=[])
        Kc = rename(controller, outputs={c: "__loop_out"}, prefix="K:")
        Pl = rename(Pl, inputs={c: f"{c}_ext"})
        return connect([Pl, Kc], [f"{c}_ext"], ["__loop_out"])

    def loop(self, V: float, controller: StateSpace, w=None, gain: float = 1.0):
        """``(w, L(i w), T)``: loop transfer ``L = -gain K G`` on ``w``."""
        T = self.loop_system(V, controller)
        if w is None:
            w = self._wgrid(T.A)
        L = -gain * T.freq_response(w)[:, 0, 0]
        return np.asarray(w), L, T

    def margins(self, V: float, controller: StateSpace, w=None, gain: float = 1.0) -> Margins:
        """Gain/phase margins and the Nyquist check at speed ``V``.  ``P``
        counts the unstable poles of the open-loop system (plant,
        actuator and controller)."""
        w, L, T = self.loop(V, controller, w, gain)
        poles = np.linalg.eigvals(T.A)
        m = loop_margins(L, w, poles=poles)
        cl = self.closed_loop(V, controller, gain, gust=False, extra_outputs=[])
        m.closed_loop_stable = bool(np.all(np.linalg.eigvals(cl.A).real < 1e-9))
        return m

    # ------------------------------------------------------------------
    def gust_response(self, V: float, H: float, Uds: float, controller: StateSpace | None = None,
                      gain: float = 1.0, t_end: float = 2.0, dt: float = 1e-3, outputs=None) -> dict:
        """1-cos gust response (gust reference at the leading edge of the
        RFA gust columns).  Returns a dict with ``t``, ``y`` (nt, nout),
        ``outputs``, ``wg`` and ``peak`` (max |y| per output)."""
        from .gust import one_minus_cosine
        cl = self.closed_loop(V, controller, gain, gust=True, extra_outputs=outputs)
        t = np.arange(0.0, t_end + 0.5 * dt, dt)
        wg, wgd = one_minus_cosine(t, V, H, Uds)
        cl = self.marcher(cl)
        y, _ = cl.simulate(t, np.c_[wg, wgd])
        r = {"t": t, "y": y, "outputs": list(cl.outputs), "wg": wg,
             "peak": dict(zip(cl.outputs, np.max(np.abs(y), axis=0)))}
        if self.elements:
            r.update({k: cl.info[k] for k in ("deflection", "force", "events")})
        return r

    def limited_response(self, V: float, t, u, controller=None, limit=None, rate=None, outputs=None, blocks=None,
                         inputs=("wg", "wg_dot"), gain: float = 1.0, law=None) -> dict:
        """Closed-loop response with actuator deflection / rate limits (:func:`simulate_limited`): ``limit`` and
        ``rate`` in the unit of each actuator (rad, rad/s for a surface), one value or one per actuator.  ``blocks`` (default: the plant with gust and the controller)
        and ``inputs`` describe the excitation ``u``.  The nonlinear elements of the ``controller`` act (with own
        ``blocks``, whose law must then be a :meth:`ControlLaw.cut`: those of ``law``); their signals follow the
        commands in ``demand``, ``command`` and ``saturated``."""
        from .law_nonlinear import Held
        law = list(getattr(controller, "nonlinear", ()) if law is None else law)
        blocks = self._loop_blocks(V, controller, gain, True, outputs, bool(law)) if blocks is None else blocks
        ends = Held(law=law)
        cmd = self.commands
        cut = [rename(b, inputs={s: f"{s}__in" for s in cmd if s in b.inputs},
                      outputs={s: f"{s}__out" for s in cmd if s in b.outputs}) for b in blocks]
        own = self.sensor_names + [f"{a.name}{d}" for a in self.actuators for d in ("", "_dot")]
        outs = list(dict.fromkeys(own + _names(outputs or [])))
        outs = [o for o in outs if o not in cmd]
        nl = self.nl_names
        outs = [o for o in outs if o not in nl] + nl
        S = connect(cut, list(inputs) + [f"{c}__in" for c in cmd] + ends.inputs + self.nl_inputs,
                    outs + [f"{c}__out" for c in cmd] + ends.outputs)
        if self.elements:
            nr = self.marcher(S, limit, rate, law)
            y, _ = nr.simulate(t, u)
            lim = nr.info["limits"]
            r = {"t": np.asarray(t, float), "y": y, "outputs": list(nr.outputs),
                 **{k: lim[k] for k in ("demand", "command", "saturated")},
                 **{k: nr.info[k] for k in ("deflection", "force", "events")}}
            outs = r["outputs"]
        else:
            r = simulate_limited(S, t, u, cmd, limit, rate, law)
        r["y"], r["outputs"] = np.c_[r["y"][:, :len(outs)], r["command"][:, :len(cmd)]], outs + cmd
        r["peak"] = dict(zip(r["outputs"], np.max(np.abs(r["y"]), axis=0)))
        return r

    # ------------------------------------------------------------------ general loops (MIMO)
    def _loop_blocks(self, V, controller, gain, gust, extra_outputs, cut_law: bool = False):
        """[plant, controller (outputs = commands), zero sources for the commands it does not drive].  ``cut_law``: the
        control law broken at its nonlinear elements (:meth:`ControlLaw.cut`) instead of linear."""
        controller = controller.cut(float(V), self.rho) if cut_law else self._resolve(controller, V)
        Pl = self.plant(V, gust, extra_outputs)
        blocks = [Pl]
        made = set()
        if controller is not None and gain != 0.0:
            Kc = rename(controller, prefix="K:")
            g = np.array([1.0 if o.startswith("law:") else gain for o in Kc.outputs])[:, None]
            blocks.append(StateSpace(Kc.A, Kc.B, g * Kc.C, g * Kc.D, Kc.states, Kc.inputs, Kc.outputs))
            made = set(Kc.outputs)
        blocks += [gain_zero(c) for c in self.commands if c not in made]
        return blocks

    def broken_loop(self, V: float, controller, cut, gain: float = 1.0) -> StateSpace:
        """Loop broken at the signals ``cut`` (actuator commands = plant input, or sensor signals = plant
        output), all other loops closed.  The producer of each cut signal ``s`` drives the output ``s__out``
        and its consumers read the input ``s__in``; the returned system is ``s__in -> s__out`` (``T``), so
        the loop transfer matrix for negative feedback is ``L = -T`` and the closed loop is ``I + L``."""
        cut = _names(cut)
        blocks = self._loop_blocks(V, controller, gain, False, [])
        out = []
        for b in blocks:
            outs = {s: f"{s}__out" for s in cut if s in b.outputs}
            ins = {s: f"{s}__in" for s in cut if s in b.inputs}
            out.append(rename(b, inputs=ins, outputs=outs) if (outs or ins) else b)
        made = {o for b in out for o in b.outputs}
        miss = [s for s in cut if f"{s}__out" not in made]
        if miss:
            raise ValueError(f"loop cut: no block produces {miss} (cut at actuator commands or sensor signals)")
        return connect(out, [f"{s}__in" for s in cut], [f"{s}__out" for s in cut])

    def _wgrid(self, A, n=3000):
        wm = np.sqrt(np.abs(np.linalg.eigvals(np.linalg.solve(self.system.M, self.system.K))))
        wm = wm[wm > 1e-6] if np.any(wm > 1e-6) else np.array([1.0])
        w = frequency_grid(A, 0.02 * wm.min(), 200 * wm.max(), n)
        # down to nearly 0 Hz: a gain margin in the limit w -> 0 (divergence) shows only where L has become real
        return np.concatenate([np.geomspace(2e-5 * wm.min(), 0.02 * wm.min(), 60, endpoint=False), w])

    def cut_margins(self, V: float, controller, cut, gain: float = 1.0, w=None) -> Margins:
        """SISO margins of the single loop broken at signal ``cut`` with every other loop closed."""
        if self.direct is not None:
            return self.direct.cut_margins(V, controller, cut, gain, w)
        T = self.broken_loop(V, controller, [cut], gain)
        w = self._wgrid(T.A) if w is None else np.asarray(w, float)
        L = -T.freq_response(w)[:, 0, 0]
        poles = np.linalg.eigvals(T.A)
        m = loop_margins(L, w, poles=poles)
        cl = self.closed_loop(V, controller, gain, gust=False, extra_outputs=[])
        m.closed_loop_stable = bool(np.all(np.linalg.eigvals(cl.A).real < 1e-9))
        m.w, m.L = w, L
        return m

    def mimo_margins(self, V: float, controller, cut, gain: float = 1.0, w=None) -> "MimoMargins":
        """Multivariable margins with the loops broken at all signals ``cut`` (see :class:`MimoMargins`)."""
        if self.direct is not None:
            return self.direct.mimo_margins(V, controller, _names(cut), gain, w)
        T = self.broken_loop(V, controller, cut, gain)
        w = self._wgrid(T.A) if w is None else np.asarray(w, float)
        L = -T.freq_response(w)
        poles = np.linalg.eigvals(T.A)
        cl = self.closed_loop(V, controller, gain, gust=False, extra_outputs=[])
        stable = bool(np.all(np.linalg.eigvals(cl.A).real < 1e-9))
        return mimo_margins(L, w, poles, _names(cut), stable)

    # ------------------------------------------------------------------ frequency-domain closed loop (no RFA)
    def deflection_transfer(self, V: float, controller, gain: float = 1.0):
        """``G(s)``: control deflections of the actuated controls per unit structural coordinates,
        ``delta(s) = G(s) eta(s)``, through sensors -> controller -> actuators (no aerodynamics involved).
        Returns a callable ``s -> (n_act, ns)`` (zero for the open loop).  Sensors that read aerodynamic
        output groups (force-summation loads) are not supported here (use mdm load sensors)."""
        ns, nact = self.system.ns, len(self.actuators)
        if self._resolve(controller, V) is None or gain == 0.0:
            return lambda s: np.zeros((nact, ns), complex)
        H = self.control_side(V, controller, (), gain)
        A, B, C, D = H.A, H.B, H.C, H.D
        I = np.eye(A.shape[0])

        def G(s):
            Hs = D + (C @ np.linalg.solve(s * I - A, B) if A.size else 0.0)
            return Hs[:, :ns] + s * Hs[:, ns:2 * ns] + s * s * Hs[:, 2 * ns:]
        return G

    def control_side(self, V: float, controller, cut=(), gain: float = 1.0) -> StateSpace:
        """Sensors -> controller -> actuators without the plant: inputs structural coordinates, their rates and
        accelerations, then ``<s>__in`` of the signals ``cut`` where the loop is open; outputs the control deflections,
        then ``<s>__out``.  Raises for sensors that read aerodynamic output groups."""
        ns = self.system.ns
        cut = _names(cut) if cut else []
        controller = self._resolve(controller, V)
        sn = self.struct_names
        ext = [f"eta:{n}" for n in sn] + [f"etad:{n}" for n in sn] + [f"etadd:{n}" for n in sn]
        blocks = [a.state_space() for a in self.actuators]
        blocks += [s.block(self.struct_names, self.ctrl_names) for s in self.sensors]
        check_actuator_ddot(self.actuators, blocks)
        Kc = rename(controller, prefix="K:")
        blocks.append(StateSpace(Kc.A, Kc.B, gain * Kc.C, gain * Kc.D, Kc.states, Kc.inputs, Kc.outputs))
        made = set(Kc.outputs)
        blocks += [gain_zero(c) for c in self.commands if c not in made]
        blocks = [rename(b, inputs={s: f"{s}__in" for s in cut if s in b.inputs},
                         outputs={s: f"{s}__out" for s in cut if s in b.outputs}) for b in blocks] if cut else blocks
        cin = [f"{s}__in" for s in cut]
        miss = [s for s in cut if not any(f"{s}__out" in b.outputs for b in blocks)]
        if miss:
            raise ValueError(f"loop cut: no block produces {miss} (cut at actuator commands or sensor signals)")
        need = {i for b in blocks for i in b.inputs} - {o for b in blocks for o in b.outputs} - set(ext) - set(cin)
        for g in self.system.groups:
            use = [l for l in g.labels if l in need]
            if not use:
                continue
            if g.R is not None or g.Rg is not None:
                raise ValueError(f"frequency-domain loop: sensor signal(s) {use} carry aerodynamic terms "
                                 "(force-summation loads); use mdm load sensors")
            rows = [g.labels.index(l) for l in use]
            Kg = np.zeros((len(use), 3 * ns))
            if g.stiffness is not None:
                Kg[:, :ns] = np.asarray(g.stiffness)[rows]
            if g.inertia is not None:
                Kg[:, 2 * ns:] = np.asarray(g.inertia)[rows, :ns]
            blocks.append(ss(np.zeros((0, 0)), np.zeros((0, len(ext))), np.zeros((len(use), 0)), Kg, ext, use))
        return connect(blocks, ext + cin, [a.name for a in self.actuators] + [f"{s}__out" for s in cut])

    def flutter_freq(self, table, velocities, controller=None, gain: float = 1.0, tol: float = 1e-7,
                     maxit: int = 80):
        """Closed-loop p-k flutter on the *tabulated* GAFs ``Q(ik)`` (no rational approximation)::

            [s^2 M + s C + K - q Q_ss(ik)] eta + [s^2 M_c - q Q_sc(ik)] G(s) eta = 0,   k = |Im s| b / V

        with ``G(s)`` from :meth:`deflection_transfer` (sensors, controller and actuators exact in s).
        Each structural branch is iterated with ``Q`` and ``G`` frozen at the previous root and the
        quadratic eigenproblem solved by companion linearisation (root nearest the previous one), then
        continued over ``velocities``.  At a flutter crossing (Re s = 0) the root is exact; damped roots
        carry the usual p-k approximation of evaluating ``Q`` on the imaginary axis.  Returns a
        :class:`~flaap.flutter.FlutterResult` (method ``pk_freq``)."""
        from .flutter import FlutterResult, identify
        sysm = self.system
        ns = sysm.ns
        M, Cs, K = sysm.M, sysm.C, sysm.K
        paths = self.load_paths()
        direct = [j for j, a in enumerate(self.actuators) if a.name not in paths]
        ia = [self.ctrl_names.index(self.actuators[j].name) for j in direct]
        Mc = sysm.M_ctrl[:, ia]
        cols = [ns + i for i in ia]
        spring = [(j, *paths[a.name]) for j, a in enumerate(self.actuators) if a.name in paths]
        Vs = np.asarray(velocities, float)
        b = float(table.bref)
        kmax = float(np.max(table.k))
        lam0, vec0 = np.linalg.eig(np.linalg.solve(M, K))
        w_all = np.sqrt(np.maximum(lam0.real, 0))
        order0 = np.argsort(w_all)
        order0 = order0[w_all[order0] > 1e-6]            # rigid-body modes (zero frequency) have no p-k branch
        w0 = w_all[order0]
        nb = w0.size
        S = np.zeros((Vs.size, nb), complex)
        conv = np.zeros((Vs.size, nb), bool)
        nit = np.zeros((Vs.size, nb), int)
        cur = 1j * w0 - 1e-3 * w0
        for iv, V in enumerate(Vs):
            q = 0.5 * self.rho * V * V
            G = self.deflection_transfer(V, controller, gain)
            for j in range(nb):
                s = cur[j]
                for it in range(maxit):
                    k = min(abs(s.imag) * b / V, kmax)
                    Q, _ = table.interp(k)
                    Q = np.asarray(Q)
                    Gs = G(s)
                    Mt = M + Mc @ Gs[direct]
                    Kt = K - q * Q[:ns, :ns] - q * Q[:ns, cols] @ Gs[direct]
                    for i, bh, Kh, Ch in spring:
                        Kt = Kt - np.outer(bh * (Kh + s * Ch), Gs[i])
                    Z = np.zeros((ns, ns))
                    Acomp = np.block([[Z, np.eye(ns)], [-np.linalg.solve(Mt, Kt), -np.linalg.solve(Mt, Cs)]])
                    ev = np.linalg.eigvals(Acomp)
                    ev = ev[ev.imag >= -1e-12] if np.any(ev.imag >= -1e-12) else ev
                    s_new = ev[np.argmin(np.abs(ev - s))]
                    done = abs(s_new - s) < tol * max(abs(s), 1.0)
                    s = s_new
                    if done:
                        conv[iv, j] = True
                        break
                nit[iv, j] = it + 1
                S[iv, j] = s
                cur[j] = s
        # A root whose imaginary part is rounding noise next to its real part (|Im s| <= 1e-9 (|Re s| + 1), the rule of
        # flaap.flutter.pk_method) is a REAL root: frequency and k are exactly 0 (not 1e-31 Hz) and g is the sign
        # placeholder +-10; ``real_root`` flags them.
        real = np.abs(S.imag) <= 1e-9 * (np.abs(S.real) + 1.0)
        S = np.where(real, S.real + 0j, S)
        w = np.abs(S.imag)
        with np.errstate(divide="ignore", invalid="ignore"):
            g = np.where(w > 0, 2 * S.real / np.maximum(w, 1e-300), np.sign(S.real) * 10.0)
        k = w * b / Vs[:, None]
        if nb <= len(self.struct_names):
            from .flutter import _branch_names
            # the branch keeps the name of the coordinate it starts from (not names[:nb]: with rigid-body modes
            # in front, the first elastic branch is not "rigid1")
            names = _branch_names(self.struct_names, np.real(vec0[:, order0]), M, nb)
        else:
            names = [f"mode {i + 1}" for i in range(nb)]
        res = FlutterResult("pk_freq", np.repeat(Vs[:, None], nb, 1), w / (2 * np.pi), g, k, self.rho, b,
                            names=names, k_valid=kmax, converged=conv, iterations=nit)
        res.points = identify(res)
        res.roots = S
        res.real_root = real
        return res


def gain_zero(output: str) -> StateSpace:
    """A zero source for an unused command signal."""
    return ss(np.zeros((0, 0)), np.zeros((0, 0)), np.zeros((1, 0)), np.zeros((1, 0)), [], [output])


# ======================================================================
# general control laws (ZAERO ASE generality: elements wired by signal name)
# ======================================================================
def pade_delay(T: float, order: int = 2, input: str = "u", output: str = "y") -> StateSpace:
    """Pade ``(n, n)`` approximation of the pure delay ``exp(-s T)``::

        e^{-sT} ~ sum_k c_k (-sT)^k / sum_k c_k (sT)^k,   c_k = (2n-k)! n! / ((2n)! k! (n-k)!)

    (unit DC gain, all-pass).  ``T <= 0`` or ``order = 0`` gives a unit gain."""
    from math import factorial
    n = int(order)
    if T <= 0 or n == 0:
        return gain(1.0, input, output)
    c = [factorial(2 * n - k) * factorial(n) / (factorial(2 * n) * factorial(k) * factorial(n - k))
         for k in range(n + 1)]
    num = [c[k] * (-T) ** k for k in range(n, -1, -1)]
    den = [c[k] * T ** k for k in range(n, -1, -1)]
    return tf(num, den, input, output)


def _find_ci(d: dict, key: str):
    for k, v in d.items():
        if str(k).lower() == key.lower():
            return v
    return None


def load_state_space(path, inputs=None, outputs=None, names=("A", "B", "C", "D"), prefix=None) -> StateSpace:
    """MIMO state space ``x' = A x + B u, y = C x + D u`` from a file.

    * ``.npz``: arrays ``A, B, C, D`` (``D`` optional); string arrays ``inputs`` / ``outputs`` /
      ``states`` are used when present; with ``prefix`` the keys ``<prefix>.A`` ... are read;
    * ``.op4``: NASTRAN OUTPUT4 (formatted) matrices, by name (case-insensitive, ``D`` optional);
    * any other suffix: a FLAAP text file (config grammar) holding ``table A matrix`` ... blocks,
      optionally under a dotted ``prefix`` (e.g. ``open_1`` of ``ase_statespace.txt``) and with
      ``inputs`` / ``outputs`` lists.

    ``inputs`` / ``outputs`` (signal names) override the file's; their counts must match ``B`` / ``C``.
    """
    from pathlib import Path
    p = Path(path)
    sig = {}
    nA, nB, nC, nD = names
    if p.suffix.lower() == ".npz":
        z = np.load(p, allow_pickle=False)
        mats = {k: z[k] for k in z.files}
        if prefix:                                  # keys "<prefix>.A", ... (ase_statespace.npz)
            pre = f"{prefix}.".lower()
            mats = {k[len(pre):]: a for k, a in mats.items() if k.lower().startswith(pre)}
            if not mats:
                raise ValueError(f"{p}: no arrays under '{prefix}'")
        for key in ("inputs", "outputs", "states"):
            if key in mats:
                sig[key] = [str(s) for s in np.atleast_1d(mats[key])]
        get = lambda n: _find_ci(mats, n)
    elif p.suffix.lower() == ".op4":
        from .io.op4 import read_op4
        mats = read_op4(p)
        get = lambda n: _find_ci(mats, n)
    else:
        from .io.results_txt import parse_txt
        vals = parse_txt(p.read_text(encoding="utf-8"))["values"]
        node = vals
        if prefix:
            for seg in str(prefix).split("."):
                node = _find_ci(node, seg) if isinstance(node, dict) else None
                if node is None:
                    raise ValueError(f"{p}: no block '{prefix}'")
        elif _find_ci(node, nA) is None:
            node = next((v for v in node.values() if isinstance(v, dict) and _find_ci(v, nA) is not None), node)
        for key in ("inputs", "outputs", "states"):
            v = _find_ci(node, key)
            if v is not None:
                sig[key] = [str(s) for s in (v if isinstance(v, list) else [v])]
        get = lambda n: _find_ci(node, n)
    A = get(nA)
    B = get(nB)
    C = get(nC)
    if A is None or B is None or C is None:
        raise ValueError(f"{p}: matrices {nA}, {nB}, {nC} are required")
    A = np.atleast_2d(np.asarray(A, float))
    nx = A.shape[0]
    B = np.asarray(B, float).reshape(nx, -1)
    C = np.asarray(C, float).reshape(-1, nx)
    Dm = get(nD)
    D = np.zeros((C.shape[0], B.shape[1])) if Dm is None else np.asarray(Dm, float).reshape(C.shape[0], B.shape[1])
    ins = _names(inputs) if inputs is not None else sig.get("inputs", [f"u{i + 1}" for i in range(B.shape[1])])
    outs = _names(outputs) if outputs is not None else sig.get("outputs", [f"y{i + 1}" for i in range(C.shape[0])])
    if len(ins) != B.shape[1] or len(outs) != C.shape[0]:
        raise ValueError(f"{p}: {B.shape[1]} inputs / {C.shape[0]} outputs, but {len(ins)} / {len(outs)} "
                         "signal names were given")
    st = sig.get("states") if sig.get("states") and len(sig["states"]) == nx else None
    return ss(A, B, C, D, ins, outs, st, prefix="x")


@dataclass
class SignalSensor:
    """Sensor that reads a named plant output (e.g. a force-summation station load ``root.Mx``)."""

    name: str
    signal: str
    gain: float = 1.0

    def block(self, struct_names, ctrl_names) -> StateSpace:
        return gain(float(self.gain), self.signal, self.name)


@dataclass
class Schedule:
    """Gain schedule: the outputs (``C``, ``D``) of control-law element ``target`` are multiplied by
    ``f(x)``, linear in the tabulated ``(x, f)`` and held constant outside, where ``x`` is the true
    airspeed ``V`` (``var = 'v'``), the dynamic pressure ``q = rho V^2 / 2`` (``var = 'q'``) or the air density
    (``var = 'rho'``)."""

    target: str
    var: str
    x: np.ndarray
    f: np.ndarray

    def factor(self, V: float, rho: float) -> float:
        x = {"v": float(V), "q": 0.5 * float(rho) * float(V) ** 2, "rho": float(rho)}[self.var.lower()]
        xs = np.asarray(self.x, float)
        o = np.argsort(xs)
        return float(np.interp(x, xs[o], np.asarray(self.f, float)[o]))


class ControlLaw:
    """Control law made of named elements wired by signal name (ZAERO ``CJUNCT`` / ``CONCT`` style).

    ``elements`` maps an element name to a :class:`StateSpace` whose inputs/outputs are signal
    names.  External inputs (sensor or plant signals) are the consumed signals no element produces;
    outputs are the produced signals named ``<control>_cmd`` (or ``outputs``).  ``schedules`` scale
    elements with speed, dynamic pressure or density; :meth:`at` returns the connected state space at a
    flight condition (cached when unscheduled), and :class:`ASEModel` calls it for every speed.
    ``nonlinear``: more elements (:class:`flaap.law_nonlinear.LawElement`) that :meth:`at` takes with their linear
    gain; a time marching uses :meth:`cut` instead.
    """

    def __init__(self, elements: dict, schedules=(), inputs=None, outputs=None, nonlinear=()):
        self.nonlinear = list(nonlinear)
        self.linear = dict(elements)
        self.elements = {**self.linear, **{e.name: gain(np.array([e.gains]), list(e.inputs), e.output)
                                           for e in self.nonlinear}}
        if len(self.elements) != len(self.linear) + len(self.nonlinear):
            raise ValueError("control law: two elements have the same name")
        self.schedules = list(schedules)
        prod = [o for e in self.elements.values() for o in e.outputs]
        dup = sorted({o for o in prod if prod.count(o) > 1})
        if dup:
            raise ValueError(f"control law: signal(s) {dup} produced by more than one element")
        cons = []
        for e in self.elements.values():
            cons += [i for i in e.inputs if i not in prod and i not in cons]
        self.inputs = list(inputs) if inputs is not None else cons
        self.outputs = list(outputs) if outputs is not None else [o for o in prod if o.endswith("_cmd")]
        for s in self.schedules:
            if s.target not in self.elements:
                raise ValueError(f"schedule target '{s.target}' is not a control-law element")
        self._cache = None

    def factors(self, V: float, rho: float) -> dict:
        f = {n: 1.0 for n in self.elements}
        for s in self.schedules:
            f[s.target] *= s.factor(V, rho)
        return f

    def at(self, V: float, rho: float) -> StateSpace:
        if not self.schedules and self._cache is not None:
            return self._cache
        K = connect(self._blocks(self.elements, V, rho), self.inputs, self.outputs)
        if not self.schedules:
            self._cache = K
        return K

    def _blocks(self, elements, V, rho) -> list:
        f = self.factors(V, rho)
        return [StateSpace(e.A, e.B, f[n] * e.C, f[n] * e.D, [f"{n}:{s}" for s in e.states], list(e.inputs),
                           list(e.outputs)) for n, e in elements.items()]

    def cut(self, V: float, rho: float) -> StateSpace:
        """The law at a flight condition, broken at its nonlinear elements: more inputs ``law:<name>__in`` (their
        outputs) and more outputs ``law:<name>__out`` (what they read)."""
        f = self.factors(V, rho)
        blocks = self._blocks(self.linear, V, rho)
        for e in self.nonlinear:
            blocks.append(gain(f[e.name], e.cut_in, e.output))
            blocks += [gain(1.0, s, o) for s, o in zip(e.inputs, e.cut_out)]
        return connect(blocks, self.inputs + [e.cut_in for e in self.nonlinear],
                       self.outputs + [o for e in self.nonlinear for o in e.cut_out])


def feedthrough_cycles(blocks) -> list:
    """Algebraic loops: cycles of signals through non-zero feed-through (``D``) entries of ``blocks``
    (strongly connected components of the signal graph).  Returns lists of signal names."""
    edges: dict = {}
    for b in blocks:
        Dm = np.asarray(b.D)
        for j, i in enumerate(b.inputs):
            for k, o in enumerate(b.outputs):
                if Dm.size and Dm[k, j] != 0:
                    edges.setdefault(i, set()).add(o)
    index, low, stack, on, out = {}, {}, [], set(), []
    counter = [0]

    def strong(v):
        index[v] = low[v] = counter[0]
        counter[0] += 1
        stack.append(v)
        on.add(v)
        for w in edges.get(v, ()):
            if w not in index:
                strong(w)
                low[v] = min(low[v], low[w])
            elif w in on:
                low[v] = min(low[v], index[w])
        if low[v] == index[v]:
            comp = []
            while True:
                w = stack.pop()
                on.discard(w)
                comp.append(w)
                if w == v:
                    break
            if len(comp) > 1 or v in edges.get(v, ()):
                out.append(sorted(comp))

    for v in list(edges):
        if v not in index:
            strong(v)
    return out


# ======================================================================
# multivariable margins
# ======================================================================
@dataclass
class MimoMargins:
    """Multivariable (disk-type) stability margins of the loop matrix ``L(i w)`` broken at
    ``signals`` (negative feedback ``I + L``).

    With ``alpha = min_w sigma_min(I + L)`` (return difference) the loop tolerates the *simultaneous*,
    independent gain factors ``k_i`` and phases ``phi_i`` in every channel with::

        1/(1 + alpha) < k_i < 1/(1 - alpha)       (upper limit inf for alpha >= 1)
        |phi_i| < 2 arcsin(alpha / 2)

    and with ``beta = min_w sigma_min(I + L^-1)`` (inverse return difference)::

        1 - beta < k_i < 1 + beta,   |phi_i| < 2 arcsin(beta / 2)

    Source: N. A. Lehtomaki, N. R. Sandell, M. Athans, "Robustness results in linear-quadratic
    Gaussian based multivariable control designs", IEEE Trans. Automatic Control AC-26(1), 1981,
    75-93 (the guarantees assume the nominal closed loop is stable; they are conservative).
    ``N_ccw`` is the generalised-Nyquist count of ``det(I + L)`` (stable iff ``N_ccw = P``).
    """

    signals: list
    alpha: float
    w_alpha: float
    beta: float
    w_beta: float
    P: int
    N_ccw: int
    nyquist_stable: bool
    closed_loop_stable: bool | None
    w: np.ndarray | None = None
    sigma_rd: np.ndarray | None = None     # sigma_min(I + L) on w
    sigma_ird: np.ndarray | None = None    # sigma_min(I + L^-1) on w

    @property
    def gm_alpha(self):
        a = self.alpha
        return 1.0 / (1.0 + a), (1.0 / (1.0 - a) if a < 1 else np.inf)

    @property
    def pm_alpha(self):
        return float(np.degrees(2 * np.arcsin(min(self.alpha / 2, 1.0))))

    @property
    def gm_beta(self):
        b = self.beta
        return (max(1.0 - b, 0.0), 1.0 + b) if np.isfinite(b) else (np.nan, np.nan)

    @property
    def pm_beta(self):
        return float(np.degrees(2 * np.arcsin(min(self.beta / 2, 1.0)))) if np.isfinite(self.beta) else np.nan

    def as_dict(self) -> dict:
        def db(x):
            if not np.isfinite(x):
                return x
            return 20 * np.log10(x) if x > 0 else -np.inf
        lo, hi = self.gm_alpha
        lo2, hi2 = self.gm_beta
        return {"signals": list(self.signals), "sigma_min_I_plus_L": self.alpha, "w_sigma_min": self.w_alpha,
                "gm_lower_db": db(lo), "gm_upper_db": db(hi), "pm_deg": self.pm_alpha,
                "sigma_min_I_plus_Linv": self.beta, "w_sigma_min_inv": self.w_beta,
                "gm_lower_inv_db": db(lo2), "gm_upper_inv_db": db(hi2), "pm_inv_deg": self.pm_beta,
                "P": self.P, "N_ccw": self.N_ccw, "nyquist_stable": self.nyquist_stable,
                "closed_loop_stable": self.closed_loop_stable}


def mimo_margins(L, w, poles=None, signals=(), closed_loop_stable=None, tol: float = 1e-7) -> MimoMargins:
    """:class:`MimoMargins` from samples ``L(i w)`` of shape ``(nw, n, n)``.  ``poles`` are the open-loop
    eigenvalues (``P`` and the imaginary-axis indentation of the Nyquist count); an integer is taken
    as ``P`` directly."""
    L = np.asarray(L, complex)
    w = np.asarray(w, float)
    n = L.shape[1]
    I = np.eye(n)
    s1 = np.array([np.linalg.svd(I + Lw, compute_uv=False)[-1] for Lw in L])
    s2 = np.full(w.size, np.nan)
    for j, Lw in enumerate(L):
        try:
            s2[j] = np.linalg.svd(I + np.linalg.inv(Lw), compute_uv=False)[-1]
        except np.linalg.LinAlgError:
            pass
    j1 = int(np.argmin(s1))
    ok = np.isfinite(s2)
    j2 = int(np.nanargmin(s2)) if ok.any() else 0
    det = np.array([np.linalg.det(I + Lw) for Lw in L])
    if poles is None or np.isscalar(poles):
        P = int(poles or 0)
        N = nyquist_encirclements(det - 1.0, w)
    else:
        P = marginal_poles(poles, tol)[0]
        N = nyquist_encirclements(det - 1.0, w, poles, tol)
    return MimoMargins(list(signals), float(s1[j1]), float(w[j1]), float(s2[j2]) if ok.any() else np.nan,
                       float(w[j2]) if ok.any() else np.nan, P, N, N == P, closed_loop_stable, w, s1, s2)


def margin_scan(model: "ASEModel", velocities, controller, cuts, gain: float = 1.0,
                required_gm_db: float = 6.0, required_pm_deg: float = 45.0, bisect: int = 30) -> dict:
    """Single-loop margins versus speed (ZAERO ``CMARGIN``-type check).

    For each speed and each loop cut (all other loops closed) the SISO margins are evaluated; the
    requirement is lost when ``min(GM_upper, -GM_lower) < required_gm_db``, when the smallest phase
    margin is below ``required_pm_deg``, or when the loop is Nyquist-unstable.  Returns per-speed
    rows and, per cut and overall, the lowest speed where the GM / PM requirement is lost (bisected
    on the boolean, ``nan`` when it holds over the whole range)."""
    Vs = np.asarray(velocities, float)
    cuts = _names(cuts)

    def check(V, c):
        m = model.cut_margins(V, controller, c, gain)
        gm = min(m.gm_upper_db, -m.gm_lower_db)
        return m, gm < required_gm_db or not m.nyquist_stable, m.pm < required_pm_deg or not m.nyquist_stable

    rows = {c: [] for c in cuts}
    lost = {}
    for c in cuts:
        flags = []
        for V in Vs:
            m, g_bad, p_bad = check(V, c)
            rows[c].append({"velocity": float(V), "gm_upper_db": m.gm_upper_db, "gm_lower_db": m.gm_lower_db,
                            "w_gm": m.w_gm, "pm_deg": m.pm, "w_pm": m.w_pm, "P": m.P, "N_ccw": m.N_ccw,
                            "nyquist_stable": m.nyquist_stable, "closed_loop_stable": m.closed_loop_stable})
            flags.append((g_bad, p_bad))
        res = {}
        for key, idx in (("gm", 0), ("pm", 1)):
            bad = [f[idx] for f in flags]
            if not any(bad):
                res[key] = np.nan
                continue
            j = bad.index(True)
            if j == 0:
                res[key] = float(Vs[0])
                continue
            lo, hi = Vs[j - 1], Vs[j]
            for _ in range(bisect):
                mid = 0.5 * (lo + hi)
                if check(mid, c)[1 + idx]:
                    hi = mid
                else:
                    lo = mid
                if hi - lo < 1e-4 * hi:
                    break
            res[key] = float(hi)
        lost[c] = res
    fin = lambda key: [r[key] for r in lost.values() if np.isfinite(r[key])]
    return {"velocities": Vs, "rows": rows, "lost": lost,
            "V_gm_lost": min(fin("gm"), default=np.nan), "V_pm_lost": min(fin("pm"), default=np.nan),
            "V_margin_lost": min(fin("gm") + fin("pm"), default=np.nan)}


# ======================================================================
# minimum-state aerodynamics in the time domain (ZAERO MINSTAT)
# ======================================================================
class _MSView:
    """RFA-like view of a :class:`~flaap.aero.rfa.MinimumStateRFA` (``A`` holds ``A0, A1, A2`` only)."""

    def __init__(self, ms, Ag, kmax, fit_error_gust=np.nan):
        self.ms = ms
        self.A = ms.A
        self.D, self.E, self.R = ms.D, ms.E, np.asarray(ms.R, float)
        self.beta = -self.R
        self.Ag = Ag
        self.bref, self.mach, self.names = ms.bref, ms.mach, list(ms.names)
        self.fit_error = ms.fit_error
        self.fit_error_gust = fit_error_gust
        self.kmax = kmax

    @property
    def nlag(self):
        return self.beta.size


class MinStateSystem:
    """Aeroelastic state space with Karpel minimum-state aerodynamics::

        Q(p) = A0 + A1 p + A2 p^2 + D (p I - R)^-1 E p,    p = s b / V

    giving ``n_lag`` aerodynamic states in total (Roger: ``n_lag * n_modes``).  The lag states obey
    ``x_a' = (V/b) R x_a + E xi'`` and add ``q D x_a`` to the generalised forces.  The gust column is
    a Roger fit with lag roots ``-R`` (``n_lag`` extra states, as in :class:`AeroelasticSystem`).
    Aerodynamic output groups (station loads) are fitted as ``R0 + R1 p + R2 p^2 + D_r (pI-R)^-1 E p``
    on the same states.  Interface-compatible with :class:`~flaap.timedomain.AeroelasticSystem`
    (``ns``, ``nc``, ``names``, ``M``, ``K``, ``C``, ``M_ctrl``, ``groups``, ``rfa``, ``beta``,
    ``bref``, ``add_output``, ``add_aero_output``, ``state_space``, ``build_A``, ``flutter``)."""

    def __init__(self, M, K, table, nlag: int = 4, C=None, n_ctrl: int = 0, M_ctrl=None, names=None,
                 iterations: int = 30):
        from .aero.rfa import fit_minimum_state, fit_rows, evaluate_rows
        ms = fit_minimum_state(table, nlag, iterations)
        k = np.asarray(table.k, float)
        Ag, eg = None, np.nan
        if table.Qg is not None:
            Ag = fit_rows(k, table.Qg, -np.asarray(ms.R, float), True, False,
                          constrain_slope=not getattr(table, "sectional", False))
            Qgf = evaluate_rows(Ag, -np.asarray(ms.R, float), k)
            eg = float(np.linalg.norm(Qgf - table.Qg) / max(np.linalg.norm(table.Qg), 1e-30))
        self.rfa = _MSView(ms, Ag, float(k.max()), eg)
        self.rfa.sectional = bool(getattr(table, "sectional", False))
        self.M = np.atleast_2d(np.asarray(M, float))
        self.K = np.atleast_2d(np.asarray(K, float))
        ns = self.M.shape[0]
        self.ns, self.nc, self.nm = ns, n_ctrl, ms.A.shape[1]
        if self.nm != ns + n_ctrl:
            raise ValueError(f"RFA has {self.nm} modes, expected {ns} + {n_ctrl}")
        self.C = np.zeros((ns, ns)) if C is None else np.asarray(C, float)
        self.M_ctrl = np.zeros((ns, n_ctrl)) if M_ctrl is None else np.asarray(M_ctrl, float)
        self.names = list(names) if names is not None else list(ms.names)
        self.groups = []

    beta = property(lambda self: self.rfa.beta)
    bref = property(lambda self: self.rfa.bref)

    def add_output(self, group):
        self.groups.append(group)
        return group

    def add_aero_output(self, labels, k, rows, rows_g=None, constrain_k0=True, inertia=None, stiffness=None):
        """Fit output rows ``(nk, nr, nm)`` as ``R0 + R1 p + R2 p^2 + D_r diag(p/(p-R)) E`` (linear
        least squares, ``R0 = Re rows(k=0)``) and gust rows with Roger lags ``-R``."""
        from .aero.rfa import fit_rows
        from .timedomain import OutputGroup
        k = np.asarray(k, float)
        rows = np.asarray(rows)
        nk, nr, nm = rows.shape
        p = 1j * k
        R, E = self.rfa.R, self.rfa.E
        i0 = int(np.argmin(np.abs(k)))
        R0 = rows[i0].real if abs(k[i0]) < 1e-9 else np.zeros((nr, nm))
        Y = rows - R0[None]
        # unknowns per output row: [R1 (nm), R2 (nm), Dr (L)]
        Phi = np.array([np.vstack([p[n] * np.eye(nm), p[n] ** 2 * np.eye(nm), np.diag(p[n] / (p[n] - R)) @ E])
                        for n in range(nk)])                         # (nk, 2nm+L, nm)
        Mr = np.concatenate([Phi.real.transpose(0, 2, 1).reshape(-1, Phi.shape[1]),
                             Phi.imag.transpose(0, 2, 1).reshape(-1, Phi.shape[1])])
        Yr = np.concatenate([Y.real.transpose(0, 2, 1).reshape(-1, nr), Y.imag.transpose(0, 2, 1).reshape(-1, nr)])
        X, *_ = np.linalg.lstsq(Mr, Yr, rcond=None)
        Rm = np.array([R0, X[:nm].T, X[nm:2 * nm].T])
        g = OutputGroup(list(labels), Rm, None if rows_g is None else
                        fit_rows(k, rows_g, self.beta, constrain_k0, False,
                                 constrain_slope=not getattr(self.rfa, "sectional", False)), inertia, stiffness)
        g.Dr = X[2 * nm:].T
        g.tab = (k, rows, rows_g)
        return self.add_output(g)

    def state_space(self, V: float, rho: float, gust: bool = True, outputs: bool = True, forces=None) -> StateSpace:
        ns, nc, nm = self.ns, self.nc, self.nm
        rf = self.rfa
        L = rf.beta.size
        tau = self.bref / V
        q = 0.5 * rho * V * V
        A, Dm, Em = rf.A, rf.D, rf.E
        Ag = rf.Ag if (gust and rf.Ag is not None) else None
        gust = Ag is not None
        nz = L if gust else 0
        n = 2 * ns + L + nz
        forces = None if forces is None else np.asarray(forces, float).reshape(ns, -1)
        nf = 0 if forces is None else forces.shape[1]
        m = (2 if gust else 0) + 3 * nc + nf
        iE, iEd = slice(0, ns), slice(ns, 2 * ns)
        iX = 2 * ns + np.arange(L)
        iZ = 2 * ns + L + np.arange(nz)
        ug, uc = 0, (2 if gust else 0)
        iD = [uc + 3 * c for c in range(nc)]
        S = slice(0, ns)
        Mi = np.linalg.inv(self.M - q * tau * tau * A[2][S, S])
        Fx = np.zeros((ns, n))
        Fu = np.zeros((ns, m))
        Fx[:, iE] = -(self.K - q * A[0][S, S])
        Fx[:, iEd] = -(self.C - q * tau * A[1][S, S])
        Fx[:, iX] = q * Dm[S]
        if gust:
            for l in range(L):
                Fx[:, iZ[l]] = q * Ag[3 + l][S]
            Fu[:, ug] = q * Ag[0][S] / V
            Fu[:, ug + 1] = q * tau * Ag[1][S] / V
        for c in range(nc):
            j = ns + c
            Fu[:, iD[c]] = q * A[0][S, j]
            Fu[:, iD[c] + 1] = q * tau * A[1][S, j]
            Fu[:, iD[c] + 2] = q * tau * tau * A[2][S, j] - self.M_ctrl[:, c]
        if nf:
            Fu[:, m - nf:] = forces
        Accx, Accu = Mi @ Fx, Mi @ Fu
        As = np.zeros((n, n))
        Bs = np.zeros((n, m))
        As[iE, iEd] = np.eye(ns)
        As[iEd] = Accx
        Bs[iEd] = Accu
        As[iX[:, None], np.arange(ns, 2 * ns)[None, :]] += Em[:, :ns]     # x_a' = E xi' + (R / tau) x_a
        for c in range(nc):
            Bs[iX, iD[c] + 1] += Em[:, ns + c]
        As[iX, iX] += rf.R / tau
        if gust:
            for l in range(L):
                Bs[iZ[l], ug + 1] = 1.0 / V
                As[iZ[l], iZ[l]] = -rf.beta[l] / tau
        states = ([f"eta:{s}" for s in self.names[:ns]] + [f"etad:{s}" for s in self.names[:ns]]
                  + [f"ms{l + 1}" for l in range(L)] + [f"glag{l + 1}" for l in range(nz)])
        inputs = (["wg", "wg_dot"] if gust else []) + [
            f"{nm_}{suf}" for nm_ in self.names[ns:nm] for suf in ("", "_dot", "_ddot")] + [
            f"force{j + 1}" for j in range(nf)]
        Cl, Dl, labels = [], [], []
        if outputs:
            I = np.eye(n)
            Cl += [I[iE], I[iEd], Accx]
            Dl += [np.zeros((ns, m)), np.zeros((ns, m)), Accu]
            labels += ([f"eta:{s}" for s in self.names[:ns]] + [f"etad:{s}" for s in self.names[:ns]]
                       + [f"etadd:{s}" for s in self.names[:ns]])
            X0x = np.zeros((nm, n)); X0u = np.zeros((nm, m))
            X1x = np.zeros((nm, n)); X1u = np.zeros((nm, m))
            X2x = np.zeros((nm, n)); X2u = np.zeros((nm, m))
            X0x[:ns, iE] = np.eye(ns)
            X1x[:ns, iEd] = np.eye(ns)
            X2x[:ns], X2u[:ns] = Accx, Accu
            for c in range(nc):
                X0u[ns + c, iD[c]] = 1.0
                X1u[ns + c, iD[c] + 1] = 1.0
                X2u[ns + c, iD[c] + 2] = 1.0
            for g in self.groups:
                nr = len(g.labels)
                Cg = np.zeros((nr, n))
                Dg = np.zeros((nr, m))
                if g.R is not None:
                    R = g.R
                    Cg += q * (R[0] @ X0x + tau * R[1] @ X1x + tau * tau * R[2] @ X2x)
                    Dg += q * (R[0] @ X0u + tau * R[1] @ X1u + tau * tau * R[2] @ X2u)
                    Dr = getattr(g, "Dr", None)
                    if Dr is None:
                        raise ValueError(f"output group {g.labels[:2]}...: not fitted for minimum-state lags")
                    Cg[:, iX] += q * Dr
                if gust and g.Rg is not None:
                    Dg[:, ug] += q * g.Rg[0] / V
                    Dg[:, ug + 1] += q * tau * g.Rg[1] / V
                    for l in range(L):
                        Cg[:, iZ[l]] += q * g.Rg[3 + l]
                if g.inertia is not None:
                    nj = np.shape(g.inertia)[1]
                    Cg += g.inertia @ X2x[:nj]
                    Dg += g.inertia @ X2u[:nj]
                if g.stiffness is not None:
                    Cg[:, iE] += g.stiffness
                Cl.append(Cg)
                Dl.append(Dg)
                labels += list(g.labels)
        C = np.vstack(Cl) if Cl else np.zeros((0, n))
        D = np.vstack(Dl) if Dl else np.zeros((0, m))
        return StateSpace(As, Bs, C, D, states, inputs, labels)

    def build_A(self, rho: float, gust: bool = False):
        return lambda V: self.state_space(V, rho, gust=gust, outputs=False).A

    def flutter(self, velocities, rho: float, nstruct=None, w_initial=None):
        from .timedomain import AeroelasticSystem
        return AeroelasticSystem.flutter(self, velocities, rho, nstruct, w_initial)
