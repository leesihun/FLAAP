"""Whirl flutter of rotors on the elastic airframe: propeller gyroscopics and quasi-steady propeller hub
aerodynamics coupled with the structural modes and the wing unsteady aerodynamics Q(k, Mach).

Extends the stand-alone rotor / pylon model of :mod:`flaap.whirl` (two tilt DOFs about a rigid pivot) to
rotors attached to structural nodes of a modal model.  Axes as in FLAAP: x downstream (free stream +x), y
right, z up; motion ``Re(q e^{pt})``.

Kinematics of one rotor
-----------------------
The rotor sits on structural node N.  Its reference point is the pivot ``P = N + p`` (``p = 0`` without a
mount), the hub is ``H = N + h``; the arm from the pivot to the hub is ``d = h - p``.  ``e_s`` is the thrust
(shaft) axis, the rotor turns with ``Omega = 2 pi rpm / 60`` about ``e_s`` (sign = sense).  The tilt axes
are ``a_1`` (the part of +y normal to ``e_s``; +x when the shaft is near the y axis) and ``a_2 = a_1 x e_s``
(for ``e_s = -x``: a_1 = +y "pitch", a_2 = +z "yaw", as :data:`flaap.whirl.ORIENTATIONS` ``forward``).

The 6 motions of P are ``x_P = [u_P; Theta]`` with

    u_P   = u_N + theta_N x p                       (rigid offset of the pivot)
    Theta = theta_N + beta_1 a_1 + beta_2 a_2        (mount DOFs beta_i only when the rotor has a mount)

so ``x_P = B z`` with ``z = [q (modal), beta (mounts)]``, ``B[:, :nm] = T(p) Phi_N`` (``T`` =
:func:`flaap.transient.cg_transfer`) and ``B[3:6, beta_r] = [a_1 a_2]``.

Hub loads
---------
At a perturbed state (angle Theta, pivot velocity u', angular rate w) the shaft, azimuth origin and arm turn
rigidly, ``e_s' = R(Theta) e_s``, ``e_1' = R(Theta) a_1``, ``d' = R(Theta) d``; the hub moves with
``v_hub = u' + w x d'``.  The blade-element loads of :func:`flaap.whirl.hub_loads` (same inflow model as
the two-DOF route) give the force F and the moment about the hub M_H; about the pivot

    f_P = [F ; M_H + d' x F]

Central differences about the trimmed state give ``D_x = d f_P / d x_P`` (angles; displacements of P do
not change the loads) and ``D_v = d f_P / d x_P'`` (rates and hub velocities: the side force from in-plane
hub velocity, the H-force and moment from pitch / yaw rate, the axial derivatives).  The rotor terms of the
equations of motion are

    K_r = -B^T D_x B,     C_r = -B^T D_v B + B^T G_6 B,     M_r = B^T M_6 B

with the gyroscopic couple ``G_6[3:6, 3:6] = -I_p Omega [e_s x]`` (skew, ``[a x] b = a x b``; the reaction
of the rotor angular momentum ``I_p Omega e_s'`` turned by Theta: ``-I_p Omega Theta' x e_s``), and ``M_6``
the rotor mass / inertia (only when the rotor is not in the structural model: mass m at the hub,
``J_H = I_d (I - e_s e_s^T) + I_p e_s e_s^T``, moved to P by ``T(d)^T M_H T(d)``) plus the nacelle of a
mount (mass m_n at offset c from the pivot, tilt inertias about the pivot).  For a node at the pivot, pure
rotation shapes and ``d = L e_s`` this is exactly the two-DOF model of :class:`flaap.whirl.WhirlModel`.

System
------
    M_z = diag(M_q, 0) + sum M_r      C_z = diag(C_q, C_beta) + sum C_r      K_z = diag(K_q, K_beta) + sum K_r

``K_beta = diag(k_1, k_2)`` per mount, ``C_beta = 2 zeta sqrt(k_i I_i)`` (I_i: tilt inertia of rotor +
nacelle about the pivot).  The flutter roots are found with the PK k-iteration of
:func:`flaap.flutter.pk_method` (same predictor, claimed-root exclusion, mass-MAC branch tracking), with the
wing GAFs zero-padded for the mount DOFs and the rotor terms evaluated at each speed / rpm (they do not
depend on k: the rotor aerodynamics is quasi-steady).  Without wing GAFs the PK iteration is the exact
eigenvalue problem.

Half models (``symmetry symmetric | antisymmetric``) carry the rotors of the modelled half once.  The mirror
image of a rotor turns in the opposite sense (``mirror_sense opposite``, exact).  With ``same`` the two
rotors of a pair are not mirror images: the half model can only take the average of the two senses
``(R(+Omega) + R(-Omega)) / 2`` (the gyroscopic couples cancel), which neglects the coupling of the
symmetric and antisymmetric modes; a full-span model is the exact answer.

Limitations: rigid blades (no flap / lag, no blade-mode or ground / air resonance), quasi-steady blade-element
aerodynamics without dynamic inflow (opt-in per rotor: finite-blade lift-slope factor, Prandtl-Glauert
sections, Theodorsen lift deficiency of the 1/rev harmonics only; default none of them), constant rotor speed,
no aerodynamic interference between the rotor slipstream and the wing, linearised about the undeflected
shape (static thrust preload stiffness not included).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field, replace

import numpy as np

from . import whirl as W
from .flutter import FlutterResult, identify
from .transient import cg_transfer

LOCAL_NAMES = ("pitch", "yaw", "axial")
INFLOW_MODELS = W.INFLOW_MODELS
COUPLINGS = ("full", "rotor_aero_only", "wing_aero_only")
COUPLING_TITLES = {"full": "coupled (wing GAF + rotor aero)", "rotor_aero_only": "rotor aero only (no wing GAF)",
                   "wing_aero_only": "wing GAF only (no rotor aero)"}


# ----------------------------------------------------------------------
# geometry helpers
# ----------------------------------------------------------------------
def skew(a) -> np.ndarray:
    """``skew(a) @ b == a x b``."""
    x, y, z = np.asarray(a, float)
    return np.array([[0.0, -z, y], [z, 0.0, -x], [-y, x, 0.0]])


def unit(a) -> np.ndarray:
    a = np.asarray(a, float).ravel()
    n = float(np.linalg.norm(a))
    if a.size != 3 or n <= 0:
        raise ValueError("an axis needs three components, not all zero")
    return a / n


def tilt_axes(e_s):
    """(a_1, a_2): a_1 = the part of +y normal to the shaft (+x when the shaft is within ~25 deg of y),
    a_2 = a_1 x e_s.  Forward shaft (-x): (+y, +z); upward shaft (+z): (+y, +x) as :mod:`flaap.whirl`."""
    e = unit(e_s)
    ref = np.array([1.0, 0.0, 0.0]) if abs(e[1]) > 0.9 else np.array([0.0, 1.0, 0.0])
    a1 = ref - (ref @ e) * e
    a1 /= np.linalg.norm(a1)
    return a1, np.cross(a1, e)


def whirl_index_vec(theta, e_s, omega) -> float:
    """+1 circular forward whirl (the shaft orbits in the rotor's sense), -1 backward, 0 planar, from the
    complex tilt amplitude ``theta`` (3,) of a root with Im(p) > 0 (as :meth:`flaap.whirl.WhirlModel.
    whirl_index`)."""
    e = unit(e_s)
    th = np.asarray(theta, complex)
    th = th - e * (e @ th)                      # tilt part (normal to the shaft)
    re, im = th.real, th.imag
    n = re @ re + im @ im
    if n <= 1e-300:
        return 0.0
    sgn = 1.0 if omega >= 0 else -1.0
    return float(-sgn * 2.0 * (e @ np.cross(re, im)) / n)


# ----------------------------------------------------------------------
# rotor on a node
# ----------------------------------------------------------------------
@dataclass
class AttachedRotor:
    """One rotor on structural node index ``node`` (offsets in the aero frame, SI)."""
    name: str
    rotor: W.Rotor
    node: int                                   # index into the modal node array
    axis: np.ndarray                            # e_s: thrust / shaft axis (unit)
    hub: np.ndarray                             # hub offset from the node
    pivot: np.ndarray = field(default_factory=lambda: np.zeros(3))   # pivot offset from the node (mount)
    in_model: bool = True                       # rotor mass / inertia already in the structural model
    diametral_inertia: float | None = None      # I_d about a hub diameter (default I_p / 2), in_model false
    mount: tuple | None = None                  # (k_1, k_2) tilt stiffness [N m/rad] about a_1, a_2 at the pivot
    mount_inertia: tuple = (0.0, 0.0, 0.0)      # nacelle (rotor excluded) about the pivot: a_1, a_2, e_s
    mount_damping: float = 0.01                 # viscous damping ratio of each mount DOF
    nacelle_mass: float = 0.0                   # nacelle mass (rotor excluded) [kg]
    nacelle_cg: np.ndarray = field(default_factory=lambda: np.zeros(3))   # from the pivot
    thrust: float | None = 0.0                  # trim target [N] along e_s (None: torque trim or fixed collective)
    collective_deg: float | None = None
    inflow: str = "momentum"
    node_id: int | None = None
    torque: float | None = None                 # trim target: shaft torque [N m] about e_s (0 = windmilling);
    #                                             given, it replaces the thrust target

    def __post_init__(self):
        if self.torque is not None:
            self.thrust = None
        self.axis = unit(self.axis)
        self.hub = np.asarray(self.hub, float).ravel()
        self.pivot = np.asarray(self.pivot, float).ravel()
        self.nacelle_cg = np.asarray(self.nacelle_cg, float).ravel()
        if self.inflow not in INFLOW_MODELS:
            raise ValueError(f"{self.name}: inflow must be one of {INFLOW_MODELS}")
        if self.mount is not None and self.in_model:
            raise ValueError(f"{self.name}: a rotor on a mount (relative tilt DOFs) cannot be in the structural "
                             "model; give its mass / inertia (in_model=false)")
        mi = tuple(float(x) for x in self.mount_inertia) + (0.0,) * 3
        self.mount_inertia = mi[:3]

    @property
    def axes(self):
        return tilt_axes(self.axis)

    @property
    def frame(self) -> np.ndarray:
        """3 x 3 columns a_1, a_2, e_s."""
        a1, a2 = self.axes
        return np.column_stack([a1, a2, self.axis])

    @property
    def arm(self) -> np.ndarray:
        return self.hub - self.pivot

    @property
    def I_d(self) -> float:
        return 0.5 * self.rotor.polar_inertia if self.diametral_inertia is None else float(self.diametral_inertia)

    def mass6(self) -> np.ndarray:
        """6 x 6 mass at the pivot of what the structural model does not contain (rotor if not in_model,
        nacelle of a mount)."""
        M = np.zeros((6, 6))
        if not self.in_model:
            e = self.axis
            m = float(self.rotor.mass)
            JH = self.I_d * (np.eye(3) - np.outer(e, e)) + self.rotor.polar_inertia * np.outer(e, e)
            MH = np.zeros((6, 6))
            MH[:3, :3] = m * np.eye(3)
            MH[3:, 3:] = JH
            T = cg_transfer(self.arm)
            M += T.T @ MH @ T
        if self.mount is not None:
            m, c = float(self.nacelle_mass), self.nacelle_cg
            a1, a2 = self.axes
            I1, I2, I3 = self.mount_inertia
            Mn = np.zeros((6, 6))
            Mn[:3, :3] = m * np.eye(3)
            Mn[:3, 3:] = -m * skew(c)
            Mn[3:, :3] = m * skew(c)
            Mn[3:, 3:] = I1 * np.outer(a1, a1) + I2 * np.outer(a2, a2) + I3 * np.outer(self.axis, self.axis)
            M += Mn
        return M

    def tilt_inertia(self) -> np.ndarray:
        """(I_1, I_2): tilt inertias about the pivot of rotor + nacelle as far as added here."""
        J = self.mass6()[3:, 3:]
        return np.array([a @ J @ a for a in self.axes])

    def gyro6(self, rpm: float | None = None) -> np.ndarray:
        rpm = self.rotor.rpm if rpm is None else rpm
        G = np.zeros((6, 6))
        G[3:, 3:] = -self.rotor.polar_inertia * (rpm * 2.0 * math.pi / 60.0) * skew(self.axis)
        return G


@dataclass
class RotorTerms:
    """Rotor terms at one (V, rpm), at the pivot in global axes (6 x 6), and the operating point."""
    K6: np.ndarray            # aerodynamic stiffness  -d f_P / d x_P
    C6: np.ndarray            # aerodynamic damping    -d f_P / d x_P'
    G6: np.ndarray            # gyroscopic
    f0: np.ndarray            # steady pivot loads [F; M_P]
    ops: list                 # operating point(s) (two for the averaged same-sense mirror pair)


class HubRotor:
    """Blade-element hub loads of an :class:`AttachedRotor` about its pivot (reuses :mod:`flaap.whirl`)."""

    def __init__(self, ar: AttachedRotor, rho: float, rpm: float | None = None):
        self.ar = ar
        self.rotor = ar.rotor if rpm is None else replace(ar.rotor, rpm=float(rpm))
        self.rho = float(rho)
        self.wm = W.WhirlModel(self.rotor, W.Pylon(), self.rho, ar.inflow)
        self.a1, self.a2 = ar.axes

    def operating_point(self, V, guess=None) -> W.OperatingPoint:
        """Trimmed rotor state at speed V (:meth:`flaap.whirl.WhirlModel.trim_point`: thrust or torque trim with a
        cold inflow start at every collective of the search, accepted only on the physical momentum branch; a
        ``guess`` from a nearby speed is checked the same way)."""
        ar, wm, rot = self.ar, self.wm, self.rotor
        e_s, e_1, z3 = ar.axis, self.a1, np.zeros(3)
        thrust = ar.thrust
        torque = ar.torque if thrust is None else None
        try:
            col, F, M, air, sol = wm.trim_point(V, e_s, e_1, z3, z3, collective_deg=ar.collective_deg, thrust=thrust,
                                                torque=torque, guess=guess)
        except ValueError as exc:
            what = f"thrust {thrust:g} N" if thrust is not None else f"torque {torque:g} N m"
            raise ValueError(f"{ar.name}: {what} cannot be trimmed at V = {V:g} m/s, "
                             f"rpm {rot.rpm:g} (advance ratio V / Omega R = {V / max(rot.tip_speed, 1e-9):.3g})"
                             f": {exc}; raise the rotor speed (rpm / rpm_range) or lower the speed") from None
        vi_vec = air - np.array([V, 0.0, 0.0])
        lag = W.make_lag(rot, col, e_s, e_1, air, z3, z3)
        return W.OperatingPoint(float(V), self.rho, float(col), float(F @ e_s), float(M @ e_s), float(sol.v), vi_vec,
                                F, M, lag, float(sol.residual), sol.status, float(sol.through_flow))

    def loads(self, op, theta=None, udot=None, wdot=None) -> np.ndarray:
        """[F; M about the pivot] at the perturbed state (angle ``theta``, pivot velocity ``udot``, rate
        ``wdot``; all inertial, 3-vectors)."""
        z3 = np.zeros(3)
        theta = z3 if theta is None else np.asarray(theta, float)
        udot = z3 if udot is None else np.asarray(udot, float)
        wdot = z3 if wdot is None else np.asarray(wdot, float)
        e_s = W.rotate(theta, self.ar.axis)
        e_1 = W.rotate(theta, self.a1)
        d = W.rotate(theta, self.ar.arm)
        v_hub = udot + np.cross(wdot, d)
        air, _ = self.wm._air(op.collective, op.velocity, e_s, e_1, v_hub, wdot, op.vi_vec, v0=op.induced)
        F, M = W.hub_loads(self.rotor, op.collective, self.rho, e_s, e_1, air, v_hub, wdot, lag=op.lag)
        return np.concatenate([F, M + np.cross(d, F)])

    def derivatives(self, op, h_angle: float = 1e-4, h_rate: float | None = None):
        """(K6, C6, f0): -d f_P / d x_P and -d f_P / d x_P' in global axes (central differences along the
        local axes a_1, a_2, e_s, as :meth:`flaap.whirl.WhirlModel.derivatives`)."""
        rot = self.rotor
        if h_rate is None:
            h_rate = 1e-4 * max(abs(op.velocity), rot.tip_speed, 1.0) / rot.radius
        h_vel = h_rate * rot.radius
        E = self.ar.frame
        Dx_loc = np.zeros((6, 6))
        Dv_loc = np.zeros((6, 6))
        for j in range(3):
            e = E[:, j]
            Dx_loc[:, 3 + j] = (self.loads(op, theta=h_angle * e) - self.loads(op, theta=-h_angle * e)) / (2 * h_angle)
            Dv_loc[:, j] = (self.loads(op, udot=h_vel * e) - self.loads(op, udot=-h_vel * e)) / (2 * h_vel)
            Dv_loc[:, 3 + j] = (self.loads(op, wdot=h_rate * e) - self.loads(op, wdot=-h_rate * e)) / (2 * h_rate)
        T = np.zeros((6, 6))
        T[:3, :3] = T[3:, 3:] = E.T                  # global perturbation -> local columns
        return -Dx_loc @ T, -Dv_loc @ T, self.loads(op)


def local6(ar: AttachedRotor, A6: np.ndarray) -> np.ndarray:
    """A 6 x 6 pivot matrix in the rotor axes (a_1, a_2, e_s for forces and moments, rows and columns)."""
    T = np.zeros((6, 6))
    T[:3, :3] = T[3:, 3:] = ar.frame
    return T.T @ A6 @ T


# ----------------------------------------------------------------------
# airframe + rotors
# ----------------------------------------------------------------------
class AirframeWhirl:
    """Modal model (M, C, K, node shapes) + attached rotors at density ``rho``.

    ``mirror_same``: half model whose mirrored rotors turn in the same sense (averaged, see the module
    docstring).  ``mount_scale``: (s_1, s_2) factors on every mount stiffness k_1 / k_2 (stability map)."""

    def __init__(self, M, K, C, nodes, shapes, rotors: list[AttachedRotor], rho: float, names=None,
                 mirror_same: bool = False):
        self.Mq = np.asarray(M, float)
        self.Kq = np.asarray(K, float)
        self.Cq = np.zeros_like(self.Mq) if C is None else np.asarray(C, float)
        self.nm = self.Mq.shape[0]
        self.nodes = np.asarray(nodes, float)
        self.shapes = np.asarray(shapes, float)
        self.rotors = list(rotors)
        self.rho = float(rho)
        self.mirror_same = bool(mirror_same)
        names = list(names) if names is not None else [f"mode {i + 1}" for i in range(self.nm)]
        self.names = names[:self.nm] + [f"mode {i + 1}" for i in range(len(names), self.nm)]
        self.beta = {}                               # rotor index -> first mount DOF in z
        n = self.nm
        for i, ar in enumerate(self.rotors):
            if ar.mount is not None:
                self.beta[i] = n
                self.names += [f"{ar.name} {LOCAL_NAMES[0]}", f"{ar.name} {LOCAL_NAMES[1]}"]
                n += 2
        self.nz = n
        self.B = [self._B(i) for i in range(len(self.rotors))]
        self._cache: dict = {}
        self._ops: dict = {}
        self.map_modes: tuple | None = None          # (i, j) 0-based: modes whose stiffness mount_scale scales

    # ------------------------------------------------------------ assembly
    def _B(self, i) -> np.ndarray:
        ar = self.rotors[i]
        B = np.zeros((6, self.nz))
        B[:, :self.nm] = cg_transfer(ar.pivot) @ self.shapes[ar.node, :, :self.nm]
        if i in self.beta:
            a1, a2 = ar.axes
            j = self.beta[i]
            B[3:, j], B[3:, j + 1] = a1, a2
        return B

    def structural(self, mount_scale=(1.0, 1.0)):
        """(M_z, C_z, K_z) without rotor aerodynamics and gyroscopics (structure + rotor / nacelle mass +
        mounts)."""
        nz, nm = self.nz, self.nm
        M = np.zeros((nz, nz))
        C = np.zeros((nz, nz))
        K = np.zeros((nz, nz))
        M[:nm, :nm], C[:nm, :nm], K[:nm, :nm] = self.Mq, self.Cq, self.Kq
        if self.map_modes is not None and not self.beta:
            d = np.ones(nm)                          # K <- D K D: K_mm x s_m, couplings x sqrt(s_m s_n)
            for s, m in enumerate(self.map_modes):
                d[m] = math.sqrt(float(mount_scale[s]))
            K[:nm, :nm] = d[:, None] * K[:nm, :nm] * d[None, :]
        for i, ar in enumerate(self.rotors):
            B = self.B[i]
            M += B.T @ ar.mass6() @ B
            if i in self.beta:
                j = self.beta[i]
                I = ar.tilt_inertia()
                for s in range(2):
                    k = float(ar.mount[s]) * float(mount_scale[s])
                    K[j + s, j + s] += k
                    C[j + s, j + s] += 2.0 * ar.mount_damping * math.sqrt(max(k * I[s], 0.0))
        return M, C, K

    def _rpms(self, rpm_scale):
        return tuple(ar.rotor.rpm * float(rpm_scale) for ar in self.rotors)

    def rotor_terms(self, i, V, rpm) -> RotorTerms:
        """Terms of rotor ``i`` at speed V and rotor speed ``rpm`` (cached; trimmed from the nearest cached
        operating point)."""
        key = (i, float(V), float(rpm))
        if key in self._cache:
            return self._cache[key]
        ar = self.rotors[i]
        senses = (rpm, -rpm) if self.mirror_same and rpm != 0 else (rpm,)
        K6, C6, G6, f0, ops = (np.zeros((6, 6)), np.zeros((6, 6)), np.zeros((6, 6)), np.zeros(6), [])
        for r in senses:
            hr = HubRotor(ar, self.rho, rpm=r)
            guess = self._nearest_op(i, V, r)
            op = hr.operating_point(V, guess=guess)
            self._ops.setdefault((i, float(r)), []).append(op)
            Kr, Cr, fr = hr.derivatives(op)
            w = 1.0 / len(senses)
            K6 += w * Kr
            C6 += w * Cr
            G6 += w * ar.gyro6(r)
            f0 += w * fr
            ops.append(op)
        t = RotorTerms(K6, C6, G6, f0, ops)
        self._cache[key] = t
        return t

    def trim_ops(self, i, velocities, rpm_scale=1.0) -> list:
        """Operating points of rotor ``i`` (first sense) at the given speeds (trimmed and cached as the sweeps do)."""
        rpm = self._rpms(rpm_scale)[i]
        return [self.rotor_terms(i, float(V), rpm).ops[0] for V in np.asarray(velocities, float).ravel()]

    def _nearest_op(self, i, V, rpm):
        lst = self._ops.get((i, float(rpm)))
        if not lst:
            return None
        return min(lst, key=lambda o: abs(o.velocity - V))

    def matrices(self, V, rpm_scale=1.0, rotor_aero=True, mount_scale=(1.0, 1.0)):
        """(M_z, C_z, K_z) at speed V with the rotor terms (gyroscopic always; aerodynamic when
        ``rotor_aero``)."""
        M, C, K = self.structural(mount_scale)
        rpms = self._rpms(rpm_scale)
        for i, ar in enumerate(self.rotors):
            B = self.B[i]
            if rotor_aero:
                t = self.rotor_terms(i, V, rpms[i])
                K = K + B.T @ t.K6 @ B
                C = C + B.T @ (t.C6 + t.G6) @ B
            else:
                G = ar.gyro6(rpms[i])
                if self.mirror_same:
                    G = 0.0 * G
                C = C + B.T @ G @ B
        return M, C, K

    def hub_motion(self, i, z) -> np.ndarray:
        """Complex 6-vector x_P of rotor ``i`` for the system vector ``z``."""
        return self.B[i] @ np.asarray(z)

    def whirl_index(self, i, z, rpm_scale=1.0) -> float:
        ar = self.rotors[i]
        return whirl_index_vec(self.hub_motion(i, z)[3:], ar.axis, ar.rotor.rpm * rpm_scale)

    # ------------------------------------------------------------ sweeps
    def speed_sweep(self, velocities, table=None, coupling="full", rpm_scale=1.0, mount_scale=(1.0, 1.0),
                    method=None, **kw) -> FlutterResult:
        """PK speed sweep at fixed rpm (``coupling`` in :data:`COUPLINGS`; the wing GAF ``table`` is not
        used for ``rotor_aero_only``)."""
        V = np.asarray(velocities, float).ravel()
        tab = None if coupling == "rotor_aero_only" else table
        ra = coupling != "wing_aero_only"
        fn = (lambda n: self.matrices(V[n], rpm_scale, ra, mount_scale))
        r = _pk_sweep(fn, tab, self.rho, V, V, self.names, self.nm, self.structural(mount_scale),
                      b=None if tab is not None else self._bref(), **kw)
        r.method = method or f"whirl pk ({COUPLING_TITLES.get(coupling, coupling)})"
        return r

    def rpm_sweep(self, V, rpm_scales, table=None, coupling="full", mount_scale=(1.0, 1.0), **kw):
        """PK sweep over the rotor speed (all rotors scaled by ``rpm_scales``, increasing) at speed V.  The
        returned result has the rpm scale in its V columns (continuation parameter)."""
        s = np.asarray(rpm_scales, float).ravel()
        tab = None if coupling == "rotor_aero_only" else table
        ra = coupling != "wing_aero_only"
        Vs = np.full(s.size, float(V))
        fn = (lambda n: self.matrices(float(V), s[n], ra, mount_scale))
        r = _pk_sweep(fn, tab, self.rho, Vs, s, self.names, self.nm, self.structural(mount_scale),
                      b=None if tab is not None else self._bref(), **kw)
        r.method = f"whirl pk rpm sweep ({COUPLING_TITLES.get(coupling, coupling)})"
        return r

    def stability_map(self, velocities, scales1, scales2, table=None, coupling="full", rpm_scale=1.0, log=None):
        """Critical speed over mount stiffness scale factors (k_1 x scales1[i], k_2 x scales2[j]):
        (Vcrit (n1, n2) [nan: stable over the sweep], fcrit, whirl index of the critical mode)."""
        s1, s2 = np.asarray(scales1, float), np.asarray(scales2, float)
        Vc = np.full((s1.size, s2.size), np.nan)
        Fc = np.full_like(Vc, np.nan)
        Wc = np.full_like(Vc, np.nan)
        for a, x in enumerate(s1):
            for b, y in enumerate(s2):
                r = self.speed_sweep(velocities, table, coupling, rpm_scale, (x, y))
                c = r.critical()
                if c is not None:
                    Vc[a, b], Fc[a, b] = c.velocity, c.freq_hz
                    Wc[a, b] = self.critical_whirl(r, c, rpm_scale)[0] if self.rotors else np.nan
                if log:
                    log(f"  map k1 x {x:.4g}, k2 x {y:.4g}: "
                        + ("stable" if c is None else f"{c.kind} V = {c.velocity:.4g} m/s, f = {c.freq_hz:.4g} Hz"))
        return Vc, Fc, Wc

    def critical_whirl(self, r: FlutterResult, c, rpm_scale=1.0):
        """Whirl index of every rotor in the critical root (vector interpolated at the crossing)."""
        z = critical_vector(r, c)
        if z is None:
            return [0.0] * len(self.rotors)
        return [self.whirl_index(i, z, rpm_scale) for i in range(len(self.rotors))]

    def _bref(self) -> float:
        return float(max((ar.rotor.radius for ar in self.rotors), default=1.0))


def critical_vector(r: FlutterResult, c):
    """System vector of branch ``c.branch`` at the sweep point nearest the crossing (largest = 1)."""
    if r.vectors is None or c is None:
        return None
    Vb = r.V[:, c.branch]
    n = int(np.nanargmin(np.abs(Vb - c.velocity)))
    z = np.asarray(r.vectors[n, :, c.branch], complex)
    i = int(np.argmax(np.abs(z)))
    return z / z[i] if abs(z[i]) > 0 else z


# ----------------------------------------------------------------------
# PK sweep (the algorithm of flaap.flutter.pk_method with V / rpm dependent M, C, K)
# ----------------------------------------------------------------------
_TAKEN_TOL = 1e-2          # as flaap.flutter (claimed-root exclusion)


def _mmac(vector, candidates, mass):
    mv = mass @ vector
    mc = mass @ candidates
    den = np.real(vector.conj() @ mv) * np.real(np.sum(candidates.conj() * mc, axis=0))
    return np.abs(vector.conj() @ mc) ** 2 / np.maximum(den, 1e-300)


def _state(M, C, K, Q, q, rho, V, b, k):
    QR, QI = Q.real, Q.imag
    Ceff = C - (rho * V * b / (2 * k)) * QI
    Keff = K - q * QR
    nm = M.shape[0]
    Minv = np.linalg.inv(M)
    A = np.zeros((2 * nm, 2 * nm))
    A[:nm, nm:] = np.eye(nm)
    A[nm:, :nm] = -Minv @ Keff
    A[nm:, nm:] = -Minv @ Ceff
    return A


def _branch_names(names, vecs, M):
    """Name of the coordinate with the largest mass-weighted participation per start vector (unique)."""
    out, used = [], set()
    for j in range(vecs.shape[1]):
        part = np.abs(np.diag(M)) * np.abs(vecs[:, j]) ** 2
        for i in np.argsort(-part):
            if i not in used:
                used.add(int(i))
                out.append(names[i] if i < len(names) else f"q{i + 1}")
                break
    return out


def _pk_sweep(mats, table, rho, velocities, tp, names, nm, struct, b=None, tol=1e-6, maxit=60, kmin=1e-4):
    """PK continuation over the points n of ``tp`` (strictly increasing) with ``mats(n) -> (M, C, K)`` of the
    nz system; ``table``: wing GAFs (nm x nm, zero-padded) or None (quasi-steady, exact eigenvalues)."""
    V_all = np.asarray(velocities, float)
    tp = np.asarray(tp, float)
    if V_all.size == 0 or np.any(~np.isfinite(V_all)) or np.any(V_all <= 0):
        raise ValueError("whirl: the speeds must be finite and positive")
    if tp.size > 1 and np.any(np.diff(tp) <= 0):
        raise ValueError("whirl: the sweep parameter must be strictly increasing")
    Ms, Cs, Ks = struct
    nz = Ms.shape[0]
    b = table.bref if table is not None else float(b)
    zero = np.zeros((nz, nz), complex)

    def Qz(k):
        if table is None:
            return zero
        Q, _ = table.interp(k)
        out = np.zeros((nz, nz), complex)
        out[:nm, :nm] = Q[:nm, :nm]
        return out

    nb = nz
    lam0, vec0 = np.linalg.eig(np.linalg.solve(Ms, Ks))
    order = np.argsort(lam0.real)[:nb]
    w0 = np.sqrt(np.maximum(lam0.real[order], 0))
    v_prev = [vec0[:, i].astype(complex) for i in order]
    p_prev = [1j * w for w in w0]
    frozen = set()
    rig = [j for j in range(nb) if w0[j] <= 1e-3 * max(float(w0.max()), 1e-12)]
    if rig:
        V0 = float(V_all[0])
        M0, C0, K0 = mats(0)
        kref = kmin if table is None or float(table.k.min()) <= kmin else max(kmin, float(table.k[table.k > 0].min()))
        lam, vec = np.linalg.eig(_state(M0, C0, K0, Qz(kref), 0.5 * rho * V0 * V0, rho, V0, b, kref))
        scale = max(float(np.abs(lam).max()), 1e-12)
        wel = float(w0[[j for j in range(nb) if j not in rig]].min()) if len(rig) < nb else np.inf
        tiny = 1e-3 * min(wel, scale)
        up = [i for i in range(lam.size) if lam[i].imag >= -1e-9 * abs(lam[i])]
        osc = sorted([i for i in up if lam[i].imag > 1e-6 * scale and tiny <= abs(lam[i]) < 0.5 * wel],
                     key=lambda i: abs(lam[i]))[:len(rig)]
        rest = sorted([i for i in up if i not in osc], key=lambda i: (not tiny <= abs(lam[i]) < 0.5 * wel, abs(lam[i])))
        pick = sorted((osc + rest)[:len(rig)], key=lambda i: abs(lam[i]))
        ref = min([abs(lam[i]) for i in osc], default=scale)
        for j, i in zip(rig, pick):
            p_prev[j], v_prev[j] = lam[i], vec[:nz, i]
            if abs(lam[i]) < max(1e-2 * ref, tiny):
                p_prev[j] = 0j
                frozen.add(j)
    npts = V_all.size
    out_V = np.zeros((npts, nb))
    out_F, out_G, out_K, out_S = (np.zeros_like(out_V) for _ in range(4))
    out_vec = np.zeros((npts, nz, nb), complex)
    converged = np.zeros((npts, nb), bool)
    iterations = np.zeros((npts, nb), int)
    hist = [[p] for p in p_prev]
    for n in range(npts):
        V = float(V_all[n])
        q = 0.5 * rho * V * V
        M, C, K = mats(n)
        taken = []
        for j in range(nb):
            if j in frozen:
                converged[n, j] = True
                hist[j].append(0j)
                out_V[n, j] = V
                out_vec[n, :, j] = v_prev[j]
                continue
            if len(hist[j]) >= 2 and n >= 2:
                dv = tp[n - 1] - tp[n - 2]
                pg = hist[j][-1] + (hist[j][-1] - hist[j][-2]) * (tp[n] - tp[n - 1]) / dv
            else:
                pg = hist[j][-1]
            k = max(abs(pg.imag) * b / V, kmin)
            pj, vj = pg, None
            iteration_prev = None
            for it in range(maxit):
                A = _state(M, C, K, Qz(k), q, rho, V, b, k)
                lam, vec = np.linalg.eig(A)
                cand = np.where(lam.imag >= -1e-9 * np.abs(lam))[0]
                claimed = np.zeros(len(cand), bool)
                for root, shape in taken:
                    close = np.abs(lam[cand] - root) <= _TAKEN_TOL * max(abs(root), 1e-6)
                    if np.any(close):
                        claimed[close] |= _mmac(shape, vec[:nz, cand[close]], M) > 0.9
                free = cand[~claimed]
                cand = free if free.size else cand
                d = np.abs(lam[cand] - pg) / max(abs(pg), 1e-6)
                mac = _mmac(v_prev[j], vec[:nz, cand], M)
                i = cand[np.argmin(d - 0.2 * mac)]
                pj, vj = lam[i], vec[:nz, i]
                k_new = max(abs(pj.imag) * b / V, kmin)
                if abs(k_new - k) < tol * max(k, 1e-3):
                    converged[n, j] = True
                    k = k_new
                    break
                residual = k_new - k
                next_k = 0.5 * (k + k_new) if it > 20 else k_new
                if it > 20 and iteration_prev is not None:
                    old_k, old_residual = iteration_prev
                    dr = residual - old_residual
                    if abs(dr) > 1e-14 * max(abs(residual), abs(old_residual), 1e-12):
                        candidate = k - residual * (k - old_k) / dr
                        if max(kmin, 0.5 * min(k, k_new)) <= candidate <= 2 * max(k, k_new):
                            next_k = candidate
                iteration_prev = (k, residual)
                k = next_k
            iterations[n, j] = it + 1
            hist[j].append(pj)
            taken.append((pj, vj))
            if vj is not None:
                v_prev[j] = vj
            w = abs(pj.imag)
            out_V[n, j] = tp[n]
            out_F[n, j] = w / (2 * np.pi)
            out_G[n, j] = 2 * pj.real / w if w > 1e-9 * (abs(pj.real) + 1) else np.sign(pj.real) * 1.0
            out_K[n, j] = w * b / V
            out_S[n, j] = pj.real
            out_vec[n, :, j] = vj
            if not converged[n, j]:
                out_F[n, j] = out_G[n, j] = out_K[n, j] = out_S[n, j] = np.nan
    res = FlutterResult("whirl pk", out_V, out_F, out_G, out_K, rho, b, _branch_names(names, vec0[:, order], Ms),
                        out_vec, k_valid=float(table.k.max()) if table is not None else np.inf,
                        converged=converged, iterations=iterations)
    res.sigma = out_S
    identify(res)
    fmax = float(np.nanmax(res.freq)) if np.any(np.isfinite(res.freq)) else 0.0
    for p in res.points:
        if p.freq_hz < 1e-3 * max(fmax, 1e-9) and p.kind == "flutter":
            p.kind = "divergence"
    return res


# ----------------------------------------------------------------------
# reporting
# ----------------------------------------------------------------------
def derivative_summary(aw: AirframeWhirl, i: int, V: float, rpm_scale: float = 1.0) -> dict:
    """Rotor ``i`` at speed V in its own axes (a_1 pitch, a_2 yaw, e_s axial): operating point, tilt
    stiffness / damping about the pivot, in-plane force per tilt angle / rate / hub velocity."""
    ar = aw.rotors[i]
    t = aw.rotor_terms(i, float(V), ar.rotor.rpm * rpm_scale)
    K, C = local6(ar, t.K6), local6(ar, t.C6)
    op = t.ops[0]
    return {"velocity": float(V), "rpm": ar.rotor.rpm * rpm_scale, "collective_deg": op.collective_deg,
            "thrust": op.thrust, "torque": op.torque, "induced": op.induced,
            "through_flow": op.through_flow, "momentum_residual": op.momentum_residual,
            "inflow_status": op.inflow_status,
            "K_moment_angle": K[3:5, 3:5], "C_moment_rate": C[3:5, 3:5], "K_force_angle": K[0:2, 3:5],
            "C_force_rate": C[0:2, 3:5], "C_force_velocity": C[0:2, 0:2], "C_moment_velocity": C[3:5, 0:2],
            "C_thrust_axial_velocity": C[2, 2],
            "f0_local": np.concatenate([ar.frame.T @ t.f0[:3], ar.frame.T @ t.f0[3:]])}
