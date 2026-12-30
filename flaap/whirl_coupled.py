"""Coupled proprotor model: flap, lag and rotor-speed degrees of freedom on a pylon or on wing modes.

Extends :mod:`flaap.whirl` (whose default models are not changed) by

* **blade lag** (``LagBlade``, ``mode = 'hinged'``): each blade has, outboard of its flap hinge, a lag hinge at the
  offset e_zeta (``offset`` * R) with a spring k_zeta (or the rotating lag frequency nu_zeta per rev) and a damper;
  multiblade coordinates zeta_k = zeta_0 + zeta_b cos psi_k + zeta_a sin psi_k (lag positive against the rotation);
* a **rotor-speed degree of freedom** (``RotorSpeed``): the rotor azimuth perturbation phi of the hub relative to the
  shaft support, ``fixed`` (default: constant rpm, the old model), ``free`` (windmilling / free-wheeling: no torque
  is transmitted to the support) or ``drivetrain`` (spring and damper to a governor / engine);
* a **wing-mode mount** (``WingMount``): the hub and pylon are carried by a few wing modes q_j with generalised mass,
  stiffness and damping and with the translation u_j [m] and rotation theta_j [rad] per unit q_j of a reference point
  (e.g. the wing-tip effective elastic axis) that lies ``pivot_distance`` behind the hub on the shaft; a rigid pylon
  (mass, c.g. offset, inertias about the reference point) moves with it; quasi-steady strip aerodynamics of the wing
  (lift slope, C_L0, C_D0, aerodynamic-centre offset, spanwise shapes (y / y_T)^n of the modes).

Equations of motion
-------------------
All inertial terms of the rotating parts come from one Lagrangian, evaluated numerically (Kane's form of Lagrange's
equations): the rotor is a set of point masses -- the hub (mass ``rotor.mass`` and polar inertia
``rotor.polar_inertia`` as a ring of radius R with a compensating centre mass) and per blade up to three masses that
reproduce the blade mass M_b, the static moment S_beta and inertia I_beta about the flap hinge and S_zeta, I_zeta
about the lag hinge (:func:`blade_masses`).  A mass point at position r(x, t) (exact kinematics: support rotation /
translation, rotor azimuth Omega t + phi, flap rotation about the flap hinge, lag rotation about the flapped normal at
the lag hinge) contributes, linearised about x = 0 and averaged over the azimuth (N >= 3 isotropic rotor, constant
coefficients)::

    M_jk = sum m r_j . r_k,   C_jk = 2 sum m r_j . dr_k/dt,   K_jk = sum m (r_j . d2r_k/dt2 + r_jk . d2r_0/dt2)

with r_j = dr/dx_j, r_jk = d2r/dx_j dx_k (central differences) and the time derivatives d/dt = Omega d/dpsi taken
spectrally over the azimuth grid (exact for the low harmonics of the kinematics).  This reproduces the analytic
matrices of the flapping model (:meth:`flaap.whirl.WhirlModel.flap_structural`; ``tests/test_whirl_lag.py``), the
rigid-rotor gyroscopic matrix, and gives the lag Coriolis terms (rotating lag frequency nu_zeta, fixed-frame
(1 +- nu_zeta) Omega) and the flap-lag / lag-shaft / lag-hub-translation couplings without a separate derivation.
Rotating-frame springs and dampers of the blades (flap / gimbal, lag) are transformed in the same way (the damper gives
the +-(N/2) c Omega skew terms).  The non-rotating structure (pylon tilt inertias about the pivot; or wing generalised
masses + the rigid pylon) is added analytically.

The aerodynamic generalised forces are the virtual work of the blade-element loads (the section law of
:func:`flaap.whirl.hub_loads_flap`) on the same kinematics, Q_j = sum dF . dr/dx_j, evaluated on the azimuth grid with
the element velocity Omega dr/dpsi + sum_j dr/dx_j x'_j (so the lag rate, the rotor-speed perturbation and the hub
translation of the wing modes are seen by the blade sections), plus the wing strip loads; K_a and C_a are central
differences as in :mod:`flaap.whirl`.  The trim (collective to thrust / torque) is that of :class:`flaap.whirl.WhirlModel`
(undeflected rotor; no steady coning or lag in the linearisation base).

Limitations: rigid blades on hinges (an elastic lag / flap mode is represented by an equivalent hinge whose offset,
static moment and inertia match the modal integrals); no blade torsion, no pitch-lag coupling, no dynamic inflow; the
wing strip theory is quasi-steady (no lift deficiency, no rotor-wing interference); the wing-mount kinematics are linear
in q (rotation by the rotation vector sum q_j theta_j); forward (axial-flow) orientation for the wing mount.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from . import whirl as W
from .flutter import FlutterResult, identify

LAG_MODES = ("none", "hinged")
LAG_DAMPING_BASES = ("rotating", "nonrotating")
SPEED_MODES = ("fixed", "free", "drivetrain")


# ----------------------------------------------------------------------
# data
# ----------------------------------------------------------------------
@dataclass
class LagBlade:
    """Blade lag hinge.  ``static_moment`` / ``inertia`` are about the lag hinge (None: from the blade mass model of
    the flap data, the masses outboard of the lag hinge); ``frequency`` (rotating lag frequency nu_zeta per rev at the
    rotor speed) overrides ``spring``; ``damping`` is the damping ratio of the rotating lag mode."""
    mode: str = "none"
    offset: float = 0.0                 # e_zeta / R
    static_moment: float | None = None  # S_zeta [kg m]
    inertia: float | None = None        # I_zeta [kg m^2]
    spring: float = 0.0                 # k_zeta [N m/rad] per blade
    frequency: float | None = None      # nu_zeta [per rev]
    damping: float = 0.0                # damping ratio of the rotating lag mode (``damping_basis`` rotating)
    frequency_table: tuple = ()         # ((V / Omega R, nu_zeta), ...): nu_zeta varying with the inflow ratio
    damping_basis: str = "rotating"     # rotating: zeta of the rotating lag frequency nu Omega (c varies with rpm);
    #                                     nonrotating: zeta of sqrt(k_zeta / I_zeta), a viscous damper c = 2 zeta sqrt(k I)

    def __post_init__(self):
        if self.damping_basis not in LAG_DAMPING_BASES:
            raise ValueError(f"lag damping basis must be one of {LAG_DAMPING_BASES}")
        if self.frequency_table:
            t = np.asarray(self.frequency_table, float)
            if t.ndim != 2 or t.shape[1] != 2 or t.shape[0] < 2 or np.any(np.diff(t[:, 0]) <= 0) \
                    or np.any(t[:, 1] <= 0):
                raise ValueError("lag frequency table needs >= 2 pairs (V / Omega R, nu_zeta > 0), increasing")
        if self.mode not in LAG_MODES:
            raise ValueError(f"lag mode must be one of {LAG_MODES}")
        if self.offset < 0 or self.spring < 0 or self.damping < 0:
            raise ValueError("lag offset, spring and damping must not be negative")
        if self.frequency is not None and not self.frequency > 0:
            raise ValueError("lag frequency must be positive")

    @property
    def on(self) -> bool:
        return self.mode != "none"


@dataclass
class RotorSpeed:
    """Rotor-speed degree of freedom: ``fixed`` (constant rpm), ``free`` (windmilling, no torque to the support) or
    ``drivetrain`` (torsion spring ``stiffness`` [N m/rad] and damper ``damping`` [N m s/rad] between hub and
    support)."""
    mode: str = "fixed"
    stiffness: float = 0.0
    damping: float = 0.0

    def __post_init__(self):
        if self.mode not in SPEED_MODES:
            raise ValueError(f"rotor speed mode must be one of {SPEED_MODES}")
        if self.stiffness < 0 or self.damping < 0:
            raise ValueError("drive-train stiffness and damping must not be negative")
        if self.mode == "drivetrain" and self.stiffness <= 0 and self.damping <= 0:
            raise ValueError("rotor speed drivetrain needs a drive-train stiffness and / or damping")

    @property
    def on(self) -> bool:
        return self.mode != "fixed"


@dataclass
class WingMode:
    """One wing mode: generalised mass [kg m^2 or kg], stiffness, viscous damping (same units / s), the translation
    [m] and rotation [rad] of the reference point per unit modal coordinate."""
    name: str
    mass: float
    stiffness: float
    damping: float = 0.0
    translation: tuple = (0.0, 0.0, 0.0)
    rotation: tuple = (0.0, 0.0, 0.0)

    def __post_init__(self):
        if not self.mass > 0 or self.stiffness < 0 or self.damping < 0:
            raise ValueError(f"wing mode {self.name}: mass > 0, stiffness >= 0 and damping >= 0 needed")


@dataclass
class WingMount:
    """Hub / pylon carried by wing modes (see the module docstring).  Wing strip aerodynamics when ``span`` > 0:
    span y_T [m], chord [m], lift slope C_L_alpha [1/rad], trim C_L0 and C_D0, aerodynamic centre ``ac_offset`` * chord
    aft of the elastic axis; the strip displacement of a mode is its reference-point translation times
    (y / y_T)^``bending_exponent`` (vertical z and chordwise x) and its pitch rotation (about y) times
    (y / y_T)^``torsion_exponent``."""
    modes: list = field(default_factory=list)
    pylon_mass: float = 0.0
    pylon_cg: tuple = (0.0, 0.0, 0.0)          # from the reference point [m]
    pylon_inertia: tuple = (0.0, 0.0, 0.0)     # Ixx, Iyy, Izz about the reference point [kg m^2]
    span: float = 0.0
    chord: float = 0.0
    lift_slope: float = 2.0 * math.pi
    cl0: float = 0.0
    cd0: float = 0.0
    ac_offset: float = 0.0
    bending_exponent: float = 2.0
    torsion_exponent: float = 1.0
    n_span: int = 12

    def __post_init__(self):
        if not self.modes:
            raise ValueError("wing mount needs at least one wing mode")
        if self.pylon_mass < 0 or min(self.pylon_inertia) < 0:
            raise ValueError("pylon mass and inertias must not be negative")
        if self.span < 0 or (self.span > 0 and not self.chord > 0):
            raise ValueError("wing aerodynamics: span >= 0 and chord > 0 needed")

    @property
    def aero(self) -> bool:
        return self.span > 0


def blade_masses(m_b: float, S_b: float, I_b: float, d_lag: float = 0.0, S_z: float | None = None,
                 I_z: float | None = None):
    """Point masses [(s, m), ...] (s: distance from the flap hinge along the blade) of a rigid blade with mass m_b,
    static moment S_b and inertia I_b about the flap hinge, and -- when the lag hinge lies d_lag outboard of the flap
    hinge and S_z, I_z (about the lag hinge) are given -- that static moment / inertia of the lagging part.

    Without lag data: m_b - S_b^2 / I_b at the hinge and S_b^2 / I_b at I_b / S_b (exact for every quadratic
    integral); S_b = 0 (no coupling of the flapping with the hub) as two equal masses on both sides of the hinge.
    With lag data: m_c = S_z^2 / I_z at d_lag + I_z / S_z (the lagging mass), the rest inboard of the
    lag hinge (one mass at s_b <= d_lag from the remaining first and second moments, the remainder at the hinge).
    Raises ValueError when the data cannot be met by a blade with all its mass outboard of the flap hinge and the
    lagging mass outboard of the lag hinge."""
    if m_b <= 0 or I_b <= 0:
        raise ValueError("blade mass and inertia must be positive")
    if S_z is None or I_z is None:
        if S_b <= 0:                               # static moment left out: the inertia stays, without a net moment
            s = (I_b / m_b) ** 0.5
            return [(-s, 0.5 * m_b), (s, 0.5 * m_b)]
        m2 = S_b * S_b / I_b
        return [(0.0, m_b - m2), (I_b / S_b, m2)]
    if S_z <= 0 or I_z <= 0:
        raise ValueError("lag static moment and inertia must be positive")
    m_c = S_z * S_z / I_z
    s_c = d_lag + I_z / S_z
    A = S_b - m_c * s_c                      # first / second moment left for the inboard part
    B = I_b - m_c * s_c * s_c
    tol = 1e-6 * max(I_b, 1e-12)
    pts = [(s_c, m_c)]
    if abs(B) <= tol and abs(A) <= 1e-6 * max(abs(S_b), 1e-12):
        m_in, s_in = 0.0, 0.0
    else:
        if A <= 0 or B <= 0:
            raise ValueError(f"lag data (S_zeta {S_z:g}, I_zeta {I_z:g} about a hinge {d_lag:g} m outboard of the "
                             f"flap hinge) need more first / second moment than the blade has (S {S_b:g}, I {I_b:g})")
        s_in, m_in = B / A, A * A / B
        if s_in > d_lag * 1.02 + 1e-9:
            raise ValueError(f"lag data: the non-lagging blade mass would have to lie {s_in:.4g} m outboard of the "
                             f"flap hinge, outboard of the lag hinge ({d_lag:.4g} m); check S_zeta / I_zeta / offset")
        if s_in > d_lag:            # within 2 %: put it at the lag hinge, first moment kept (I_beta short by B - A d)
            s_in, m_in = d_lag, A / d_lag if d_lag > 0 else 0.0
    m_a = m_b - m_c - m_in
    if m_a < -1e-6 * m_b:
        raise ValueError(f"lag data: the lagging and inboard masses ({m_c + m_in:.4g} kg) exceed the blade mass "
                         f"{m_b:.4g} kg")
    if m_in > 0:
        pts.append((s_in, m_in))
    if m_a > 1e-12 * m_b:
        pts.append((0.0, m_a))
    return sorted(pts)


def _rotmat(v):
    """Rotation matrix of the rotation vector v (Rodrigues)."""
    th = float(np.linalg.norm(v))
    if th < 1e-300:
        return np.eye(3)
    k = np.asarray(v, float) / th
    Kx = np.array([[0.0, -k[2], k[1]], [k[2], 0.0, -k[0]], [-k[1], k[0], 0.0]])
    return np.eye(3) + math.sin(th) * Kx + (1.0 - math.cos(th)) * (Kx @ Kx)


def _dpsi(a, n_axis=0, order=1):
    """Spectral derivative d^order/dpsi^order of samples over a full period along ``n_axis``."""
    n = a.shape[n_axis]
    k = np.fft.fftfreq(n, 1.0 / n)
    if n % 2 == 0:
        k[n // 2] = 0.0
    f = np.fft.fft(a, axis=n_axis)
    shape = [1] * a.ndim
    shape[n_axis] = n
    return np.fft.ifft(f * ((1j * k) ** order).reshape(shape), axis=n_axis).real


# ----------------------------------------------------------------------
# model
# ----------------------------------------------------------------------
class CoupledWhirlModel(W.WhirlModel):
    """Rotor (rigid / hinged / gimballed flap, optional lag hinge and rotor-speed DOF) on the pylon of ``pylon`` or on
    the wing modes of ``wing``.  DOF order: support (pitch, yaw | wing modes), flap_a, flap_b (, flap_0), lag_a, lag_b,
    lag_0, rotor_speed."""

    def __init__(self, rotor: W.Rotor, pylon: W.Pylon, rho: float, inflow: str = "momentum",
                 lag: LagBlade | None = None, speed: RotorSpeed | None = None, wing: WingMount | None = None,
                 n_psi: int = 32):
        super().__init__(rotor, pylon, rho, inflow)
        self.lag = lag or LagBlade()
        self.speed = speed or RotorSpeed()
        self.wing = wing
        self.n_psi = int(n_psi)
        if rotor.blades < 3:
            raise ValueError("coupled rotor model: the constant-coefficient multiblade model needs blades >= 3")
        if wing is not None and pylon.orientation != "forward":
            raise ValueError("wing mount: forward orientation (rotor shaft along the flight direction) only")
        if self.lag.on and not rotor.flapping:
            raise ValueError("blade lag needs flapping-blade data: rotor flap hinged or gimballed (a stiff hinge "
                             "spring represents a blade rigid in flap)")
        e_b = rotor.hinge_offset
        self.e_lag = self.lag.offset * rotor.radius if self.lag.on else e_b
        if self.lag.on and self.e_lag < e_b - 1e-12:
            raise ValueError("lag hinge must lie at or outboard of the flap hinge (lag offset >= flap offset)")
        # DOFs
        lab, kind = [], []
        if wing is None:
            lab += list(pylon.names)
            kind += [("sup", 0), ("sup", 1)]
        else:
            lab += [m.name for m in wing.modes]
            kind += [("sup", j) for j in range(len(wing.modes))]
        if rotor.flapping:
            lab += ["flap_a", "flap_b"]
            kind += [("flap", "a"), ("flap", "b")]
            if rotor.flap == "hinged":
                lab.append("flap_0")
                kind.append(("flap", "0"))
        if self.lag.on:
            lab += ["lag_a", "lag_b", "lag_0"]
            kind += [("lag", "a"), ("lag", "b"), ("lag", "0")]
        if self.speed.on:
            lab.append("rotor_speed")
            kind.append(("speed", None))
        self._labels, self._kind = tuple(lab), kind
        self.n_support = 2 if wing is None else len(wing.modes)
        self._points = self._mass_points()
        self._cache = {}

    # ------------------------------------------------------------ bookkeeping
    @property
    def ndof(self) -> int:
        return len(self._labels)

    @property
    def dof_labels(self) -> tuple:
        return self._labels

    def index(self, label: str) -> int:
        return self._labels.index(label)

    @property
    def cyclic_dofs(self) -> list:
        """Indices of ignorable coordinates (the rotor azimuth of a free-wheeling rotor): no stiffness column."""
        return [self.index("rotor_speed")] if self.speed.mode == "free" else []

    def lag_section(self):
        """(e_zeta [m], S_zeta, I_zeta about the lag hinge) of the blade mass model."""
        e_b = self.rotor.hinge_offset
        S = sum(m * (e_b + s - self.e_lag) for s, m in self._blade_pts if e_b + s > self.e_lag + 1e-12)
        I = sum(m * (e_b + s - self.e_lag) ** 2 for s, m in self._blade_pts if e_b + s > self.e_lag + 1e-12)
        return self.e_lag, S, I

    def lag_frequency_at(self, velocity=None):
        """Prescribed rotating lag frequency [per rev] at the speed ``velocity`` (``frequency_table`` interpolated in
        V / Omega R, constant beyond its ends), ``frequency``, or None (spring given)."""
        if self.lag.frequency_table and velocity is not None:
            t = np.asarray(self.lag.frequency_table, float)
            return float(np.interp(abs(velocity) / self.rotor.tip_speed, t[:, 0], t[:, 1]))
        if self.lag.frequency_table:
            return float(np.asarray(self.lag.frequency_table, float)[0, 1])
        return self.lag.frequency

    def lag_spring(self, velocity=None) -> float:
        """Lag spring per blade [N m/rad]: ``lag.spring`` or, with a prescribed rotating lag frequency nu,
        I_z Omega^2 (nu^2 - e S_z / I_z)."""
        if not self.lag.on:
            return 0.0
        nu = self.lag_frequency_at(velocity)
        if nu is None:
            return self.lag.spring
        e, S, I = self.lag_section()
        k = I * self.rotor.omega ** 2 * (nu ** 2 - e * S / I)
        if k < 0:
            raise ValueError(f"lag frequency {nu:g}/rev is below the centrifugal value "
                             f"{math.sqrt(e * S / I):.4g}/rev of the lag hinge")
        return k

    def rotating_lag_frequency(self, velocity=None) -> float:
        """nu_zeta [per rev] of one blade on a fixed hub: sqrt(e S_z / I_z + k / (I_z Omega^2))."""
        if not self.lag.on:
            return float("nan")
        e, S, I = self.lag_section()
        return math.sqrt(e * S / I + self.lag_spring(velocity) / (I * self.rotor.omega ** 2))

    def _mass_points(self):
        """[(r from the shaft, mass per blade, kind)] with kind 'hub' (moves with the hub) or 'blade'."""
        rot = self.rotor
        N = rot.blades
        pts = []
        # hub: polar inertia as a ring of radius R (thin ring: diametral inertia = polar / 2), mass at the centre
        Ip, mh = rot.polar_inertia, rot.mass
        if Ip > 0:
            m_ring = Ip / rot.radius ** 2
            pts.append((rot.radius, m_ring / N, "hub"))
            pts.append((0.0, (mh - m_ring) / N, "hub"))
        elif mh > 0:
            pts.append((0.0, mh / N, "hub"))
        self._blade_pts = []
        if rot.flapping:
            e_b = rot.hinge_offset
            d = self.e_lag - e_b
            if self.lag.on and (self.lag.static_moment is not None or self.lag.inertia is not None):
                if self.lag.static_moment is None or self.lag.inertia is None:
                    raise ValueError("give both the lag static moment and the lag inertia (or neither)")
                bp = blade_masses(rot.blade_mass, rot.blade_static_moment, rot.blade_inertia, d,
                                  self.lag.static_moment, self.lag.inertia)
            else:
                bp = blade_masses(rot.blade_mass, rot.blade_static_moment, rot.blade_inertia)
            self._blade_pts = bp
            pts += [(e_b + s, m, "blade") for s, m in bp]
        return pts

    # ------------------------------------------------------------ kinematics
    def _split(self, x):
        x = np.asarray(x, float)
        sup = x[:self.n_support]
        fl = {"a": 0.0, "b": 0.0, "0": 0.0}
        lg = {"a": 0.0, "b": 0.0, "0": 0.0}
        phi = 0.0
        for i, (k, s) in enumerate(self._kind):
            if k == "flap":
                fl[s] = x[i]
            elif k == "lag":
                lg[s] = x[i]
            elif k == "speed":
                phi = x[i]
        return sup, fl, lg, phi

    def _support(self, sup):
        """(R, hub) of the support state: rotation matrix of the shaft frame and hub displacement (inertial)."""
        py = self.pylon
        e_s = py.e_s
        if self.wing is None:
            a = py.axes
            R = _rotmat(sup[0] * a[0] + sup[1] * a[1])
            L1, L2 = py.pivots
            if L1 == L2:
                hub = R @ (L1 * e_s) - L1 * e_s
            else:
                hub = (_rotmat(sup[0] * a[0]) @ (L1 * e_s) - L1 * e_s) + (_rotmat(sup[1] * a[1]) @ (L2 * e_s)
                                                                          - L2 * e_s)
            return R, hub
        u = np.zeros(3)
        th = np.zeros(3)
        for q, m in zip(sup, self.wing.modes):
            u += q * np.asarray(m.translation, float)
            th += q * np.asarray(m.rotation, float)
        R = _rotmat(th)
        L = py.pivot_distance
        return R, u + R @ (L * e_s) - L * e_s

    def _rotor_frames(self, x, psi):
        """Body-frame (shaft frame, hub at the origin) blade vectors over the azimuths ``psi``: e_r, e_l, flapped
        e_r1 / n1, lagged e_r2 / e_l2, the flap angle beta (n_psi,), and the support (R, hub)."""
        rot = self.rotor
        sup, fl, lg, phi = self._split(x)
        R, hub = self._support(sup)
        e_s = self.pylon.e_s
        e_1 = self.pylon.axes[0]
        e_2 = np.cross(e_s, e_1)
        sgn = 1.0 if rot.omega >= 0 else -1.0
        pa = np.asarray(psi, float) + phi
        c, s = np.cos(pa), np.sin(pa)
        e_r = c[:, None] * e_1 + s[:, None] * e_2
        e_l = sgn * np.cross(e_s[None, :], e_r)
        beta = fl["0"] + fl["b"] * c + fl["a"] * s
        zeta = lg["0"] + lg["b"] * c + lg["a"] * s
        cb, sb = np.cos(beta)[:, None], np.sin(beta)[:, None]
        e_r1 = cb * e_r + sb * e_s
        n1 = cb * e_s - sb * e_r
        cz, sz = np.cos(zeta)[:, None], np.sin(zeta)[:, None]
        e_r2 = cz * e_r1 - sz * e_l
        e_l2 = cz * e_l + sz * e_r1
        return dict(e_r=e_r, e_l=e_l, e_r1=e_r1, n1=n1, e_r2=e_r2, e_l2=e_l2, beta=beta, R=R, hub=hub, e_s=e_s)

    def _positions(self, fr, radii, kinds):
        """Inertial positions (n_psi, n_pts, 3) of points at radii (from the shaft) of the given kinds."""
        e_b, e_z = self.rotor.hinge_offset, self.e_lag
        r = np.asarray(radii, float)[None, :, None]
        blade = np.array([k == "blade" for k in kinds])[None, :, None]
        e_r, e_r1, e_r2 = fr["e_r"][:, None, :], fr["e_r1"][:, None, :], fr["e_r2"][:, None, :]
        p_hub = r * e_r
        p_in = e_b * e_r + (r - e_b) * e_r1                          # between the flap and the lag hinge
        p_out = e_b * e_r + (e_z - e_b) * e_r1 + (r - e_z) * e_r2      # outboard of the lag hinge
        pb = np.where(r <= e_b + 1e-12, p_hub, np.where(r <= e_z + 1e-12, p_in, p_out))
        p = np.where(blade, pb, p_hub)
        return fr["hub"] + p @ fr["R"].T

    def _psi_grid(self, n):
        return 2.0 * np.pi * np.arange(n) / n

    def mass_positions(self, x, psi=None):
        psi = self._psi_grid(self.n_psi) if psi is None else psi
        fr = self._rotor_frames(x, psi)
        rr = [p[0] for p in self._points]
        kk = [p[2] for p in self._points]
        return self._positions(fr, rr, kk)

    # ------------------------------------------------------------ structure (inertia from the Lagrangian)
    def inertial_matrices(self, h1: float = 1e-6, h2: float = 1e-4):
        """M, C, K (ndof x ndof) of the rotating masses (numeric Lagrangian, see the module docstring) and the steady
        generalised inertia force F0 (~0 for an equilibrium)."""
        if "inertia" in self._cache:
            return self._cache["inertia"]
        n = self.ndof
        Om = self.rotor.omega
        N = self.rotor.blades
        m = np.array([p[1] for p in self._points])
        if m.size == 0:
            z = np.zeros((n, n))
            self._cache["inertia"] = (z, z.copy(), z.copy(), np.zeros(n))
            return self._cache["inertia"]
        z0 = np.zeros(n)
        P0 = self.mass_positions(z0)
        E = np.eye(n)
        Pj = np.array([(self.mass_positions(h1 * E[j]) - self.mass_positions(-h1 * E[j])) / (2 * h1)
                       for j in range(n)])
        Pjk = np.zeros((n, n) + P0.shape)
        for j in range(n):
            Pjk[j, j] = (self.mass_positions(h2 * E[j]) - 2 * P0 + self.mass_positions(-h2 * E[j])) / h2 ** 2
            for k in range(j + 1, n):
                v = (self.mass_positions(h2 * (E[j] + E[k])) - self.mass_positions(h2 * (E[j] - E[k]))
                     - self.mass_positions(h2 * (E[k] - E[j])) + self.mass_positions(-h2 * (E[j] + E[k]))) \
                    / (4 * h2 * h2)
                Pjk[j, k] = Pjk[k, j] = v
        dPj = Om * _dpsi(Pj, 1, 1)
        ddPj = Om * Om * _dpsi(Pj, 1, 2)
        ddP0 = Om * Om * _dpsi(P0, 0, 2)
        w = N * m / self.n_psi                                         # mass weight, averaged over psi
        M = np.einsum("jpai,kpai,a->jk", Pj, Pj, w)
        C = 2.0 * np.einsum("jpai,kpai,a->jk", Pj, dPj, w)
        K = np.einsum("jpai,kpai,a->jk", Pj, ddPj, w) + np.einsum("jkpai,pai,a->jk", Pjk, ddP0, w)
        F0 = np.einsum("jpai,pai,a->j", Pj, ddP0, w)
        self._cache["inertia"] = (M, C, K, F0)
        return self._cache["inertia"]

    def _blade_coordinate(self, kind):
        """(b_j(psi), d b_j / dpsi) of the blade coordinate (flap or lag angle of the blade at azimuth psi) with
        respect to each DOF, on the psi grid."""
        n = self.ndof
        psi = self._psi_grid(self.n_psi)
        b = np.zeros((n, self.n_psi))
        db = np.zeros((n, self.n_psi))
        for i, (k, s) in enumerate(self._kind):
            if k != kind:
                continue
            if s == "a":
                b[i], db[i] = np.sin(psi), np.cos(psi)
            elif s == "b":
                b[i], db[i] = np.cos(psi), -np.sin(psi)
            else:
                b[i] = 1.0
        return b, db

    def _blade_spring_damper(self, kind, k_b, c_b):
        """K, C of a rotating-frame spring k_b and damper c_b on each blade's flap or lag angle."""
        N, Om = self.rotor.blades, self.rotor.omega
        b, db = self._blade_coordinate(kind)
        avg = lambda u, v: N * np.einsum("jp,kp->jk", u, v) / self.n_psi      # noqa: E731
        K = k_b * avg(b, b) + c_b * Om * avg(b, db)
        C = c_b * avg(b, b)
        return K, C

    def structural(self, velocity=None):
        """M, C, K (ndof x ndof) in vacuum: rotating masses, support, blade springs / dampers, drive train
        (``velocity``: speed for a lag frequency that varies with the inflow ratio)."""
        key = ("structural", self.lag_frequency_at(velocity) if self.lag.on else None)
        if key in self._cache:
            return self._cache[key]
        rot, py = self.rotor, self.pylon
        n, ns = self.ndof, self.n_support
        M, C, K, _ = (a.copy() for a in self.inertial_matrices())
        if self.wing is None:
            Itot = py.total_inertia(rot)
            Ipy = np.asarray(py.inertia, float) - (0.5 * rot.polar_inertia if rot.mass == 0 else 0.0)
            M[:2, :2] += np.diag(Ipy)
            Ks = np.asarray(py.stiffness, float)
            K[:2, :2] += np.diag(Ks)
            C[:2, :2] += np.diag(2.0 * np.array(py.dampings) * np.sqrt(Ks * Itot))
        else:
            wg = self.wing
            mP, c = wg.pylon_mass, np.asarray(wg.pylon_cg, float)
            Ip = np.diag(np.asarray(wg.pylon_inertia, float))
            u = [np.asarray(md.translation, float) for md in wg.modes]
            th = [np.asarray(md.rotation, float) for md in wg.modes]
            for j, mj in enumerate(wg.modes):
                M[j, j] += mj.mass
                K[j, j] += mj.stiffness
                C[j, j] += mj.damping
                for k in range(ns):
                    M[j, k] += mP * (u[j] @ u[k] + u[j] @ np.cross(th[k], c) + u[k] @ np.cross(th[j], c)) \
                        + th[j] @ Ip @ th[k]
        if rot.flapping:
            N = rot.blades
            k_b = rot.flap_spring if rot.flap == "hinged" else 2.0 * rot.flap_spring / N
            c_b = 2.0 * rot.flap_damping * rot.blade_inertia * rot.rotating_flap_frequency if rot.flap_damping > 0 \
                else 0.0
            Kf, Cf = self._blade_spring_damper("flap", k_b, c_b)
            K += Kf
            C += Cf
        if self.lag.on:
            e, S, I = self.lag_section()
            k_z = self.lag_spring(velocity)
            w_z = math.sqrt(k_z / I) if self.lag.damping_basis == "nonrotating" \
                else self.rotating_lag_frequency(velocity) * abs(rot.omega)
            c_z = 2.0 * self.lag.damping * I * w_z
            Kl, Cl = self._blade_spring_damper("lag", k_z, c_z)
            K += Kl
            C += Cl
        if self.speed.on:
            i = self.index("rotor_speed")
            K[i, i] += self.speed.stiffness
            C[i, i] += self.speed.damping
        for i in self.cyclic_dofs:
            K[:, i] = 0.0
        self._cache[key] = (M, C, K)
        return M, C, K

    # ------------------------------------------------------------ aerodynamics
    def _aero_kinematics(self, x):
        """Element kinematics at the state x on the azimuth grid (n_azimuth, n_radial): positions, partial
        velocities dr/dx_j, dr/dpsi, section lead / normal vectors, flap angle, shaft axis, hub partials."""
        key = ("akin", tuple(np.round(np.asarray(x, float), 15)))
        if key in self._cache:
            return self._cache[key]
        rot = self.rotor
        n = self.ndof
        psi = self._psi_grid(rot.n_azimuth)
        r, wr = rot.stations()
        kinds = ["blade" if rot.flapping else "hub"] * r.size
        x = np.asarray(x, float)

        def pos(xx, ps=psi):
            return self._positions(self._rotor_frames(xx, ps), r, kinds)

        fr = self._rotor_frames(x, psi)
        P = self._positions(fr, r, kinds)
        h = 1e-6
        dpsi = (pos(x, psi + h) - pos(x, psi - h)) / (2 * h)
        E = np.eye(n)
        J = np.array([(pos(x + h * E[j]) - pos(x - h * E[j])) / (2 * h) for j in range(n)])
        sup = self._split(x)[0]
        Jhub = np.array([(self._support(self._split(x + h * E[j])[0])[1]
                          - self._support(self._split(x - h * E[j])[0])[1]) / (2 * h) for j in range(n)])
        R = fr["R"]
        e_b, e_z = rot.hinge_offset, self.e_lag
        out = (r[None, :, None] > e_z + 1e-12)
        mid = (r[None, :, None] > e_b + 1e-12)
        el = np.where(out, fr["e_l2"][:, None, :], fr["e_l"][:, None, :]) @ R.T
        nn = np.where(mid, fr["n1"][:, None, :], np.broadcast_to(fr["e_s"], fr["n1"].shape)[:, None, :]) @ R.T
        e_s = R @ self.pylon.e_s
        e_1 = R @ self.pylon.axes[0]
        res = dict(P=P, J=J, dpsi=dpsi, el=np.broadcast_to(el, P.shape), n=np.broadcast_to(nn, P.shape),
                   beta=fr["beta"] if rot.flapping else np.zeros(psi.size), r=r, w=wr, e_s=e_s, e_1=e_1, Jhub=Jhub,
                   sup=sup)
        if len(self._cache) > 400:
            self._cache = {k: v for k, v in self._cache.items() if not (isinstance(k, tuple) and k[0] == "akin")}
        self._cache[key] = res
        return res

    def _element_loads(self, kin, xd, collective, air, lag=None):
        """Element forces dF (n_az, n_r, 3) for the kinematics ``kin``, DOF rates ``xd`` and air velocity ``air``."""
        rot = self.rotor
        v = rot.omega * kin["dpsi"] + np.einsum("j,jpri->pri", np.asarray(xd, float), kin["J"])
        wv = air - v
        el, nn = kin["el"], kin["n"]
        UT = -np.einsum("pri,pri->pr", wv, el)
        UP = -np.einsum("pri,pri->pr", wv, nn)
        U = np.hypot(UT, UP)
        theta = collective + rot.twist(kin["r"])
        theta = theta[None, :] - math.tan(math.radians(rot.delta3_deg)) * kin["beta"][:, None]
        alpha = theta - np.arctan2(UP, UT)
        alpha = (alpha + np.pi) % (2.0 * np.pi) - np.pi
        alpha = np.where(alpha > 0.5 * np.pi, alpha - np.pi, np.where(alpha < -0.5 * np.pi, alpha + np.pi, alpha))
        if lag is not None:
            alpha = lag.apply(alpha)
        cl = np.clip(rot.section_lift_slope(U) * alpha, -rot.cl_max, rot.cl_max)
        qd = 0.5 * self.rho * rot.chord * U
        fn = qd * (cl * UT - rot.cd0 * UP)
        fl = -qd * (cl * UP + rot.cd0 * UT)
        return fn[..., None] * nn + fl[..., None] * el

    def _sum(self, kin, dF, vec):
        """(N / n_az) sum w_r dF . vec over the grid (vec (n_az, n_r, 3) or (3,))."""
        rot = self.rotor
        if np.ndim(vec) == 1:
            s = np.einsum("pri,i,r->", dF, vec, kin["w"])
        else:
            s = np.einsum("pri,pri,r->", dF, vec, kin["w"])
        return rot.blades * s / rot.n_azimuth

    def _air(self, op, kin, xd, collective):
        """Air velocity at the disc for the state (inflow model of the WhirlModel)."""
        V = op.velocity
        v_inf = np.array([V, 0.0, 0.0])
        if self.inflow == "none":
            return v_inf
        if self.inflow == "frozen":
            return v_inf + op.vi_vec
        e_s = kin["e_s"]
        v_hub = np.asarray(xd, float) @ kin["Jhub"]
        rel = v_inf - v_hub
        vn = -(rel @ e_s)
        vt = float(np.linalg.norm(rel + vn * e_s))
        A2 = 2.0 * self.rho * self.rotor.disk_area

        def res(v):
            dF = self._element_loads(kin, xd, collective, v_inf - v * e_s, op.lag)
            return A2 * v * math.hypot(vn + v, vt) - self._sum(kin, dF, e_s)

        v = float(op.induced)
        scale = max(self.rotor.tip_speed, abs(V), 1.0)
        h = 1e-7 * scale
        for _ in range(30):
            r0 = res(v)
            d = (res(v + h) - r0) / h
            if d == 0 or not math.isfinite(d):
                break
            step = r0 / d
            v -= step
            if abs(step) < 1e-12 * scale:
                break
        return v_inf - v * e_s

    def generalized_loads(self, op, x=None, xd=None):
        """Generalised aerodynamic forces (ndof,) of the rotor (virtual work of the blade-element loads) and of the
        wing strips at the state x, rates xd."""
        n = self.ndof
        x = np.zeros(n) if x is None else np.asarray(x, float)
        xd = np.zeros(n) if xd is None else np.asarray(xd, float)
        kin = self._aero_kinematics(x)
        air = self._air(op, kin, xd, op.collective)
        dF = self._element_loads(kin, xd, op.collective, air, op.lag)
        Q = np.array([self._sum(kin, dF, kin["J"][j]) for j in range(n)])
        if self.wing is not None and self.wing.aero:
            Q[:self.n_support] += self.wing_loads(op.velocity, x[:self.n_support], xd[:self.n_support])
        return Q

    def wing_loads(self, V, q, qd):
        """Quasi-steady strip loads of the wing on its modes (generalised forces of the perturbation; the steady
        part is removed)."""
        wg = self.wing
        rho = self.rho
        xg, wgt = W._leggauss(int(wg.n_span))
        y = 0.5 * wg.span * (xg + 1.0)
        wy = 0.5 * wg.span * wgt
        fb = (y / wg.span) ** wg.bending_exponent
        ft = (y / wg.span) ** wg.torsion_exponent
        c, xa = wg.chord, wg.ac_offset * wg.chord
        d34 = xa + 0.5 * c                                             # 3/4-chord point aft of the elastic axis

        def section(qq, qqd):
            hz = sum(a * md.translation[2] for a, md in zip(qq, wg.modes)) * fb
            hzd = sum(a * md.translation[2] for a, md in zip(qqd, wg.modes)) * fb
            xd_ = sum(a * md.translation[0] for a, md in zip(qqd, wg.modes)) * fb
            th = sum(a * md.rotation[1] for a, md in zip(qq, wg.modes)) * ft
            thd = sum(a * md.rotation[1] for a, md in zip(qqd, wg.modes)) * ft
            wx = V - xd_
            wz = -(hzd - d34 * thd)
            Um = np.hypot(wx, wz)
            alpha = th + np.arctan2(wz, wx)
            qdyn = 0.5 * rho * Um * Um * c
            Lm = qdyn * (wg.cl0 + wg.lift_slope * alpha)
            Dm = qdyn * wg.cd0
            ux, uz = wx / Um, wz / Um
            Fx = Dm * ux + Lm * (-uz)                                   # lift dir = w_hat x e_y = (-u_z, 0, u_x)
            Fz = Dm * uz + Lm * ux
            Mp = -xa * Fz - rho * Um * c ** 3 * wg.lift_slope * thd / 16.0
            return Fx, Fz, Mp
        Fx, Fz, Mp = section(np.asarray(q, float), np.asarray(qd, float))
        Fx0, Fz0, Mp0 = section(np.zeros(len(q)), np.zeros(len(q)))
        out = np.zeros(len(q))
        for j, md in enumerate(wg.modes):
            out[j] = np.sum(wy * ((Fz - Fz0) * md.translation[2] * fb + (Fx - Fx0) * md.translation[0] * fb
                                  + (Mp - Mp0) * md.rotation[1] * ft))
        return out

    def derivatives(self, op, h_angle: float = 1e-4, h_rate: float | None = None):
        """K_a = -dQ/dx, C_a = -dQ/dx' (central differences) and the steady generalised forces Q0."""
        if h_rate is None:
            h_rate = 1e-4 * max(abs(op.velocity), self.rotor.tip_speed, 1.0) / self.rotor.radius
        n = self.ndof
        Ka, Ca = np.zeros((n, n)), np.zeros((n, n))
        E = np.eye(n)
        for j in range(n):
            Ka[:, j] = -(self.generalized_loads(op, h_angle * E[j]) - self.generalized_loads(op, -h_angle * E[j])) \
                / (2 * h_angle)
            Ca[:, j] = -(self.generalized_loads(op, None, h_rate * E[j])
                         - self.generalized_loads(op, None, -h_rate * E[j])) / (2 * h_rate)
        for i in self.cyclic_dofs:
            Ka[:, i] = 0.0
        return Ka, Ca, self.generalized_loads(op)

    def matrices(self, op, aero: bool = True):
        M, C, K = self.structural(None if op is None else op.velocity)
        n = self.ndof
        if aero and op is not None:
            Ka, Ca, Q0 = self.derivatives(op)
        else:
            Ka, Ca, Q0 = np.zeros((n, n)), np.zeros((n, n)), np.zeros(n)
        return M, C + Ca, K + Ka, (Ka, Ca, Q0)

    # ------------------------------------------------------------ modes
    def shaft_tilt(self, xvec):
        """Complex (pitch, yaw | roll) tilt of the shaft about the pylon axes for a mode vector (for the whirl
        sense)."""
        xvec = np.asarray(xvec)
        if self.wing is None:
            return xvec[:2]
        th = sum(xvec[j] * np.asarray(m.rotation, float) for j, m in enumerate(self.wing.modes))
        return np.array([self.pylon.axes[0] @ th, self.pylon.axes[1] @ th])

    def state_matrix(self, M, C, K):
        """First-order state matrix; the displacement of an ignorable coordinate (free rotor azimuth) is dropped:
        states [x (without it), x']."""
        n = self.ndof
        keep = [i for i in range(n) if i not in self.cyclic_dofs]
        Mi = np.linalg.inv(M)
        nk = len(keep)
        A = np.zeros((nk + n, nk + n))
        A[:nk, nk:] = np.eye(n)[keep]
        A[nk:, :nk] = -(Mi @ K)[:, keep]
        A[nk:, nk:] = -Mi @ C
        return A, keep

    def eigen(self, M, C, K):
        """(lambda, mode vectors x (ndof,)) of the roots with Im >= 0; the vector is the velocity part / lambda."""
        A, keep = self.state_matrix(M, C, K)
        lam, X = np.linalg.eig(A)
        nk = len(keep)
        ok = lam.imag >= -1e-9 * max(1.0, float(np.max(np.abs(lam))))
        lam, X = lam[ok], X[:, ok]
        vel = X[nk:, :]
        with np.errstate(divide="ignore", invalid="ignore"):
            vec = np.where(np.abs(lam)[None, :] > 1e-12, vel / lam[None, :], vel)
        return lam, vec

    def participation(self, M, vec):
        """Kinetic-energy share of each DOF in a mode vector: |x_j|^2 M_jj normalised."""
        e = np.abs(vec) ** 2 * np.real(np.diag(M))
        s = e.sum()
        return e / s if s > 0 else e

    def dof_groups(self) -> list[str]:
        """Group name of each DOF: a support DOF (``body pitch`` ... with blade DOFs, a wing mode keeps its name),
        ``flap collective`` / ``lag collective``, ``flap cyclic`` / ``lag cyclic`` (the multiblade pair) and
        ``rotor speed``."""
        g = []
        for j, (k, sub) in enumerate(self._kind):
            if k == "sup":
                g.append(self._labels[j] if self.wing is not None or not self.rotor.flapping
                         else f"body {self._labels[j]}")
            elif k in ("flap", "lag"):
                g.append(f"{k} collective" if sub == "0" else f"{k} cyclic")
            else:
                g.append("rotor speed")
        return g

    def group_shares(self, M, vec) -> dict:
        """Kinetic-energy share of each DOF group (:meth:`dof_groups`) in a mode vector."""
        p = self.participation(M, vec)
        share: dict[str, float] = {}
        for j, g in enumerate(self.dof_groups()):
            share[g] = share.get(g, 0.0) + float(p[j])
        return share

    def mode_name(self, M, vec, lam) -> str:
        """Name of a mode from the DOF group with the largest kinetic-energy share (:meth:`dof_groups`; a support
        DOF with at least 25 % of the energy in the blades is ``body roll + flap``); a cyclic
        flap / lag mode is ``regressing`` or ``advancing``: regressing = the pattern of the blade deflection moves
        backward relative to the blades.  A pattern that turns with the rotor (+psi) at the fixed-frame frequency w
        is regressing for w < |Omega| (rotating frequency |Omega| - w), a pattern against it (-psi) always (rotating
        frequency |Omega| + w); advancing otherwise."""
        share = self.group_shares(M, vec)
        best = max(share, key=share.get)
        if not best.endswith(" cyclic"):
            sup = {g for g, (k, _) in zip(self.dof_groups(), self._kind) if k == "sup"}
            rest = {g: x for g, x in share.items() if g.endswith((" cyclic", " collective"))}
            two = max(rest, key=rest.get) if rest else None
            if best in sup and two is not None and rest[two] >= 0.25:  # e.g. "body roll + flap": >= 25 % blade
                return f"{best} + {two.split()[0]}"
            return best
        kind = best.split()[0]
        xs = np.sign(self.rotor.omega) * vec[self._kind.index((kind, "a"))]     # sin-psi coefficient (turning sense)
        xc = vec[self._kind.index((kind, "b"))]                                # cos-psi coefficient
        a_fwd, a_bwd = abs(xc + 1j * xs), abs(xc - 1j * xs)
        w = abs(complex(lam).imag)
        regressing = a_bwd > a_fwd or w < abs(self.rotor.omega)
        return f"{'regressing' if regressing else 'advancing'} {kind}"


# ----------------------------------------------------------------------
# sweep
# ----------------------------------------------------------------------
def coupled_sweep(model: CoupledWhirlModel, velocities, collective_deg=None, thrust=None, torque=None,
                  aero: bool = True, method: str = "whirl p-method (coupled rotor)", models=None,
                  speeds=None, mac_weight: str = "mass") -> W.WhirlResult:
    """Eigenvalues of the coupled model over the speed sweep, tracked by eigenvalue distance and mode-shape
    correlation (MAC), one branch per DOF (the free rotor azimuth has its first-order rotor-speed root).  Branch
    names come from the DOF group with the largest kinetic-energy share at the first point
    (:meth:`CoupledWhirlModel.mode_name`).  ``models`` (one model per point, same DOFs) and ``speeds`` (flight speed
    per point) turn the sweep into a sweep over another parameter: ``velocities`` then is that parameter (the rotor
    speed |rpm| of :func:`flaap.launcher.whirl_routes.route_whirl`, mode upward / forward with ``rpm_range``).
    ``mac_weight`` is the weight of the mode-shape correlation: ``mass`` (diagonal of M: kinetic energy; default) or
    ``unit`` (the DOF amplitudes as they are: a heavy body then does not hide the blade angles of a mode, which
    the rotor-speed sweeps need where a lag and a flap root cross).  Returns a
    :class:`flaap.whirl.WhirlResult` (``roots``, ``vectors`` = shaft tilt, ``K_aero`` ...) with the full mode vectors
    in ``result.modes`` (npts, ndof, nbranch)."""
    from scipy.optimize import linear_sum_assignment
    V = np.asarray(velocities, float).ravel()
    npts, nd = V.size, model.ndof
    nb = nd
    roots = np.zeros((npts, nb), complex)
    modes = np.zeros((npts, nd, nb), complex)
    tilt = np.zeros((npts, 2, nb), complex)
    Ka_all, Ca_all, Q0_all = np.zeros((npts, nd, nd)), np.zeros((npts, nd, nd)), np.zeros((npts, nd))
    ops = []
    prev_l = prev_v = None
    Mref = None
    for n, v in enumerate(V):
        mdl = model if models is None else models[n]
        if speeds is not None:
            v = float(speeds[n])
        op = mdl.operating_point(v, collective_deg, thrust, guess=ops[-1] if ops else None,
                                 torque=torque) if aero else None
        ops.append(op)
        M, C, K, (Ka, Ca, Q0) = mdl.matrices(op, aero)
        Ka_all[n], Ca_all[n], Q0_all[n] = Ka, Ca, Q0
        lam, vec = mdl.eigen(M, C, K)
        if Mref is None:
            Mref = np.real(np.diag(M)) if mac_weight == "mass" else np.ones(M.shape[0])
        nv = vec / np.maximum(np.sqrt(np.sum(np.abs(vec) ** 2 * Mref[:, None], axis=0)), 1e-300)
        if prev_l is None:
            osc = np.argsort(np.abs(lam))
            sel = list(osc[:nb])
            sel.sort(key=lambda i: (abs(lam[i].imag) < 1e-9, abs(lam[i])))
        else:
            sc = max(1.0, float(np.max(np.abs(prev_l))))
            dl = np.abs(lam[:, None] - prev_l[None, :]) / sc
            mac = np.abs(np.einsum("ia,ib->ab", np.conj(nv) * Mref[:, None], prev_v)) ** 2
            cost = dl + 0.5 * (1.0 - mac)
            rows, cols = linear_sum_assignment(cost)
            sel = [None] * nb
            for r_, c_ in zip(rows, cols):
                sel[c_] = r_
        roots[n] = lam[sel]
        modes[n] = vec[:, sel]
        prev_l, prev_v = roots[n].copy(), nv[:, sel]
        for b in range(nb):
            tilt[n, :, b] = W._sorted_q(mdl.shaft_tilt(vec[:, sel[b]]))
    # branch names: from the point (of at most seven, spread over the sweep) where each mode is most nearly one DOF
    # group (the largest mean of the largest group share), so that a point where the groups couple strongly (the
    # coalescence of ground resonance) does not name the branches
    best = -1.0
    for n in sorted(set(np.linspace(0, npts - 1, min(npts, 7)).round().astype(int))):
        mdl = model if models is None else models[n]
        M = mdl.matrices(ops[n], aero)[0]
        pur = float(np.mean([max(mdl.group_shares(M, modes[n][:, b]).values()) for b in range(nb)]))
        if pur > best + 1e-9:
            best, nref = pur, n
    mdl = model if models is None else models[nref]
    M = mdl.matrices(ops[nref], aero)[0]
    names = [mdl.mode_name(M, modes[nref][:, b], roots[nref, b]) for b in range(nb)]
    for b, nm in enumerate(list(names)):               # unique names
        if names.count(nm) > 1:
            names[b] = f"{nm} ({names[:b + 1].count(nm)})"
    w = np.abs(roots.imag)
    F = w / (2 * np.pi)
    with np.errstate(divide="ignore", invalid="ignore"):
        G = np.where(w > 1e-9, 2.0 * roots.real / w, np.sign(roots.real))
    Vm = np.repeat(V[:, None], nb, axis=1)
    Vk = Vm if speeds is None else np.repeat(np.asarray(speeds, float)[:, None], nb, axis=1)
    kk = w * model.rotor.radius / np.maximum(Vk, 1e-12)
    widx = np.array([[(model if models is None else models[n]).whirl_index(tilt[n, :, b]) for b in range(nb)]
                     for n in range(npts)])
    res = FlutterResult(method, Vm, F, G, kk, model.rho, model.rotor.radius, list(names), vectors=tilt)
    identify(res)
    msg = W.inflow_warning([o for o in ops if o is not None], "whirl rotor")
    if msg:
        from .notices import warn
        warn(msg)
    out = W.WhirlResult(res, V, roots, tilt, widx, ops, Ka_all, Ca_all, Q0_all, tuple(model.dof_labels))
    out.modes = modes
    return out


def damping_ratio(lam):
    """Damping ratio zeta = -Re(lambda) / |lambda| (fraction of critical, as in NASA TN D-7677)."""
    lam = np.asarray(lam, complex)
    with np.errstate(divide="ignore", invalid="ignore"):
        return np.where(np.abs(lam) > 0, -lam.real / np.abs(lam), np.nan)
