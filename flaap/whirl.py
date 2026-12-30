"""Propeller / proprotor whirl flutter: rigid or flapping-blade rotor on a flexible pylon (or mast).

Model
-----
Two tilt degrees of freedom ``q = [q1, q2]`` of the pylon about a pivot that lies
``pivot_distance`` (L) behind / below the hub, along the shaft::

    orientation  shaft (thrust) axis e_s   q1 (axis a1)     q2 (axis a2)
    forward      -x (into the wind)        pitch (about y)  yaw  (about z)
    upward       +z (vertical)             pitch (about y)  roll (about x)

(FLAAP axes: x downstream, y right, z up; the free stream is V along +x in both
cases: axial inflow for ``forward``, edgewise flight for ``upward``.)  Rotations
are right-handed (pitch about +y is nose-up for the forward rotor).  The rotor
turns right-handed about e_s for ``rpm > 0`` (negative ``rpm`` reverses it).

Equations of motion about the undeflected shaft::

    M q'' + (C_s + G + C_a(V)) q' + (K_s + K_a(V)) q = 0
    M = diag(I1, I2)                        pylon + rotor inertia about the pivot
    K_s = diag(K1, K2), C_s = diag(2 zeta sqrt(K_i I_i))
    G_ij = I_p Omega a_i . (a_j x e_s)       gyroscopic coupling (skew)

The quasi-steady aerodynamic stiffness ``K_a = -dQ/dq`` and damping
``C_a = -dQ/dq'`` are central finite differences of the generalized moments
``Q_i = a_i . (M_hub + L e_s x F_hub)`` about the pivot, where the hub force and
moment come from a blade-element integration (Gauss over the radius, uniform
azimuth average) with, at every element,

* free stream + induced inflow + hub translational velocity ``omega x L e_s``
  + element velocity ``(omega + Omega e_s) x r`` from the pylon rate and spin,
* linear lift ``c_l = a alpha`` (clipped at +-``cl_max``, reverse-flow sections
  treated as a reversed airfoil), constant profile drag ``c_d0``,
* uniform momentum inflow (Glauert, ``T = 2 rho A v_i |V_rel - v_i e_s|``), re-solved
  in every perturbed state (``momentum``), frozen at the trim value (``frozen``)
  or omitted (``none``, classic Ribner / Houbolt-Reed strip theory).  With an axial
  through-flow V_n the root is taken on the physical branch v_i > -V_n / 2
  (:func:`momentum_lower_bound`); below the momentum-theory thrust limit
  ``-rho A V_n^2 / 2`` there is no momentum solution and v_i is held at the limit
  (flagged ``clamped`` in :class:`OperatingPoint`, with the momentum residual).

The azimuth average is the constant (0/rev) part of the fixed-frame hub loads,
which is exact for an isotropic rotor (``blades >= 3``) in axial flow; in
edgewise flight (``upward``) it is the usual constant-coefficient approximation
of the periodic system.  The collective is either given or trimmed at each speed
to a target thrust or a target shaft torque (torque 0 = windmilling; thrust 0 is a
zero-thrust propeller that still absorbs shaft power, not a windmilling one).  The eigenvalues ``p`` of the 4x4 state matrix are tracked
over the speed sweep (two branches), with ``g = 2 Re(p) / |Im(p)|`` and
``f = |Im(p)| / 2 pi`` as in the FLAAP p-method, so :func:`flaap.flutter.identify`
finds the g = 0 crossings.  Each branch is classified as forward or backward
whirl from the sense of rotation of the shaft-tip orbit relative to Omega.

Flapping blades (``Rotor.flap = 'hinged' | 'gimballed'``; default ``'rigid'`` = all of the above)
--------------------------------------------------------------------------------------------------
Blade k (azimuth psi_k = Omega t + 2 pi k / N) is a rigid body hinged at radius e
(``flap_offset`` * R) with flap angle beta_k, positive toward the thrust direction
e_s.  Blade data: mass m_b, static moment S_b = int (r - e) dm and inertia I_b =
int (r - e)^2 dm about the hinge (``blade_mass``, ``blade_static_moment``,
``blade_inertia``), hinge spring k_b (``flap_spring``, default 0), flap damping
c_b = 2 zeta I_b w_beta (``flap_damping`` = zeta), pitch-flap coupling delta_3:
the section pitch is theta - tan(delta_3) beta.  A blade element at spanwise
distance s from the hinge is at ``p = (e + s cos beta) e_r + s sin beta e_s``.

*Multiblade coordinates* (N >= 3 blades, rotating -> fixed frame)::

    beta_k = beta_0 + beta_b cos psi_k + beta_a sin psi_k

so that the rotor disc is tilted by ``chi = beta_a a1 + beta_b a2`` (the same
axes as the pylon, i.e. beta_a is a tilt in the sense of q1 = pitch, beta_b in
the sense of q2 = yaw; TP-1047 q3, q4) and beta_0 is the coning (collective) mode.
The generalized forces on the flap coordinates are the blade moments about the
hinge M_k = sum dF . dp/dbeta projected like the coordinates:
``Q_a = sum M_k sin psi_k``, ``Q_b = sum M_k cos psi_k``, ``Q_0 = sum M_k``.
The blades are rigid bodies, so the aerodynamic hub loads, the flap moments and
the blade velocity (element position and rate from q', beta' and the spin) are
evaluated on the exact kinematics (:func:`hub_loads_flap`); at beta = 0 they equal
:func:`hub_loads`.

Kinetic energy to second order in (q', beta, beta') for N blades (the first-order
steady terms cancel; I_r = I_b + 2 e S_b + e^2 m_b is the blade inertia about the
shaft axis, I_c = I_b + e S_b, I1 = N I_r / 2, I2 = N I_c / 2, I3 = N I_b / 2,
eS = N e S_b / 2)::

    T = 1/2 sum_i (J_i + M h_i^2 + ...) q_i'^2                         pylon (+ blades about pivot i)
      + 1/2 I3 (b_a'^2 + b_b'^2) + I2 (b_a' q1' + b_b' q2')              flap-tilt inertia coupling
      + I3 Omega (b_b' b_a - b_a' b_b)                                   Coriolis of the rotating frame
      + 2 I2 Omega (b_a q2' - b_b q1') - 1/2 eS Omega^2 (b_a^2 + b_b^2)  gyroscopic / centrifugal flap stiffness
      + N (1/2 I_b b_0'^2 - 1/2 Omega^2 I_c b_0^2)                       collective mode (decoupled)
      + gyro (spin inertia I_p + N I_r)                                  as for the rigid rotor

with potential energy 1/2 (N/2) k_b (b_a^2 + b_b^2) + N/2 k_b b_0^2 + 1/2 sum K_i q_i^2.
Consequences (all used in ``tests/test_whirl_flap.py``):

* In vacuum, with the pylon locked, the rotating flap frequency is
  ``w_beta = Omega sqrt(1 + e S_b / I_b + k_b / (I_b Omega^2))`` =: nu Omega; the
  fixed-frame cyclic modes are at (nu - 1) Omega (regressing, a "backward" disc
  whirl) and (nu + 1) Omega (advancing), the collective mode at nu Omega.
* k_b -> infinity locks the disc to the shaft: the pylon block of the aerodynamic
  matrices and the pylon roots converge to those of the rigid rotor with the same
  total inertia (``total_inertia`` adds the blades, spin inertia = hub I_p + N I_r).
* The mass, damping (the rotating-frame damper gives skew terms +-(N/2) c_b Omega)
  and stiffness matrices are the ones of TP-1047 Appendix B (B2, B4, B6, B7) entry
  by entry; rotating the disc / pylon axes by any angle about e_s leaves
  M, C, K, K_a and C_a invariant (isotropic rotor, N >= 3).

``flap = 'gimballed'`` is the gimballed hub of NASA TN D-1807 / TP-1047 ref. 15:
the offset is zero, the disc (not each blade) is spring restrained by the hub spring
K_H = N k_b / 2 against the shaft, the collective mode is dropped (4 DOF).
DOF order of the state ``q`` for flapping rotors: ``[q1, q2, flap_a, flap_b (, flap_0)]``;
the eigenvalue sweep then tracks 2 ``ndof`` branches by an assignment between
neighbouring speeds.  ``rotor_mass`` / ``rotor_polar_inertia`` describe the rotor
without blades (hub) when ``flap`` is on.  The aerodynamic matrices are the
central finite differences of the same generalized moments with respect to
(q, q', beta_a, beta_b, beta_0 and their rates).  Not included: steady coning /
static flap deflection in the linearisation base (the trim flap angles are
zero), lag and blade torsion, flap-lag coupling.

Limitations (stated in the route log as well)
---------------------------------------------
* Blades are rigid and (``flap = 'rigid'``, the default) cannot flap.  With
  ``flap = 'hinged' | 'gimballed'`` flap is a rigid-body hinge / gimbal degree of
  freedom (above); lag, torsion, flap-lag coupling and elastic blade modes are
  not modelled, so air / ground resonance and blade-mode coupled whirl are out of
  scope.  For a hingeless rotor modelled as rigid the 1/rev hub moments are those of
  a rigid rotor.
* Quasi-steady aerodynamics, no dynamic inflow, no stall model beyond the c_l
  clip.  Opt-in section options (Rotor fields; defaults = the original model):
  ``lift_slope_correction`` (A / (A + 2) of TN D-1807 p. 9-10, or a factor),
  ``compressibility`` (Prandtl-Glauert at the section Mach number) and
  ``unsteady`` (Theodorsen lift deficiency of the 1/rev harmonics, see
  :func:`make_lag`: the whirl frequency itself, apparent-mass lift and the
  helical wake geometry are not included).
* Linearised about the undeflected shaft; the static tilt under the steady hub
  moment is reported but its geometric (preload) stiffness is not included.
* Rigid pivot support (no wing modes); constant rotor speed (governor).

Validation (``validation/80_whirl_forward_prop_tnd1807/input/run_tnd1807.py``)
compares the ``forward`` model with the NASA TN D-1807 wind-tunnel test (55
windmilling whirl-flutter points of a 4-blade propeller on a gimballed pylon).
With c_l_alpha = 2 pi the quasi-steady strip theory is conservative (flutter
speed -29 % mean, -42 .. -20 %; frequency +3 % at the test rpm): it
over-predicts the cross-coupled stiffness C*m_psi about twofold.  With the
measured static derivatives (Fig. 11) in place of the strip-theory stiffness
the flutter speed is +0.4 % mean (-18 .. +26 %, 46 sting-mounted points) and
the frequency within 6 %.

The flapping-blade model is validated against NASA TP-1047 (76 measured whirl-flutter points of a 3-blade
windmilling proprotor with offset hinges and pitch-flap coupling; ``validation/81_whirl_proprotor_tp1047``) with the
inputs of the report's own theory (lift slope 5.73, no inflow, no drag): V_F/(Omega R) -1.4 % mean, 9.5 % mean abs
(-27 .. +27 %), w_F/Omega +6.8 % mean (backward whirl +14 %); the published ref. 1 / ref. 15 theories give -2.4 % /
-1.3 % and 9.8 % / 10.8 % at the same points, and FLAAP differs from ref. 1 by 2.6 % mean abs in V_F.  Whirl
direction: the first instability has the test's sense in 74 of 76 points (76 of 76 reach it below 2 Omega R).
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from .errors import InputError
from .flutter import FlutterResult, identify

ORIENTATIONS = {
    "forward": {"e_s": (-1.0, 0.0, 0.0), "axes": ((0.0, 1.0, 0.0), (0.0, 0.0, 1.0)), "names": ("pitch", "yaw"),
                "title": "rotor shaft along the flight direction (propeller / tiltrotor airplane mode)"},
    "upward": {"e_s": (0.0, 0.0, 1.0), "axes": ((0.0, 1.0, 0.0), (1.0, 0.0, 0.0)), "names": ("pitch", "roll"),
               "title": "rotor shaft vertical, edgewise flight (helicopter / tiltrotor hover-conversion)"},
}
INFLOW_MODELS = ("momentum", "frozen", "none")
COMPRESSIBILITY_MODELS = ("none", "prandtl_glauert")
UNSTEADY_MODELS = ("quasi_steady", "theodorsen", "theodorsen_phase")
FLAP_MODES = ("rigid", "hinged", "gimballed")
PG_MACH_CAP = 0.95
_GAUSS: dict = {}


def _cross(a, b):
    """``np.cross`` of (..., 3) arrays (same operations, without its axis handling overhead)."""
    a0, a1, a2 = a[..., 0], a[..., 1], a[..., 2]
    b0, b1, b2 = b[..., 0], b[..., 1], b[..., 2]
    return np.stack(np.broadcast_arrays(a1 * b2 - a2 * b1, a2 * b0 - a0 * b2, a0 * b1 - a1 * b0), axis=-1)


def _leggauss(n: int):
    """Gauss-Legendre nodes / weights on [-1, 1] (memoised; the same arrays as numpy's leggauss)."""
    if n not in _GAUSS:
        _GAUSS[n] = np.polynomial.legendre.leggauss(n)
    return _GAUSS[n]


# ----------------------------------------------------------------------
# data
# ----------------------------------------------------------------------
@dataclass
class Rotor:
    """Rigid rotor (blade-element data).  ``collective`` is set per operating point."""
    blades: int = 3
    radius: float = 3.81              # R [m]
    chord: float = 0.356              # constant chord [m]
    root_cutout: float = 0.15         # inner end of the lifting blade, fraction of R
    lift_slope: float = 2.0 * math.pi  # a [1/rad]
    cd0: float = 0.01                 # profile drag coefficient
    twist_deg: float = -25.0          # linear twist: theta(r) = theta_75 + twist (r/R - 0.75)
    rpm: float = 565.0                # rotor speed [rev/min]; sign = sense of rotation about e_s
    polar_inertia: float = 1000.0     # I_p [kg m^2]
    mass: float = 0.0                 # rotor mass [kg]; > 0 adds m L^2 + I_p / 2 to the pylon inertias
    cl_max: float = 1.6               # |c_l| clip (crude stall)
    n_radial: int = 16
    n_azimuth: int = 36
    # section-aerodynamics options (defaults = the original quasi-steady incompressible strip theory)
    lift_slope_correction: object = "none"   # 'none' | 'aspect_ratio' (A / (A + 2)) | factor on lift_slope
    compressibility: str = "none"            # 'none' | 'prandtl_glauert' (section Mach U / sound_speed)
    sound_speed: float = 340.29              # [m/s]
    unsteady: str = "quasi_steady"           # 'quasi_steady' | 'theodorsen' | 'theodorsen_phase'
    # flapping blades (defaults = the rigid rotor of the original model, which none of the fields below touches)
    flap: str = "rigid"                      # 'rigid' | 'hinged' (offset flap hinges) | 'gimballed' (disc tilt)
    flap_offset: float = 0.0                 # hinge offset e / R ('hinged')
    blade_mass: float = 0.0                  # mass of one blade [kg]
    blade_static_moment: float = 0.0         # int m s ds about the hinge [kg m]  (s: distance from the hinge)
    blade_inertia: float = 0.0               # int m s^2 ds about the hinge [kg m^2]
    flap_spring: float = 0.0                 # hinged: spring of each blade [N m/rad]; gimballed: hub spring K_H [N m/rad]
    flap_damping: float = 0.0                # flap damping ratio zeta_beta of the rotating flap mode
    delta3_deg: float = 0.0                  # pitch-flap coupling angle: d theta = -tan(delta3) beta
    tip_end: float = 1.0                     # outer end of the lifting blade, fraction of R
    twist_table: tuple = ()                  # ((r/R, theta - theta_75 [deg]), ...): tabulated twist instead of
                                             # twist_deg (linear interpolation, constant beyond the ends)

    def __post_init__(self):
        if self.blades < 1 or self.radius <= 0 or self.chord <= 0:
            raise ValueError("rotor needs blades >= 1, radius > 0 and chord > 0")
        if not 0.0 <= self.root_cutout < 1.0:
            raise ValueError("root_cutout must be a fraction of the radius in [0, 1)")
        if not self.root_cutout < self.tip_end <= 1.0:
            raise ValueError("tip_end must be a fraction of the radius in (root_cutout, 1]")
        if self.flap not in FLAP_MODES:
            raise ValueError(f"flap must be one of {FLAP_MODES}")
        if self.flap != "rigid":
            if self.blades < 3:
                raise ValueError("flapping blades: the constant-coefficient multiblade model needs blades >= 3")
            if self.blade_inertia <= 0 or self.blade_mass <= 0:
                raise ValueError("flapping blades need blade_mass > 0 and blade_inertia (about the hinge) > 0")
            if self.blade_static_moment < 0 or self.flap_spring < 0 or self.flap_damping < 0 or self.flap_offset < 0:
                raise ValueError("blade_static_moment, flap_spring, flap_damping and flap_offset must not be negative")
            if self.blade_static_moment ** 2 > self.blade_mass * self.blade_inertia * (1 + 1e-9):
                raise ValueError("blade_static_moment^2 must not exceed blade_mass * blade_inertia (Cauchy-Schwarz)")
            if self.hinge_offset > self.root_cutout * self.radius * (1 + 1e-9):
                raise ValueError("the lifting blade must start outboard of the flap hinge: root_cutout R >= e")
            if abs(self.delta3_deg) >= 89.0:
                raise ValueError("delta3_deg must be within +-89 deg")
        if self.twist_table:
            t = np.asarray(self.twist_table, float)
            if t.ndim != 2 or t.shape[1] != 2 or t.shape[0] < 2 or np.any(np.diff(t[:, 0]) <= 0):
                raise ValueError("twist_table needs >= 2 pairs (r/R, deg) with increasing r/R")
        if self.compressibility not in COMPRESSIBILITY_MODELS:
            raise ValueError(f"compressibility must be one of {COMPRESSIBILITY_MODELS}")
        if self.unsteady not in UNSTEADY_MODELS:
            raise ValueError(f"unsteady must be one of {UNSTEADY_MODELS}")
        if not self.sound_speed > 0:
            raise ValueError("sound_speed must be positive")
        if not self.lift_slope_factor > 0:
            raise ValueError("lift_slope_correction: the factor must be positive")

    def twist(self, r):
        """Built-in twist theta(r) - theta_75 [rad] at the radii ``r`` [m]: ``twist_table`` (r/R, deg) interpolated
        linearly when given, else the linear twist ``twist_deg`` (r/R - 0.75)."""
        if self.twist_table:
            t = np.asarray(self.twist_table, float)
            return np.radians(np.interp(np.asarray(r, float) / self.radius, t[:, 0], t[:, 1]))
        return math.radians(self.twist_deg) * (r / self.radius - 0.75)

    @property
    def lift_slope_factor(self) -> float:
        """Factor on ``lift_slope``: 1 ('none'), A / (A + 2) with the blade aspect ratio A = (1 - root_cutout) R /
        chord ('aspect_ratio', the finite-wing correction of Houbolt & Reed as applied in NASA TN D-1807 p. 9-10),
        or the given number."""
        c = self.lift_slope_correction
        if isinstance(c, str):
            s = c.strip().lower()
            if s == "none":
                return 1.0
            if s == "aspect_ratio":
                A = (1.0 - self.root_cutout) * self.radius / self.chord
                return A / (A + 2.0)
            try:
                return float(s)
            except ValueError:
                raise ValueError(f"lift_slope_correction must be none, aspect_ratio or a number (got {c!r})") from None
        return float(c)

    def section_lift_slope(self, U=None):
        """Section lift-curve slope: ``lift_slope`` x :attr:`lift_slope_factor`, divided by sqrt(1 - M^2) with the
        section Mach number M = U / sound_speed (capped at :data:`PG_MACH_CAP`) for ``prandtl_glauert``.  Returns
        ``lift_slope`` itself (the same float) with the default options."""
        f = self.lift_slope_factor
        a = self.lift_slope if f == 1.0 else self.lift_slope * f
        if self.compressibility == "none" or U is None:
            return a
        m = np.minimum(np.abs(U) / self.sound_speed, PG_MACH_CAP)
        return a / np.sqrt(1.0 - m * m)

    def aero_label(self) -> str:
        """Description of the non-default section-aerodynamics options ('' for the original strip theory)."""
        parts = []
        if self.lift_slope_factor != 1.0:
            parts.append(f"lift slope x {self.lift_slope_factor:.4g}")
        if self.compressibility != "none":
            parts.append(f"Prandtl-Glauert (a = {self.sound_speed:g} m/s)")
        if self.unsteady != "quasi_steady":
            parts.append(f"lift deficiency {self.unsteady}")
        return ", ".join(parts)

    # ---- flapping blades (see the module docstring, "Flapping blades")
    @property
    def flapping(self) -> bool:
        return self.flap != "rigid"

    @property
    def hinge_offset(self) -> float:
        """Flap hinge offset e [m] (0 for the rigid rotor and the gimballed rotor)."""
        return self.flap_offset * self.radius if self.flap == "hinged" else 0.0

    @property
    def blade_spin_inertia(self) -> float:
        """One blade about the shaft axis: int m (e + s)^2 ds = I_b + 2 e S_b + e^2 m_b."""
        e = self.hinge_offset
        return self.blade_inertia + 2.0 * e * self.blade_static_moment + e * e * self.blade_mass

    @property
    def spin_inertia(self) -> float:
        """Polar inertia of the spinning rotor: ``polar_inertia`` (the rotating part other than the blades when the
        blades flap) plus the blades N (I_b + 2 e S_b + e^2 m_b) when they flap."""
        return self.polar_inertia + (self.blades * self.blade_spin_inertia if self.flapping else 0.0)

    @property
    def rotating_flap_frequency(self) -> float:
        """Rotating flap frequency [rad/s] of one blade on a fixed hub: sqrt(Omega^2 (1 + e S_b / I_b) + k_b / I_b)."""
        if not self.flapping:
            return float("nan")
        k = self.flap_spring if self.flap == "hinged" else 2.0 * self.flap_spring / self.blades
        e = self.hinge_offset
        return math.sqrt(self.omega ** 2 * (1.0 + e * self.blade_static_moment / self.blade_inertia)
                         + k / self.blade_inertia)

    @property
    def omega(self) -> float:
        return self.rpm * 2.0 * math.pi / 60.0

    @property
    def tip_speed(self) -> float:
        return abs(self.omega) * self.radius

    @property
    def disk_area(self) -> float:
        return math.pi * self.radius ** 2

    @property
    def solidity(self) -> float:
        return self.blades * self.chord / (math.pi * self.radius)

    def stations(self):
        """Gauss-Legendre radii r [m] and weights [m] over [root_cutout R, R]."""
        x, w = _leggauss(int(self.n_radial))
        r0, r1 = self.root_cutout * self.radius, self.tip_end * self.radius
        return 0.5 * (r1 + r0) + 0.5 * (r1 - r0) * x, 0.5 * (r1 - r0) * w


@dataclass
class Pylon:
    """Pylon / mast: two tilt DOFs about a pivot ``pivot_distance`` behind (forward) or below (upward) the hub."""
    orientation: str = "forward"
    pivot_distance: float = 1.3                 # L [m]
    stiffness: tuple = (8.9e5, 1.2e6)           # K1, K2 [N m/rad]
    inertia: tuple = (2500.0, 2500.0)           # I1, I2 about the pivot [kg m^2] (incl. the rotor if rotor.mass = 0)
    damping: float = 0.01                       # viscous damping ratio of each DOF (of the total inertia)
    pivot_distance_2: float | None = None       # hub distance of the second axis (None: = pivot_distance)
    damping_2: float | None = None              # damping ratio of the second DOF (None: = damping)

    def __post_init__(self):
        if self.orientation not in ORIENTATIONS:
            raise ValueError(f"orientation must be one of {list(ORIENTATIONS)}")

    @property
    def pivots(self) -> tuple:
        """Hub distances (L_1, L_2) of the two tilt axes."""
        return (self.pivot_distance, self.pivot_distance if self.pivot_distance_2 is None else self.pivot_distance_2)

    @property
    def dampings(self) -> tuple:
        return (self.damping, self.damping if self.damping_2 is None else self.damping_2)

    @property
    def e_s(self) -> np.ndarray:
        return np.array(ORIENTATIONS[self.orientation]["e_s"])

    @property
    def axes(self) -> np.ndarray:
        return np.array(ORIENTATIONS[self.orientation]["axes"])

    @property
    def names(self) -> tuple:
        return ORIENTATIONS[self.orientation]["names"]

    def total_inertia(self, rotor: Rotor | None = None) -> np.ndarray:
        """Tilt inertias about the pivot: the given ones + rotor m L^2 + I_p / 2 (diametral) when rotor.mass > 0."""
        I = np.asarray(self.inertia, float).copy()
        if rotor is not None and rotor.mass > 0:
            if self.pivot_distance_2 is None:
                I += rotor.mass * self.pivot_distance ** 2 + 0.5 * rotor.polar_inertia
            else:
                I += rotor.mass * np.array(self.pivots) ** 2 + 0.5 * rotor.polar_inertia
        if rotor is not None and rotor.flapping:        # the blades as a rigid body: N/2 int m r^2 ds + N m_b L_i^2
            I += 0.5 * rotor.blades * rotor.blade_spin_inertia + rotor.blades * rotor.blade_mass \
                * np.array(self.pivots) ** 2
        return I

    def uncoupled_hz(self, rotor: Rotor | None = None) -> np.ndarray:
        return np.sqrt(np.asarray(self.stiffness, float) / self.total_inertia(rotor)) / (2 * math.pi)

    def structural(self, rotor: Rotor):
        """M, C_s, G, K_s (2x2)."""
        K = np.diag(np.asarray(self.stiffness, float))
        M = np.diag(self.total_inertia(rotor))
        C = np.diag(2.0 * np.array(self.dampings) * np.sqrt(np.diag(K) * np.diag(M))) \
            if self.damping_2 is not None else np.diag(2.0 * self.damping * np.sqrt(np.diag(K) * np.diag(M)))
        a, e = self.axes, self.e_s
        G = rotor.spin_inertia * rotor.omega * np.array([[a[i] @ np.cross(a[j], e) for j in range(2)]
                                                           for i in range(2)])
        return M, C, G, K


@dataclass
class OperatingPoint:
    velocity: float
    density: float
    collective: float          # blade pitch at 0.75 R [rad]
    thrust: float              # [N] along e_s
    torque: float              # aerodynamic shaft moment [N m] along e_s (negative = absorbs power)
    induced: float             # uniform induced velocity v_i [m/s] (along -e_s)
    vi_vec: np.ndarray         # induced velocity vector (inertial) at trim
    hub_force: np.ndarray      # steady hub force (inertial) [N]
    hub_moment: np.ndarray     # steady hub moment about the hub (inertial) [N m]
    lag: object = None         # LagFilter of the trim state (rotor.unsteady != 'quasi_steady')
    momentum_residual: float = float("nan")   # 2 rho A v_i |V_rel - v_i e_s| - T [N] (nan: inflow none)
    inflow_status: str = "ok"                 # see :class:`InflowSolution`
    through_flow: float = float("nan")        # V_n + v_i: axial flow through the disk along -e_s [m/s]

    @property
    def collective_deg(self) -> float:
        return math.degrees(self.collective)


INFLOW_STATUS = ("ok", "clamped", "not_converged", "none")


@dataclass
class InflowSolution:
    """Uniform momentum inflow of one rotor state.

    ``status``: ``ok`` (momentum equation satisfied on the physical branch), ``clamped`` (the blade-element thrust
    is below the momentum-theory limit ``-rho A V_n^2 / 2`` of an axial through-flow V_n: Glauert's momentum
    theory has no solution there (turbulent-wake / vortex-ring region); v_i is held at the limit ``-V_n / 2``),
    ``not_converged`` (the iteration ended with a residual above the tolerance), ``none`` (inflow model none:
    v_i = 0, no momentum equation)."""
    v: float                   # induced velocity along -e_s [m/s]
    residual: float            # 2 rho A v |V_rel - v e_s| - T(v) [N]
    status: str
    through_flow: float        # V_n + v [m/s]
    lower_bound: float | None = None   # v_i limit of the physical branch (None: no limit)


def momentum_lower_bound(vn: float, vt: float):
    """Lower end of the physical branch of Glauert's momentum relation T = 2 rho A v hypot(V_n + v, V_t).

    For a through-flow V_n > 0 the function g(v) = v hypot(V_n + v, V_t) has a local minimum at
    v* = (-3 V_n + sqrt(V_n^2 - 8 V_t^2)) / 4 (= -V_n / 2 in axial flow); the physical branch is v > v*, where
    g increases monotonically (the branch connected to hover and to the unloaded rotor, v -> 0 as T -> 0).  Returns
    None when g has no such minimum (V_n <= 0: hover / descent; or V_t^2 >= V_n^2 / 8: edgewise flow dominates)."""
    vn, vt = float(vn), float(vt)
    if vn <= 0.0:
        return None
    disc = vn * vn - 8.0 * vt * vt
    if disc <= 0.0:
        return None
    return 0.25 * (-3.0 * vn + math.sqrt(disc))


def inflow_warning(ops, label: str = "rotor") -> str | None:
    """One message for the operating points whose momentum inflow was clamped or did not converge (None: all
    fine)."""
    bad = [o for o in ops if o is not None and getattr(o, "inflow_status", "ok") in ("clamped", "not_converged")]
    if not bad:
        return None
    V = sorted(float(o.velocity) for o in bad)
    cl = sum(o.inflow_status == "clamped" for o in bad)
    nc = len(bad) - cl
    parts = []
    if cl:
        parts.append(f"{cl} with the thrust below the momentum-theory limit -rho A V_n^2 / 2 (no momentum solution; "
                     "v_i held at -V_n / 2, turbulent-wake / windmill-brake region)")
    if nc:
        parts.append(f"{nc} where the momentum inflow iteration did not converge")
    return (f"{label}: momentum inflow not satisfied at {len(bad)} operating point(s) (V = {V[0]:.4g} .. "
            f"{V[-1]:.4g} m/s): " + "; ".join(parts) + "; see momentum residual / through-flow in the trim output")


# ----------------------------------------------------------------------
# blade-element hub loads
# ----------------------------------------------------------------------
def rotate(phi: np.ndarray, v: np.ndarray) -> np.ndarray:
    """Rodrigues rotation of ``v`` by the rotation vector ``phi``."""
    th = float(np.linalg.norm(phi))
    if th < 1e-300:
        return np.array(v, float)
    k = phi / th
    return v * math.cos(th) + np.cross(k, v) * math.sin(th) + k * (k @ v) * (1.0 - math.cos(th))


def _elements(rotor: Rotor, collective: float, e_s, e_1, air, v_hub, omega):
    """Blade-element kinematics at the (azimuth, radius) grid: radii and weights, leading-edge directions e_l,
    element positions, tangential / perpendicular speeds, their magnitude U and the angle of attack alpha (wrapped
    to the reversed-airfoil range)."""
    e_2 = _cross(e_s, e_1)
    psi = 2.0 * np.pi * np.arange(rotor.n_azimuth) / rotor.n_azimuth
    r, w = rotor.stations()
    e_r = np.cos(psi)[:, None] * e_1 + np.sin(psi)[:, None] * e_2            # (np, 3)
    sgn = 1.0 if rotor.omega >= 0 else -1.0
    e_l = sgn * _cross(e_s, e_r)                                           # leading-edge direction
    pos = r[None, :, None] * e_r[:, None, :]                                 # (np, nr, 3)
    v_el = v_hub + _cross(omega + rotor.omega * e_s, pos)
    wv = air - v_el                                                          # air relative to the element
    UT = -np.einsum("pri,pi->pr", wv, e_l)
    UP = -wv @ e_s
    U = np.hypot(UT, UP)
    theta = collective + rotor.twist(r)
    alpha = theta[None, :] - np.arctan2(UP, UT)
    alpha = (alpha + np.pi) % (2.0 * np.pi) - np.pi
    alpha = np.where(alpha > 0.5 * np.pi, alpha - np.pi, np.where(alpha < -0.5 * np.pi, alpha + np.pi, alpha))
    return r, w, e_l, pos, UT, UP, U, alpha


@dataclass
class LagFilter:
    """Lift-deficiency filter of the blade sections (Theodorsen), acting on the azimuth harmonics of the angle-of-
    attack perturbation: the trim field ``alpha0`` (np, nr) is kept, ``alpha - alpha0`` is multiplied harmonic by
    harmonic with the response ``H`` (np, nr) and transformed back (see :func:`make_lag`)."""
    alpha0: np.ndarray
    H: np.ndarray

    def apply(self, alpha):
        d = np.fft.fft(alpha - self.alpha0, axis=0)
        return self.alpha0 + np.fft.ifft(d * self.H, axis=0).real


def make_lag(rotor: Rotor, collective: float, e_s, e_1, air, v_hub=None, omega=None):
    """Lift-deficiency filter of ``rotor.unsteady`` at the trim state (None for ``quasi_steady``).

    A perturbation of the angle of attack that varies like exp(i n psi) over the azimuth (n = 1: the 1/rev
    variation produced by a tilt of the shaft, a hub velocity or a pylon rate in the fixed frame) is seen by a
    blade section at the circular frequency n Omega and the reduced frequency k = n Omega (c / 2) / U(r), U(r) the
    azimuth-mean section speed at the trim state.  ``theodorsen``: the section lift responds as C(k) = F + iG
    (Theodorsen 1935, NACA Rep. 496 eq. XI-XIII; C(-k) = conj C(k), C(0) = 1), i.e. lift deficiency and phase lag;
    ``theodorsen_phase``: only the phase of C(k) (C / |C|), as the lag terms that NASA TN D-1807 takes from NASA
    TN D-659 appendix (the magnitude is not reduced).  Not included: the frequency of the whirl motion itself
    (the filter is evaluated at the rotation frequency harmonics alone), non-circulatory (apparent-mass) lift and
    the helical wake geometry."""
    if rotor.unsteady == "quasi_steady":
        return None
    from .aero.strip import theodorsen
    v_hub = np.zeros(3) if v_hub is None else np.asarray(v_hub, float)
    omega = np.zeros(3) if omega is None else np.asarray(omega, float)
    e_s, e_1, air = (np.asarray(x, float) for x in (e_s, e_1, air))
    _, _, _, _, _, _, U, alpha0 = _elements(rotor, collective, e_s, e_1, air, v_hub, omega)
    npz = rotor.n_azimuth
    n = np.fft.fftfreq(npz, 1.0 / npz)                                       # signed harmonic numbers
    Ubar = np.mean(U, axis=0)
    k = n[:, None] * rotor.omega * 0.5 * rotor.chord / np.maximum(Ubar, 1e-12)[None, :]
    C = theodorsen(np.abs(k))
    C = np.where(k < 0, np.conj(C), C)
    if rotor.unsteady == "theodorsen_phase":
        C = C / np.maximum(np.abs(C), 1e-300)
    return LagFilter(alpha0, C)


def hub_loads(rotor: Rotor, collective: float, rho: float, e_s, e_1, air, v_hub=None, omega=None, lag=None):
    """Azimuth-averaged aerodynamic hub force and moment (about the hub) of the N-blade rotor.

    ``e_s`` shaft (thrust) axis, ``e_1`` in-plane azimuth origin, ``air`` air velocity at the disk (free
    stream + induced, inertial), ``v_hub`` hub velocity, ``omega`` pylon angular velocity (inertial), ``lag`` a
    :class:`LagFilter` (lift deficiency of the section lift, from :func:`make_lag` at the trim state)."""
    e_s, e_1, air = (np.asarray(x, float) for x in (e_s, e_1, air))
    v_hub = np.zeros(3) if v_hub is None else np.asarray(v_hub, float)
    omega = np.zeros(3) if omega is None else np.asarray(omega, float)
    r, w, e_l, pos, UT, UP, U, alpha = _elements(rotor, collective, e_s, e_1, air, v_hub, omega)
    if lag is not None:
        alpha = lag.apply(alpha)
    cl = np.clip(rotor.section_lift_slope(U) * alpha, -rotor.cl_max, rotor.cl_max)
    qd = 0.5 * rho * rotor.chord * U
    fs = qd * (cl * UT - rotor.cd0 * UP)                                     # along e_s (thrust)
    fl = -qd * (cl * UP + rotor.cd0 * UT)                                    # along e_l (in-plane)
    dF = fs[..., None] * e_s + fl[..., None] * e_l[:, None, :]
    dM = _cross(pos, dF)
    F = rotor.blades * np.einsum("pri,r->i", dF, w) / rotor.n_azimuth
    M = rotor.blades * np.einsum("pri,r->i", dM, w) / rotor.n_azimuth
    return F, M


def flap_angles(rotor: Rotor, beta_a=0.0, beta_b=0.0, beta_0=0.0, rate_a=0.0, rate_b=0.0, rate_0=0.0):
    """Blade flap angle and rate over the azimuth grid from the multiblade coordinates (see the module docstring):
    beta(psi) = beta_0 + beta_b cos psi + beta_a sin psi,
    d beta / dt = rate_0 + (rate_b + Omega beta_a) cos psi + (rate_a - Omega beta_b) sin psi."""
    psi = 2.0 * np.pi * np.arange(rotor.n_azimuth) / rotor.n_azimuth
    c, s = np.cos(psi), np.sin(psi)
    Om = rotor.omega
    return (beta_0 + beta_b * c + beta_a * s,
            rate_0 + (rate_b + Om * beta_a) * c + (rate_a - Om * beta_b) * s)


def hub_loads_flap(rotor: Rotor, collective: float, rho: float, e_s, e_1, air, v_hub=None, omega=None, lag=None,
                   beta=None, betad=None):
    """Hub force F, hub moment M (about the hub) and multiblade flap forces ``(Q_a, Q_b, Q_0)`` of the rotor with
    flapping blades whose flap angle / rate over the azimuth grid are ``beta`` / ``betad`` (:func:`flap_angles`).

    The blade of azimuth psi flaps about the hinge at radius e along the radial line e_r(psi) by the angle beta
    (positive toward +e_s): element at distance s from the hinge, position (e + s cos beta) e_r + s sin beta e_s,
    velocity v_hub + (omega + Omega e_s) x p + betad dp/dbeta, blade normal n = cos(beta) e_s - sin(beta) e_r,
    chord direction e_l (unchanged by flapping), pitch theta - tan(delta3) beta.  The element force
    dF = f_n n + f_l e_l (same section law as :func:`hub_loads`) gives the hub loads and the flap generalized force
    of each blade, dF . dp/dbeta; the multiblade forces are Q_a = sum_k M_k sin psi_k, Q_b = sum_k M_k cos psi_k,
    Q_0 = sum_k M_k (N blades, azimuth average)."""
    e_s, e_1, air = (np.asarray(x, float) for x in (e_s, e_1, air))
    v_hub = np.zeros(3) if v_hub is None else np.asarray(v_hub, float)
    omega = np.zeros(3) if omega is None else np.asarray(omega, float)
    npz = rotor.n_azimuth
    if beta is None:
        beta, betad = np.zeros(npz), np.zeros(npz)
    e_2 = _cross(e_s, e_1)
    psi = 2.0 * np.pi * np.arange(npz) / npz
    r, w = rotor.stations()
    e_off = rotor.hinge_offset
    s = r - e_off                                                            # distance from the hinge
    e_r = np.cos(psi)[:, None] * e_1 + np.sin(psi)[:, None] * e_2            # (np, 3)
    sgn = 1.0 if rotor.omega >= 0 else -1.0
    e_l = sgn * _cross(e_s, e_r)
    cb, sb = np.cos(beta), np.sin(beta)
    pos = (e_off + s[None, :] * cb[:, None])[:, :, None] * e_r[:, None, :] \
        + (s[None, :] * sb[:, None])[:, :, None] * e_s                       # (np, nr, 3)
    dpb = (-s[None, :] * sb[:, None])[:, :, None] * e_r[:, None, :] \
        + (s[None, :] * cb[:, None])[:, :, None] * e_s                       # d pos / d beta
    v_el = v_hub + _cross(omega + rotor.omega * e_s, pos) + betad[:, None, None] * dpb
    wv = air - v_el
    n = cb[:, None] * e_s - sb[:, None] * e_r
    UT = -np.einsum("pri,pi->pr", wv, e_l)
    UP = -np.einsum("pri,pi->pr", wv, n)
    U = np.hypot(UT, UP)
    theta = collective + rotor.twist(r)
    theta = theta[None, :] - math.tan(math.radians(rotor.delta3_deg)) * beta[:, None]
    alpha = theta - np.arctan2(UP, UT)
    alpha = (alpha + np.pi) % (2.0 * np.pi) - np.pi
    alpha = np.where(alpha > 0.5 * np.pi, alpha - np.pi, np.where(alpha < -0.5 * np.pi, alpha + np.pi, alpha))
    if lag is not None:
        alpha = lag.apply(alpha)
    cl = np.clip(rotor.section_lift_slope(U) * alpha, -rotor.cl_max, rotor.cl_max)
    qd = 0.5 * rho * rotor.chord * U
    fn = qd * (cl * UT - rotor.cd0 * UP)                                     # along n (thrust)
    fl = -qd * (cl * UP + rotor.cd0 * UT)                                    # along e_l (in-plane)
    dF = fn[..., None] * n[:, None, :] + fl[..., None] * e_l[:, None, :]
    dM = _cross(pos, dF)
    N = rotor.blades
    F = N * np.einsum("pri,r->i", dF, w) / npz
    M = N * np.einsum("pri,r->i", dM, w) / npz
    Mb = np.einsum("pri,pri,r->p", dF, dpb, w)                              # flap moment of each blade position
    Qa = N * float(np.mean(Mb * np.sin(psi)))
    Qb = N * float(np.mean(Mb * np.cos(psi)))
    Q0 = N * float(np.mean(Mb))
    return F, M, (Qa, Qb, Q0)


# ----------------------------------------------------------------------
# rotor-pylon model
# ----------------------------------------------------------------------
class WhirlModel:
    """Rotor + pylon at density ``rho``; ``inflow`` in :data:`INFLOW_MODELS`."""

    def __init__(self, rotor: Rotor, pylon: Pylon, rho: float, inflow: str = "momentum"):
        if inflow not in INFLOW_MODELS:
            raise ValueError(f"inflow must be one of {INFLOW_MODELS}")
        self.rotor, self.pylon, self.rho, self.inflow = rotor, pylon, float(rho), inflow

    # ------------------------------------------------------------ kinematics
    def _state(self, q, qd):
        a, L = self.pylon.axes, self.pylon.pivot_distance
        phi = q[0] * a[0] + q[1] * a[1]
        e_s = rotate(phi, self.pylon.e_s)
        e_1 = rotate(phi, a[0])
        om = qd[0] * a[0] + qd[1] * a[1]
        arm = L * e_s
        if self.pylon.pivot_distance_2 is not None:        # two axes at different hub distances
            L1, L2 = self.pylon.pivots
            return e_s, e_1, om, arm, np.cross(qd[0] * a[0], L1 * e_s) + np.cross(qd[1] * a[1], L2 * e_s)
        return e_s, e_1, om, arm, np.cross(om, arm)

    def _pivot_moments(self, M, F, arm, e_s):
        """Generalized moments Q_i = a_i . (M_hub + L_i e_s x F_hub) about the tilt axes (virtual work)."""
        if self.pylon.pivot_distance_2 is not None:
            L1, L2 = self.pylon.pivots
            a = self.pylon.axes
            return np.array([a[0] @ (M + np.cross(L1 * e_s, F)), a[1] @ (M + np.cross(L2 * e_s, F))])
        return self.pylon.axes @ (M + np.cross(arm, F))

    def _inflow(self, collective, V, e_s, e_1, v_hub, om, v0=None, flap=None) -> InflowSolution:
        """Uniform momentum inflow v_i along -e_s: 2 rho A v |V_rel - v e_s| = T(v).

        Newton from ``v0`` (or the momentum estimate).  With an axial through-flow V_n > 0 the root must lie on the
        physical branch v > :func:`momentum_lower_bound` (about -V_n / 2): Glauert's relation has further roots on
        the windmill-brake side (v <= -V_n / 2, e.g. v = -V_n at T = 0, no flow through the disk) where momentum
        theory does not hold.  A Newton result there (or one that did not converge) is replaced by the root of the
        residual bracketed on the physical branch, where the residual increases monotonically; if the thrust is
        below the branch minimum (no physical root) v is held at the limit (status ``clamped``).  Hover / descent
        (V_n <= 0) keep the Newton result; its residual is checked as well (status ``not_converged``)."""
        rot, rho = self.rotor, self.rho
        v_inf = np.array([V, 0.0, 0.0])
        rel = v_inf - v_hub
        vn = -(rel @ e_s)                                   # through-flow along -e_s
        vt = float(np.linalg.norm(rel + vn * e_s))
        A2 = 2.0 * rho * rot.disk_area

        def res(v):
            if flap is None:
                T = hub_loads(rot, collective, rho, e_s, e_1, v_inf - v * e_s, v_hub, om)[0] @ e_s
            else:                                           # flapping blades: (beta, betad) over the azimuth grid
                T = hub_loads_flap(rot, collective, rho, e_s, e_1, v_inf - v * e_s, v_hub, om, None,
                                   flap[0], flap[1])[0] @ e_s
            return A2 * v * math.hypot(vn + v, vt) - T, T

        if v0 is None:
            t0 = res(0.0)[1]
            sp = math.hypot(vn, vt)
            vh = math.sqrt(abs(t0) / A2)                    # hover value
            v = math.copysign(vh * vh / (0.5 * sp + math.sqrt(0.25 * sp * sp + vh * vh)) if vh > 0 else 0.0, t0)
        else:
            v = float(v0)
        scale = max(rot.tip_speed, abs(V), 1.0)
        h = 1e-6 * scale
        r0, T = math.inf, 0.0
        for _ in range(50):
            r0, T = res(v)
            d = (res(v + h)[0] - r0) / h
            if d == 0 or not math.isfinite(d):
                break
            step = r0 / d
            lim = 0.5 * max(abs(v), math.sqrt(abs(T) / A2), 0.01 * scale)
            step = max(-lim, min(lim, step))
            v -= step
            if abs(step) < 1e-11 * scale:
                break
        # r0: residual at the last Newton iterate before its final (tiny) step -- an upper estimate, no extra call
        tol = 1e-6 * max(abs(T), 1e-3 * rho * rot.disk_area * rot.tip_speed ** 2, 1.0)
        ok = math.isfinite(r0) and abs(r0) <= tol
        lo = momentum_lower_bound(vn, vt)
        if lo is None:
            return InflowSolution(v, r0, "ok" if ok else "not_converged", vn + v, None)
        if ok and v > lo:
            return InflowSolution(v, r0, "ok", vn + v, lo)
        # physical branch: residual increasing on (lo, inf)
        rlo = res(lo)[0]
        if rlo >= 0.0:
            return InflowSolution(lo, rlo, "clamped", vn + lo, lo)
        span = max(1.0, 0.5 * vn)
        hi = lo + span
        while res(hi)[0] <= 0.0:
            span *= 2.0
            hi = lo + span
            if span > 1e4 * scale:
                return InflowSolution(v, r0, "not_converged", vn + v, lo)
        from scipy.optimize import brentq
        v = brentq(lambda x: res(x)[0], lo, hi, xtol=1e-12 * scale, rtol=4.0 * np.finfo(float).eps, maxiter=200)
        r1, T = res(v)
        tol = 1e-6 * max(abs(T), 1e-3 * rho * rot.disk_area * rot.tip_speed ** 2, 1.0)
        return InflowSolution(v, r1, "ok" if abs(r1) <= tol else "not_converged", vn + v, lo)

    def _solve_inflow(self, collective, V, e_s, e_1, v_hub, om, v0=None):
        """Induced velocity v_i of :meth:`_inflow` (float)."""
        return self._inflow(collective, V, e_s, e_1, v_hub, om, v0).v

    def _air_sol(self, collective, V, e_s, e_1, v_hub, om, vi_vec=None, v0=None, flap=None):
        """(air velocity at the disk, :class:`InflowSolution`)."""
        v_inf = np.array([V, 0.0, 0.0])
        if self.inflow == "none":
            vn = -((v_inf - v_hub) @ e_s)
            return v_inf, InflowSolution(0.0, float("nan"), "none", float(vn))
        if self.inflow == "frozen" and vi_vec is not None:
            vn = -((v_inf + vi_vec - v_hub) @ e_s)
            return v_inf + vi_vec, InflowSolution(float(np.linalg.norm(vi_vec)), float("nan"), "ok", float(vn))
        sol = self._inflow(collective, V, e_s, e_1, v_hub, om, v0) if flap is None \
            else self._inflow(collective, V, e_s, e_1, v_hub, om, v0, flap)
        return v_inf - sol.v * e_s, sol

    def _air(self, collective, V, e_s, e_1, v_hub, om, vi_vec=None, v0=None, flap=None):
        air, sol = self._air_sol(collective, V, e_s, e_1, v_hub, om, vi_vec, v0, flap)
        return air, sol.v

    def loads(self, op: OperatingPoint, q=(0.0, 0.0), qd=(0.0, 0.0)):
        """Generalized aerodynamic moments Q about the pivot (2,), hub force and hub moment (inertial)."""
        e_s, e_1, om, arm, v_hub = self._state(np.asarray(q, float), np.asarray(qd, float))
        air, _ = self._air(op.collective, op.velocity, e_s, e_1, v_hub, om, op.vi_vec, v0=op.induced)
        F, M = hub_loads(self.rotor, op.collective, self.rho, e_s, e_1, air, v_hub, om, lag=op.lag)
        if self.pylon.pivot_distance_2 is not None:
            return self._pivot_moments(M, F, arm, e_s), F, M
        Mp = M + np.cross(arm, F)
        return self.pylon.axes @ Mp, F, M

    # ------------------------------------------------------------ trim
    def rotor_state(self, col, V, e_s, e_1, v_hub, om, v0=None):
        """(F, M, air, :class:`InflowSolution`) of the rotor at collective ``col`` [rad] (inflow solved from ``v0``,
        None = cold start)."""
        air, sol = self._air_sol(col, V, e_s, e_1, v_hub, om, v0=v0)
        F, M = hub_loads(self.rotor, col, self.rho, e_s, e_1, air, v_hub, om)
        return F, M, air, sol

    def trim_point(self, V, e_s, e_1, v_hub, om, collective_deg=None, thrust=None, torque=None, guess=None):
        """(collective [rad], F, M, air, InflowSolution) at speed V: fixed collective, or the collective trimmed to
        ``thrust`` [N] or to the shaft ``torque`` [N m] (0 = windmilling).

        Trim: every collective of the search is solved from a cold inflow start (no warm start carried along the
        scan, which could drift onto the windmill-brake branch), and a converged collective is accepted only if its
        inflow is physical and converged (status ``ok``); otherwise the next bracket of the scan is tried.  ``guess``
        (operating point of a nearby speed) gives the secant start; its result is checked the same way."""
        if thrust is not None and torque is not None:
            raise ValueError("whirl: trim to thrust or to torque, not both")
        if thrust is None and torque is None:
            col = math.radians(0.0 if collective_deg is None else float(collective_deg))
            return (col,) + self.rotor_state(col, V, e_s, e_1, v_hub, om, v0=None if guess is None else guess.induced)
        Ts = self.rho * self.rotor.disk_area * self.rotor.tip_speed ** 2
        if thrust is not None:
            target, what, unit, scale, comp = float(thrust), "thrust", "N", Ts, 0
        else:
            target, what, unit, scale, comp = float(torque), "torque", "N m", Ts * self.rotor.radius, 1
        last = {}

        def run(c):
            if last.get("c") != c:
                last["c"], last["s"] = c, self.rotor_state(c, V, e_s, e_1, v_hub, om)
            return last["s"]

        def f(c):
            return run(c)[comp] @ e_s - target

        def valid(c):
            return run(c)[3].status in ("ok", "none")

        col = self._trim(f, None if guess is None else guess.collective, V, target, valid=valid, what=what,
                         unit=unit, scale=scale)
        return (col,) + run(col)

    def operating_point(self, V: float, collective_deg: float | None = None, thrust: float | None = None,
                        guess: OperatingPoint | None = None, torque: float | None = None) -> OperatingPoint:
        """Rotor state at speed V: fixed collective, or collective trimmed to ``thrust`` [N] or to the shaft
        ``torque`` [N m] (``torque=0``: windmilling; ``thrust=0`` is a zero-thrust propeller, which absorbs shaft
        power) (``guess``: the operating point of a nearby speed, used as starting value)."""
        z = np.zeros(2)
        e_s, e_1, om, arm, v_hub = self._state(z, z)
        col, F, M, air, sol = self.trim_point(V, e_s, e_1, v_hub, om, collective_deg, thrust, torque, guess)
        vi_vec = air - np.array([V, 0.0, 0.0])
        lag = make_lag(self.rotor, col, e_s, e_1, air, v_hub, om)
        return OperatingPoint(float(V), self.rho, float(col), float(F @ e_s), float(M @ e_s), float(sol.v), vi_vec,
                              F, M, lag, float(sol.residual), sol.status, float(sol.through_flow))

    def _trim(self, f, c0, V, target, valid=None, what="thrust", unit="N", scale=None):
        """Collective with f(c) = X(c) - X_target = 0 (X = thrust or torque): secant from c0, else scan [-30, 85] deg
        + Brent; a root is accepted only if ``valid(c)`` (physical, converged inflow), else the next bracket."""
        if scale is None:
            scale = self.rho * self.rotor.disk_area * self.rotor.tip_speed ** 2
        tol = 1e-9 * max(abs(target), scale * 1e-3, 1.0)
        valid = valid or (lambda c: True)
        rejected = []
        if c0 is not None:
            c1 = c0 + math.radians(0.5)
            f0, f1 = f(c0), f(c1)
            for _ in range(30):
                if abs(f1) < tol:
                    if valid(c1):
                        return c1
                    rejected.append(c1)
                    break
                if f1 == f0:
                    break
                c2 = c1 - f1 * (c1 - c0) / (f1 - f0)
                if not math.radians(-30.0) <= c2 <= math.radians(85.0):
                    break
                c0, f0, c1, f1 = c1, f1, c2, f(c2)
        from scipy.optimize import brentq
        grid = np.radians(np.arange(-30.0, 85.01, 2.5))
        vals = [f(c) for c in grid]
        for i in range(len(grid) - 1):
            if vals[i] == 0:
                if valid(grid[i]):
                    return grid[i]
                rejected.append(grid[i])
                continue
            if vals[i] * vals[i + 1] < 0:
                c = brentq(f, grid[i], grid[i + 1], xtol=1e-12)
                if abs(f(c)) > 1e3 * tol:
                    continue                    # a jump of f (reversed-flow wrap of alpha, c_l clip), not a root
                if valid(c):
                    return c
                rejected.append(c)
        help_ = (f"Give a {what} in that range, change the speed range, check rotor_rpm and rotor_radius, or set the "
                 "blade pitch itself with collective_deg.")
        if rejected:
            raise InputError(f"whirl: {what} {target:g} {unit} at V = {V:g} m/s is reached only at collective(s) "
                             + ", ".join(f"{math.degrees(c):.3g}" for c in dict.fromkeys(rejected))
                             + " deg, where the momentum inflow has no physical solution (thrust below the "
                             "momentum-theory limit) or did not converge", field_name=f"rotor_{what}", hint=help_)
        raise InputError(f"whirl: {what} {target:g} {unit} cannot be trimmed at V = {V:g} m/s with the collective "
                         f"in [-30, 85] deg ({what} range {min(vals) + target:.4g} .. {max(vals) + target:.4g} {unit})",
                         field_name=f"rotor_{what}", hint=help_)

    # ------------------------------------------------------------ derivatives
    @property
    def ndof(self) -> int:
        """Degrees of freedom: 2 tilt DOFs (rigid blades), + two cyclic flap DOFs (gimballed) + the collective flap
        DOF (hinged blades)."""
        return {"rigid": 2, "gimballed": 4, "hinged": 5}[self.rotor.flap]

    @property
    def dof_labels(self) -> tuple:
        n = tuple(self.pylon.names)
        if self.rotor.flap == "rigid":
            return n
        return n + ("flap_a", "flap_b") + (("flap_0",) if self.rotor.flap == "hinged" else ())

    def flap_loads(self, op: OperatingPoint, x=None, xd=None):
        """Generalized aerodynamic forces Q = (Q_q1, Q_q2, Q_flap_a, Q_flap_b, Q_flap_0)[:ndof] of the rotor with
        flapping blades for the state x = (q1, q2, beta_a, beta_b, beta_0) and rates xd (zeros by default): pivot
        moments of the hub loads about the tilt axes and the multiblade flap forces (:func:`hub_loads_flap`)."""
        x = np.zeros(5) if x is None else np.asarray(x, float)
        xd = np.zeros(5) if xd is None else np.asarray(xd, float)
        e_s, e_1, om, arm, v_hub = self._state(x[:2], xd[:2])
        flap = flap_angles(self.rotor, x[2], x[3], x[4], xd[2], xd[3], xd[4])
        air, _ = self._air(op.collective, op.velocity, e_s, e_1, v_hub, om, op.vi_vec, v0=op.induced, flap=flap)
        F, M, (Qa, Qb, Q0) = hub_loads_flap(self.rotor, op.collective, self.rho, e_s, e_1, air, v_hub, om,
                                            op.lag, flap[0], flap[1])
        Qp = self._pivot_moments(M, F, arm, e_s)
        return np.array([Qp[0], Qp[1], Qa, Qb, Q0])[:self.ndof]

    def derivatives(self, op: OperatingPoint, h_angle: float = 1e-4, h_rate: float | None = None):
        """Quasi-steady aerodynamic stiffness K_a = -dQ/dq, damping C_a = -dQ/dq' (central differences) and the
        steady generalized moment Q0 about the pivot.  With flapping blades the matrices are ndof x ndof over
        (q1, q2, beta_a, beta_b[, beta_0]) (:meth:`flap_loads`)."""
        if h_rate is None:
            h_rate = 1e-4 * max(abs(op.velocity), self.rotor.tip_speed, 1.0) / self.rotor.radius
        if self.rotor.flapping:
            n = self.ndof
            Ka, Ca = np.zeros((n, n)), np.zeros((n, n))
            for j in range(n):
                e = np.zeros(5)
                e[j] = 1.0
                Ka[:, j] = -(self.flap_loads(op, h_angle * e) - self.flap_loads(op, -h_angle * e)) / (2 * h_angle)
                Ca[:, j] = -(self.flap_loads(op, None, h_rate * e) - self.flap_loads(op, None, -h_rate * e)) \
                    / (2 * h_rate)
            return Ka, Ca, self.flap_loads(op)
        Ka, Ca = np.zeros((2, 2)), np.zeros((2, 2))
        z = np.zeros(2)
        for j in range(2):
            e = np.zeros(2)
            e[j] = 1.0
            Ka[:, j] = -(self.loads(op, h_angle * e, z)[0] - self.loads(op, -h_angle * e, z)[0]) / (2 * h_angle)
            Ca[:, j] = -(self.loads(op, z, h_rate * e)[0] - self.loads(op, z, -h_rate * e)[0]) / (2 * h_rate)
        Q0 = self.loads(op)[0]
        return Ka, Ca, Q0

    def flap_structural(self):
        """M, C, K (ndof x ndof, order q1, q2, beta_a, beta_b[, beta_0]) of the rotor-pylon system in vacuum with
        flapping blades (module docstring, "Flapping blades").  C holds the pylon damping, the gyroscopic and
        Coriolis terms and the flap damping; K the pylon springs, the flap springs, the centrifugal restoring
        moment and the skew term of the damping of the rotating flap motion."""
        rot, py = self.rotor, self.pylon
        N, Om, e = rot.blades, rot.omega, rot.hinge_offset
        Ib, Sb = rot.blade_inertia, rot.blade_static_moment
        Ic = Ib + e * Sb
        I2, I3, eS = 0.5 * N * Ic, 0.5 * N * Ib, 0.5 * N * e * Sb
        n = self.ndof
        M0, Cs, G, Ks = py.structural(rot)
        M, C, K = np.zeros((n, n)), np.zeros((n, n)), np.zeros((n, n))
        M[:2, :2], C[:2, :2], K[:2, :2] = M0, Cs + G, Ks
        M[2, 2] = M[3, 3] = I3
        M[0, 2] = M[2, 0] = M[1, 3] = M[3, 1] = I2
        C[0, 3], C[1, 2], C[2, 3], C[3, 2], C[2, 1], C[3, 0] = (-2 * I2 * Om, 2 * I2 * Om, -2 * I3 * Om, 2 * I3 * Om,
                                                                  -2 * I2 * Om, 2 * I2 * Om)
        kh = 0.5 * N * rot.flap_spring if rot.flap == "hinged" else rot.flap_spring       # cyclic hub spring K_H
        K[2, 2] = K[3, 3] = eS * Om ** 2 + kh
        if rot.flap_damping > 0:
            k_b = rot.flap_spring if rot.flap == "hinged" else 2.0 * rot.flap_spring / N
            c_b = 2.0 * rot.flap_damping * Ib * rot.rotating_flap_frequency
            cc = 0.5 * N * c_b
            C[2, 2] += cc
            C[3, 3] += cc
            K[2, 3] += -cc * Om
            K[3, 2] += cc * Om
        if n == 5:
            M[4, 4] = N * Ib
            K[4, 4] = N * (Om ** 2 * Ic + rot.flap_spring)
            if rot.flap_damping > 0:
                C[4, 4] += N * c_b
        return M, C, K

    def matrices(self, op: OperatingPoint | None, aero: bool = True):
        """M, C, K of the coupled system (2x2; ndof x ndof with flapping blades) and the aerodynamic parts
        (K_a, C_a, Q0)."""
        if self.rotor.flapping:
            M, C, K = self.flap_structural()
            if aero and op is not None:
                Ka, Ca, Q0 = self.derivatives(op)
            else:
                Ka, Ca, Q0 = np.zeros((self.ndof,) * 2), np.zeros((self.ndof,) * 2), np.zeros(self.ndof)
            return M, C + Ca, K + Ka, (Ka, Ca, Q0)
        M, Cs, G, Ks = self.pylon.structural(self.rotor)
        if aero and op is not None:
            Ka, Ca, Q0 = self.derivatives(op)
        else:
            Ka, Ca, Q0 = np.zeros((2, 2)), np.zeros((2, 2)), np.zeros(2)
        return M, Cs + G + Ca, Ks + Ka, (Ka, Ca, Q0)

    # ------------------------------------------------------------ whirl sense
    def whirl_index(self, qvec) -> float:
        """+1 circular forward whirl (shaft tip orbits in the rotor's sense), -1 circular backward whirl, 0 planar.
        ``qvec`` = complex amplitudes of the root with Im(p) > 0 (motion Re(q e^{i w t}), w > 0)."""
        a = self.pylon.axes
        phi = qvec[0] * a[0] + qvec[1] * a[1]
        re, im = phi.real, phi.imag
        n = re @ re + im @ im
        if n <= (1e-12 if self.rotor.flapping else 0.0):
            return 0.0
        sgn = 1.0 if self.rotor.omega >= 0 else -1.0
        return float(-sgn * 2.0 * (self.pylon.e_s @ np.cross(re, im)) / n)


def axial_derivatives_analytic(model: WhirlModel, op: OperatingPoint):
    """Closed-form azimuth average of the linearised strip-theory derivatives for axial flow (``forward``,
    rpm > 0): Ribner / Houbolt-Reed type integrals of the section derivatives

        dF_s, dF_q w.r.t. U_T and U_P   (F_s thrust, F_q in-plane force opposing the rotation)

    with in-plane hub velocity u = (V_e phi - L omega) x e_s and normal element velocity -r omega . e_t:

        H-force  F = N/2 int (A_q u + B_q r omega) dr
        moment   M = N/2 int (A_s r u + B_s r^2 omega) dr + Q_aero (phi x e_s)
        Q_i = a_i . (M + L e_s x F)

    (V_e = V for momentum / none inflow, V + v_i for frozen inflow).  Returns (K_a, C_a).  Used to check the
    finite-difference / numerical-azimuth implementation; no stall clip (keep |alpha| small)."""
    rot, py = model.rotor, model.pylon
    if py.orientation != "forward" or rot.omega <= 0:
        raise ValueError("analytic derivatives: forward orientation with rpm > 0 only")
    rho, c, a, cd = model.rho, rot.chord, rot.lift_slope, rot.cd0
    r, w = rot.stations()
    UT = rot.omega * r
    UP = op.velocity + op.induced * np.ones_like(r)
    U = np.hypot(UT, UP)
    theta = op.collective + rot.twist(r)
    cl = a * (theta - np.arctan2(UP, UT))
    k = 0.5 * rho * c
    A_s = k * (UT / U * (cl * UT - cd * UP) + U * (a * UP / U ** 2 * UT + cl))
    B_s = k * (UP / U * (cl * UT - cd * UP) + U * (-a * UT / U ** 2 * UT - cd))
    A_q = k * (UT / U * (cl * UP + cd * UT) + U * (a * UP / U ** 2 * UP + cd))
    B_q = k * (UP / U * (cl * UP + cd * UT) + U * (-a * UT / U ** 2 * UP + cl))
    N, L, e_s, ax = rot.blades, py.pivot_distance, py.e_s, py.axes
    Ve = op.velocity + (op.induced if model.inflow == "frozen" else 0.0)
    torque = op.torque

    def Q(phi, om):
        u = np.cross(Ve * phi - L * om, e_s)
        F = 0.5 * N * (np.sum(w * A_q) * u + np.sum(w * B_q * r) * om)
        M = 0.5 * N * (np.sum(w * A_s * r) * u + np.sum(w * B_s * r ** 2) * om) + torque * np.cross(phi, e_s)
        return ax @ (M + np.cross(L * e_s, F))
    Ka = -np.column_stack([Q(ax[j], np.zeros(3)) for j in range(2)])
    Ca = -np.column_stack([Q(np.zeros(3), ax[j]) for j in range(2)])
    return Ka, Ca


# ----------------------------------------------------------------------
# eigenvalue sweep
# ----------------------------------------------------------------------
@dataclass
class WhirlResult:
    flutter: FlutterResult
    velocities: np.ndarray
    roots: np.ndarray                 # (npts, 2) complex, tracked
    vectors: np.ndarray               # (npts, 2, 2) complex q amplitudes per branch (largest = 1)
    whirl: np.ndarray                 # (npts, 2) whirl index (+1 forward, -1 backward)
    ops: list = field(default_factory=list)
    K_aero: np.ndarray | None = None  # (npts, 2, 2)
    C_aero: np.ndarray | None = None
    Q0: np.ndarray | None = None      # (npts, 2) steady generalized moments about the pivot
    dof_names: tuple = ("q1", "q2")

    def direction(self, branch: int, velocity: float) -> str:
        """'forward' / 'backward' whirl of a branch at a speed (whirl index interpolated)."""
        V = self.velocities
        x = float(np.interp(velocity, V, self.whirl[:, branch]))
        return direction_name(x)

    def critical(self):
        return self.flutter.critical()


def direction_name(index: float, tol: float = 0.05) -> str:
    return "forward" if index > tol else "backward" if index < -tol else "planar"


def _sorted_q(vec):
    """Tilt amplitudes (q1, q2) of a mode, scaled so that the larger one is 1; for a mode with flap DOFs (len(vec) >
    2) whose tilt is below 1e-6 of its largest component (the collective flap mode) they are scaled by that
    component instead and stay small (whirl sense 0)."""
    q = np.asarray(vec[:2], complex)
    i = int(np.argmax(np.abs(q)))
    if len(vec) > 2:
        big = float(np.max(np.abs(vec)))
        if abs(q[i]) <= 1e-6 * big:
            return q / big if big > 0 else q
    return q / q[i] if abs(q[i]) > 0 else q


def whirl_sweep(model: WhirlModel, velocities, collective_deg: float | None = None, thrust: float | None = None,
                aero: bool = True, method: str = "whirl p-method (quasi-steady blade element)",
                torque: float | None = None, models=None, speeds=None) -> WhirlResult:
    """Eigenvalues of the rotor-pylon system over the speed sweep, tracked (two branches; with flapping blades one
    per DOF), identified.  The rotor collective is fixed (``collective_deg``) or trimmed at each speed to ``thrust``
    [N] or shaft ``torque`` [N m].  ``models`` (one model per point) and ``speeds`` (flight speed per point) make it a
    sweep over another parameter (``velocities`` is then that parameter: the rotor speed |rpm| of ``rpm_range``)."""
    V = np.asarray(velocities, float).ravel()
    npts = V.size
    nd = model.ndof
    roots = np.zeros((npts, nd), complex)
    vecs = np.zeros((npts, 2, nd), complex)
    Ka_all, Ca_all, Q0_all = np.zeros((npts, nd, nd)), np.zeros((npts, nd, nd)), np.zeros((npts, nd))
    ops = []
    prev = None
    for n, v in enumerate(V):
        mdl = model if models is None else models[n]
        if speeds is not None:
            v = float(speeds[n])
        op = mdl.operating_point(v, collective_deg, thrust, guess=ops[-1] if ops else None,
                                 torque=torque) if aero else None
        ops.append(op)
        M, C, K, (Ka, Ca, Q0) = mdl.matrices(op, aero)
        Ka_all[n], Ca_all[n], Q0_all[n] = Ka, Ca, Q0
        Mi = np.linalg.inv(M)
        A = np.block([[np.zeros((nd, nd)), np.eye(nd)], [-Mi @ K, -Mi @ C]])
        lam, X = np.linalg.eig(A)
        keep = lam.imag >= -1e-9 * max(1.0, float(np.max(np.abs(lam))))
        lam, X = lam[keep], X[:, keep]
        if prev is None:
            osc = np.where(lam.imag > 1e-9)[0]
            order = osc[np.argsort(lam[osc].imag)] if osc.size >= nd else np.argsort(np.abs(lam))
            sel = list(order[:nd])
        elif nd == 2:
            best, sel = np.inf, None
            for i in range(len(lam)):
                for j in range(len(lam)):
                    if i == j:
                        continue
                    d = abs(lam[i] - prev[0]) + abs(lam[j] - prev[1])
                    if d < best:
                        best, sel = d, [i, j]
        else:                                          # assignment of the eigenvalues to the tracked branches
            from scipy.optimize import linear_sum_assignment
            cost = np.abs(lam[:, None] - prev[None, :])
            rows, cols = linear_sum_assignment(cost)
            sel = [int(rows[list(cols).index(b)]) for b in range(nd)]
        roots[n] = lam[sel]
        for b, i in enumerate(sel):
            vecs[n, :, b] = _sorted_q(X[:, i])
        prev = roots[n].copy()
    w = np.abs(roots.imag)
    F = w / (2 * np.pi)
    with np.errstate(divide="ignore", invalid="ignore"):
        G = np.where(w > 1e-9, 2.0 * roots.real / w, np.sign(roots.real))
    Vm = np.repeat(V[:, None], nd, axis=1)
    Vk = Vm if speeds is None else np.repeat(np.asarray(speeds, float)[:, None], nd, axis=1)
    kk = w * model.rotor.radius / np.maximum(Vk, 1e-12)
    widx = np.array([[(model if models is None else models[n]).whirl_index(vecs[n, :, b]) for b in range(nd)]
                     for n in range(npts)])
    names = []
    for b in range(nd):
        q0 = vecs[0, :, b]
        dom = model.pylon.names[int(np.argmax(np.abs(q0)))]
        names.append(f"{direction_name(widx[0, b])} whirl ({dom})" if model.rotor.omega != 0 else f"{dom}")
    res = FlutterResult(method, Vm, F, G, kk, model.rho, model.rotor.radius, names,
                        vectors=np.transpose(vecs, (0, 1, 2)))
    identify(res)
    msg = inflow_warning(ops, "whirl rotor")
    if msg:
        from .notices import warn
        warn(msg)
    return WhirlResult(res, V, roots, vecs, widx, ops, Ka_all, Ca_all, Q0_all, tuple(model.dof_labels))


def gyroscopic_frequencies(inertia: float, stiffness: float, polar_inertia: float, omega: float):
    """Analytic backward / forward whirl frequencies [Hz] of an isotropic pylon (I, K) carrying a rotor with
    angular momentum I_p Omega, without aerodynamics:  I w^2 +- I_p Omega w - K = 0."""
    h = abs(polar_inertia * omega)
    s = math.sqrt(h * h + 4.0 * inertia * stiffness)
    return (s - h) / (4 * math.pi * inertia), (s + h) / (4 * math.pi * inertia)
