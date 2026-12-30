"""Key catalogue, defaults and validation of the ``whirl`` route (propeller / rotor whirl flutter).

Registered in :mod:`flaap.launcher.specs` from the names exported here::

    INDEXED_PATTERNS.update(ROTOR_INDEXED)
    _route("whirl", WHIRL_DESCRIPTION, WHIRL_MODES, STRUCT_AERO + FLIGHT + (rotor, pylon, flight, AIRFRAME_KEYS),
           WHIRL_DEFAULTS, WHIRL_REQUIRED, validators=(whirl_rules,), base={}, mode_keys=WHIRL_MODE_KEYS
           + airframe_mode_keys(...), essential=WHIRL_ESSENTIAL)

The physics is in :mod:`flaap.whirl` (rigid pylon, modes forward / upward) and :mod:`flaap.whirl_fe` (rotors on
the elastic airframe, mode airframe); the route function is :func:`flaap.launcher.whirl_routes.route_whirl`.
Mode airframe reads the structure / aero / flight keys of the flutter route; their defaults (BASE_DEFAULTS) and
AIRFRAME_DEFAULTS are applied by the route, so the resolved configs of modes forward / upward are unchanged.  Validation against the NASA TN
D-1807 propeller whirl test: validation/80_whirl_forward_prop_tnd1807.
"""
from __future__ import annotations

import math
import re

from .diagnostics import Severity
from . import words_spec as W

WHIRL_DESCRIPTION = ("Whirl flutter of a rotor on a flexible pylon / mast (two tilt DOFs, gyroscopic coupling, "
                     "quasi-steady blade-element hub loads; rigid blades, or hinged / gimballed flapping blades "
                     "with pitch-flap coupling).")

WHIRL_MODES: dict[str, str] = {
    "forward": "shaft along the flight direction (propeller / tiltrotor airplane mode): pylon pitch + yaw about a "
               "pivot behind the hub (Houbolt-Reed problem)",
    "upward": "vertical shaft in edgewise flight (helicopter / tiltrotor conversion): mast pitch + roll about a "
              "pivot below the hub, Glauert momentum inflow",
    "airframe": "rotors (rotorN) on nodes of the elastic airframe: gyroscopic and quasi-steady propeller hub "
                "derivatives in the modal basis (optional nacelle mount tilt DOFs) coupled with the structural "
                "modes and the wing GAFs Q(k, Mach) (PK); speed sweep, rpm sweep (rpm_range), mount stiffness "
                "stability map (map_scales); whirl_coupling compare runs rotor-only / wing-only / coupled",
}

WHIRL_KEYS: dict[str, tuple[str, str]] = {
    # rotor
    "rotor_blades": ("number of blades (>= 3: isotropic rotor, the azimuth average is exact in axial flow)", "int"),
    "rotor_radius": ("rotor tip radius R [m]", "float"),
    "rotor_chord": ("blade chord (constant) [m]", "float"),
    "rotor_root_cutout": ("inner end of the lifting blade, fraction of R", "float"),
    "rotor_lift_slope": ("section lift-curve slope [1/rad]", "float"),
    "rotor_cd0": ("section profile drag coefficient", "float"),
    "rotor_cl_max": ("section |c_l| clip (crude stall model)", "float"),
    "rotor_twist_deg": ("linear blade twist root-to-tip [deg] (theta = theta_75 + twist (r/R - 0.75))", "float"),
    "rotor_rpm": ("rotor speed [rev/min]; the sign is the sense of rotation about the shaft (thrust) axis", "float"),
    "rotor_polar_inertia": ("rotor polar mass moment of inertia I_p [kg m^2]", "float"),
    "rotor_mass": ("rotor mass [kg]; > 0 adds m L^2 + I_p/2 to the pylon inertias (0: inertias are totals)",
                   "float"),
    "rotor_thrust": ("trim the collective at each speed to this thrust [N]; 0 = zero-thrust propeller, which is not "
                     "windmilling (at zero thrust the rotor still absorbs shaft power; a windmilling rotor has zero "
                     "shaft torque and a small negative thrust: use rotor_torque 0)", "float"),
    "rotor_torque": ("trim the collective at each speed to this aerodynamic shaft torque [N m] about the shaft axis "
                     "(negative = the rotor absorbs power, positive = it drives the shaft); 0 = windmilling "
                     "(free-wheeling at the set rpm); instead of rotor_thrust", "float"),
    "collective_deg": ("fixed blade pitch at 0.75 R [deg] instead of a thrust / torque trim", "float"),
    "rotor_inflow": ("induced inflow: momentum (re-solved in every perturbed state) | frozen | none (strip theory)",
                     "str"),
    "rotor_aero": ("section aerodynamics preset: blade_element (default: linear c_l = a alpha, incompressible, "
                   "quasi-steady) | houbolt_reed (= rotor_lift_slope_correction aspect_ratio, the A / (A + 2) "
                   "finite-blade correction that NASA TN D-1807 p. 9-10 attributes to Houbolt & Reed) | theodorsen_lag "
                   "(= rotor_unsteady theodorsen: lift lag of the 1/rev harmonics with Theodorsen's C(k) on the "
                   "blade-element strip theory; it is not Ribner's propeller-derivative theory, but with a lift slope "
                   "of 2 pi it reproduces the Fig. 10 CZ_theta and CZ_psi of the theory that TN D-1807 takes from "
                   "Ribner, NACA Rep. 820, with the lag terms of TN D-659, within 3 % at blade angles 25 and 58 deg; "
                   "ribner is a deprecated alias of it, with a notice); "
                   "the three keys below override the preset", "str"),
    "rotor_lift_slope_correction": ("factor on rotor_lift_slope: none | aspect_ratio (A / (A + 2), A = (1 - "
                                    "root_cutout) R / chord) | a number (e.g. 0.635)", "str"),
    "rotor_compressibility": ("section compressibility: none | prandtl_glauert (c_l alpha / sqrt(1 - M^2), M = "
                              "section speed / rotor_sound_speed, capped at 0.95)", "str"),
    "rotor_sound_speed": ("speed of sound for rotor_compressibility [m/s]", "float"),
    "rotor_unsteady": ("lift deficiency of the blade sections at the 1/rev (rotation-frequency) harmonics: "
                       "quasi_steady (default) | theodorsen (Theodorsen C(k): lag and magnitude) | "
                       "theodorsen_phase (phase of C(k) only); the whirl frequency itself is not included", "str"),
    "rotor_n_radial": ("blade-element Gauss points along the radius", "int"),
    "rotor_n_azimuth": ("azimuth stations of the average over one revolution", "int"),
    "rotor_tip_end": ("outer end of the lifting blade, fraction of R (1 = full blade; 0.94 = a tip of half a chord "
                      "carries no lift)", "float"),
    # flapping blades (default rigid: none of these keys is read)
    "rotor_flap": ("blade flapping: rigid (default, the rigid-blade model) | hinged (flap hinges at the offset "
                   "rotor_flap_offset: collective + two cyclic multiblade flap DOFs coupled to the pylon) | "
                   "gimballed (the disc tilts as a whole on a gimbal: the two cyclic DOFs; hinge offset 0, spring = "
                   "the gimbal spring)", "str"),
    "rotor_flap_offset": ("flap hinge offset e / R (hinged)", "float"),
    "rotor_blade_mass": ("mass of one blade [kg] (flapping blades)", "float"),
    "rotor_blade_static_moment": ("static moment of one blade about its flap hinge, int m s ds [kg m] "
                                  "(flapping blades; s = distance from the hinge)", "float"),
    "rotor_blade_inertia": ("moment of inertia of one blade about its flap hinge, int m s^2 ds [kg m^2] "
                            "(flapping blades)", "float"),
    "rotor_flap_spring": ("hinged: flap spring of each blade [N m/rad]; gimballed: gimbal (hub) spring [N m/rad] "
                          "(0 = free hinge)", "float"),
    "rotor_flap_damping": ("damping ratio of the rotating flap mode (0 = undamped hinge)", "float"),
    "rotor_delta3_deg": ("pitch-flap coupling angle delta_3 [deg]: the blade pitch changes by -tan(delta_3) times "
                         "the flap angle (positive: flapping toward the thrust direction reduces the pitch)", "float"),
    "rotor_twist_table": ("blade twist as a table: pairs r/R, theta - theta_75 [deg] (r/R increasing, linear "
                          "interpolation, constant beyond the ends); replaces the linear rotor_twist_deg", "list"),
    # blade lag and rotor speed (coupled model, flaap.whirl_coupled; default: none of these DOFs)
    "rotor_lag": ("blade lag: none (default) | hinged (lag hinge at rotor_lag_offset, at or outboard of the flap "
                  "hinge: two cyclic and the collective multiblade lag DOFs, Coriolis flap-lag coupling; needs "
                  "rotor_flap hinged or gimballed and rotor_blades >= 3)", "str"),
    "rotor_lag_offset": ("lag hinge offset e_zeta / R (default: the flap hinge offset); an equivalent hinge of an "
                         "elastic (hingeless / gimballed) blade", "float"),
    "rotor_lag_static_moment": ("static moment of the lagging part of one blade about the lag hinge [kg m] (with "
                                "rotor_lag_inertia; default: from the flap mass data, the mass outboard of the "
                                "lag hinge)", "float"),
    "rotor_lag_inertia": ("lag inertia of one blade about the lag hinge [kg m^2] (with rotor_lag_static_moment)",
                          "float"),
    "rotor_lag_spring": ("lag spring of each blade [N m/rad] (0 = free lag hinge: nu_zeta^2 = e S_zeta / I_zeta)",
                         "float"),
    "rotor_lag_frequency": ("rotating lag frequency nu_zeta [per rev] at the set rpm; sets the lag spring (instead "
                            "of rotor_lag_spring)", "float"),
    "rotor_lag_frequency_table": ("rotating lag frequency varying with the inflow ratio: pairs V / (Omega R), "
                                  "nu_zeta [per rev] (interpolated at each speed, constant beyond the ends; e.g. a "
                                  "blade whose bending frequency depends on the collective pitch); instead of "
                                  "rotor_lag_frequency", "list"),
    "rotor_lag_damping": ("damping ratio of the lag mode: of the rotating lag frequency nu Omega "
                          "(rotor_lag_damping_basis rotating, default) or of the nonrotating lag frequency "
                          "sqrt(k_zeta / I_zeta) (basis nonrotating)", "float"),
    "rotor_lag_damping_basis": ("what rotor_lag_damping is a fraction of: rotating (default: of the rotating lag "
                                "frequency nu Omega, so the viscous damper c = 2 zeta I nu Omega follows the rotor "
                                "speed) | nonrotating (of sqrt(k_zeta / I_zeta): a constant viscous damper c = 2 "
                                "zeta sqrt(k_zeta I_zeta), whose damping ratio of the rotating mode then falls "
                                "with the rotor speed: a rotor-speed sweep with a damper measured at rest)", "str"),
    "rotor_speed_dof": ("rotor speed perturbation: fixed (default, constant rpm) | free (free-wheeling / windmilling "
                        "hub: the rotor azimuth is a DOF without stiffness, no shaft-torque perturbation reaches the "
                        "support) | drivetrain (torsion spring / damper of the drive train between the hub and a "
                        "governed shaft)", "str"),
    "rotor_drive_stiffness": ("drive-train torsion stiffness hub to support [N m/rad] (rotor_speed_dof drivetrain)",
                              "float"),
    "rotor_drive_damping": ("drive-train torsion damping [N m s/rad] (rotor_speed_dof drivetrain)", "float"),
    # wing-mode mount (mode forward)
    "support": ("what carries the hub (mode forward): pylon (default: pitch / yaw springs about a pivot, the "
                "pylon_* keys) | wing_modes (the modes wing_modeN of a cantilever wing with a rigid pylon; the "
                "wing reference point (e.g. the tip elastic axis) lies pivot_distance behind the hub on the "
                "shaft)", "str"),
    "wing_pylon_mass": ("support wing_modes: mass of the rigid pylon / nacelle (without the rotor) [kg]", "float"),
    "wing_pylon_cg": ("support wing_modes: pylon c.g. from the wing reference point: dx, dy, dz [m]", "list"),
    "wing_pylon_inertia": ("support wing_modes: pylon inertias Ixx, Iyy, Izz about the wing reference point "
                           "[kg m^2] (without the rotor)", "list"),
    "wing_span": ("support wing_modes: wing semi-span to the reference point [m] for the quasi-steady strip "
                  "aerodynamics of the wing (0 = no wing aerodynamics)", "float"),
    "wing_chord": ("support wing_modes: wing chord [m] (constant)", "float"),
    "wing_lift_slope": ("support wing_modes: wing section lift slope [1/rad] (finite span: e.g. 2 pi A / (A + 2))",
                        "float"),
    "wing_cl0": ("support wing_modes: trim lift coefficient of the wing (steady lift rotated by the mode motion)",
                 "float"),
    "wing_cd0": ("support wing_modes: wing profile drag coefficient", "float"),
    "wing_ac_offset": ("support wing_modes: aerodynamic centre aft of the elastic axis, fraction of the chord "
                       "(negative = ahead)", "float"),
    "wing_bending_exponent": ("support wing_modes: spanwise shape (y / y_T)^n of the mode translations for the "
                              "wing strips", "float"),
    "wing_torsion_exponent": ("support wing_modes: spanwise shape (y / y_T)^n of the mode pitch rotation for the "
                              "wing strips", "float"),
    # pylon / mast
    "pivot_distance": ("distance L from the pivot to the hub along the shaft [m] (behind / below the hub)", "float"),
    "pivot_distance_yaw": ("distance of the yaw axis from the hub [m] if it differs from pivot_distance "
                           "(non-coincident pitch and yaw axes; default pivot_distance)", "float"),
    "pivot_distance_roll": ("distance of the roll axis from the hub [m] if it differs from pivot_distance "
                            "(default pivot_distance)", "float"),
    "pylon_pitch_stiffness": ("pitch spring about the pivot (y axis) [N m/rad]", "float"),
    "pylon_yaw_stiffness": ("yaw spring about the pivot (z axis) [N m/rad] (mode forward)", "float"),
    "pylon_roll_stiffness": ("roll spring about the pivot (x axis) [N m/rad] (mode upward)", "float"),
    "pylon_pitch_inertia": ("pitch inertia about the pivot [kg m^2] (incl. the rotor if rotor_mass = 0)", "float"),
    "pylon_yaw_inertia": ("yaw inertia about the pivot [kg m^2] (mode forward)", "float"),
    "pylon_roll_inertia": ("roll inertia about the pivot [kg m^2] (mode upward)", "float"),
    "pylon_damping": ("viscous damping ratio zeta of each pylon DOF (of the first DOF when pylon_yaw_damping / "
                      "pylon_roll_damping is given)", "float"),
    "pylon_yaw_damping": ("viscous damping ratio of the yaw DOF (mode forward; default pylon_damping)", "float"),
    "pylon_roll_damping": ("viscous damping ratio of the roll DOF (mode upward; default pylon_damping)", "float"),
    # flight / sweep (same meaning as in the other routes)
    "density": ("air density [kg/m^3] (overrides altitude)", "float"),
    "altitude": ("ISA altitude [m]", "float"),
    "velocities": ("speed sweep start, stop, count [m/s]", "list"),
    "velocity": ("speed at which the aerodynamic derivatives and roots are reported [m/s] "
                 "(default: the critical speed, else the sweep end)", "float"),
    "in_vacuo": ("no aerodynamics: the rotor blades and the wing strips carry no air loads (modes forward / upward: "
                 "gyroscopic, inertial and spring terms only, e.g. a ground-resonance or whirl test in vacuo); "
                 "density, altitude, the blade section aerodynamics, the thrust / collective trim and the wing "
                 "strip data are not used (default false)", "bool"),
    "weak_crossing_g": ("flutter identification: a branch whose |g| stays below this over the whole sweep is "
                        "reported as a weak crossing", "float"),
    "animation": ("write figures/anim_whirl.gif: the shaft-tip orbit of the critical mode (needs plots and "
                  "Pillow)", "bool"),
}

WHIRL_DEFAULTS: dict = {
    "plots": True, "verbose": True, "animation": False,
    "density": 1.225, "velocities": [10.0, 200.0, 96], "in_vacuo": False,
    "rotor_blades": 3, "rotor_radius": 3.81, "rotor_chord": 0.356, "rotor_root_cutout": 0.15,
    "rotor_lift_slope": 6.2832, "rotor_cd0": 0.01, "rotor_cl_max": 1.6, "rotor_twist_deg": -25.0,
    "rotor_rpm": 565.0, "rotor_polar_inertia": 1000.0, "rotor_mass": 0.0, "rotor_inflow": "momentum",
    "rotor_aero": "blade_element", "rotor_sound_speed": 340.29,
    "rotor_n_radial": 16, "rotor_n_azimuth": 36, "rotor_tip_end": 1.0,
    "rotor_flap": "rigid", "rotor_flap_offset": 0.0, "rotor_blade_mass": 0.0, "rotor_blade_static_moment": 0.0,
    "rotor_blade_inertia": 0.0, "rotor_flap_spring": 0.0, "rotor_flap_damping": 0.0, "rotor_delta3_deg": 0.0,
    "pivot_distance": 1.3, "pylon_pitch_stiffness": 8.9e5, "pylon_yaw_stiffness": 1.2e6,
    "pylon_roll_stiffness": 1.2e6, "pylon_pitch_inertia": 2500.0, "pylon_yaw_inertia": 2500.0,
    "pylon_roll_inertia": 2500.0, "pylon_damping": 0.01,
    "rotor_lag": "none", "rotor_lag_damping": 0.0, "rotor_lag_damping_basis": "rotating", "rotor_speed_dof": "fixed", "rotor_drive_stiffness": 0.0,
    "rotor_drive_damping": 0.0, "support": "pylon", "wing_pylon_mass": 0.0, "wing_span": 0.0,
    "wing_lift_slope": 6.2832, "wing_cl0": 0.0, "wing_cd0": 0.0, "wing_ac_offset": 0.0,
    "wing_bending_exponent": 2.0, "wing_torsion_exponent": 1.0,
}

# Applied by the route (and logged to summary["defaults"]) only when none of rotor_thrust, rotor_torque and
# collective_deg is given:
# zero-thrust propeller in airplane mode, a lifting rotor (about 3 t) in edgewise flight.
WHIRL_MODE_DEFAULTS: dict[str, dict] = {
    "forward": {"rotor_thrust": 0.0},
    "upward": {"rotor_thrust": 29000.0},
}

WHIRL_REQUIRED: dict[str, tuple[str, ...]] = {"forward": (), "upward": (), "airframe": ()}

WHIRL_MODE_KEYS: dict[str, tuple[str, ...]] = {
    "pylon_yaw_stiffness": ("forward",), "pylon_yaw_inertia": ("forward",),
    "pylon_roll_stiffness": ("upward",), "pylon_roll_inertia": ("upward",),
    # rigid-pivot pylon of modes forward / upward (mode airframe: rotorN on structural nodes, mount=...)
    "pivot_distance": ("forward", "upward"), "pylon_pitch_stiffness": ("forward", "upward"),
    "pylon_pitch_inertia": ("forward", "upward"), "pylon_damping": ("forward", "upward"),
    "animation": ("forward", "upward"),
    "pivot_distance_yaw": ("forward",), "pylon_yaw_damping": ("forward",),
    "pivot_distance_roll": ("upward",), "pylon_roll_damping": ("upward",),
    **{k: ("forward", "upward") for k in (
        "rotor_flap", "rotor_flap_offset", "rotor_blade_mass", "rotor_blade_static_moment", "rotor_blade_inertia",
        "rotor_flap_spring", "rotor_flap_damping", "rotor_delta3_deg", "rotor_tip_end", "rotor_twist_table",
        "rotor_lag", "rotor_lag_offset", "rotor_lag_static_moment", "rotor_lag_inertia", "rotor_lag_spring",
        "rotor_lag_frequency", "rotor_lag_frequency_table", "rotor_lag_damping", "rotor_lag_damping_basis",
        "rotor_speed_dof", "rotor_drive_stiffness", "rotor_drive_damping")},
    "in_vacuo": ("forward", "upward"),
    **{k: ("forward",) for k in (
        "support", "wing_pylon_mass", "wing_pylon_cg", "wing_pylon_inertia", "wing_span", "wing_chord",
        "wing_lift_slope", "wing_cl0", "wing_cd0", "wing_ac_offset", "wing_bending_exponent",
        "wing_torsion_exponent")},
}

# ----------------------------------------------------------------- wing-mode mount (support wing_modes)
WING_FIELDS = ("name", "mass", "stiffness", "frequency", "damping", "zeta", "translation", "rotation")
WING_FORMAT = ("field=value ... [fields: mass= generalised mass [kg or kg m^2 per unit q]; stiffness= generalised "
               "stiffness (or frequency= uncoupled frequency [Hz]); damping= viscous damping [stiffness units x s] "
               "or zeta= damping ratio (frequency= and zeta= refer to mass= alone, without the pylon and rotor); "
               "translation=dx,dy,dz [m] and rotation=rx,ry,rz [rad] of the wing reference "
               "point per unit modal coordinate (default 0); name=label]")
WING_INDEXED = {"wing_mode": (re.compile(r"^wing_mode(\d+)$"), WING_FORMAT)}


def wing_mode_spec(value, key: str = "wing_mode") -> dict:
    """Checked fields of one ``wing_modeN`` value: name, mass, stiffness, damping (viscous), translation, rotation;
    raises ValueError with an actionable message."""
    from .transient_spec import _floats, _one, parse_fields
    f = parse_fields(value)
    bad = [k for k in f if k not in WING_FIELDS]
    if bad:
        raise ValueError(f"unknown field(s) {', '.join(bad)}; fields: {', '.join(WING_FIELDS)}")
    if "mass" not in f:
        raise ValueError("mass= (generalised mass) is needed")
    out = {"name": _one(f, "name") if "name" in f else key}
    m = _floats(f, "mass", 1)[0]
    if not m > 0:
        raise ValueError(f"mass must be positive (got {m:g})")
    if ("stiffness" in f) == ("frequency" in f):
        raise ValueError("give stiffness= (generalised stiffness) or frequency= (uncoupled frequency [Hz]), one of "
                         "them")
    if "stiffness" in f:
        k = _floats(f, "stiffness", 1)[0]
    else:
        k = m * (2.0 * math.pi * _floats(f, "frequency", 1)[0]) ** 2
    if k < 0:
        raise ValueError(f"stiffness must not be negative (got {k:g})")
    if "damping" in f and "zeta" in f:
        raise ValueError("give damping= (viscous) or zeta= (damping ratio), not both")
    if "zeta" in f:
        c = 2.0 * _floats(f, "zeta", 1)[0] * math.sqrt(k * m)
    else:
        c = _floats(f, "damping", 1)[0] if "damping" in f else 0.0
    if c < 0:
        raise ValueError("damping must not be negative")
    out.update(mass=m, stiffness=k, damping=c, translation=_vec3(f, "translation", (0.0, 0.0, 0.0)),
               rotation=_vec3(f, "rotation", (0.0, 0.0, 0.0)))
    if not any(out["translation"]) and not any(out["rotation"]):
        raise ValueError("the mode does not move the reference point: give translation= and / or rotation=")
    return out


def wing_mode_specs(vals: dict) -> list[dict]:
    """All wing_modeN of a config, in number order (ValueError names the key)."""
    rx = WING_INDEXED["wing_mode"][0]
    out = []
    for k in sorted((k for k in vals if rx.match(k)), key=lambda k: int(rx.match(k).group(1))):
        try:
            out.append(dict(wing_mode_spec(vals[k], k), key=k))
        except ValueError as exc:
            raise ValueError(f"{k}: {exc}") from None
    return out


def uses_coupled_model(vals: dict) -> bool:
    """True when the config needs :class:`flaap.whirl_coupled.CoupledWhirlModel` (lag, rotor speed DOF or wing
    modes); otherwise the route runs the original :class:`flaap.whirl.WhirlModel` unchanged."""
    return (str(vals.get("rotor_lag", "none")).lower() != "none"
            or str(vals.get("rotor_speed_dof", "fixed")).lower() != "fixed"
            or str(vals.get("support", "pylon")).lower() != "pylon")

# ----------------------------------------------------------------- mode airframe
ROTOR_FIELDS = ("name", "node", "at", "axis", "hub", "pivot", "radius", "blades", "chord", "root_cutout", "twist",
                "lift_slope", "cd0", "cl_max", "rpm", "polar_inertia", "diametral_inertia", "mass", "in_model",
                "thrust", "torque", "collective", "inflow", "mount", "mount_inertia", "mount_damping", "nacelle_mass",
                "nacelle_cg", "n_radial", "n_azimuth", "aero", "lift_slope_correction", "compressibility",
                "sound_speed", "unsteady")
ROTOR_FORMAT = ("field=value ... [fields: node=ID | at=x,y,z (nearest structural node); axis=dx,dy,dz (thrust / "
                "shaft axis, default -1,0,0 = flight direction); hub=dx,dy,dz (hub offset from the node [m], default "
                "0); radius, blades, chord, root_cutout, twist [deg], lift_slope, cd0, cl_max, n_radial, n_azimuth; "
                "rpm (sign = sense of rotation about axis); polar_inertia I_p [kg m^2]; in_model=true|false (rotor "
                "mass / inertia already in the structural model, default true without a mount); mass [kg] and "
                "diametral_inertia I_d [kg m^2, default I_p/2] when in_model=false; thrust=N (trim, default "
                "rotor_thrust, else rotor_torque, else 0 = zero thrust, which is not windmilling) | torque=N m (trim "
                "to the shaft torque; torque=0 = windmilling) | collective=deg; inflow=momentum|frozen|none; section "
                "aerodynamics aero=blade_element|houbolt_reed|theodorsen_lag, lift_slope_correction=none|aspect_ratio|"
                "<factor>, compressibility=none|prandtl_glauert, sound_speed [m/s], unsteady=quasi_steady|theodorsen|"
                "theodorsen_phase (meaning as the rotor_aero ... rotor_unsteady keys); nacelle mount "
                "(relative tilt DOFs about the pivot): mount=k_pitch,k_yaw [N m/rad], pivot=dx,dy,dz (from the "
                "node, default 0), mount_inertia=I_pitch,I_yaw[,I_axial] (nacelle without rotor, about the pivot), "
                "mount_damping=zeta (default 0.01), nacelle_mass=m, nacelle_cg=dx,dy,dz (from the pivot); name=label]"
                "; fields not given take the rotor_* keys")
ROTOR_INDEXED = {"rotor": (re.compile(r"^rotor(\d+)$"), ROTOR_FORMAT)}

AIRFRAME_KEYS: dict[str, tuple[str, str]] = {
    "whirl_coupling": ("airframe: full (wing GAF + rotor aero + gyroscopics, default) | rotor_aero_only (no wing "
                       "GAF) | wing_aero_only (no rotor aerodynamics) | compare (all three)", "str"),
    "rpm_range": ("rotor speed sweep at the speed `velocity`: |rpm| start, stop, count (the sense of rotation of "
                  "rotor_rpm / of each rotor is kept). Modes forward / upward: replaces the speed sweep "
                  "`velocities` (without `velocity` the flight speed is 0: hover / ground resonance): the roots of the "
                  "fixed-system modes (frequency, decay rate) over the rotor speed, tracked by mode shape, with "
                  "the first rpm of instability; rotor_rpm is not used, a rotor_lag_frequency (per rev) is turned "
                  "into a lag spring at rotor_rpm and kept. Mode airframe: rotors with different rpm are scaled "
                  "together", "list"),
    "map_scales": ("airframe: stability map over the nacelle mount stiffness: scale factor start, stop, count "
                   "(log-spaced) on k_pitch and on k_yaw of every mount (or on the stiffness of map_modes)", "list"),
    "map_modes": ("airframe: two structural mode numbers (1-based) whose stiffness map_scales scales when no rotor "
                  "has a mount (e.g. the nacelle pitch and yaw modes of the modal model)", "list"),
    "rotor_mirror_sense": ("airframe, half model (symmetry symmetric / antisymmetric): the mirrored rotor turns in "
                           "the opposite sense (default, exact mirror image) or the same sense (averaged over both "
                           "senses: gyroscopic couples cancel; a full-span model is exact)", "str"),
}
AIRFRAME_DEFAULTS: dict = {"whirl_coupling": "full", "rotor_mirror_sense": "opposite"}
COUPLING_CHOICES = ("full", "rotor_aero_only", "wing_aero_only", "compare")
MIRROR_CHOICES = ("opposite", "same")
WHIRL_MODE_KEYS.update({k: ("airframe",) for k in AIRFRAME_KEYS})
WHIRL_MODE_KEYS["rpm_range"] = ("forward", "upward", "airframe")        # forward / upward: ground-resonance sweep

# rotorN field -> rotor_* key giving its default
_FIELD_KEY = {"radius": "rotor_radius", "blades": "rotor_blades", "chord": "rotor_chord",
              "root_cutout": "rotor_root_cutout", "twist": "rotor_twist_deg", "lift_slope": "rotor_lift_slope",
              "cd0": "rotor_cd0", "cl_max": "rotor_cl_max", "rpm": "rotor_rpm", "polar_inertia": "rotor_polar_inertia",
              "mass": "rotor_mass", "inflow": "rotor_inflow", "n_radial": "rotor_n_radial",
              "n_azimuth": "rotor_n_azimuth"}


def _vec3(f, k, default):
    from .transient_spec import _floats
    return _floats(f, k, 3, "three (dx, dy, dz)") if k in f else list(default)


def rotor_spec(value, key: str = "rotor", vals: dict | None = None) -> dict:
    """Checked fields of one ``rotorN`` value (fields not given take the rotor_* keys / WHIRL_DEFAULTS);
    raises ValueError with an actionable message."""
    from .transient_spec import _floats, _one, _where, parse_fields
    f = parse_fields(value)
    bad = [k for k in f if k not in ROTOR_FIELDS]
    if bad:
        raise ValueError(f"unknown field(s) {', '.join(bad)}; fields: {', '.join(ROTOR_FIELDS)}")
    d = dict(WHIRL_DEFAULTS, **AIRFRAME_DEFAULTS)
    d.update({k: v for k, v in (vals or {}).items() if v is not None})
    out: dict = {"name": _one(f, "name") if "name" in f else key}
    _where(f, out, "rotor")
    out["axis"] = _vec3(f, "axis", (-1.0, 0.0, 0.0))
    if not any(out["axis"]):
        raise ValueError("axis must not be the zero vector")
    out["hub"] = _vec3(f, "hub", (0.0, 0.0, 0.0))
    out["pivot"] = _vec3(f, "pivot", (0.0, 0.0, 0.0))
    for fld, k in _FIELD_KEY.items():
        if fld == "inflow":
            out[fld] = (_one(f, fld) if fld in f else str(d[k])).lower()
            if out[fld] not in INFLOW_CHOICES:
                raise ValueError(f"inflow={out[fld]}: use one of {', '.join(INFLOW_CHOICES)}")
            continue
        x = _floats(f, fld, 1)[0] if fld in f else float(d[k])
        if fld in ("blades", "n_radial", "n_azimuth"):
            if x != int(x):
                raise ValueError(f"{fld} must be an integer (got {x:g})")
            x = int(x)
        out[fld] = x
    for fld in ("radius", "chord", "lift_slope", "cl_max", "n_radial", "n_azimuth"):
        if not out[fld] > 0:
            raise ValueError(f"{fld} must be positive (got {out[fld]:g})")
    for fld in ("cd0", "polar_inertia", "mass"):
        if out[fld] < 0:
            raise ValueError(f"{fld} must not be negative (got {out[fld]:g})")
    if out["blades"] < 2:
        raise ValueError(f"blades={out['blades']}: whirl flutter needs at least 2 blades")
    if not 0.0 <= out["root_cutout"] < 0.9:
        raise ValueError(f"root_cutout {out['root_cutout']:g} must be a fraction of R in [0, 0.9)")
    out.update(aero_options(_one(f, "aero") if "aero" in f else d.get("rotor_aero"),
                            _one(f, "lift_slope_correction") if "lift_slope_correction" in f
                            else d.get("rotor_lift_slope_correction"),
                            _one(f, "compressibility") if "compressibility" in f else d.get("rotor_compressibility"),
                            _one(f, "unsteady") if "unsteady" in f else d.get("rotor_unsteady"),
                            _floats(f, "sound_speed", 1)[0] if "sound_speed" in f else d.get("rotor_sound_speed")))
    out["diametral_inertia"] = _floats(f, "diametral_inertia", 1)[0] if "diametral_inertia" in f else None
    if out["diametral_inertia"] is not None and out["diametral_inertia"] < 0:
        raise ValueError("diametral_inertia must not be negative")
    if sum(k in f for k in ("thrust", "torque", "collective")) > 1:
        raise ValueError("give one of thrust=N (trimmed collective), torque=N m (trimmed collective) or "
                         "collective=deg (fixed), not several")
    vv = vals or {}
    out["torque"] = None
    if "collective" in f:
        out["thrust"], out["collective_deg"] = None, _floats(f, "collective", 1)[0]
    elif "thrust" in f:
        out["thrust"], out["collective_deg"] = _floats(f, "thrust", 1)[0], None
    elif "torque" in f:
        out["thrust"], out["collective_deg"], out["torque"] = None, None, _floats(f, "torque", 1)[0]
    elif vv.get("rotor_thrust") is None and vv.get("rotor_torque") is not None:
        out["thrust"], out["collective_deg"], out["torque"] = None, None, float(vv["rotor_torque"])
    elif vv.get("collective_deg") is not None and vv.get("rotor_thrust") is None:
        out["thrust"], out["collective_deg"] = None, float(vals["collective_deg"])
    else:
        out["thrust"], out["collective_deg"] = float(d.get("rotor_thrust") or 0.0), None
    out["mount"] = _floats(f, "mount", 2, "two (k_pitch, k_yaw)") if "mount" in f else None
    if out["mount"] is not None and min(out["mount"]) <= 0:
        raise ValueError("mount stiffnesses k_pitch, k_yaw must be positive")
    if "in_model" in f:
        b = _one(f, "in_model").lower()
        if b not in ("true", "false"):
            raise ValueError("in_model=true or in_model=false")
        out["in_model"] = b == "true"
    else:
        out["in_model"] = out["mount"] is None
    if out["mount"] is not None and out["in_model"]:
        raise ValueError("a rotor on a mount (own tilt DOFs) cannot be in the structural model: use "
                         "in_model=false with mass= (and the nacelle via nacelle_mass / mount_inertia)")
    mi = _floats(f, "mount_inertia", (2, 3), "two or three (I_pitch, I_yaw[, I_axial])")         if "mount_inertia" in f else [0.0, 0.0, 0.0]
    if min(mi) < 0:
        raise ValueError("mount_inertia must not be negative")
    out["mount_inertia"] = (mi + [0.0])[:3]
    out["mount_damping"] = _floats(f, "mount_damping", 1)[0] if "mount_damping" in f else 0.01
    if out["mount_damping"] < 0:
        raise ValueError("mount_damping must not be negative")
    out["nacelle_mass"] = _floats(f, "nacelle_mass", 1)[0] if "nacelle_mass" in f else 0.0
    if out["nacelle_mass"] < 0:
        raise ValueError("nacelle_mass must not be negative")
    out["nacelle_cg"] = _vec3(f, "nacelle_cg", (0.0, 0.0, 0.0))
    if out["mount"] is None and any(k in f for k in ("pivot", "mount_inertia", "mount_damping", "nacelle_mass",
                                                     "nacelle_cg")):
        raise ValueError("pivot / mount_inertia / mount_damping / nacelle_mass / nacelle_cg belong to a mount: "
                         "give mount=k_pitch,k_yaw")
    return out


def rotor_specs(vals: dict) -> list[dict]:
    """All rotorN of a config, in number order (ValueError names the key)."""
    rx = ROTOR_INDEXED["rotor"][0]
    out = []
    for k in sorted((k for k in vals if rx.match(k)), key=lambda k: int(rx.match(k).group(1))):
        try:
            out.append(dict(rotor_spec(vals[k], k, vals), key=k))
        except ValueError as exc:
            raise ValueError(f"{k}: {exc}") from None
    return out

WHIRL_ESSENTIAL: dict[str, tuple[str, ...]] = {
    "forward": ("rotor_radius", "rotor_rpm", "rotor_polar_inertia", "rotor_flap", "rotor_thrust", "pivot_distance",
                "pylon_pitch_stiffness", "pylon_yaw_stiffness", "pylon_pitch_inertia", "pylon_yaw_inertia",
                "velocities"),
    "upward": ("rotor_radius", "rotor_rpm", "rotor_polar_inertia", "rotor_flap", "rotor_thrust", "pivot_distance",
               "pylon_pitch_stiffness", "pylon_roll_stiffness", "pylon_pitch_inertia", "pylon_roll_inertia",
               "velocities"),
    "airframe": ("structure", "nmodes", "symmetry", "mach", "density", "velocities", "whirl_coupling",
                 "rotor_radius", "rotor_rpm", "rotor_polar_inertia", "rotor_thrust", "velocity", "rpm_range",
                 "map_scales"),
}

_POSITIVE = ("rotor_radius", "rotor_chord", "rotor_lift_slope", "rotor_cl_max", "rotor_n_radial", "rotor_n_azimuth",
             "pivot_distance", "pivot_distance_yaw", "pivot_distance_roll", "rotor_tip_end", "pylon_pitch_stiffness", "pylon_yaw_stiffness", "pylon_roll_stiffness",
             "pylon_pitch_inertia", "pylon_yaw_inertia", "pylon_roll_inertia")
_NON_NEGATIVE = ("rotor_cd0", "rotor_polar_inertia", "rotor_mass", "pylon_damping", "pylon_yaw_damping",
                 "pylon_roll_damping", "rotor_flap_offset", "rotor_blade_mass", "rotor_blade_static_moment",
                 "rotor_blade_inertia", "rotor_flap_spring", "rotor_flap_damping")
INFLOW_CHOICES = ("momentum", "frozen", "none")
FLAP_CHOICES = ("rigid", "hinged", "gimballed")
AERO_CHOICES = ("blade_element", "houbolt_reed", "theodorsen_lag")
AERO_PRESETS = {"blade_element": {}, "houbolt_reed": {"lift_slope_correction": "aspect_ratio"},
                "theodorsen_lag": {"unsteady": "theodorsen"}}
# deprecated preset names -> the preset that does what the name suggested it did not: ``ribner`` only sets a
# Theodorsen lift lag on the blade-element model, it is not Ribner's propeller-derivative theory (NACA Rep. 820)
AERO_ALIASES = {"ribner": "theodorsen_lag"}
COMPRESSIBILITY_CHOICES = ("none", "prandtl_glauert")
UNSTEADY_CHOICES = ("quasi_steady", "theodorsen", "theodorsen_phase")


def aero_options(aero=None, lift_slope_correction=None, compressibility=None, unsteady=None, sound_speed=None) -> dict:
    """Checked section-aerodynamics options of a rotor (flaap.whirl.Rotor fields): the ``aero`` preset first, the
    explicit values override it; None = not given.  Raises ValueError with an actionable message."""
    aero = "blade_element" if aero is None else str(aero).strip().lower()
    if aero in AERO_ALIASES:
        from ..notices import warn
        warn(f"aero preset {aero!r} is deprecated and was renamed {AERO_ALIASES[aero]!r}: it only sets "
             f"rotor_unsteady theodorsen (a Theodorsen lift lag on the blade-element strip theory), it is not "
             f"Ribner's propeller-derivative theory; {aero!r} still works as an alias", notice=True, stacklevel=2)
        aero = AERO_ALIASES[aero]
    if aero not in AERO_CHOICES:
        raise ValueError(f"aero {aero!r}: use one of {', '.join(AERO_CHOICES)} (deprecated alias: "
                         f"{', '.join(AERO_ALIASES)})")
    out = {"lift_slope_correction": "none", "compressibility": "none", "unsteady": "quasi_steady",
           "sound_speed": 340.29}
    out.update(AERO_PRESETS[aero])
    if lift_slope_correction is not None:
        out["lift_slope_correction"] = lift_slope_correction
    if compressibility is not None:
        out["compressibility"] = str(compressibility).strip().lower()
    if unsteady is not None:
        out["unsteady"] = str(unsteady).strip().lower()
    if sound_speed is not None:
        out["sound_speed"] = float(sound_speed)
    c = out["lift_slope_correction"]
    if isinstance(c, (list, tuple)):
        raise ValueError(f"lift_slope_correction {', '.join(map(str, c))}: give one value (none, aspect_ratio or a "
                         "positive number)")
    if isinstance(c, str):
        c = c.strip().lower()
        if c not in ("none", "aspect_ratio"):
            try:
                c = float(c)
            except ValueError:
                raise ValueError(f"lift_slope_correction {c!r}: use none, aspect_ratio or a positive number") from None
    if not isinstance(c, str) and not (math.isfinite(float(c)) and float(c) > 0):
        raise ValueError(f"lift_slope_correction {c!r}: the factor must be positive")
    out["lift_slope_correction"] = c
    if out["compressibility"] not in COMPRESSIBILITY_CHOICES:
        raise ValueError(f"compressibility {out['compressibility']!r}: use one of "
                         f"{', '.join(COMPRESSIBILITY_CHOICES)}")
    if out["unsteady"] not in UNSTEADY_CHOICES:
        raise ValueError(f"unsteady {out['unsteady']!r}: use one of {', '.join(UNSTEADY_CHOICES)}")
    if not out["sound_speed"] > 0:
        raise ValueError("sound_speed must be positive")
    return out


def rotor_aero_from_values(vals: dict) -> dict:
    """:func:`aero_options` of the rotor_aero / rotor_lift_slope_correction / ... keys of a resolved config."""
    return aero_options(vals.get("rotor_aero"), vals.get("rotor_lift_slope_correction"),
                        vals.get("rotor_compressibility"), vals.get("rotor_unsteady"), vals.get("rotor_sound_speed"))


def _isnum(x) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool)


def whirl_rules(pc, vals: dict, rep) -> None:
    """Route-specific checks (density / velocity positivity and the velocities triple are common validators)."""
    def add(code, sev, msg, key, hint=None, strict=False):
        rep.add(code, sev, msg, field_name=key, location=pc.location(key), hint=hint, promote_in_strict=strict)

    for k in _POSITIVE:
        if k in vals and _isnum(vals[k]) and vals[k] <= 0:
            add("CFG-VALUE-002", Severity.ERROR, f"{k} must be positive (got {vals[k]}).", k)
    for k in _NON_NEGATIVE:
        if k in vals and _isnum(vals[k]) and vals[k] < 0:
            add("CFG-WHIRL-001", Severity.ERROR, f"{k} must not be negative (got {vals[k]}).", k)

    nb = vals.get("rotor_blades")
    if _isnum(nb):
        if nb < 2:
            add("CFG-WHIRL-002", Severity.ERROR, f"rotor_blades {nb}: whirl flutter needs at least 2 blades.",
                "rotor_blades")
        elif nb == 2:
            add("CFG-WHIRL-002", Severity.WARNING, "A two-bladed rotor is not isotropic: its hub loads are periodic "
                "even in axial flow and the azimuth-averaged (constant-coefficient) model is approximate.",
                "rotor_blades", hint="use rotor_blades >= 3 or treat the result as indicative", strict=True)

    try:
        rotor_aero_from_values(vals)
    except ValueError as exc:
        add("CFG-WHIRL-020", Severity.ERROR, f"rotor aerodynamics: {exc}.", "rotor_aero")

    cut = vals.get("rotor_root_cutout")
    if _isnum(cut) and not 0.0 <= cut < 0.9:
        add("CFG-WHIRL-003", Severity.ERROR, f"rotor_root_cutout {cut} must be a fraction of R in [0, 0.9).",
            "rotor_root_cutout")
    _flap_rules(vals, add, pc)
    if vals.get("mode") != "airframe":
        _coupled_rules(pc, vals, add)

    if "rotor_torque" in pc.values and "rotor_thrust" in pc.values:
        add("CFG-WHIRL-021", Severity.ERROR, "Both rotor_thrust and rotor_torque given: the collective can be "
            "trimmed to one target only.", "rotor_torque",
            hint="remove the rotor_thrust line   # or the rotor_torque line")
    elif "rotor_torque" in pc.values and "collective_deg" in pc.values:
        add("CFG-WHIRL-005", Severity.WARNING, "Both rotor_torque and collective_deg given; the collective is "
            "trimmed to rotor_torque and collective_deg is ignored.", "collective_deg", strict=True)

    rpm = vals.get("rotor_rpm")
    if vals.get("mode") == "airframe":
        _airframe_rules(pc, vals, add)
        return
    if _isnum(rpm) and rpm == 0:
        add("CFG-WHIRL-004", Severity.ERROR, "rotor_rpm is 0: a stopped rotor has no whirl flutter "
            "(no gyroscopic coupling, no blade-element loads in this model).", "rotor_rpm")
    rr = vals.get("rpm_range")
    if rr is not None:
        _rpm_sweep_rules(pc, vals, add)
    if vals.get("in_vacuo") is True:                    # the keys that only the air loads and the thrust trim read
        unread = [k for k, c in W.ROUTE_SHOWN_WHEN["whirl"].items() if c.get("in_vacuo") == [False] and k in pc.values]
        if unread:
            add("CFG-KEY-003", Severity.WARNING, f"{', '.join(unread)}: not read with in_vacuo true (no aerodynamic "
                "loads).", unread[0], strict=True)

    inflow = vals.get("rotor_inflow")
    if inflow is not None and str(inflow).lower() not in INFLOW_CHOICES:
        add("CFG-VALUE-001", Severity.ERROR, W.choice_message("rotor_inflow", inflow, INFLOW_CHOICES),
            "rotor_inflow", hint="rotor_inflow momentum")

    if "rotor_thrust" in pc.values and "collective_deg" in pc.values and "rotor_torque" not in pc.values:
        add("CFG-WHIRL-005", Severity.WARNING, "Both rotor_thrust and collective_deg given; the collective is "
            "trimmed to rotor_thrust and collective_deg is ignored.", "collective_deg", strict=True)

    # advance ratio / tip Mach over the sweep
    R, vel = vals.get("rotor_radius"), vals.get("velocities")
    if rr is not None:                                 # rpm_range: the speed is `velocity`, the rpm the range
        vel = [vals.get("velocity") or 0.0] * 3
        rpm = max(abs(float(rr[0])), abs(float(rr[1]))) if _range(rr) else rpm
    if _isnum(rpm) and rpm != 0 and _isnum(R) and R > 0 and isinstance(vel, list) and len(vel) == 3 \
            and all(_isnum(t) for t in vel):
        vt = abs(rpm) * 2.0 * math.pi / 60.0 * R
        vmax = max(abs(float(vel[0])), abs(float(vel[1])))
        if vals.get("mode") == "upward" and vmax / vt > 0.5:
            add("CFG-WHIRL-006", Severity.NOTICE, f"Advance ratio up to mu = {vmax / vt:.2f} in edgewise flight: "
                "beyond mu ~ 0.5 the constant-coefficient (azimuth-averaged) model and uniform inflow degrade.",
                "velocities" if "velocities" in pc.values else "rotor_rpm")
        mt = math.hypot(vt, vmax) / 340.3
        if mt > 0.9:
            add("CFG-WHIRL-007", Severity.NOTICE, f"Helical tip Mach number up to {mt:.2f}: the blade-element model "
                "is incompressible (no Prandtl-Glauert or drag rise).", "rotor_rpm")

    if vals.get("mode") == "forward" and _isnum(rpm) and _isnum(vals.get("rotor_thrust")) \
            and vals.get("rotor_thrust", 0) < 0:
        add("CFG-WHIRL-008", Severity.NOTICE, "Negative rotor_thrust: the propeller is trimmed to a "
            "drag-producing (windmilling-side) state.", "rotor_thrust")


def _rpm_sweep_rules(pc, vals: dict, add) -> None:
    """rpm_range of mode forward / upward: the rotor speed sweep at the speed ``velocity`` (default 0)."""
    rr = vals.get("rpm_range")
    if not _range(rr) or min(float(rr[0]), float(rr[1])) <= 0 or int(rr[2]) < 2 or float(rr[2]) != int(rr[2]):
        add("CFG-WHIRL-014", Severity.ERROR, f"rpm_range needs |rpm| start, stop (> 0), count (an integer >= 2); "
            f"got {rr}.", "rpm_range", hint="rpm_range 250, 1000, 76")
        return
    if "rotor_rpm" in pc.values:
        add("CFG-WHIRL-051", Severity.NOTICE, "rpm_range sweeps the rotor speed: rotor_rpm gives only the sense of "
            "rotation (its sign) and the speed at which rotor_lag_frequency is turned into a lag spring.", "rotor_rpm")
    if "velocities" in pc.values:
        add("CFG-WHIRL-051", Severity.NOTICE, "rpm_range replaces the speed sweep: velocities is not used (the "
            "sweep is made at velocity, default 0 = hover).", "velocities")
    v = vals.get("velocity")
    if _isnum(v) and float(v) < 0:
        add("CFG-WHIRL-051", Severity.ERROR, f"velocity {v} must not be negative with rpm_range.", "velocity")


def _flap_rules(vals: dict, add, pc=None) -> None:
    """Flapping-blade keys (rotor_flap hinged / gimballed): consistency of the blade data."""
    flap = vals.get("rotor_flap")
    if flap is None:
        return
    if str(flap).lower() not in FLAP_CHOICES:
        add("CFG-VALUE-001", Severity.ERROR, W.choice_message("rotor_flap", flap, FLAP_CHOICES), "rotor_flap",
            hint="rotor_flap hinged")
        return
    tip, cut = vals.get("rotor_tip_end"), vals.get("rotor_root_cutout")
    if _isnum(tip) and _isnum(cut) and not cut < tip <= 1.0:
        add("CFG-WHIRL-030", Severity.ERROR, f"rotor_tip_end {tip} must lie in (rotor_root_cutout, 1].",
            "rotor_tip_end")
    if str(flap).lower() == "rigid":
        return
    nb = vals.get("rotor_blades")
    if _isnum(nb) and nb < 3:
        add("CFG-WHIRL-031", Severity.ERROR, f"rotor_flap {flap} needs rotor_blades >= 3 (the multiblade "
            "coordinates of an isotropic rotor).", "rotor_blades")
    m, S, I = (vals.get(k) for k in ("rotor_blade_mass", "rotor_blade_static_moment", "rotor_blade_inertia"))
    if not (_isnum(m) and m > 0 and _isnum(I) and I > 0):
        add("CFG-WHIRL-032", Severity.ERROR, f"rotor_flap {flap}: give rotor_blade_mass > 0 and rotor_blade_inertia "
            "> 0 (about the flap hinge).", "rotor_blade_inertia")
    elif _isnum(S) and S * S > m * I * (1 + 1e-9):
        add("CFG-WHIRL-033", Severity.ERROR, f"rotor_blade_static_moment {S:g}: S^2 must not exceed "
            f"rotor_blade_mass * rotor_blade_inertia ({m * I:g}); check the units and the reference point (the "
            "hinge).", "rotor_blade_static_moment")
    off, R = vals.get("rotor_flap_offset"), vals.get("rotor_radius")
    if str(flap).lower() == "hinged" and _isnum(off) and _isnum(cut) and off > cut * (1 + 1e-9) \
            and vals.get("in_vacuo") is not True:           # in vacuo the lifting blade is not used
        add("CFG-WHIRL-034", Severity.ERROR, f"rotor_flap_offset {off:g} is larger than rotor_root_cutout {cut:g}: "
            "the lifting blade must start outboard of the hinge.", "rotor_flap_offset")
    if str(flap).lower() == "gimballed" and _isnum(off) and off != 0:
        add("CFG-WHIRL-035", Severity.WARNING, "rotor_flap_offset is ignored for a gimballed rotor (hinge at the "
            "shaft axis).", "rotor_flap_offset", strict=True)
    d3 = vals.get("rotor_delta3_deg")
    if _isnum(d3) and abs(d3) >= 89.0:
        add("CFG-WHIRL-036", Severity.ERROR, f"rotor_delta3_deg {d3:g} must be within +-89 deg.", "rotor_delta3_deg")
    if pc is not None and "rotor_polar_inertia" not in pc.values:
        add("CFG-WHIRL-038", Severity.WARNING, "rotor_polar_inertia is not given: with flapping blades it is the "
            f"polar inertia of the non-blade rotor (hub), but the default {WHIRL_DEFAULTS['rotor_polar_inertia']:g} "
            "kg m^2 is that of a large rigid rotor.", "rotor_polar_inertia", hint="rotor_polar_inertia 0", strict=True)
    if vals.get("rotor_mass", 0) and _isnum(vals.get("rotor_mass")) and vals.get("rotor_mass") > 0:
        add("CFG-WHIRL-037", Severity.NOTICE, "With flapping blades rotor_mass and rotor_polar_inertia describe the "
            "non-blade rotor (hub): the blades are added from the blade data.", "rotor_mass")


LAG_CHOICES = ("none", "hinged")
LAG_DAMPING_BASIS_CHOICES = ("rotating", "nonrotating")
SPEED_CHOICES = ("fixed", "free", "drivetrain")
SUPPORT_CHOICES = ("pylon", "wing_modes")
_LAG_DATA = ("rotor_lag_offset", "rotor_lag_static_moment", "rotor_lag_inertia", "rotor_lag_spring",
             "rotor_lag_frequency", "rotor_lag_frequency_table", "rotor_lag_damping", "rotor_lag_damping_basis")
_WING_DATA = ("wing_pylon_mass", "wing_pylon_cg", "wing_pylon_inertia", "wing_span", "wing_chord", "wing_lift_slope",
              "wing_cl0", "wing_cd0", "wing_ac_offset", "wing_bending_exponent", "wing_torsion_exponent")


def _pairs(x, what):
    """((a, b), ...) of a flat list of numbers in pairs, first entries increasing (ValueError otherwise)."""
    if not isinstance(x, list) or len(x) < 4 or len(x) % 2 or not all(_isnum(t) for t in x):
        raise ValueError(f"{what} needs pairs of numbers (at least two pairs)")
    p = [(float(x[i]), float(x[i + 1])) for i in range(0, len(x), 2)]
    if any(b[0] <= a[0] for a, b in zip(p, p[1:])):
        raise ValueError(f"{what}: the first value of the pairs must increase")
    return tuple(p)


def _coupled_rules(pc, vals: dict, add) -> None:
    """Twist table, blade lag, rotor-speed DOF and wing-mode mount (modes forward / upward)."""
    tt = vals.get("rotor_twist_table")
    if tt is not None:
        try:
            p = _pairs(tt, "rotor_twist_table")
            if p[0][0] < 0 or p[-1][0] > 1.0 + 1e-9:
                raise ValueError("rotor_twist_table: r/R must lie in [0, 1]")
        except ValueError as exc:
            add("CFG-WHIRL-040", Severity.ERROR, f"{exc}.", "rotor_twist_table",
                hint="rotor_twist_table 0.2, 12, 0.75, 0, 1.0, -5")
        if "rotor_twist_deg" in pc.values:
            add("CFG-WHIRL-040", Severity.WARNING, "rotor_twist_deg is ignored: rotor_twist_table gives the twist.",
                "rotor_twist_deg", strict=True)
    bad = False
    for k, choices in (("rotor_lag", LAG_CHOICES), ("rotor_speed_dof", SPEED_CHOICES), ("support", SUPPORT_CHOICES),
                       ("rotor_lag_damping_basis", LAG_DAMPING_BASIS_CHOICES)):
        x = vals.get(k)
        if x is not None and str(x).lower() not in choices:
            add("CFG-VALUE-001", Severity.ERROR, W.choice_message(k, x, choices), k, hint=f"{k} {choices[0]}")
            bad = True
    if bad:
        return
    lag = str(vals.get("rotor_lag", "none")).lower()
    flap = str(vals.get("rotor_flap", "rigid")).lower()
    nb = vals.get("rotor_blades")
    coupled = uses_coupled_model(vals)
    if coupled and _isnum(nb) and nb < 3:
        add("CFG-WHIRL-041", Severity.ERROR, "rotor_lag / rotor_speed_dof / support wing_modes need rotor_blades >= 3 "
            "(constant-coefficient multiblade model).", "rotor_blades")
    for k in ("rotor_lag_offset", "rotor_lag_static_moment", "rotor_lag_inertia", "rotor_lag_spring",
              "rotor_lag_damping", "rotor_drive_stiffness", "rotor_drive_damping", "wing_pylon_mass", "wing_span",
              "wing_chord", "wing_cd0", "wing_bending_exponent", "wing_torsion_exponent"):
        if _isnum(vals.get(k)) and vals[k] < 0:
            add("CFG-WHIRL-001", Severity.ERROR, f"{k} must not be negative (got {vals[k]}).", k)
    if lag == "none":
        given = [k for k in _LAG_DATA if k in pc.values]
        if given:
            add("CFG-WHIRL-042", Severity.WARNING, f"{', '.join(given)}: not read with rotor_lag none.", given[0],
                hint="rotor_lag hinged", strict=True)
    else:
        if flap == "rigid":
            add("CFG-WHIRL-043", Severity.ERROR, "rotor_lag hinged needs flapping-blade data: rotor_flap hinged or "
                "gimballed (a stiff flap spring represents a blade rigid in flap).", "rotor_lag",
                hint="rotor_flap gimballed")
        off, foff = vals.get("rotor_lag_offset"), vals.get("rotor_flap_offset", 0.0)
        if flap == "gimballed":
            foff = 0.0
        if _isnum(off) and _isnum(foff) and off < foff - 1e-12:
            add("CFG-WHIRL-044", Severity.ERROR, f"rotor_lag_offset {off:g} lies inboard of the flap hinge "
                f"({foff:g}): the lag hinge must be at or outboard of the flap hinge.", "rotor_lag_offset")
        if _isnum(off) and off >= 0.9:
            add("CFG-WHIRL-044", Severity.ERROR, f"rotor_lag_offset {off:g} must be a fraction of R below 0.9.",
                "rotor_lag_offset")
        if ("rotor_lag_static_moment" in pc.values) != ("rotor_lag_inertia" in pc.values):
            add("CFG-WHIRL-045", Severity.ERROR, "Give rotor_lag_static_moment and rotor_lag_inertia together (or "
                "neither: then they follow from the flap mass data).", "rotor_lag_inertia")
        S, I = vals.get("rotor_lag_static_moment"), vals.get("rotor_lag_inertia")
        if _isnum(S) and _isnum(I) and (S <= 0 or I <= 0):
            add("CFG-WHIRL-045", Severity.ERROR, "rotor_lag_static_moment and rotor_lag_inertia must be positive.",
                "rotor_lag_inertia")
        blade = [vals.get("rotor_blade_" + k) for k in ("mass", "static_moment", "inertia")]
        R = vals.get("rotor_radius")
        if S is None and I is None and flap != "rigid" and all(_isnum(x) for x in [*blade, R]) and blade[2] > 0:
            d = (off - foff) * R if _isnum(off) and _isnum(foff) else 0.0
            if blade[1] <= 0:
                add("CFG-WHIRL-052", Severity.ERROR, "rotor_lag hinged needs the static moment of the blade: without it "
                    "the blade has no lag inertia.", "rotor_blade_static_moment",
                    hint="Give rotor_blade_static_moment > 0, or rotor_lag_static_moment and rotor_lag_inertia.")
            elif d >= blade[2] / blade[1]:
                add("CFG-WHIRL-052", Severity.ERROR, f"rotor_lag_offset {off:g} puts the lag hinge {d:.4g} m outboard of the "
                    f"flap hinge, beyond the blade mass (inertia / static moment = {blade[2] / blade[1]:.4g} m).",
                    "rotor_lag_offset", hint="Check the offset, or give rotor_lag_static_moment and rotor_lag_inertia.")
        if all(_isnum(x) and x > 0 for x in [S, I, *blade, vals.get("rotor_radius")]) and _isnum(off) and _isnum(foff):
            from ..whirl_coupled import blade_masses
            try:
                blade_masses(*blade, (off - foff) * vals["rotor_radius"], S, I)
            except ValueError as exc:
                add("CFG-WHIRL-045", Severity.ERROR, f"The {exc}.", "rotor_lag_inertia",
                    hint="Check the blade mass, static moment and inertia against the lag data and the rotor radius.")
        ft = vals.get("rotor_lag_frequency_table")
        if ft is not None:
            try:
                p = _pairs(ft, "rotor_lag_frequency_table")
                if p[0][0] < 0 or any(b <= 0 for _, b in p):
                    raise ValueError("rotor_lag_frequency_table: V / (Omega R) >= 0 and nu_zeta > 0 needed")
            except ValueError as exc:
                add("CFG-WHIRL-046", Severity.ERROR, f"{exc}.", "rotor_lag_frequency_table",
                    hint="rotor_lag_frequency_table 0.3, 1.6, 1.0, 1.3")
        nf = vals.get("rotor_lag_frequency")
        if _isnum(nf) and nf <= 0:
            add("CFG-VALUE-002", Severity.ERROR, f"rotor_lag_frequency must be positive (got {nf}).",
                "rotor_lag_frequency")
        n_given = sum(k in pc.values for k in ("rotor_lag_spring", "rotor_lag_frequency", "rotor_lag_frequency_table"))
        if str(vals.get("rotor_lag_damping_basis", "rotating")).lower() == "nonrotating" and n_given == 0 \
                and _isnum(vals.get("rotor_lag_damping")) and vals["rotor_lag_damping"] > 0:
            add("CFG-WHIRL-050", Severity.ERROR, "rotor_lag_damping_basis nonrotating refers the damping to "
                "sqrt(k_zeta / I_zeta): give rotor_lag_spring or rotor_lag_frequency.", "rotor_lag_damping_basis",
                hint="rotor_lag_spring 28.2")
        if n_given > 1:
            add("CFG-WHIRL-046", Severity.WARNING, "Several of rotor_lag_spring / rotor_lag_frequency / "
                "rotor_lag_frequency_table given: the table wins, then the frequency, then the spring.",
                "rotor_lag_frequency", strict=True)
        elif n_given == 0:
            add("CFG-WHIRL-046", Severity.NOTICE, "No lag spring or lag frequency: a free lag hinge (only the "
                "centrifugal stiffness of the hinge offset).", "rotor_lag",
                hint="rotor_lag_frequency 1.4   # stiff in-plane blade")
    spd = str(vals.get("rotor_speed_dof", "fixed")).lower()
    if spd == "drivetrain" and not (vals.get("rotor_drive_stiffness", 0) or vals.get("rotor_drive_damping", 0)):
        add("CFG-WHIRL-047", Severity.ERROR, "rotor_speed_dof drivetrain needs rotor_drive_stiffness and / or "
            "rotor_drive_damping > 0.", "rotor_drive_stiffness", hint="rotor_speed_dof free   # windmilling hub")
    elif spd != "drivetrain":
        given = [k for k in ("rotor_drive_stiffness", "rotor_drive_damping") if k in pc.values]
        if given:
            add("CFG-WHIRL-047", Severity.WARNING, f"{', '.join(given)}: read only with rotor_speed_dof drivetrain.",
                given[0], strict=True)
    sup = str(vals.get("support", "pylon")).lower()
    rx = WING_INDEXED["wing_mode"][0]
    wkeys = [k for k in pc.values if rx.match(k)]
    if sup == "pylon":
        given = [k for k in _WING_DATA if k in pc.values] + wkeys
        if given:
            add("CFG-WHIRL-048", Severity.WARNING, f"{', '.join(given)}: read only with support wing_modes.",
                given[0], hint="support wing_modes", strict=True)
        return
    if vals.get("mode") != "forward":
        add("CFG-WHIRL-048", Severity.ERROR, "support wing_modes is available for mode forward (rotor shaft along the "
            "flight direction) only.", "support")
        return
    if not wkeys:
        add("CFG-WHIRL-049", Severity.ERROR, "support wing_modes needs at least one wing mode: wing_mode1 name=... "
            "mass=... stiffness=... translation=dx,dy,dz rotation=rx,ry,rz.", "wing_mode1",
            hint="wing_mode1 name=q1 mass=858 stiffness=9.2e6 damping=9030 translation=0,0,5.09 rotation=1.74,0,0")
    for k in sorted(wkeys, key=lambda k: int(rx.match(k).group(1))):
        try:
            wing_mode_spec(pc.values[k], k)
        except ValueError as exc:
            add("CFG-WHIRL-049", Severity.ERROR, f"{k}: {exc}", k, hint=WING_FORMAT)
    for k in ("wing_pylon_cg", "wing_pylon_inertia"):
        x = vals.get(k)
        if x is not None and not _range(x):
            add("CFG-VALUE-005", Severity.ERROR, f"{k} needs three numbers.", k)
        elif k == "wing_pylon_inertia" and x is not None and min(float(t) for t in x) < 0:
            add("CFG-WHIRL-001", Severity.ERROR, "wing_pylon_inertia must not be negative.", k)
    span, chord = vals.get("wing_span", 0.0), vals.get("wing_chord")
    if _isnum(span) and span > 0 and not (_isnum(chord) and chord > 0):
        add("CFG-WHIRL-049", Severity.ERROR, "wing_span > 0 (wing strip aerodynamics) needs wing_chord > 0.",
            "wing_chord")
    pyk = [k for k in pc.values if k.startswith("pylon_") or k in ("pivot_distance_yaw",)]
    if pyk:
        add("CFG-WHIRL-048", Severity.WARNING, f"{', '.join(pyk)}: not read with support wing_modes (the wing modes "
            "carry the hub; the pylon is wing_pylon_mass / _cg / _inertia).", pyk[0], strict=True)


def _range(x, n=3):
    return isinstance(x, list) and len(x) == n and all(_isnum(t) for t in x)


def _airframe_rules(pc, vals: dict, add) -> None:
    """Mode airframe: rotorN lines, coupling, sweeps, map (node existence / hub rotations are checked by the
    route once the modal model is built: CFG-WHIRL-018 / 019)."""
    for k, choices in (("whirl_coupling", COUPLING_CHOICES), ("rotor_mirror_sense", MIRROR_CHOICES)):
        x = vals.get(k)
        if x is not None and str(x).lower() not in choices:
            add("CFG-VALUE-001", Severity.ERROR, W.choice_message(k, x, choices), k,
                hint=f"{k} {choices[0]}")
    coupling = str(vals.get("whirl_coupling", AIRFRAME_DEFAULTS["whirl_coupling"])).lower()
    rx = ROTOR_INDEXED["rotor"][0]
    keys = sorted((k for k in pc.values if rx.match(k)), key=lambda k: int(rx.match(k).group(1)))
    if not keys:
        add("CFG-WHIRL-009", Severity.ERROR, "There is no rotor yet: add one at a node of the airframe.", "rotor1",
            hint="Give its node, radius, speed and polar inertia   (config line: rotor1 node=11 axis=-1,0,0 "
                 "hub=-0.6,0,0 radius=0.8 blades=3 chord=0.08 rpm=2000 polar_inertia=1.5)")
    specs = []
    for k in keys:
        try:
            specs.append((k, rotor_spec(pc.values[k], k, vals)))
        except ValueError as exc:
            add("CFG-WHIRL-010", Severity.ERROR, f"{k}: {exc}", k)
    vel = vals.get("velocities")
    vmax = max(abs(float(vel[0])), abs(float(vel[1]))) if _range(vel) else 0.0
    if _range(vel) and min(float(vel[0]), float(vel[1])) <= 0:
        add("CFG-WHIRL-017", Severity.ERROR, f"velocities {vel}: the airframe sweep needs speeds > 0 (the wing "
            "GAF and the reduced frequency k = omega b / V are not defined at V = 0).", "velocities")
    rr = vals.get("rpm_range")
    for k, r in specs:
        if r["rpm"] == 0 and coupling != "wing_aero_only":
            add("CFG-WHIRL-011", Severity.ERROR, f"{k}: rpm is 0: a stopped rotor has no whirl (no gyroscopic "
                "coupling, no blade-element loads); remove the rotor or give rpm", k)
        if not r["in_model"] and r["mass"] <= 0:
            add("CFG-WHIRL-012", Severity.ERROR, f"{k}: in_model=false but no rotor mass: give mass=<kg> (and "
                "diametral_inertia, default I_p/2) so the rotor inertia enters the system.", k)
        elif not r["in_model"] and r["diametral_inertia"] is None:
            add("CFG-WHIRL-012", Severity.NOTICE, f"{k}: diametral_inertia not given; I_d = I_p / 2 = "
                f"{0.5 * r['polar_inertia']:g} kg m^2 (thin disc) is used.", k)
        if r["in_model"] and r["mass"] > 0:
            add("CFG-WHIRL-012", Severity.WARNING, f"{k}: mass={r['mass']:g} is ignored with in_model=true (the "
                "structural model already contains the rotor).", k, strict=True)
        if r["mount"] is not None and r["mount_inertia"][0] + r["mount_inertia"][1] + r["nacelle_mass"]                 + r["mass"] <= 0:
            add("CFG-WHIRL-010", Severity.ERROR, f"{k}: the mount DOFs have no inertia: give mass= (rotor), "
                "nacelle_mass / nacelle_cg or mount_inertia.", k)
        if r["blades"] == 2:
            add("CFG-WHIRL-002", Severity.WARNING, f"{k}: a two-bladed rotor is not isotropic; the "
                "azimuth-averaged model is approximate.", k, strict=True)
        rpm_max = abs(r["rpm"]) * (max(float(rr[0]), float(rr[1])) / max(abs(r["rpm"]), 1e-12)
                                   if _range(rr) and r["rpm"] != 0 else 1.0)
        vt = rpm_max * 2.0 * math.pi / 60.0 * r["radius"]
        mt = math.hypot(vt, vmax) / 340.3
        if mt > 0.9:
            add("CFG-WHIRL-013", Severity.NOTICE, f"{k}: helical tip Mach number up to {mt:.2f}: the "
                "blade-element model is incompressible (no Prandtl-Glauert or drag rise).", k)
    if rr is not None:
        if not _range(rr) or min(float(rr[0]), float(rr[1])) <= 0 or int(rr[2]) < 2:
            add("CFG-WHIRL-014", Severity.ERROR, f"rpm_range needs |rpm| start, stop (> 0), count (>= 2); got {rr}.",
                "rpm_range")
        elif not _isnum(vals.get("velocity")):
            add("CFG-WHIRL-014", Severity.ERROR, "rpm_range sweeps the rotor speed at the speed `velocity`; give "
                "velocity [m/s].", "velocity")
        elif any(r["rpm"] == 0 for _, r in specs):
            add("CFG-WHIRL-014", Severity.ERROR, "rpm_range scales the rpm of every rotor: a rotor has rpm 0.",
                "rpm_range")
    ms, mm = vals.get("map_scales"), vals.get("map_modes")
    if ms is not None and (not _range(ms) or min(float(ms[0]), float(ms[1])) <= 0 or int(ms[2]) < 2):
        add("CFG-WHIRL-015", Severity.ERROR, f"map_scales needs scale start, stop (> 0), count (>= 2); got {ms}.",
            "map_scales")
    if mm is not None:
        if not (_range(mm, 2) and all(float(t) == int(t) and int(t) >= 1 for t in mm) and mm[0] != mm[1]):
            add("CFG-WHIRL-015", Severity.ERROR, f"map_modes needs two different mode numbers (1-based); got {mm}.",
                "map_modes")
        elif any(r["mount"] is not None for _, r in specs):
            add("CFG-WHIRL-015", Severity.WARNING, "map_modes is ignored: map_scales scales the mount stiffness "
                "of the rotors with mount=.", "map_modes", strict=True)
        elif _isnum(vals.get("nmodes")) and max(mm) > vals["nmodes"]:
            add("CFG-WHIRL-015", Severity.ERROR, f"map_modes {mm}: the model has nmodes {vals['nmodes']}.",
                "map_modes")
    if ms is not None and mm is None and specs and not any(r["mount"] is not None for _, r in specs):
        add("CFG-WHIRL-015", Severity.ERROR, "map_scales needs a rotor with mount=k_pitch,k_yaw, or map_modes "
            "(two structural modes whose stiffness is scaled).", "map_modes",
            hint="map_modes 1, 2")
    sym = str(vals.get("symmetry", "none")).lower()
    if sym in ("symmetric", "antisymmetric"):
        if str(vals.get("rotor_mirror_sense", "opposite")).lower() == "same":
            add("CFG-WHIRL-016", Severity.NOTICE, "Half model with rotor_mirror_sense same: the rotor terms are "
                "averaged over both senses of rotation (gyroscopic couples cancel); a full-span model "
                "(symmetry none) is exact.", "rotor_mirror_sense")
        for k, r in specs:
            if "at" in r and abs(r["at"][1]) < 1e-9:
                add("CFG-WHIRL-016", Severity.WARNING, f"{k}: rotor on the plane of symmetry of a half model: its "
                    "lateral motion is constrained by the symmetry condition; use symmetry none.", k, strict=True)
