"""Plain names and units of the numbers in the ``summary`` of ``results.txt``.

A number has a path: ``flutter_pk.velocity``, ``peak.root.Mx.fsm``, ``frequencies_hz:3`` (value 3 of a list).

* :func:`headline` says whether a number is a main result of its analysis, and gives its rank, name and unit;
* :func:`describe` gives the name and the unit of any number;
* :func:`is_result` is False for the numbers that describe the model, the input or the numerics;
* :func:`offered` leaves the numbers out that say the same as another one.

The parameter study (:mod:`flaap.launcher.study_routes`) chooses and labels the results that it compares with them.
"""
from __future__ import annotations

import re

from .signal_units import signal_unit

METHODS = {"pk": "PK method", "k": "K method", "p": "p method", "g": "g method", "tsd": "TSD", "uvlm": "UVLM",
           "uvlm_state_space": "UVLM state space", "open": "open loop", "closed": "closed loop",
           "freq_open": "open loop", "freq_closed": "closed loop", "whirl": "whirl flutter",
           "whirl_rotor": "rotor aerodynamics only", "whirl_wing": "wing aerodynamics only",
           "whirl_coupled": "wing and rotor aerodynamics"}
FLUTTER = re.compile(r"flutter_([a-z]\w*)\.(velocity|freq_hz)\Z")

# ----------------------------------------------------------------- the main results
# (path, name, unit, models) in the order they are chosen; \1 in the name is the first group, the name None leaves the
# words to describe(), the models None stands for every analysis
HEADLINE = [(re.compile(rx + r"\Z"), name, unit, models) for rx, name, unit, models in (
    (r"flutter_([a-z]\w*)\.velocity", "Flutter speed", "m/s", None),
    (r"flutter_([a-z]\w*)\.freq_hz", "Flutter frequency", "Hz", None),
    (r"flutter_speed_mean", "Mean flutter speed", "m/s", None),
    (r"flutter_speed_p05", "Flutter speed, 5th percentile", "m/s", None),
    (r"flutter_speed_p95", "Flutter speed, 95th percentile", "m/s", None),
    (r"flutter_speed_std", "Standard deviation of the flutter speed", "m/s", None),
    (r"V_f_open", "Flutter speed, open loop", "m/s", None),
    (r"V_f_closed", "Flutter speed, closed loop", "m/s", None),
    (r"V_f_increase_pct", "Increase of the flutter speed", "%", None),
    (r"V_f_linear", "Linear flutter speed", "m/s", None),
    (r"V_fold", "Lowest speed with a limit cycle", "m/s", None),
    (r"bifurcation\.first_lco_up", "First speed with a limit cycle", "m/s", None),
    (r"lco\.amplitude_deg", "Limit cycle amplitude", "deg", None),
    (r"lco\.freq_hz", "Limit cycle frequency", "Hz", None),
    (r"V_f_nominal", "Flutter speed, nominal stiffness", "m/s", None),
    (r"V_f_gap", "Flutter speed inside the gap", "m/s", None),
    (r"gvt_rms_error_percent", "Frequency error against the test, rms", "%", None),
    (r"gvt_max_error_percent", "Largest frequency error against the test", "%", None),
    (r"gvt_min_mac", "Lowest MAC", "", None),
    (r"frequencies_hz:(\d+)", None, None, ("modal",)),
    (r"elastica\.(tip_z_m|tip_twist_deg|root_Mx_Nm)", None, None, None),
    (r"load_case\.CL", None, None, None),
    (r"load_case\.Cm", None, None, None),
    (r"load_case\.CDi", None, None, None),
    (r"load_case\.L_over_D", None, None, None),
    (r"derivatives\.CL_alpha_per_deg", None, None, None),
    (r"derivatives\.x_ac", None, None, None),
    (r"V_reversal", "Control reversal speed", "m/s", None),
    (r"response\.effectiveness", "Control effectiveness", "", None),
    (r"derivatives_(restrained|unrestrained)\.CL_alpha", r"Lift curve slope, \1", "1/rad", None),
    (r"static_margin_(rigid|unrestrained)", None, None, None),
    (r"neutral_point_unrestrained", None, None, None),
    (r"alpha_deg", "Angle of attack", "deg", ("trim",)),
    (r"controls_deg\.(.+)", r"Deflection of \1", "deg", None),
    (r"lift", "Lift", "N", ("trim",)),
    (r"heating\.q_max", "Largest heat flux", "W/m²", ("aero",)),
    (r"heating\.Tw_max", "Highest wall temperature", "K", ("aero",)),
    (r"heating\.q_stagnation", "Heat flux of the hottest edge or nose", "W/m²", ("aero",)),
    (r"heating\.Tw_stagnation", "Wall temperature of the hottest edge or nose", "K", ("aero",)),
    (r"heating\.heat_rate", "Heat taken up", "W", ("aero",)),
    (r"element_stress_(right|left)\.max_stress", r"Largest element stress, \1 side", "Pa", None),
    (r"element_stress\.max_stress", "Largest element stress", "Pa", None),
    (r"maximum_displacement_m", "Largest displacement", "m", None),
    (r"peak_nz", None, None, None),
    (r"peak_alpha_deg", None, None, None),
    (r"envelope\.(.+)\.M[xb]\.max", None, None, None),
    (r"envelope\.(.+)\.Fz\.max", None, None, None),
    (r"matched_filter\.(.+)\.M[xb]\.peak", None, None, None),
    (r"force\.outputs\.(.+)\.M[xb](\.\w+)?\.closed", None, None, None),
    (r"(peak|peak_loads|A_bar)\.(.+)\.M[xb](\.\w+)?", None, None, None),
    (r"(peak|peak_loads)\.(.+)\.Fz(\.\w+)?", None, None, None),
    (r"(peak|peak_loads)\.(.+)\.M[yt](\.\w+)?", None, None, None),
    (r"root_loads\.Mx_max", None, None, None),
    (r"loads\.(.+)\.M[xb]", None, None, ("trim",)),
    (r"loads\.(.+)\.Fz", None, None, ("trim",)),
    (r"root_loads\.Mx", None, None, None),
    (r"root_loads\.Fz", None, None, None),
    (r"peak\.disp:.+", None, None, None),
    (r"peak\.acc:.+", None, None, None),
    (r"margins\.gm_lower_db", "Lower gain margin", "dB", None),
    (r"margins\.gm_upper_db", "Upper gain margin", "dB", None),
    (r"margins\.pm_deg", "Phase margin", "deg", None),
    (r"mimo_margins\.gm_lower_db", "Lower gain margin, all loops", "dB", None),
    (r"mimo_margins\.gm_upper_db", "Upper gain margin, all loops", "dB", None),
    (r"mimo_margins\.pm_deg", "Phase margin, all loops", "deg", None),
    (r"closed_min_damping", "Lowest damping ratio, closed loop", "", None),
    (r"gla\.root_Mx_envelope_reduction", "Reduction of the root bending moment", "", None),
    (r"turbulence\.outputs\.(.+)\.reduction", None, None, None),
    (r"turbulence\.outputs\.(.+)\.design_closed", None, None, None),
    (r"response\.peak\.(.+)", None, None, ("ase",)),
    (r"CL", "Lift coefficient CL", "", ("tsd",)),
    (r"cp_min", "Lowest pressure coefficient", "", ("tsd",)),
    (r"CL_alpha_per_deg", "Lift curve slope", "1/deg", ("uvlm",)),
    (r"dCL_gust_peak", "Peak lift coefficient increment", "", None),
    (r"dL_gust_peak", "Peak lift increment", "N", None),
    (r"CL_1st_harmonic_amplitude", "Lift coefficient amplitude, first harmonic", "", None),
    (r"CL_1st_harmonic_phase_deg", "Phase of the lift, first harmonic", "deg", None),
    (r"CT_mean_last_cycle", "Mean thrust coefficient of the last cycle", "", None),
    (r"CL_final", "Final lift coefficient", "", ("uvlm",)),
    (r"CD_final", "Final drag coefficient", "", ("uvlm",)),
    (r"V_divergence", "Divergence speed", "m/s", None),
    (r"q_divergence", "Divergence dynamic pressure", "Pa", None),
)]


def headline(path: str, model: str):
    """``(rank, name, unit, method)`` of a main result of ``model``, or None.  ``method``: key of METHODS when it is
    the speed or the frequency of a flutter point."""
    for i, (rx, name, unit, models) in enumerate(HEADLINE):
        m = rx.match(path)
        if m and (models is None or model in models):
            if name is None:
                name, unit = describe(path)
            return i, m.expand(name) if "\\" in name else name, unit, m.group(1) if FLUTTER.match(path) else None
    return None


# ----------------------------------------------------------------- signals: loads, node motions, modal coordinates
_LOADS = {"Fx": "axial force", "Fy": "side force", "Fz": "shear force", "Mx": "bending moment", "Mb": "bending moment",
          "My": "torsion moment", "Mt": "torsion moment", "Mz": "in-plane bending moment"}
_COORDINATE = {"eta": "modal coordinate", "etad": "modal velocity", "etadd": "modal acceleration"}
_MOTION = {"disp": ("displacement", "rotation"), "vel": ("velocity", "angular velocity"),
           "acc": ("acceleration", "angular acceleration")}
_QUANTITY = {"n_z": ("load factor", ""), "nz": ("load factor", ""), "dnz": ("load factor increment", ""),
             "dny": ("side load factor increment", ""),
             "alpha_deg": ("angle of attack", "deg"), "q_deg_s": ("pitch rate", "deg/s"),
             "control_deg": ("control deflection", "deg")}


def signal(name: str) -> tuple[str, str]:
    """(words, unit) of one signal: ``root.Mx.fsm`` -> 'bending moment at root', 'N m'."""
    if name in _QUANTITY:
        return _QUANTITY[name]
    head, _, tail = name.partition(":")
    if tail and head in _COORDINATE:
        return f"{_COORDINATE[head]} of {tail}", ""
    if tail and head in _MOTION:
        node, _, comp = tail.rpartition(".")
        node = re.sub(r"\An(?=\d+\Z)", "node ", node)
        return f"{_MOTION[head][comp.startswith('r')]} {comp} at {node}", signal_unit(name) or ""
    m = re.fullmatch(r"(.+)\.([FM][xyzbt])(?:\.\w+)?", name)
    if m:
        return f"{_LOADS[m.group(2)]} at {m.group(1).replace('_', ' ')}", "N" if m.group(2)[0] == "F" else "N m"
    return name.replace("_", " "), signal_unit(name) or ""


# groups with one number per signal: words with {} for the signal, unit ("+..." after the unit of the signal)
_GROUPS = {"peak": ("Peak {}", "+"), "peak_linear": ("Peak {}, linear model", "+"), "peak_loads": ("Peak {}", "+"), "rms": ("Rms {}", "+"),
           "max": ("Maximum {}", "+"), "min": ("Minimum {}", "+"), "final": ("{} at the end", "+"),
           "loads": ("{}", "+"), "peak_time": ("Time of the peak, {}", "s"),
           "critical_H": ("Gust gradient distance of the peak, {}", "m"),
           "N0_hz": ("Zero crossings per second, {}", "1/s"),
           "A_bar": ("Rms per gust intensity, {}", "+ per m/s"), "design_increment": ("Design gust value, {}", "+"),
           "response.peak": ("Peak {}", "+"), "response.final": ("{} at the end", "+")}


# peaks of an actuator (ase_routes._SHOWN): deflection of a surface, force or moment of an effector, load on the modes
_USE = {"deflection_peak_deg": ("deflection", "deg"), "rate_peak_deg_s": ("rate", "deg/s"),
        "force_peak_N": ("force", "N"), "rate_peak_N_s": ("rate", "N/s"),
        "moment_peak_Nm": ("moment", "N m"), "rate_peak_Nm_s": ("rate", "N m/s"),
        "load_peak": ("generalized load", ""), "rate_peak": ("rate", "1/s")}


# ----------------------------------------------------------------- further numbers
def _load(m, end="") -> str:
    return _LOADS[m] + end


# (path, name, unit): \1 as in HEADLINE; "+" as the unit: N or N m after the load component in the path
_NAMES = [(re.compile(rx + r"\Z"), name, unit) for rx, name, unit in (
    (r"frequencies_hz:(\d+)", r"Frequency of mode \1", "Hz"),
    (r"flutter_speed_nominal", "Flutter speed, nominal model", "m/s"),
    (r"flutter_speed_min", "Lowest flutter speed of the samples", "m/s"),
    (r"flutter_speed_max", "Highest flutter speed of the samples", "m/s"),
    (r"flutter_speed_p50", "Flutter speed, median", "m/s"),
    (r"flutter_freq_nominal", "Flutter frequency, nominal model", "Hz"),
    (r"flutter_freq_mean", "Mean flutter frequency", "Hz"),
    (r"flutter_freq_std", "Standard deviation of the flutter frequency", "Hz"),
    (r"divergence_speed_eas_mean", "Mean divergence speed, equivalent airspeed", "m/s"),
    (r"divergence_speed_eas_std", "Standard deviation of the divergence speed", "m/s"),
    (r"flutter_\w+_margin\.V_flutter", "Flutter speed, equivalent airspeed", "m/s"),
    (r"flutter_\w+_margin\.margin", "Margin above the design speed", ""),
    # a branch already unstable where it enters the GAF table (runner._unstable_entry): a flag, not a result
    (r"flutter_\w+_unstable_entry\.entry_velocity", "Speed where an unstable branch enters the GAF table", "m/s"),
    (r"flutter_\w+_unstable_entry\.entry_k", "Reduced frequency where the unstable branch enters the GAF table", ""),
    (r"flutter_\w+_unstable_entry\.entry_freq_hz", "Frequency where the unstable branch enters the GAF table", "Hz"),
    (r"flutter_\w+_unstable_entry\.entry_g", "Damping g where the unstable branch enters the GAF table", ""),
    (r"flutter_\w+_unstable_entry\.onset_velocity_extrapolated",
     "Onset speed of the unstable branch on extrapolated GAFs (estimate)", "m/s"),
    (r"flutter_\w+_unstable_entry\.onset_k_extrapolated",
     "Reduced frequency of that onset on extrapolated GAFs (estimate)", ""),
    (r"flutter_\w+_unstable_entry\.kmax", "Largest reduced frequency of the GAF table", ""),
    (r"flutter_\w+_unstable_entry\.critical_velocity", "Critical speed of the sweep", "m/s"),
    (r"flutter_\w+_unstable_entry\.mode", "Branch already unstable where it enters the GAF table", ""),
    (r"short_period_wn", "Short period natural frequency", "rad/s"),
    (r"short_period_zeta", "Short period damping ratio", ""),
    (r"peak_nz", "Peak load factor", ""),
    (r"min_nz", "Lowest load factor", ""),
    (r"dnz_max", "Largest load factor increment", ""),
    (r"dnz_min", "Lowest load factor increment", ""),
    (r"dny_max", "Largest side load factor increment", ""),
    (r"dny_min", "Lowest side load factor increment", ""),
    (r"peak_alpha_deg", "Peak angle of attack", "deg"),
    (r"peak_control_deg", "Peak control deflection", "deg"),
    (r"peak_q_deg_s", "Peak pitch rate", "deg/s"),
    (r"commands\.(\d+)\.control", r"Command \1, control", ""),
    (r"commands\.(\d+)\.shape", r"Command \1, time history", ""),
    (r"commands\.(\d+)\.unit", r"Command \1, unit of the amplitude", ""),
    (r"commands\.(\d+)\.amplitude", r"Command \1, amplitude", ""),
    (r"commands\.(\d+)\.t0", r"Command \1, start", "s"),
    (r"commands\.(\d+)\.duration", r"Command \1, duration", "s"),
    (r"peak_controls_deg\.(.+)", r"Peak deflection of \1", "deg"),
    (r"peak_bank_deg", "Peak bank angle (right wing up positive)", "deg"),
    (r"final\.bank_deg", "Final bank angle (right wing up positive)", "deg"),
    (r"peak_roll_rate_deg_s", "Peak roll rate (right wing up positive)", "deg/s"),
    (r"final\.roll_rate_deg_s", "Final roll rate (right wing up positive)", "deg/s"),
    (r"peak_yaw_deg", "Peak yaw angle (nose left positive)", "deg"),
    (r"final\.yaw_deg", "Final yaw angle (nose left positive)", "deg"),
    (r"peak_yaw_rate_deg_s", "Peak yaw rate (nose left positive)", "deg/s"),
    (r"final\.yaw_rate_deg_s", "Final yaw rate (nose left positive)", "deg/s"),
    (r"peak_beta_deg", "Peak sideslip angle (wind from the right positive)", "deg"),
    (r"final\.beta_deg", "Final sideslip angle (wind from the right positive)", "deg"),
    (r"peak_ny", "Peak side load factor (to the right positive)", "g"),
    (r"final\.ny", "Final side load factor (to the right positive)", "g"),
    (r"load_case\.CL", "Lift coefficient CL", ""),
    (r"load_case\.Cm", "Pitching moment coefficient Cm", ""),
    (r"load_case\.CDi", "Induced drag coefficient CDi", ""),
    (r"load_case\.CD", "Drag coefficient CD", ""),
    (r"load_case\.Cl_roll", "Rolling moment coefficient", ""),
    (r"load_case\.L_over_D", "Lift to drag ratio", ""),
    (r"load_case\.lift_N", "Lift", "N"),
    (r"load_case\.drag_N", "Drag", "N"),
    (r"load_case\.induced_drag_N", "Induced drag", "N"),
    (r"load_case\.pitch_moment_Nm", "Pitching moment", "N m"),
    (r"load_case\.roll_moment_Nm", "Rolling moment", "N m"),
    (r"(?:load_case\.)?span_efficiency", "Span efficiency", ""),
    (r"derivatives\.CL_alpha_per_deg", "Lift curve slope", "1/deg"),
    (r"(?:derivatives\.)?CL_alpha_per_rad", "Lift curve slope", "1/rad"),
    (r"(?:derivatives\.)?x_ac", "Aerodynamic centre x", "m"),
    (r"derivatives\.alpha_zero_lift_deg", "Angle of zero lift", "deg"),
    (r"derivatives\.(CL|Cm)0", r"\1 at zero angle of attack", ""),
    (r"derivatives\.(CL|Cm)0_(twist|camber)", r"\1 at zero angle of attack, part of the \2", ""),
    (r"derivatives\.(CL|Cl|Cm|Cn|CY)_(\w+)_per_deg", r"\1 per degree of \2", "1/deg"),
    (r"derivatives_(\w+)\.(CL|Cl|Cm|Cn|CY)_(\w+)", r"Derivative \2_\3, \1", ""),
    (r"static_margin_(\w+)", r"Static margin, \1", ""),
    (r"neutral_point_(\w+)", r"Neutral point x, \1", "m"),
    (r"q_divergence_(\w+)", r"Divergence dynamic pressure, \1", "Pa"),
    (r"body_lift_slope_linear(?::(\d+))?", "Lift slope of the body on its largest section, linear theory", "1/rad"),
    (r"body_lift_slope(?::(\d+))?", "Lift slope of the body on its largest section", "1/rad"),
    (r"CL_max_alpha", "Lift coefficient at the largest angle of attack", ""),
    (r"CDi_max_alpha", "Induced drag coefficient at the largest angle of attack", ""),
    (r"cp_star", "Critical pressure coefficient", ""),
    (r"tsd_reynolds", "Reynolds number of the boundary layer", ""),
    (r"tsd_mean_points", "Points of the steady flow file", ""),
    (r"tsd_pitch_k", "Forced pitch, reduced frequency", ""),
    (r"tsd_pitch_deg", "Forced pitch, amplitude", "deg"),
    (r"tsd_pitch_axis_x", "Forced pitch, axis position x", "m"),
    (r"tsd_pitch_order", "Forced pitch, harmonics (0 = small amplitude)", ""),
    (r"tsd_static_q", "Dynamic pressure of the deformed wing", "Pa"),
    (r"tsd_static_tip_deflection", "Static tip deflection", "m"),
    (r"tsd_static_tip_twist_deg", "Static tip twist", "deg"),
    (r"tsd_static_divergence_q", "Divergence dynamic pressure about the deformed flow", "Pa"),
    (r"tsd_static_CL_undeformed", "Lift coefficient of the undeformed wing", ""),
    (r"tsd_hbar_max", "Largest shape parameter of the boundary layer", ""),
    (r"tsd_separated_span_percent", "Share of the span with separated flow", "%"),
    (r"elastica\.tip_z_m", "Tip deflection", "m"),
    (r"elastica\.tip_twist_deg", "Tip twist", "deg"),
    (r"elastica\.tip_angle_deg", "Slope at the tip", "deg"),
    (r"elastica\.root_Mx_Nm", "Root bending moment", "N m"),
    (r"elastica\.root_torque_Nm", "Root torsion moment", "N m"),
    (r"elastica\.lift_N", "Lift", "N"),
    (r"response\.lift_N", "Lift of the control", "N"),
    (r"response\.lift_rigid_N", "Lift of the control, rigid wing", "N"),
    (r"response\.roll_flexible", "Rolling moment of the control", "N m"),
    (r"response\.roll_rigid", "Rolling moment of the control, rigid wing", "N m"),
    (r"derivatives_computed\.(CL|Cm)0", r"Computed \1 at zero incidence, before the given value", ""),
    (r"derivatives_computed\.(CL|CY|Cm|Cl|Cn)_(\w+)", r"Computed \1 per radian of \2, before the given value", "1/rad"),
    (r"derivatives_given\.(CL|Cm)0", r"Given \1 at zero incidence", ""),
    (r"derivatives_given\.(CL|CY|Cm|Cl|Cn)_(\w+)", r"Given \1 per radian of \2", "1/rad"),
    (r"CL_trim", "Trim lift coefficient", ""),
    (r"CDi_trim", "Trim induced drag coefficient", ""),
    (r"atmosphere", "Atmosphere table of the run", ""),
    (r"CD_trim", "Drag coefficient in the balance along the flight path", ""),
    (r"drag_N", "Drag in the balance along the flight path", "N"),
    (r"drag_area", "Reference area of the drag coefficient", "m^2"),
    (r"drag_basis", "Drag refers to", ""),
    (r"nx", "Load factor along the flight path nx, forward positive", "g"),
    (r"lift_to_drag", "Lift over drag", ""),
    (r"CD_pressure_trim", "Trim pressure drag coefficient, no leading-edge suction", ""),
    (r"element_loads\.element(\d+)\.(axial_force|shear_1|shear_2|mx|my|mxy)", r"Element \1, \2", "N"),
    (r"element_loads\.element(\d+)\.(torque|moment\w*)", r"Element \1, \2", "N m"),
    (r"element_loads\.element(\d+)\.(nx|ny|nxy|qx|qy|\w*flow\w*)", r"Element \1, \2", "N/m"),
    (r"element_loads\.element(\d+)\.(\w+)", r"Element \1, \2", "Pa"),
    (r"lift_rigid", "Lift, rigid wing", "N"),
    (r"hinge_moments_Nm\.(.+)", r"Hinge moment of \1", "N m"),
    (r"body_loads\.([FM][xyz])", r"Load on the bodies, \1", "+"),
    (r"element_stress_(right|left)\.margin_of_safety", r"Margin of safety, \1 side", ""),
    (r"element_stress_(right|left)\.max_displacement", r"Largest displacement, stress solution, \1 side", "m"),
    (r"element_stress_(right|left)\.groups\.(.+)\.stress", r"Largest stress in \2, \1 side", "Pa"),
    (r"element_stress_(right|left)\.groups\.(.+)\.margin", r"Margin of safety of \2, \1 side", ""),
    (r"element_stress\.margin_of_safety", "Margin of safety", ""),
    (r"element_stress\.t", "Time of the largest element stress", "s"),
    (r"element_stress\.max_stress_fixed_controls", "Largest element stress, fixed controls", "Pa"),
    (r"element_stress\.groups\.(.+)\.t", r"Time of the largest stress in \1", "s"),
    (r"element_stress\.max_displacement", "Largest displacement, stress solution", "m"),
    (r"element_stress\.groups\.(.+)\.stress", r"Largest stress in \1", "Pa"),
    (r"element_stress\.groups\.(.+)\.margin", r"Margin of safety of \1", ""),
    (r"vn\.gust_load_factor_VC", "Gust load factor at VC", ""),
    (r"vn\.speeds_eas\.(\w+)", r"Speed \1, equivalent airspeed", "m/s"),
    (r"envelope\.(.+)\.hinge\.max", r"Maximum hinge moment of \1", "N m"),
    (r"envelope\.(.+)\.hinge\.min", r"Minimum hinge moment of \1", "N m"),
    (r"gain_max_abs", "Largest controller gain", ""),
    (r"(open|closed)_max_re", r"Real part of the least stable root, \1 loop", "1/s"),
    (r"max_real_root", "Real part of the least stable root", "1/s"),
    (r"max_real_root_gap", "Real part of the least stable root, elements in the gap", "1/s"),
    (r"element_response\.(.+)\.peak_deg", r"Largest deflection of \1", "deg"),
    (r"element_response\.(.+)\.peak_m", r"Largest deflection of \1", "m"),
    (r"element_response\.(.+)\.load_peak_Nm", r"Largest load in \1", "N m"),
    (r"element_response\.(.+)\.load_peak_N", r"Largest load in \1", "N"),
    (r"element_response\.(.+)\.motion_left_deg", r"Motion of \1 left after the load", "deg"),
    (r"element_response\.(.+)\.motion_left_m", r"Motion of \1 left after the load", "m"),
    (r"max_real_root_open", "Real part of the least stable root, open loop", "1/s"),
    (r"V_margin_lost", "Speed where a margin is lost", "m/s"),
    (r"V_gm_lost", "Speed where the gain margin is lost", "m/s"),
    (r"V_pm_lost", "Speed where the phase margin is lost", "m/s"),
    (r"(?:mimo_)?margins\.w_pm", "Frequency of the phase margin", "rad/s"),
    (r"(?:mimo_)?margins\.w_gm", "Frequency of the gain margin", "rad/s"),
    (r"actuator_limits\.(.+)\.deflection_peak_deg", r"Peak deflection of \1", "deg"),
    (r"actuator_limits\.(.+)\.demand_peak_deg", r"Peak demand of \1", "deg"),
    (r"actuator_limits\.(.+)\.rate_peak_deg_s", r"Peak rate of \1", "deg/s"),
    (r"actuator_limits\.(.+)\.force_peak_N", r"Peak force of \1", "N"),
    (r"actuator_limits\.(.+)\.moment_peak_Nm", r"Peak moment of \1", "N m"),
    (r"actuator_limits\.(.+)\.load_peak", r"Peak generalized load of \1", ""),
    (r"actuator_limits\.(.+)\.demand_peak_Nm", r"Peak demand of \1", "N m"),
    (r"actuator_limits\.(.+)\.demand_peak_N", r"Peak demand of \1", "N"),
    (r"actuator_limits\.(.+)\.demand_peak", r"Peak demand of \1", ""),
    (r"actuator_limits\.(.+)\.rate_peak_Nm_s", r"Peak rate of \1", "N m/s"),
    (r"actuator_limits\.(.+)\.rate_peak_N_s", r"Peak rate of \1", "N/s"),
    (r"actuator_limits\.(.+)\.rate_peak", r"Peak rate of \1", "1/s"),
    (r"effector_static_completeness\.(.+)", r"Share of the static deflection under \1 that the modes hold", ""),
    (r"actuator_limits\.(.+)\.limited_time_share", r"Share of the time at a limit, \1", ""),
    (r"actuator_limits\.(.+)\.limited_time", r"Time at a limit, \1", "s"),
    (r"law_nonlinear\.(.+)\.input_peak", r"Largest input of the control element \1", ""),
    (r"law_nonlinear\.(.+)\.output_peak", r"Largest output of the control element \1", ""),
    (r"law_nonlinear\.(.+)\.time_share", r"Share of the time at the limit or in the dead band, \1", ""),
    (r"law_nonlinear\.(.+)\.linear_gain", r"Gain of the control element \1 in linear analyses", ""),
    (r"rotor\.tip_speed", "Rotor tip speed", "m/s"),
    (r"rotor\.advance_ratio", "Advance ratio", ""),
    (r"rotor\.collective_deg", "Collective pitch", "deg"),
    (r"rotor\.shaft_power_kw", "Shaft power", "kW"),
    (r"rotor\.thrust", "Rotor thrust", "N"),
    (r"rotor\.torque", "Rotor torque", "N m"),
    (r"rotor\.(induced_velocity|through_flow)", None, "m/s"),
    (r"rotor\.static_tilt_deg\.(\w+)", r"Static tilt of the rotor, \1", "deg"),
    (r"Q0_diag:(\d+)", r"Generalised force of mode \1 on itself at k = 0", ""),
    (r"t_peak", "Time of the peak", "s"),
    (r"dMy_gust_(peak|max)", "Peak pitching moment increment", "N m"),
    (r"CL_at_peak", "Lift coefficient at the peak", ""),
    (r"(V_f|f_f)_(outer|stuck)(?:_hz)?", None, None),
    (r"mass_kg", "Mass", "kg"),
)]
# last part of the path of a flutter point
_POINT = {"flight_mach": ("flight Mach number", ""), "mach": ("Mach number", ""), "altitude": ("altitude", "m"),
          "eas": ("equivalent airspeed", "m/s"), "q": ("dynamic pressure", "Pa"), "k": ("reduced frequency", ""),
          "density": ("air density", "kg/m^3"), "mode": ("number of the flutter mode", "")}
_UNITS = (("_per_deg", "1/deg"), ("_per_rad", "1/rad"), ("_deg_s", "deg/s"), ("_deg", "deg"), ("freq_hz", "Hz"),
          ("_hz", "Hz"), ("_Nm", "N m"), ("_N", "N"), ("_Pa", "Pa"), ("_kg", "kg"), ("_m", "m"), ("_s", "s"), ("_db", "dB"),
          ("_percent", "%"), ("_pct", "%"), (".velocity", "m/s"), ("q_reversal", "Pa"))


def _component_unit(path: str) -> str:
    comp = next((p for p in reversed(re.split(r"[._]", path)) if re.fullmatch(r"[FM][xyzbt]", p)), None)
    return "" if comp is None else "N" if comp[0] == "F" else "N m"


def _cap(text: str) -> str:
    """First letter a capital, unless the text starts with a symbol such as dCL or a name such as eMode."""
    return text if text[1:2].isupper() else text[:1].upper() + text[1:]


def describe(path: str) -> tuple[str, str]:
    """(name, unit) of any number; a path without an entry in the tables is written in words."""
    if path.startswith("nose_down."):
        name, unit = describe(path[10:])
        return f"Nose-down case: {name[:1].lower() + name[1:] if name[1:2].islower() else name}", unit
    for rx, name, unit in _NAMES:
        m = rx.match(path)
        if m and name:
            return m.expand(name), _component_unit(path) if unit == "+" else unit
    m = re.fullmatch(r"element_stress\.outputs\.\"?element(\d+)\.(\w+?)\"?\.(max|min|t_max|t_min|run_max|run_min|A_bar|N0|design)", path)
    if m:
        from ..trim_objective import element_unit
        what, unit = m.group(2).replace("_", " "), element_unit(m.group(2))
        words, unit = {"max": ("largest", unit), "min": ("smallest", unit), "t_max": ("time of the largest", "s"),
                       "t_min": ("time of the smallest", "s"), "run_max": ("run of the largest", ""),
                       "run_min": ("run of the smallest", ""), "A_bar": ("rms per gust intensity of the", f"{unit} per m/s"),
                       "N0": ("zero crossings per second of the", "1/s"), "design": ("design gust value of the", unit)}[m.group(3)]
        return f"Element {m.group(1)}, {words} {what}", unit
    m = re.fullmatch(r"root_loads(?:_(open|closed))?\.([FM][xyz])(?:_(max|min))?", path)
    if m:
        words = f"root {_LOADS[m.group(2)]}"
        words = {"max": "maximum ", "min": "minimum "}.get(m.group(3), "") + words
        return _cap(words) + (f", {m.group(1)} loop" if m.group(1) else ""), _component_unit(path)
    m = re.fullmatch(r"envelope\.(.+\.[FM][xyzbt])\.(max|min)", path)
    if m:
        words, unit = signal(m.group(1))
        return f"{m.group(2).capitalize()}imum {words}", unit
    m = re.fullmatch(r"matched_filter\.(.+)\.(peak|reduction|peak_nonlinear|peak_limited)", path)
    if m:
        words, unit = signal(m.group(1))
        if m.group(2)[4:5] == "_":
            return f"Peak {words}, " + ("with the nonlinear elements" if m.group(2)[5:] == "nonlinear"
                                        else "with the limits of the control law"), unit
        return (f"Peak {words}", unit) if m.group(2) == "peak" else (f"Reduction by the control law, {words}", "")
    m = re.fullmatch(r"force\.outputs\.(.+)\.(open|closed|reduction|t_open|t_closed|closed_linear|limited)", path)
    if m:
        words, unit = signal(m.group(1))
        loop = {"open": "fixed controls", "t_open": "fixed controls", "closed_linear": "control law, linear model",
                "limited": "control law with its limits"}.get(m.group(2), "control law")
        if m.group(2) == "reduction":
            return f"Reduction by the control law, {words}", ""
        return (f"Time of the peak, {words}, {loop}", "s") if m.group(2)[:2] == "t_" else (f"Peak {words}, {loop}", unit)
    m = re.fullmatch(r"actuator_use\.(.+?)[._](%s)" % "|".join(_USE), path)
    if m:
        what, unit = _USE[m.group(2)]
        load = re.fullmatch(r"(.+\.[FM][xyzbt](?:\.\w+)?)\.(.+)", m.group(1))
        if load:
            return f"Peak {what} of {load.group(2)} in the worst gust of {signal(load.group(1))[0]}", unit
        return f"Peak {what} of {m.group(1).replace('_', ' ')}", unit
    m = re.fullmatch(r"correlated_loads\.(.+\.[FM][xyzbt])\.(\w+\.[FM][xyzbt])", path)
    if m:
        (when, _), (words, unit) = signal(m.group(1)), signal(m.group(2))
        return _cap(f"{words} at the peak of the {when}"), unit
    m = re.fullmatch(r"turbulence\.outputs\.(.+)\.(design|Abar|N0|reduction)(?:_(open|closed))?(?:_hz)?", path)
    if m:
        words, unit = signal(m.group(1))
        head, unit = {"design": ("Design gust value", unit), "Abar": ("Rms per gust intensity", f"{unit} per m/s".strip()),
                      "N0": ("Zero crossings per second", "1/s"), "reduction": ("Reduction", "")}[m.group(2)]
        return f"{head}, {words}" + (f", {m.group(3)} loop" if m.group(3) else ""), unit
    m = re.fullmatch(r"flutter_([a-z]\w*)\.(\w+)", path)
    if m and m.group(2) in _POINT:
        name, unit = _POINT[m.group(2)]
        return f"{_cap(name)}, {METHODS.get(m.group(1), m.group(1))}", unit
    for head, (words, unit) in _GROUPS.items():
        if path.startswith(head + "."):
            name, own = signal(path[len(head) + 1:])
            return _cap(words.format(name)), (own + unit[1:] if own or len(unit) == 1 else "") if unit[:1] == "+" else unit
    return _in_words(path)


def _in_words(path: str) -> tuple[str, str]:
    """``rotor.through_flow`` -> 'Rotor: through flow'; the unit when the end of the name states it."""
    bare = re.sub(r":\d+\Z", "", path)
    unit = next((u for end, u in _UNITS if bare.endswith(end)), None)
    if unit is None:
        unit = "m/s" if re.match(r"V_(f|fold|div|rev)", bare.split(".")[-1]) else _component_unit(bare)
    if (hit := next((u for rx, name, u in _NAMES if name is None and u and rx.match(path)), None)):
        unit = hit
    head, _, last = path.rpartition(".")
    for end, u in _UNITS:                                        # the unit stands beside the name
        if u == unit and end.startswith("_") and "per" not in end and last.endswith(end) and len(last) > len(end):
            last = last[:-len(end)]
            break
    last = last.replace(":", " ").replace("_", " ")
    return _cap(f"{', '.join(head.split('.'))}: {last}".replace("_", " ") if head else last), unit


# ----------------------------------------------------------------- what is not a result
_NOT_A_RESULT = re.compile("|".join((
    # the model
    r"(model|geometry|export|defaults|jig|per_surface|modes_in_use|station_ref|root_loads_ref|whirl_airframe|vn\.(chord_m"
    r"|mass_kg|altitudes_m|wing_area_m2|n_max|n_min|lift_slope)|aspect_ratio|span|K_h|wing_body|actuator_(orders|hz)"
    r"|(plant|aero)_states\w*|feedback_gains|synthesis_[qr]|gvt_(pairs|test_modes|models_solved|start_\w+)|mass_ratio)\b",
    # the numerics
    r"(elapsed|t_end|steps|response_decayed|element_events|stores|store_release|static_completeness|correlated_loads"
    r"|trim_state|load_state|response_state|residual_vectors|stiffness_scan|aic_correction|statespace|sweep"
    r"|loads_net|critical_loads|whirl_derivatives\w*|whirl_compare|divergence_mode|turbulence_\w+|record_end_s"
    r"|post_gust_time|motion_period|end_over_peak|response_growth\w*|cycles_\w+|short_period_k|nodal_\w+|body_loads\.(on_nodes"
    r"|unattached)|k_(flutter|lco)_\w+|closed_stable_band|closed_unstable_speeds|tsd_(?!CL\Z|alpha)\w+)\b",
    r"n_\w+|rfa_|uq_|zona\d|gust_\w+|flutter_mode_|flutter_\w+_(boundary|participation|crossings|weak_crossings|converged"
    r"|statespace|unstable_entry)\b",
    r"(nose_down\.)?checked\.|(dt|nk|nsteps|nmodes|kmax|bref|[scx]_ref|F_g|U_sigma|iterations|objective)\Z",
    r".*(iterations|residual|tolerance|method_agreement|participation|rel_error)\w*\Z",
    r".*\.(P|N_ccw|whirl_index:\d+|momentum_residual|solidity)\Z|matched_filter\..*\.(?!(?:peak|peak_nonlinear|peak_limited|reduction)\Z)\w+\Z",
    # inputs, written back
    r"((response|rotor|load_case|gla|design|effectiveness|turbulence)[._])?(velocity|velocities|mach|Mach|density|rho|q"
    r"|altitude|dynamic_pressure|V|Uds|L|U_sigma)\Z|.*\.V\Z|(nz|ny|delta0\w*|velocity_range\S*|mach_numbers\S*"
    r"|required_\w+|lift_target|gravity\w*|gust_direction\S*|applied_forces\..*|control_schedules\..*|trim_links\..*|derivatives_given\..*)\Z",
    r"response\.deflection_deg\Z|heating\.(total_temperature|velocity|dynamic_pressure|reynolds_per_m|q_max_at(:\d+)?)\Z"
    r"|load_case\.(alpha_deg|s_force|cd0|deflections_deg\..*)\Z"
    r"|loads\.\w+\.(amplitude|duration|impulse|node|t0|pattern\S*)\Z",
    r".*\b(aero_mach|mach_difference|speed_of_sound)\Z",
)))


def is_result(path: str) -> bool:
    """False for a number that describes the model, the numerics or an input of the run."""
    return not _NOT_A_RESULT.match(path)


def offered(paths) -> list[str]:
    """The paths of results, without a second entry for the same number: the methods mdm / mam beside fsm, N0 beside
    N0_hz, the loads of the root beside those of the station "root", the slope per radian beside the one per degree."""
    have = set(paths)

    def twin(p):
        m = re.fullmatch(r"(.+)\.(mdm|mam)(\.\w+)?", p)
        if m:
            end = m.group(3) or ""
            return f"{m.group(1)}.fsm{end}" in have or m.group(2) == "mam" and f"{m.group(1)}.mdm{end}" in have
        if p.startswith("N0."):
            return True
        if (m := re.fullmatch(r"root_envelope\.(.+)", p)):
            return f"envelope.root.{m.group(1)}" in have
        if (m := re.fullmatch(r"root_loads\.([FM][xyz])", p)):
            return f"loads.root.{m.group(1)}" in have
        if (m := re.fullmatch(r"(\w+)_deg", p)):
            return f"controls_deg.{m.group(1)}" in have
        if (m := re.fullmatch(r"(flutter_\w+)_margin\.V_flutter", p)):
            return f"{m.group(1)}.eas" in have
        if p.endswith("CL_alpha_per_rad"):
            return p[:-3] + "deg" in have
        return p in ("response.lift_flexible", "response.lift_rigid") and "response.lift_N" in have

    return [p for p in paths if is_result(p) and not twin(p)]
