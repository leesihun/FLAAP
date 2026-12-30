"""Keys, indexed-key grammar and diagnostics of the general aeroservoelastic route (``model ase``).

The ``ase`` route runs on the two built-in plants (``structure section | goland_flap``, the original
static-output-feedback form with ``sensors`` / ``feedback_gains``) and, ZAERO-ASE style, on any builder
structure with ``controlN`` control surfaces.  The general form wires named blocks by signal name::

    actuatorN  control [, order, f_hz [, zeta [, tau]]]          or   control, tf, num=..., den=...
    sensorN    name, kind [, field=value ...]                     (see SENSOR_FORMAT)
    elementN   name, type [, field=value ...] in=..., out=...    (see ELEMENT_FORMAT)
    scheduleN  element, v|q|rho, x1, f1 [, x2, f2 ...]

An element output named ``<control>_cmd`` drives that control's actuator.  ``feedback_gains`` stays the
short form (a static gain matrix from the sensors to the actuator commands).

This module only parses and checks; :mod:`flaap.launcher.ase_routes` builds and runs the model.
"""
from __future__ import annotations

import re
from pathlib import Path

import numpy as np

from ..law_nonlinear import LAW_TYPES, LawElement
from .diagnostics import Severity
from . import words_spec as W
from .transient_spec import (TRANSIENT_INDEXED, TRANSIENT_LOAD_KEYS, TRANSIENT_STORE_KEYS, _floats, _tok,
                             load_store_rules, parse_fields)

NL_PLANTS = ("section", "goland_flap")
OLD_MODES = ("flutter_suppression", "margins", "gla")
NEW_MODES = ("mimo_margins", "turbulence", "response", "statespace", "flutter_freq", "synthesis", "force",
             "matched_filter")
SECTION_SENSORS = ("pitch", "pitch_rate", "plunge", "plunge_rate")
GOLAND_SENSORS = ("root_bending", "tip_accel")

ASE_DESCRIPTION = ("Aeroservoelasticity: actuators + sensors + control law (static output feedback or elements "
                   "wired by signal name, gain-scheduled) on the RFA state space of a built-in plant or of any "
                   "structure with controlN surfaces. The time responses (gla, response, force, matched_filter) take "
                   "nonlinearN rows (freeplay, friction, bilinear, cubic ...) at a hinge (hinge_dof) or a node.")

ASE_MODES = {
    "flutter_suppression": "open- vs closed-loop p-method flutter (V-g, root locus)",
    "margins": "loop Bode/Nyquist, gain/phase margins at 'velocity' and versus speed (per loop cut; speed where "
               "the required GM / PM is lost); open / closed-loop flutter speed",
    "gla": "1-cos gust load alleviation (goland_flap: root bending, flap demand; general: stationN loads)",
    "mimo_margins": "multivariable margins sigma_min(I + L), sigma_min(I + L^-1) with all loops broken at "
                    "loop_cut (default: every actuator command)",
    "turbulence": "von Karman continuous turbulence: RMS per unit sigma_w (A-bar) and design value of sensors, "
                  "deflections and station loads, open vs closed loop",
    "response": "closed-loop response to a step or tabulated input added at a named signal (command or "
                "disturbance)",
    "statespace": "open / closed-loop A, B, C, D with signal names at statespace_velocities "
                  "(ase_statespace.txt, ase_statespace.npz)",
    "flutter_freq": "closed-loop p-k flutter on the tabulated GAFs Q(ik) (no RFA) with the exact loop T(s), "
                    "compared with the state-space p-method",
    "force": "response to applied nodal forces (loadN) and store ejection (store_* / storeN), with the control law and "
             "with fixed controls: sensors, station loads, control deflections",
    "matched_filter": "worst gust of each load (matched filter) with the control law, compared with fixed controls",
}

SENSOR_KINDS = ("disp", "rate", "acc", "rot", "rot_rate", "rot_acc", "load", "modal", "modal_rate", "modal_acc",
                "control", "control_rate", "control_acc", "signal")
ELEMENT_TYPES = ("tf", "gain", "pid", "leadlag", "lowpass", "notch", "washout", "sum", "delay", "ss") + LAW_TYPES
MARCHING_MODES = ("gla", "response", "force", "matched_filter")   # modes that march nonlinear elements in time

ACTUATOR_FORMAT = ("control (or effectorN name) [, order, f_hz [, zeta [, tau]]] ... (order 1: tau = 1/(2 pi f_hz) unless given; "
                   "order 2: f_hz, zeta (default actuator_frequency, actuator_damping); order 3: second order x "
                   "1/(tau s + 1), tau required) or control, tf, num=b0,b1,..., den=a0,a1,... (descending powers "
                   "of s, strictly proper). The command input is <control>_cmd [rad], of an effector <name>_cmd [N or N m]")
SENSOR_FORMAT = ("name, kind [, field=value ...] ... kinds: disp | rate | acc at=x,y,z [dir=dx,dy,dz | dir=normal "
                 "(default 0,0,1; normal = local surface normal: dihedral, fin, any attitude)] "
                 "[method=spline|node] = displacement / velocity / acceleration of the point along dir "
                 "(spline: the aero-surface normal displacement evaluated at the point through the structural "
                 "spline, incl. control rotation; the direction must be within 26 deg of the surface normal "
                 "(|n.dir| >= 0.9), use dir=normal otherwise; node: nearest structural node, translation + "
                 "rotation x lever, plus the control rotation when the point lies on a control surface); "
                 "node=ID in place of at=: the motion of that structural grid itself (no control rotation); "
                 "rot | rot_rate | rot_acc at=x,y,z [axis=ax,ay,az (default 0,1,0)] = rotation of the surface "
                 "at the point about the unit axis (right-hand rule; axis 0,1,0 = nose-up pitch about the y "
                 "axis, a swept or streamwise gyro axis is given by its direction) [rad, rad/s, rad/s^2]; "
                 "load station=NAME [comp=fz|mx|my (default mx)] [method=mdm|fsm|aero] = stationN load "
                 "(station axes); modal | modal_rate | modal_acc mode=N (1-based); control | control_rate | "
                 "control_acc control=NAME = control deflection (rad, TE down); signal signal=NAME = any plant "
                 "output; every kind: gain=G (sensitivity)")
ELEMENT_FORMAT = ("name, type [, field=value ...] in=..., out=... ... types: tf num=,den= | gain k= (row-major "
                  "n_out x n_in) | pid kp=,ki=,kd=,tau= | leadlag k=,fz=,fp= [Hz] | lowpass f= [Hz] order=1|2 "
                  "zeta= | notch f= [Hz] zeta_num=,zeta_den= | washout f= [Hz] | sum in=+a,-b | delay t= [s] "
                  "order= (Pade) | ss file= (or the ss_file key) prefix= (.npz, .op4 or FLAAP txt); out "
                  "defaults to the element name; out=<control>_cmd drives that actuator. Nonlinear types, in the units of the signal: "
                  "limit max= (or lo=,hi=) rate= [per s] | deadband width= | table x=,y= [extend=yes] | "
                  "scale x=,f= [extend=yes] in=a,z (a times f(z)) | product k= in=a,b; every one: slope= gain in linear analyses "
                  "(default: slope at zero, deadband 1). gla, response, force and matched_filter march them in time")
EFFECTOR_FORMAT = ("field=value ... [fields: name=label; node=ID | at=x,y,z (nearest node); dof=fx|fy|fz|mx|my|mz | "
                   "dir=dx,dy,dz (force direction) | mdir=mx,my,mz (moment axis); amp=weight (default 1); or modal=p1,p2,... "
                   "(generalized load on each structural mode, in place of the node)]. The actuator output times the weight "
                   "is the force [N] or moment [N m]; rows with the same name act together (a jet over several nodes, "
                   "the two end moments of a piezo patch). The command input is <name>_cmd")
SCHEDULE_FORMAT = ("target, v|q|rho, x1, f1 [, x2, f2 ...] (element outputs x f(V [m/s], q [Pa] or air density [kg/m3]), "
                   "linear, held outside)")

ASE_INDEXED = {
    "actuator": (re.compile(r"^actuator(\d+)$"), ACTUATOR_FORMAT),
    "sensor": (re.compile(r"^sensor(\d+)$"), SENSOR_FORMAT),
    "element": (re.compile(r"^element(\d+)$"), ELEMENT_FORMAT),
    "schedule": (re.compile(r"^schedule(\d+)$"), SCHEDULE_FORMAT),
    "effector": (re.compile(r"^effector(\d+)$"), EFFECTOR_FORMAT),
}

ASE_GENERAL_KEYS: dict[str, tuple[str, str]] = {
    "structure": ("section | goland_flap (built-in plants), or any builder structure (goland, plate, nastran, "
                  "calculix, ...) whose controlN surfaces are the actuated controls", "str"),
    "sensors": ("section: pitch, pitch_rate, plunge, plunge_rate | goland_flap: root_bending, tip_accel; general "
                "plant: the sensorN names in the order of the feedback_gains columns (default: all sensorN)",
                "list"),
    "feedback_gains": ("static output feedback u_cmd = K y: one gain per sensor (one actuator), or n_act x "
                       "n_sens values row-major (actuators in actuatorN / controlN order, sensors in 'sensors' "
                       "order); ignored when elementN gives the control law", "list"),
    "actuator_frequency": ("actuator bandwidth [Hz] of the 2nd-order actuators (default for actuatorN)", "float"),
    "actuator_damping": ("actuator damping ratio (default for actuatorN)", "float"),
    "actuator_limit": ("gla / response / force / matched_filter: largest actuator deflection [deg], for an effectorN its largest force [N] or moment [N m] (one value, or one per actuator): the command "
                       "of each actuator is held within +/- this value; the response with the limits is written next to "
                       "the linear one", "list"),
    "actuator_rate_limit": ("gla / response / force / matched_filter: largest rate of the actuator command [deg/s], for an effectorN [N/s] or [N m/s] (one value, or one per "
                            "actuator)", "list"),
    "rfa": ("general plant: rational approximation of the GAFs, roger (default; nlag lag terms per mode) | "
            "minstate (Karpel minimum state, nlag lag states in total)", "str"),
    "rfa_max_error": ("general plant: the run stops when the relative error |Q_rfa - Q| / |Q| of the rational "
                      "approximation of the GAFs (gust column too for gla / turbulence / matched_filter) exceeds this value "
                      "(default 0.10; 0 = only warn).  Raise nlag, use rfa minstate or a denser k_list/kmax", "float"),
    "control_mass": ("general plant: control-surface mass [kg] (modelled half), spread over its boxes -> the "
                     "inertial coupling M_ctrl of the control acceleration to the wing modes, or the inertia of a control "
                     "with hinge_dof (one value, or one per control: those of hinge_dof first, then the other actuated ones)",
                     "list"),
    "hinge_inertia": ("general plant: control inertia about its hinge [kg m^2] (replaces the one from "
                      "control_mass; several values in the order of control_mass)", "list"),
    "hinge_static_moment": ("general plant: control static moment about its hinge [kg m], c.g. aft positive "
                            "(replaces the one from control_mass); none of the three: M_ctrl = 0. Several values in "
                            "the order of control_mass", "list"),
    "required_gm_db": ("margins: required gain margin [dB] (default 6)", "float"),
    "required_pm_deg": ("margins: required phase margin [deg] (default 45)", "float"),
    "margins_method": ("margins / mimo_margins: loop transfer function from rfa (default; the state space with the rational "
                       "fit of the aerodynamics) | direct (the tabulated GAFs at every frequency, no fit; the unstable "
                       "poles of the open loop are counted by the argument principle). direct: load sensors with "
                       "method=mdm only, no built-in section", "str"),
    "loop_cut": ("margins / mimo_margins: signals where the loops are broken (actuator commands <control>_cmd or "
                 "sensor names; default every actuator command)", "list"),
    "statespace_velocities": ("statespace: speeds [m/s] of the written A, B, C, D (default: velocity)", "list"),
    "response_signal": ("response: signal the input is added to (<control>_cmd = command, a sensor or element "
                        "output = disturbance)", "str"),
    "response_input": ("response: step (default) | table", "str"),
    "response_amplitude": ("response: step size (rad for commands, N or N m for those of an effectorN, sensor units "
                           "otherwise; default 0.01745 = 1 deg, no default for an effectorN)", "float"),
    "response_table": ("response table: t1, u1, t2, u2, ... (piecewise linear, 0 before t1, held after)", "list"),
    "ss_file": ("state-space file of an elementN of type ss without file= (.npz A, B, C, D; .op4; FLAAP txt "
                "table blocks, e.g. ase_statespace.txt with prefix=closed_1)", "path"),
    "t_end": ("gla / response / force: simulation end time [s] (force default: end of the last load / release + 5 "
              "periods of the lowest elastic mode)", "float"),
    "dt": ("gla / response / force: time step [s]", "float"),
}

ASE_MODE_KEYS: dict[str, tuple[str, ...]] = {
    "methods": (), "weak_crossing_g": (),
    "gust_amplitude": ("gla",), "gust_gradients": ("gla",),
    "t_end": ("gla", "response", "force"), "dt": ("gla", "response", "force"),
    "actuator_limit": ("gla", "response", "force", "matched_filter"),
    "actuator_rate_limit": ("gla", "response", "force", "matched_filter"),
    "velocity": ("margins", "gla", "mimo_margins", "turbulence", "response", "statespace", "force", "matched_filter"),
    # the sweep of the flutter / margin / V_f runs; mimo_margins, response and statespace work at one speed
    "velocities": ("flutter_suppression", "margins", "gla", "turbulence", "flutter_freq", "force", "matched_filter"),
    "required_gm_db": ("margins",), "required_pm_deg": ("margins",),
    "loop_cut": ("margins", "mimo_margins"), "margins_method": ("margins", "mimo_margins"),
    "statespace_velocities": ("statespace",),
    "response_signal": ("response",), "response_input": ("response",), "response_amplitude": ("response",),
    "response_table": ("response",),
    "turbulence_length": ("turbulence", "matched_filter"), "turbulence_intensity": ("turbulence", "matched_filter"),
    "matched_loads": ("matched_filter",),
    # applied forces and stores: the keys of the transient route
    **{k: ("force",) for k in (*TRANSIENT_LOAD_KEYS, *TRANSIENT_STORE_KEYS) if k not in ("t_end", "dt", "in_vacuo")},
    "in_vacuo": (),
    **{k: ("gla", "response", "force", "matched_filter") for k in ("nonlinear_residual", "nonlinear_check_tol")},
}

_E = ("structure", "sensors", "feedback_gains", "actuator_frequency")
ASE_ESSENTIAL: dict[str, tuple[str, ...]] = {
    "flutter_suppression": _E + ("velocities",),
    "margins": _E + ("velocity", "velocities", "required_gm_db", "required_pm_deg", "loop_cut"),
    "gla": _E + ("velocity", "gust_amplitude", "gust_gradients", "actuator_limit", "actuator_rate_limit"),
    "mimo_margins": _E + ("velocity", "loop_cut"),
    "turbulence": _E + ("velocity", "turbulence_length", "turbulence_intensity"),
    "response": _E + ("velocity", "response_signal", "response_input", "response_amplitude", "t_end", "actuator_limit",
                      "actuator_rate_limit"),
    "statespace": _E + ("velocity", "statespace_velocities"),
    "flutter_freq": _E + ("velocities",),
    "force": _E + ("velocity", "t_end", "response_nodes", "actuator_limit", "actuator_rate_limit"),
    "matched_filter": _E + ("velocity", "matched_loads", "turbulence_length", "turbulence_intensity", "actuator_limit",
                            "actuator_rate_limit"),
}

ASE_DEFAULTS_GENERAL = {"rfa": "roger", "rfa_max_error": 0.10, "required_gm_db": 6.0, "required_pm_deg": 45.0,
                        "response_input": "step", "response_amplitude": float(np.radians(1.0))}


# ----------------------------------------------------------------- tokens
def _numbered(vals: dict, kind: str) -> list[str]:
    rx = ASE_INDEXED[kind][0]
    return sorted((k for k in vals if rx.match(k)), key=lambda k: int(rx.match(k).group(1)))


def _split(value):
    """``value`` (as parsed) -> (positional tokens before the first ``field=value``, fields)."""
    items = value if isinstance(value, (list, tuple)) else [value]
    head = [_tok(x).strip() for x in items]
    head = head[:next((i for i, t in enumerate(head) if "=" in t), len(head))]
    gap = next((i for i, t in enumerate(head) if not t and any(head[i:])), None)
    if gap is not None:                                    # the values after it would move one place to the left
        raise ValueError(f"value {gap + 1} is empty")
    text = re.sub(r"\s*=\s*", "=", " ".join(_tok(x) for x in items))
    toks = [t for t in re.split(r"[\s,;]+", text) if t]
    i = 0
    while i < len(toks) and "=" not in toks[i]:
        i += 1
    return toks[:i], (parse_fields(toks[i:]) if i < len(toks) else {})


def _num(t, what):
    try:
        return float(t)
    except ValueError:
        raise ValueError(f"{what}: number expected, got {t!r}") from None


def _vec3(fields, key, default=None):
    if key not in fields:
        if default is None:
            raise ValueError(f"{key}=x,y,z is required")
        return np.asarray(default, float)
    return np.asarray(_floats(fields, key, 3, "3 (x, y, z)"), float)


def _only_fields(fields, allowed, what):
    bad = sorted(set(fields) - set(allowed))
    if bad:
        raise ValueError(f"{what}: unknown field(s) {', '.join(bad)} (allowed: {', '.join(allowed)})")


def _single(fields, key, default=None):
    if key not in fields:
        if default is None:
            raise ValueError(f"{key}= is required")
        return default
    if len(fields[key]) != 1:
        raise ValueError(f"{key} needs one value (got {' '.join(fields[key]) or 'none'})")
    return fields[key][0]


# ----------------------------------------------------------------- actuators
def actuator_spec(value, f_def: float = 20.0, z_def: float = 0.7) -> dict:
    """``actuatorN`` -> ``{control, num, den, order, text}``."""
    pos, f = _split(value)
    if not pos:
        raise ValueError("the first field is the control name")
    ctrl = pos[0]
    if len(pos) >= 2 and pos[1] == "tf":
        _only_fields(f, ("num", "den"), "actuator tf")
        if len(pos) > 2 or "num" not in f or "den" not in f:
            raise ValueError("tf actuator: control, tf, num=b0,b1,..., den=a0,a1,...")
        num, den = np.asarray(_floats(f, "num"), float), np.asarray(_floats(f, "den"), float)
        nd = np.trim_zeros(den, "f").size - 1
        nn = np.trim_zeros(num, "f").size - 1
        if nd < 1 or nd - nn < 1:
            raise ValueError("tf actuator: the transfer function must be strictly proper (deg num < deg den)")
        return dict(control=ctrl, num=num, den=den, order=nd, text=f"tf num={num.tolist()} den={den.tolist()}")
    _only_fields(f, ("order", "f", "zeta", "tau"), "actuator")
    nums = [_num(t, "actuator") for t in pos[1:]]
    if len(nums) > 4:
        raise ValueError("actuator: control, order, f_hz, zeta, tau (at most 4 numbers)")
    order = int(nums[0]) if nums else int(_num(_single(f, "order", "2"), "order"))
    fh = nums[1] if len(nums) > 1 else _num(_single(f, "f", str(f_def)), "f")
    z = nums[2] if len(nums) > 2 else _num(_single(f, "zeta", str(z_def)), "zeta")
    tau = nums[3] if len(nums) > 3 else (_num(_single(f, "tau"), "tau") if "tau" in f else None)
    if order not in (1, 2, 3):
        raise ValueError(f"actuator order {order}: 1, 2 or 3")
    if fh <= 0 and not (order == 1 and tau):
        raise ValueError("actuator: f_hz must be > 0")
    wn = 2 * np.pi * fh
    if order == 1:
        tau = tau if tau else 1.0 / wn
        num, den = np.array([1.0]), np.array([tau, 1.0])
        text = f"1st order, tau = {tau:.4g} s"
    elif order == 2:
        num, den = np.array([wn * wn]), np.array([1.0, 2 * z * wn, wn * wn])
        text = f"2nd order, {fh:g} Hz, zeta {z:g}"
    else:
        if not tau or tau <= 0:
            raise ValueError("actuator order 3 needs tau > 0 (5th number or tau=)")
        num, den = np.array([wn * wn]), np.polymul([1.0, 2 * z * wn, wn * wn], [tau, 1.0])
        text = f"3rd order, {fh:g} Hz, zeta {z:g}, tau {tau:g} s"
    return dict(control=ctrl, num=num, den=den, order=order, text=text)


def actuator_specs(vals: dict) -> list[dict]:
    fd = float(vals.get("actuator_frequency", 20.0) or 20.0)
    zd = float(vals.get("actuator_damping", 0.7) or 0.7)
    out = []
    for k in _numbered(vals, "actuator"):
        try:
            d = actuator_spec(vals[k], fd, zd)
        except ValueError as e:
            raise ValueError(f"{k}: {e}") from None
        d["key"] = k
        out.append(d)
    return out


# --------------------------------------------------------------- effectors
def effector_row(value, key: str) -> dict:
    """One ``effectorN`` row -> ``{name, key, amp, modal}`` or ``{name, key, amp, node | at, dof | dir | mdir}``."""
    from .transient_spec import _floats as floats, _one, parse_fields
    from .trim_ext_spec import FORCE_FIELDS, force_spec
    f = parse_fields(value)
    bad = [k for k in f if k not in FORCE_FIELDS + ("modal",)]
    if bad:
        raise ValueError(f"unknown field(s) {', '.join(bad)}; fields: {', '.join(FORCE_FIELDS + ('modal',))}")
    if "modal" in f:
        other = [k for k in f if k not in ("name", "modal", "amp")]
        if other:
            raise ValueError(f"modal= gives the load on each mode and takes no {', '.join(other)}")
        p = floats(f, "modal")
        if not any(p):
            raise ValueError("modal= needs at least one value that is not zero")
        d = {"name": _one(f, "name") if "name" in f else key, "key": key, "modal": p,
             "amp": floats(f, "amp", 1)[0] if "amp" in f else 1.0}
    else:
        d = force_spec(value, key)
        d["amp"] = 1.0 if d["amp"] is None else d["amp"]
    if d["amp"] == 0:
        raise ValueError("amp must not be 0")
    return d


def effector_specs(vals: dict, bad=None) -> list[dict]:
    """The force effectors ``[{name, key, unit, rows}]``: the ``effectorN`` rows grouped by name.  ``unit`` of the actuator
    output: N, N m (moments only) or "" (``modal=``).  ``bad(key, error)`` receives a row that does not parse."""
    out: dict[str, dict] = {}
    for k in _numbered(vals, "effector"):
        try:
            d = effector_row(vals[k], k)
            e = out.get(d["name"])
            if e and ("modal" in d or "modal" in e["rows"][0]):
                raise ValueError(f"{d['name']} is already given by {e['key']}; an effector with modal= has one row")
        except (ValueError, TypeError) as exc:
            if bad is None:
                raise ValueError(f"{k}: {exc}") from None
            bad(k, exc)
            continue
        out.setdefault(d["name"], {"name": d["name"], "key": k, "rows": []})["rows"].append(d)
    for e in out.values():
        r = e["rows"]
        moment = all("mdir" in d or str(d.get("dof", "")).startswith("m") for d in r)
        e["unit"] = "" if "modal" in r[0] else "N m" if moment else "N"
    return list(out.values())


def effector_names(vals: dict) -> list[str]:
    return [e["name"] for e in effector_specs(vals, lambda k, exc: None)]


# ----------------------------------------------------------------- sensors
_SENSOR_FIELDS = {
    "disp": ("at", "node", "dir", "method", "gain"), "rate": ("at", "node", "dir", "method", "gain"),
    "acc": ("at", "node", "dir", "method", "gain"),
    "rot": ("at", "node", "axis", "method", "gain"), "rot_rate": ("at", "node", "axis", "method", "gain"),
    "rot_acc": ("at", "node", "axis", "method", "gain"),
    "load": ("station", "comp", "method", "gain"),
    "modal": ("mode", "gain"), "modal_rate": ("mode", "gain"), "modal_acc": ("mode", "gain"),
    "control": ("control", "gain"), "control_rate": ("control", "gain"), "control_acc": ("control", "gain"),
    "signal": ("signal", "gain"),
}


def sensor_spec(value) -> dict:
    """``sensorN`` -> ``{name, kind, ...}``."""
    pos, f = _split(value)
    if len(pos) != 2:
        raise ValueError("name, kind [, field=value ...]")
    name, kind = pos
    if kind not in SENSOR_KINDS:
        raise ValueError(f"sensor kind {kind!r}: one of {', '.join(SENSOR_KINDS)}")
    _only_fields(f, _SENSOR_FIELDS[kind], f"sensor kind {kind}")
    d = dict(name=name, kind=kind, gain=_num(_single(f, "gain", "1"), "gain"))
    if kind in ("disp", "rate", "acc", "rot", "rot_rate", "rot_acc"):
        key = "axis" if kind.startswith("rot") else "dir"
        if "node" in f:                                 # node=ID: that structural grid itself (its own motion only)
            if "at" in f or f.get("method", ["node"]) != ["node"] or f.get(key) == ["normal"]:
                raise ValueError("node=ID is the grid itself: no at=, method=node, no dir=normal")
            try:
                d["node"] = int(_single(f, "node"))
            except ValueError:
                raise ValueError("node= is a structural grid id (integer)") from None
            d["at"] = None
        else:
            d["at"] = _vec3(f, "at")
        d["method"] = _single(f, "method", "node" if "node" in d else "spline")
        if d["method"] not in ("spline", "node"):
            raise ValueError("method=spline|node")
        if key == "dir" and f.get("dir") == ["normal"]:        # dir=normal: the local surface normal (any dihedral)
            if d["method"] != "spline":
                raise ValueError("dir=normal needs method=spline (the aero-surface normal at the point)")
            d["dir"] = "normal"
        else:
            v = _vec3(f, key, (0.0, 1.0, 0.0) if key == "axis" else (0.0, 0.0, 1.0))
            if np.linalg.norm(v) == 0:
                raise ValueError(f"{key} must not be zero")
            d[key] = v / np.linalg.norm(v)
        d["deriv"] = {"disp": 0, "rot": 0, "rate": 1, "rot_rate": 1, "acc": 2, "rot_acc": 2}[kind]
    elif kind == "load":
        d["station"] = _single(f, "station")
        comp = _single(f, "comp", "mx")
        if comp not in ("fz", "mx", "my"):
            raise ValueError("comp=fz|mx|my")
        d["comp"] = {"fz": "Fz", "mx": "Mx", "my": "My"}[comp]
        d["method"] = _single(f, "method", "") or None
        if d["method"] not in (None, "mdm", "fsm", "aero"):
            raise ValueError("method=mdm|fsm|aero")
    elif kind.startswith("modal"):
        m = _num(_single(f, "mode"), "mode")
        if m < 1 or m != int(m):
            raise ValueError("mode= is a 1-based mode number")
        d["mode"] = int(m)
        d["deriv"] = {"modal": 0, "modal_rate": 1, "modal_acc": 2}[kind]
    elif kind.startswith("control"):
        d["control"] = _single(f, "control")
        d["deriv"] = {"control": 0, "control_rate": 1, "control_acc": 2}[kind]
    else:
        d["signal"] = _single(f, "signal")
    return d


def sensor_specs(vals: dict) -> list[dict]:
    out = []
    for k in _numbered(vals, "sensor"):
        try:
            d = sensor_spec(vals[k])
        except ValueError as e:
            raise ValueError(f"{k}: {e}") from None
        d["key"] = k
        out.append(d)
    return out


# ----------------------------------------------------------------- control-law elements
_ELEM_FIELDS = {
    "tf": ("num", "den"), "gain": ("k",), "pid": ("kp", "ki", "kd", "tau"), "leadlag": ("k", "fz", "fp"),
    "lowpass": ("f", "order", "zeta"), "notch": ("f", "zeta_num", "zeta_den"), "washout": ("f",),
    "sum": (), "delay": ("t", "order"), "ss": ("file", "prefix"),
    "limit": ("max", "lo", "hi", "rate", "slope"), "deadband": ("width", "slope"), "table": ("x", "y", "extend", "slope"),
    "scale": ("x", "f", "extend", "slope"), "product": ("k", "slope"),
}


def element_spec(value) -> dict:
    """``elementN`` -> ``{name, type, fields, inputs, outputs, signs}``."""
    pos, f = _split(value)
    if len(pos) != 2:
        raise ValueError("name, type [, field=value ...] in=..., out=...")
    name, typ = pos
    if typ not in ELEMENT_TYPES:
        raise ValueError(f"element type {typ!r}: one of {', '.join(ELEMENT_TYPES)}")
    _only_fields(f, _ELEM_FIELDS[typ] + ("in", "out"), f"element type {typ}")
    ins = list(f.pop("in", []))
    outs = list(f.pop("out", [])) or ([] if typ == "ss" else [name])
    signs = None
    if typ == "sum":
        if not ins:
            raise ValueError("sum: in=+a,-b,... is required")
        signs = [-1.0 if s.startswith("-") else 1.0 for s in ins]
        ins = [s.lstrip("+-") for s in ins]
    elif typ != "ss" and not ins:
        raise ValueError("in= (input signal name) is required")
    if typ in ("scale", "product"):
        if len(ins) != 2 or len(outs) != 1 or ins[0] == ins[1]:
            raise ValueError(f"{typ}: two different input signals and one output signal, in=a,b"
                             + (" (a is multiplied by f(b))" if typ == "scale" else ""))
    elif typ not in ("gain", "ss") and (len(ins) != 1 or len(outs) != 1):
        if typ != "sum" or len(outs) != 1:
            raise ValueError(f"{typ}: one input and one output signal")
    if typ == "gain" and len(outs) < 1:
        raise ValueError("gain: out= is required")
    for s in ins + outs:
        if not re.match(r"^[A-Za-z_][\w.:]*$", s):
            raise ValueError(f"signal name {s!r}: letters, digits, _ . : (starting with a letter)")
    return dict(name=name, type=typ, fields=f, inputs=ins, outputs=outs, signs=signs)


def element_specs(vals: dict) -> list[dict]:
    out = []
    for k in _numbered(vals, "element"):
        try:
            d = element_spec(vals[k])
        except ValueError as e:
            raise ValueError(f"{k}: {e}") from None
        d["key"] = k
        out.append(d)
    names = [d["name"] for d in out]
    dup = sorted({n for n in names if names.count(n) > 1})
    if dup:
        raise ValueError(f"elementN: element name(s) {dup} used twice")
    return out


def law_element(d: dict):
    """:class:`flaap.law_nonlinear.LawElement` of a parsed nonlinear element, ``None`` for a linear one."""
    f, typ = d["fields"], d["type"]
    if typ not in LAW_TYPES:
        return None
    g = lambda key, default=None: _num(_single(f, key, default), key)  # noqa: E731
    p = {}
    if typ == "limit":
        if "max" in f and ("lo" in f or "hi" in f):
            raise ValueError("limit: give max= (both signs) or lo= and hi=, not both")
        if not {"max", "lo", "hi", "rate"} & set(f):
            raise ValueError("limit: max= (or lo=, hi=) or rate= is required")
        if "max" in f and g("max") <= 0:
            raise ValueError("limit: max= must be above 0")
        p = {"lo": -g("max"), "hi": g("max")} if "max" in f else {"lo": g("lo", "-inf"), "hi": g("hi", "inf")}
        if "rate" in f:
            p["rate"] = g("rate")
            if p["rate"] <= 0:
                raise ValueError("limit: rate= must be above 0")
    elif typ == "deadband":
        if "width" not in f:
            raise ValueError("deadband: width= is required (half of the full band: no output for |input| <= width)")
        p["width"] = g("width")
    elif typ in ("table", "scale"):
        y = "y" if typ == "table" else "f"
        if "x" not in f or y not in f:
            raise ValueError(f"{typ}: x= and {y}= are required, one value of {y} per value of x")
        p = {"x": _floats(f, "x"), "y": _floats(f, y)}
        e = str(_single(f, "extend", "no"))
        if e not in ("yes", "no"):
            raise ValueError(f"{typ}: extend= is yes (last slope goes on) or no (last value is held)")
        p["extend"] = e == "yes"
    else:
        p["k"] = g("k", "1")
    return LawElement(d["name"], typ, list(d["inputs"]), d["outputs"][0], p, g("slope") if "slope" in f else None)


def element_block(d: dict, base_dir=None, ss_file=None):
    """StateSpace of one parsed element (signal-named inputs / outputs)."""
    from .. import ase as A
    f, typ, ins, outs = d["fields"], d["type"], d["inputs"], d["outputs"]
    g = lambda key, default=None: _num(_single(f, key, None if default is None else str(default)), key)  # noqa: E731
    two_pi = 2 * np.pi
    if typ == "tf":
        if "num" not in f or "den" not in f:
            raise ValueError("tf: num= and den= are required")
        return A.tf(_floats(f, "num"), _floats(f, "den"), ins[0], outs[0])
    if typ == "gain":
        k = np.asarray(_floats(f, "k"), float) if "k" in f else None
        if k is None or k.size != len(ins) * len(outs):
            raise ValueError(f"gain: k= needs {len(outs)} x {len(ins)} = {len(ins) * len(outs)} values (row-major)")
        return A.gain(k.reshape(len(outs), len(ins)), ins, outs)
    if typ == "pid":
        tau = g("tau", 0.0)
        return A.pid(g("kp", 0.0), g("ki", 0.0), g("kd", 0.0), tau if tau > 0 else None, ins[0], outs[0])
    if typ == "leadlag":
        return A.lead_lag(g("k", 1.0), two_pi * g("fz"), two_pi * g("fp"), ins[0], outs[0])
    if typ == "lowpass":
        return A.lowpass(two_pi * g("f"), int(g("order", 2)), g("zeta", 0.7071), ins[0], outs[0])
    if typ == "notch":
        return A.notch(two_pi * g("f"), g("zeta_num", 0.02), g("zeta_den", 0.5), ins[0], outs[0])
    if typ == "washout":
        return A.washout(two_pi * g("f"), ins[0], outs[0])
    if typ in LAW_TYPES:                                 # the gain that linear analyses use
        return A.gain(np.array([law_element(d).gains]), ins, outs)
    if typ == "sum":
        return A.sumblk(outs[0], ins, d["signs"])
    if typ == "delay":
        return A.pade_delay(g("t"), int(g("order", 2)), ins[0], outs[0])
    # ss
    path = _single(f, "file", "") or ss_file
    if not path:
        raise ValueError(f"ss: give file= or the {W.label('ss_file')}")
    p = Path(path)
    if not p.is_absolute() and base_dir is not None:
        p = Path(base_dir) / p
    if not p.exists():
        raise ValueError(f"ss: file {p} not found (file= is lowercased by the parser; use the {W.label('ss_file')} for "
                         "mixed-case paths)")
    pre = _single(f, "prefix", "") or None
    return A.load_state_space(p, ins or None, outs or None, prefix=pre)


# ----------------------------------------------------------------- schedules
def schedule_spec(value):
    from ..ase import Schedule
    pos, f = _split(value)
    if f:
        raise ValueError("target, v|q|rho, x1, f1 [, x2, f2 ...] (no field=value)")
    if len(pos) < 4 or (len(pos) - 2) % 2:
        raise ValueError("target, v|q|rho, x1, f1 [, x2, f2 ...]")
    tgt, var = pos[0], pos[1]
    if var not in ("v", "q", "rho"):
        raise ValueError(f"schedule variable {var!r}: v (true airspeed), q (dynamic pressure) or rho (air density)")
    xs = [_num(t, "schedule") for t in pos[2::2]]
    fs = [_num(t, "schedule") for t in pos[3::2]]
    if len(set(xs)) != len(xs):
        raise ValueError("schedule: repeated breakpoints")
    return Schedule(tgt, var, np.asarray(xs), np.asarray(fs))


def schedule_specs(vals: dict) -> list:
    out = []
    for k in _numbered(vals, "schedule"):
        try:
            out.append(schedule_spec(vals[k]))
        except ValueError as e:
            raise ValueError(f"{k}: {e}") from None
    return out


# ----------------------------------------------------------------- helpers
def _has(vals, kind):
    return any(ASE_INDEXED[kind][0].match(k) for k in vals)


def is_general(vals: dict) -> bool:
    """True when the run needs the general ASE path (not the original built-in-plant code)."""
    return (str(vals.get("structure", "section")) not in NL_PLANTS or vals.get("mode") in NEW_MODES
            or any(_has(vals, k) for k in ASE_INDEXED)
            or any(_lst(vals.get(k)) for k in ("actuator_limit", "actuator_rate_limit"))
            or (vals.get("mode") == "margins"           # required margins / chosen cut: evaluated by the general path
                and any(vals.get(k) not in (None, "", []) for k in ("required_gm_db", "required_pm_deg", "loop_cut", "margins_method"))))


def _lst(x):
    if x is None:
        return []
    return [str(t) for t in (x if isinstance(x, (list, tuple)) else [x])]


def control_names(vals: dict) -> list[str]:
    """controlN and control_linkN names given in the config (presets may add more)."""
    names = []
    for k in sorted(vals):
        if re.match(r"^control\d+$", k) or re.match(r"^control_link\d+$", k):
            v = vals[k]
            names.append(str(v[0] if isinstance(v, list) else v).split(",")[0].strip())
    return names


def station_names(vals: dict) -> list[str]:
    return [str(vals[k][0] if isinstance(vals[k], list) else vals[k]) for k in sorted(vals)
            if re.match(r"^station\d+$", k)]


PRESET_CONTROLS = {"goland_ctrl": None, "demo_aircraft": None}     # presets that may bring their own controls

_BUILTIN_SENSOR_TEXT = {
    "pitch": "pitch angle of the wing section [rad]", "pitch_rate": "pitch rate [rad/s]",
    "plunge": "plunge displacement [m]", "plunge_rate": "plunge velocity [m/s]",
    "root_bending": "wing root bending moment [N m]", "tip_accel": "wing tip acceleration [m/s^2]",
}
_SENSOR_KIND_TEXT = {
    "disp": "displacement at a point [m]", "rate": "velocity at a point [m/s]", "acc": "acceleration at a point [m/s^2]",
    "rot": "rotation at a point [rad]", "rot_rate": "rotation rate at a point [rad/s]",
    "rot_acc": "rotation acceleration at a point [rad/s^2]", "load": "station load",
    "modal": "modal displacement", "modal_rate": "modal velocity", "modal_acc": "modal acceleration",
    "control": "control-surface rotation [rad]", "control_rate": "control-surface rotation rate [rad/s]",
    "control_acc": "control-surface rotation acceleration [rad/s^2]",
}


def response_signal_choices(vals: dict) -> list[tuple[str, str]]:
    """Names the ASE command-response input (``response_signal``) can be added to in the case ``vals``
    (the resolved values), each with a one-line description: actuator commands ``<control>_cmd``, the
    sensors, and the outputs of the control-law elements.  A row that does not parse is skipped (its own
    diagnostic reports it)."""
    struct = str(vals.get("structure", "section"))
    out: dict[str, str] = {}
    if struct in NL_PLANTS:
        ctrl = "beta" if struct == "section" else "flap"
        out[f"{ctrl}_cmd"] = f"command of the {ctrl} actuator [rad]"
        for n in (SECTION_SENSORS if struct == "section" else GOLAND_SENSORS):
            out.setdefault(n, "sensor: " + _BUILTIN_SENSOR_TEXT.get(n, n))
    acts = []
    for k in _numbered(vals, "actuator"):
        try:
            acts.append(actuator_spec(vals[k], float(vals.get("actuator_frequency", 20.0) or 20.0),
                                      float(vals.get("actuator_damping", 0.7) or 0.7)))
        except (ValueError, TypeError):
            continue
    effs = {} if struct in NL_PLANTS else {e["name"]: e["unit"] for e in effector_specs(vals, lambda k, exc: None)}
    ctrls = [d["control"] for d in acts] or ([] if struct in NL_PLANTS else control_names(vals) + list(effs))
    for c in ctrls:
        out.setdefault(f"{c}_cmd", f"command of the actuator of control {c} [rad]" if c not in effs else
                       f"command of the force effector {c}" + (f" [{effs[c]}]" if effs[c] else ""))
    if struct not in NL_PLANTS:
        for k in _numbered(vals, "sensor"):
            try:
                d = sensor_spec(vals[k])
            except (ValueError, TypeError):
                continue
            extra = f" ({d['comp']} at station {d['station']})" if d["kind"] == "load" else ""
            out.setdefault(d["name"], "sensor: " + _SENSOR_KIND_TEXT.get(d["kind"], d["kind"]) + extra)
    for k in _numbered(vals, "element"):
        try:
            d = element_spec(vals[k])
        except (ValueError, TypeError):
            continue
        for o in d["outputs"]:
            if o not in out:
                out[o] = f"output of element {d['name']} ({d['type']}): a disturbance added inside the control law"
    return list(out.items())


# ----------------------------------------------------------------- diagnostics
def ase_general_rules(pc, vals: dict, rep) -> None:
    """CFG-ASE-0xx: grammar of actuatorN / sensorN / elementN / scheduleN and the signal wiring."""
    if vals.get("model") != "ase":
        return

    def add(code, sev, msg, key, hint=None, strict=False):
        rep.add(code, sev, msg, field_name=key, location=pc.location(key), hint=hint, promote_in_strict=strict)

    struct = str(vals.get("structure", "section"))
    nl = struct in NL_PLANTS
    mode = vals.get("mode")
    if nl:
        from .nonlinear_spec import plant_unused
        own = [k for k in ("rfa", "rfa_max_error", "modes_select", "modes_omit") if k in pc.values]
        own += [k for k in plant_unused(pc, vals, struct, rep) if k not in own]
        if struct == "goland_flap" and mode in ("turbulence", "matched_filter") and "altitude" in own:
            own.remove("altitude")                          # the turbulence intensity of the specification
        if "aero_method" in own and str(vals.get("aero_method", "auto")).lower() in ("auto", "dlm"):
            own.remove("aero_method")
        if own:
            add("CFG-NL-001", Severity.WARNING, f"{', '.join(own)}: not used, because the built-in plant {struct} has "
                "its own flap, incompressible aerodynamics and air density (set density to change it).", own[0],
                hint="Remove the line, or use structure goland / plate / nastran ... with controlN.", strict=True)
    if not nl and not vals.get("aero_deck") and not vals.get("spline_parts"):
        nc = sum(1 for x in vals if re.match(r"^(control|control_link)\d+$", x))
        for k in ("control_mass", "hinge_inertia", "hinge_static_moment"):
            x = vals.get(k)
            if isinstance(x, (list, tuple)) and len(x) > nc > 0:
                add("CFG-ASE-028", Severity.ERROR, f"{W.label(k)}: {len(x)} values for {nc} control surface(s).", k,
                    hint="Give one value for all controls, or one per control.")
    rows = {k: sorted(x for x in vals if rx.match(x)) for k, (rx, _) in TRANSIENT_INDEXED.items()}
    if mode == "force":
        if nl:
            add("CFG-ASE-015", Severity.ERROR, "Loads and stores act at nodes of a structure; the built-in plant "
                f"{struct} has none.", "structure",
                hint="Choose a structure such as the Goland wing and give it a control surface   (config line: "
                     "structure goland   # and control1 ...)")
        load_store_rules(pc, vals, rep, mode, closed_loop=True)
        if str(vals.get("rfa", "roger")) == "minstate":
            add("CFG-ASE-017", Severity.ERROR, "mode force needs rfa roger: the aircraft changes its mass at a store "
                "release, and that is only solved with the Roger fit.", "rfa", hint="rfa roger")
    elif rows["load"] or rows["store"]:
        k = (rows["load"] + rows["store"])[0]
        add("CFG-KEY-003", Severity.WARNING, f"{k} is only used in mode force; it is ignored in mode {mode}.", k,
            hint="mode force")
    if mode in ("force", "matched_filter") and not nl and not _has(vals, "element") \
            and not _lst(vals.get("feedback_gains")):
        other = "transient" if mode == "force" else "gust"
        add("CFG-ASE-016", Severity.ERROR, f"mode {mode} needs a control law: feedback_gains or elementN. Without one "
            f"use model {other} with the same settings.", "feedback_gains", hint="feedback_gains -2.0e-6")
    if not is_general(vals):
        lib = SECTION_SENSORS if struct == "section" else GOLAND_SENSORS
        bad = [str(s) for s in _lst(vals.get("sensors")) if s not in lib] if nl else []
        if bad:
            add("CFG-ASE-007", Severity.ERROR, f"{W.label('sensors')}: there is no sensor {', '.join(bad)}; "
                f"the sensors are {', '.join(lib)}.", "sensors", hint=f"sensors {', '.join(lib)}")
        if nl and not bad:
            from .ext_routes import PLANT_DEFAULTS          # the run fills these when a line is missing
            plant = PLANT_DEFAULTS[struct]["ase"]
            used = [str(s) for s in _lst(vals.get("sensors")) or plant["sensors"]]
            n_k = len(_lst(vals.get("feedback_gains")) or plant["feedback_gains"])
            if len(used) != n_k:
                add("CFG-ASE-010", Severity.ERROR, f"{W.label('feedback_gains')}: {n_k} value(s) for {len(used)} "
                    f"sensor(s) ({', '.join(used)}). One gain per sensor is needed.",
                    "feedback_gains" if "feedback_gains" in pc.values else "sensors")
        return
    parsed = {}
    for kind, fn in (("actuator", actuator_spec), ("sensor", sensor_spec), ("element", element_spec),
                     ("schedule", schedule_spec)):
        lst = []
        for k in _numbered(vals, kind):
            try:
                d = (fn(vals[k], float(vals.get("actuator_frequency", 20.0) or 20.0),
                        float(vals.get("actuator_damping", 0.7) or 0.7)) if kind == "actuator" else fn(vals[k]))
            except (ValueError, TypeError) as e:
                add("CFG-ASE-001", Severity.ERROR, f"{W.row_label(k)}: {W.plain_row_error(e)}", k,
                    hint=W.syntax_hint(ASE_INDEXED[kind][1]))
                continue
            lst.append((k, d))
        parsed[kind] = lst
    effs = effector_specs(vals, lambda k, e: add(
        "CFG-ASE-001", Severity.ERROR, f"{W.row_label(k)}: {W.plain_row_error(e)}", k,
        hint="effector1 name=jet node=21 dof=fz"))
    enames = [e["name"] for e in effs]
    acts, sens, elems, scheds = parsed["actuator"], parsed["sensor"], parsed["element"], parsed["schedule"]

    if nl:
        for k in [k for k, _ in acts + sens] + _numbered(vals, "effector"):
            add("CFG-ASE-002", Severity.ERROR, f"{W.row_label(k)}: this built-in model has its own actuator and sensors, so "
                "rows of your own cannot be added.", k,
                hint="Remove the row, or choose a structure with control surfaces.   (config line: structure goland with "
                     "control1 and station1; the key 'sensors' picks the built-in ones)")
        if struct == "section" and mode in ("turbulence", "gla", "matched_filter"):
            add("CFG-ASE-013", Severity.ERROR, "This method needs the gust loads of a wing; the built-in typical "
                "section has none.",
                "structure", hint="Choose the built-in Goland wing with a flap, or a structure of your own   (config "
                                  "line: structure goland_flap)")
    else:
        from .nonlinear_spec import NL_INDEXED, RESPONSE_MODES, hinge_controls
        hinged = hinge_controls(vals)
        for k, d in acts:
            excess = np.trim_zeros(d["den"], "f").size - np.trim_zeros(d["num"], "f").size
            if d["control"] in hinged and excess < 2:
                add("CFG-ASE-018", Severity.ERROR, f"{k}: {d['control']} turns through its hinge spring (hinge_dof), and the "
                    "damping of the hinge needs the rate of the actuator output, which a first-order actuator does not "
                    "give.", k, hint="Use an actuator of order 2 or 3 (tf: at least two more poles than zeros).")
        if mode in RESPONSE_MODES["ase"] and any(NL_INDEXED["nonlinear"][0].match(x) for x in vals):
            for k, d in sens:
                if d["kind"] == "load" and d.get("method") == "mdm":
                    add("CFG-ASE-019", Severity.ERROR, f"{k}: method=mdm takes the internal load from the nominal "
                        "stiffness, which the nonlinear elements do not have.", k, hint="method=fsm")
    ctrls = control_names(vals)
    own_ctrls = struct in PRESET_CONTROLS or struct == "nastran"            # may bring controls the config does not name
    if not nl and not ctrls and not _has(vals, "effector") and not own_ctrls:
        add("CFG-ASE-004", Severity.ERROR, "The controller has nothing to move: the case has no control surface and no force "
            "effector.", "control1", hint="Add a control surface or a force effector.   (config line: control1 name, surface, "
            "hinge, eta0, eta1, or effector1 name=jet node=21 dof=fz)")

    # signals
    if nl:
        lib = SECTION_SENSORS if struct == "section" else GOLAND_SENSORS
        sensor_names = list(lib)
        act_ctrls = ["beta" if struct == "section" else "flap"]
    else:
        sensor_names = [d["name"] for _, d in sens]
        act_ctrls = [d["control"] for _, d in acts]
    made = {o: k for k, d in elems for o in d["outputs"]}
    for e in effs:
        n = e["name"]
        what = ("a control" if n in ctrls else "a sensor" if n in sensor_names else
                f"an output of {made[n]}" if n in made else None)
        if what or n.endswith("_cmd"):
            add("CFG-ASE-025", Severity.ERROR, f"{W.row_label(e['key'])}: the name {n!r} " + (
                f"is already that of {what}." if what else "ends in _cmd, which is reserved for the actuator commands."),
                e["key"], hint="Give the effector another name.")
        if "modal" in e["rows"][0]:
            for k, d in sens:
                if d["kind"] == "load" and d.get("method") == "fsm":
                    add("CFG-ASE-026", Severity.ERROR, f"{k}: method=fsm sums the forces at the nodes, but {n} is given only "
                        "by its loads on the modes (modal=).", k, hint="method=mdm, or give the nodes of the effector")
            if mode == "force" and station_names(vals):
                add("CFG-ASE-026", Severity.ERROR, f"{W.row_label(e['key'])}: the station loads of mode force need the nodes "
                    f"where {n} acts, and modal= does not name them.", e["key"],
                    hint=f"Give the nodes of {n} (node= or at=), or remove the stationN rows.")
    seen = {}
    for k, d in sens:
        if d["name"] in seen:
            add("CFG-ASE-006", Severity.ERROR, f"{k}: sensor name {d['name']!r} is already used by {seen[d['name']]}.",
                k)
        seen[d["name"]] = k
        if d["name"] in ctrls or d["name"].endswith("_cmd"):
            add("CFG-ASE-006", Severity.ERROR, f"{k}: sensor name {d['name']!r} collides with a control signal.", k)
        if d["kind"] == "load" and d["station"] not in station_names(vals):
            add("CFG-ASE-007", Severity.ERROR, f"{k}: station {d['station']!r} is not a stationN "
                f"({', '.join(station_names(vals)) or 'none defined'}).", k)
        if d["kind"].startswith("control") and d["control"] in enames:
            add("CFG-ASE-005", Severity.ERROR, f"{k}: {d['control']!r} is a force effector and has no rotation.", k,
                hint=f"kind signal with signal={d['control']} reads its force")
        elif d["kind"].startswith("control") and ctrls and d["control"] not in ctrls:
            add("CFG-ASE-005", Severity.ERROR, f"{k}: control {d['control']!r} is not a controlN "
                f"({', '.join(ctrls)}).", k)
    for k, d in acts:
        if (ctrls or (enames and not own_ctrls)) and d["control"] not in ctrls + enames:
            add("CFG-ASE-005", Severity.ERROR, f"{k}: control {d['control']!r} is not a controlN / control_linkN"
                f"{' / effectorN' if enames else ''} ({', '.join(ctrls + enames)}).", k)
    dup = [c for c in act_ctrls if act_ctrls.count(c) > 1]
    if dup and not nl:
        add("CFG-ASE-005", Severity.ERROR, f"Two actuators drive {', '.join(sorted(set(dup)))}: keep one of them.",
            next(k for i, (k, d) in enumerate(acts) if d["control"] in act_ctrls[:i]))
    sel = _lst(vals.get("sensors"))
    if sel:
        bad = [s for s in sel if s not in sensor_names]
        if bad:
            add("CFG-ASE-007", Severity.ERROR, f"{W.label('sensors')}: there is no sensor {', '.join(map(str, bad))}; "
                + (f"the sensors are {', '.join(map(str, sensor_names))}." if sensor_names else "no sensor is defined."), "sensors",
                hint=f"sensors {', '.join(map(str, sensor_names))}" if sensor_names else "remove the sensors line")

    produced = {}
    for k, d in elems:
        for o in d["outputs"]:
            produced[o] = k
    consumed = {}
    for k, d in elems:
        for i in d["inputs"]:
            consumed.setdefault(i, k)
    plant_like = lambda s: s.startswith(("eta:", "etad:", "etadd:")) or "." in s or s in ctrls or any(  # noqa: E731
        s == f"{c}{suf}" for c in ctrls + enames + act_ctrls for suf in ("", "_dot", "_ddot"))
    known = set(sensor_names) | set(produced)
    for s, k in consumed.items():
        if s not in known and not plant_like(s):
            add("CFG-ASE-007", Severity.ERROR, f"{k}: input signal {s!r} is neither a sensor nor an element output "
                f"(sensors: {', '.join(sensor_names) or 'none'}).", k,
                hint="Signals are wired by name: sensorN names, element outputs, or plant outputs such as "
                     "eta:mode1 or station loads root.Mx.")
    all_ctrls = set(ctrls) | set(enames) | set(act_ctrls)
    for o, k in produced.items():
        if o.endswith("_cmd") and (all_ctrls or nl) and o[:-4] not in all_ctrls:
            add("CFG-ASE-008", Severity.ERROR, f"{k}: output {o!r} commands control {o[:-4]!r}, which is not "
                f"defined ({', '.join(sorted(all_ctrls)) or 'none'}).", k)
        if o in sensor_names:
            add("CFG-ASE-006", Severity.ERROR, f"{k}: output {o!r} is also a sensor name.", k)
    if elems:
        cmds = {f"{c}_cmd" for c in act_ctrls}
        for c in sorted(cmds):
            if c not in produced:
                add("CFG-ASE-020", Severity.WARNING, f"actuator command {c} is not produced by any elementN (the "
                    "actuator stays at zero).", elems[0][0])
        if "feedback_gains" in pc.values:
            add("CFG-ASE-022", Severity.WARNING, "feedback_gains is ignored: elementN gives the control law.",
                "feedback_gains")
        for o, k in produced.items():
            if not o.endswith("_cmd") and o not in consumed:
                add("CFG-ASE-023", Severity.NOTICE, f"{k}: output {o!r} is not used by any element.", k)
        blocks = []
        for k, d in elems:
            try:
                blocks.append(element_block(d, pc.base_dir, vals.get("ss_file")))
                e = law_element(d)
                if e is not None and mode not in MARCHING_MODES + ("synthesis",):
                    add("CFG-ASE-027", Severity.NOTICE, f"{W.row_label(k)}: this analysis is linear, so {d['name']} ({d['type']}) acts "
                        f"as a gain of {e.gains[0]:g}. The time responses ({', '.join(MARCHING_MODES)}) use the full relation.", k,
                        hint="add slope= to use another gain")
            except (ValueError, OSError) as e:
                add("CFG-ASE-001", Severity.ERROR, f"{W.row_label(k)}: {W.plain_row_error(e)}", k)
        if len(blocks) == len(elems):
            from ..ase import feedthrough_cycles
            for cyc in feedthrough_cycles(blocks):
                add("CFG-ASE-021", Severity.WARNING, f"algebraic loop through direct feed-through: "
                    f"{' -> '.join(cyc)} (the loop is solved implicitly; check that I - D is regular).",
                    elems[0][0])
    names = {d["name"] for _, d in elems}
    for k, s in scheds:
        if s.target not in names:
            add("CFG-ASE-009", Severity.ERROR, f"{k}: schedule target {s.target!r} is not an elementN name "
                f"({', '.join(sorted(names)) or 'none'}).", k)

    if not elems and not nl and "feedback_gains" in pc.values:
        K = _lst(vals.get("feedback_gains"))
        ns_ = len(sel) if sel else len(sensor_names)
        na = len(act_ctrls) if acts else max(len(ctrls + enames), 1)
        if ns_ and K and len(K) not in (ns_ * na,):
            add("CFG-ASE-010", Severity.ERROR, f"feedback_gains has {len(K)} values; {na} actuator(s) x {ns_} "
                f"sensor(s) = {na * ns_} expected (row-major).", "feedback_gains")
    if mode == "response":
        choices = [n for n, _ in response_signal_choices(vals)]
        got = vals.get("response_signal")
        got = got[0] if isinstance(got, list) and len(got) == 1 else got
        given = str(got).strip() if got not in (None, [], "") else ""
        eg = choices[0] if choices else "flap_cmd"
        names = ", ".join(choices) if choices else "none (define an actuator, sensor or element first)"
        if not given:
            add("CFG-ASE-011", Severity.ERROR, f"{W.label('response_signal')} is required for the command "
                f"response; choose one of: {names}.", "response_signal", hint=f"response_signal {eg}")
        elif given not in choices:
            add("CFG-ASE-011", Severity.ERROR, f"{W.label('response_signal')} {given!r} is not a command, sensor "
                f"or element output of this case; choose one of: {names}.", "response_signal",
                hint=f"response_signal {eg}")
        elif given.endswith("_cmd") and given[:-4] in enames and "response_amplitude" not in pc.values \
                and str(vals.get("response_input", "step")) != "table":
            u = next(e["unit"] for e in effs if e["name"] == given[:-4])
            add("CFG-ASE-011", Severity.ERROR, f"{W.label('response_amplitude')} is required: {given[:-4]} is a force effector, "
                f"so the step has no default{f' (in {u})' if u else ''}.", "response_amplitude", hint="response_amplitude 100")
    if mode == "response" and str(vals.get("response_input", "step")) == "table":
        t = _lst(vals.get("response_table"))
        if len(t) < 2 or len(t) % 2:
            add("CFG-ASE-011", Severity.ERROR, "response_input table needs response_table t1, u1, t2, u2, ...",
                "response_table")
    mm = str(vals.get("margins_method", "rfa")).lower()
    if mm not in ("rfa", "direct"):
        add("CFG-VALUE-001", Severity.ERROR, W.choice_message("margins_method", vals.get("margins_method")), "margins_method",
            hint="margins_method rfa")
    elif mm == "direct" and mode in ("margins", "mimo_margins"):
        if str(vals.get("structure", "section")) == "section":
            add("CFG-ASE-024", Severity.ERROR, "margins_method direct needs the tabulated aerodynamic forces of a wing model; the "
                "built-in typical section has none.", "margins_method", hint="margins_method rfa")
        for k, d in sens:
            if d["kind"] == "load" and d.get("method") not in (None, "mdm"):
                add("CFG-ASE-024", Severity.ERROR, f"{k}: a load sensor that contains the air load (method=fsm or aero) has "
                    "no place in margins_method direct, where the sensors read only the motion of the structure.", k,
                    hint="Take the inertia loads only (mode displacement) in this sensor, or calculate the margins in state "
                         "space. (config line: margins_method rfa)")
    if str(vals.get("rfa", "roger")) not in ("roger", "minstate"):
        add("CFG-VALUE-001", Severity.ERROR, W.choice_message("rfa", vals.get("rfa")), "rfa", hint="rfa roger")
    try:
        if float(vals.get("rfa_max_error", 0.10)) < 0:
            raise ValueError
    except (TypeError, ValueError):
        add("CFG-VALUE-001", Severity.ERROR, "rfa_max_error must be a number >= 0 (0 = only warn).", "rfa_max_error")
    if nl and str(vals.get("rfa", "roger")) == "minstate":
        add("CFG-ASE-014", Severity.WARNING, "rfa minstate applies to builder structures; the built-in plant keeps "
            "its own approximation.", "rfa")
    n_act = len(act_ctrls) if acts else max(len(ctrls + enames), 1)
    for k in ("actuator_limit", "actuator_rate_limit"):
        if k not in pc.values:
            continue
        x = _lst(vals.get(k))
        try:
            good = bool(x) and all(float(a) > 0 for a in x)
        except (TypeError, ValueError):
            good = False
        if not good:
            add("CFG-VALUE-001", Severity.ERROR, f"{W.label(k)} must be greater than 0.", k, hint=f"{k} 20")
        elif len(x) not in (1, n_act):
            add("CFG-ASE-022", Severity.ERROR, f"{W.label(k)}: {len(x)} values, but the case has {n_act} actuator(s); "
                "give one value, or one per actuator.", k)
    cuts = _lst(vals.get("loop_cut"))
    if cuts:
        ok = {f"{c}_cmd" for c in act_ctrls} | set(sensor_names) | set(produced)
        if not acts and not nl:
            ok |= {f"{c}_cmd" for c in ctrls + enames}
        bad = [c for c in cuts if c not in ok]
        if bad:
            add("CFG-ASE-012", Severity.ERROR, f"loop_cut: {bad} are not actuator commands or sensor signals.",
                "loop_cut", hint=f"Choose from {', '.join(sorted(ok))}.")
