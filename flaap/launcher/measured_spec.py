"""Keys of the user's own stability derivatives (wind tunnel, flight test, CFD): ``aero_derivativeN`` rows.

Runtime and theory: :mod:`flaap.launcher.measured`.
"""
from __future__ import annotations

import re

from .diagnostics import Severity
from .transient_spec import _floats, _one, parse_fields

ZERO = "zero"                                                     # the loads at zero incidence (CL0, Cm0)
STATES = ("alpha", "beta", "pitch_rate", "roll_rate", "yaw_rate")
COEFFICIENTS = {"lift": "CL", "side": "CY", "pitch": "Cm", "roll": "Cl", "yaw": "Cn"}   # field -> result name
DERIVATIVE_FIELDS = ("variable", *COEFFICIENTS, "drag", "per")
DERIVATIVE_FORMAT = ("field=value ... [fields: variable=alpha|beta|pitch_rate|roll_rate|yaw_rate|<control name>|zero; "
                     "lift=, side=, pitch=, roll=, yaw= (one or more: the derivatives of CL, CY, Cm, Cl, Cn of the "
                     "complete rigid aircraft); drag= (CD, only for the force along the flight path in a "
                     "static trim, rigid_body_axes surge); per=rad|deg (angles; default rad)]. Rates are q c/2V, p b/2V, r b/2V; "
                     "beta is wind from the right, roll right wing down, yaw nose right, pitch nose up; zero gives the "
                     "coefficients at zero incidence")
MEASURED_INDEXED = {"aero_derivative": (re.compile(r"^aero_derivative(\d+)$"), DERIVATIVE_FORMAT)}
MEASURED_KEYS: dict[str, tuple[str, str]] = {
    "aero_derivative_area": ("aero_derivativeN: reference area S of the complete aircraft [m^2] of the given "
                             "derivatives (default: the reference area of the run)", "float"),
    "aero_derivative_chord": ("aero_derivativeN: reference chord c [m] of the given derivatives (default: the "
                              "reference chord of the run)", "float"),
    "aero_derivative_span": ("aero_derivativeN: reference span b (tip to tip) [m] of the given derivatives (default: "
                             "the reference span of the run)", "float"),
    "aero_derivative_point": ("aero_derivativeN: moment reference point x, y, z [m] of the given derivatives "
                              "(default: the reference point of the run)", "list"),
}
METHODS = ("auto", "dlm", "zona6", "zona7", "sonic", "piston")     # one pressure per box, summed to the loads
MEASURED_METHOD_KEYS = {k: METHODS for k in MEASURED_KEYS}
# (model, mode) that build the generalized forces from box pressures; None = every mode
MEASURED_USERS: dict[str, tuple[str, ...] | None] = {
    "flutter": ("pk", "k", "p", "g", "all", "gaf"), "gust": None, "trim": None, "maneuver": None,
    "transient": None, "ase": None}
ZERO_USERS = {"trim": ("static", "derivatives", "loads", "survey")}


def rows(vals: dict) -> list[str]:
    rx = MEASURED_INDEXED["aero_derivative"][0]
    return sorted((k for k in vals if rx.match(k)), key=lambda k: int(rx.match(k).group(1)))


def derivative_spec(value, key: str) -> dict:
    """``{"key", "variable", "given": {"CL": per rad, ...}}`` of one row; ValueError on a malformed one."""
    f = parse_fields(value)
    for k in ("cl", "cy", "cm", "cn", "cd"):
        if k in f:
            raise ValueError(f"unknown field {k}: write lift= (CL), side= (CY), pitch= (Cm), roll= (Cl), yaw= (Cn), drag= (CD)")
    bad = [k for k in f if k not in DERIVATIVE_FIELDS]
    if bad:
        raise ValueError(f"unknown field(s) {', '.join(bad)}; fields: {', '.join(DERIVATIVE_FIELDS)}")
    if "variable" not in f:
        raise ValueError("variable= is missing (alpha, beta, pitch_rate, roll_rate, yaw_rate, a control name or zero)")
    var = _one(f, "variable").lower()
    given = {COEFFICIENTS[k]: _floats(f, k, 1)[0] for k in COEFFICIENTS if k in f}
    drag = _floats(f, "drag", 1)[0] if "drag" in f else None
    if not given and drag is None:
        raise ValueError("no derivative given: lift=, side=, pitch=, roll=, yaw= or drag=")
    per = _one(f, "per").lower() if "per" in f else "rad"
    if per not in ("rad", "deg"):
        raise ValueError(f"per={per}: use rad or deg")
    if per == "deg":
        if var.endswith("_rate") or var == ZERO:
            raise ValueError(f"per=deg does not apply to {var}: it has no angle unit")
        given = {c: x * 57.29577951308232 for c, x in given.items()}
        drag = None if drag is None else drag * 57.29577951308232
    return {"key": key, "variable": var, "given": given, "drag": drag}


def path_equation(vals: dict) -> bool:
    """True when the run balances thrust and drag (:mod:`flaap.launcher.trim_drag`)."""
    ax = vals.get("rigid_body_axes")
    ax = ax if isinstance(ax, (list, tuple)) else str(ax or "").replace(",", " ").split()
    return vals.get("model") == "trim" and vals.get("mode") in ("static", "survey") and "surge" in [
        str(a).strip().lower() for a in ax]


def specs(vals: dict) -> list[dict]:
    return [derivative_spec(vals[k], k) for k in rows(vals)]


def add_rows(vals: dict, texts) -> None:
    """Append rows read from a deck; a variable that has a row in the config keeps that one."""
    have = {derivative_spec(vals[k], k)["variable"] for k in rows(vals)}
    n = max([int(k[len("aero_derivative"):]) for k in rows(vals)], default=0)
    for t in texts:
        value = [x.strip() for x in t.split(",")]
        if derivative_spec(value, "aero_derivative0")["variable"] in have:
            continue
        n += 1
        vals[f"aero_derivative{n}"] = value


def has_zero(vals: dict) -> bool:
    """A lift, side force or moment at zero incidence is given (a drag alone changes no box pressure)."""
    try:
        return any(s["variable"] == ZERO and s["given"] for s in specs(vals))
    except ValueError:
        return False


def measured_rules(pc, vals, rep) -> None:
    """CFG-AERODB-021 .. 024: the aero_derivativeN rows."""
    def add(code, sev, msg, key, hint=None):
        rep.add(code, sev, msg, field_name=key, location=pc.location(key), hint=hint)

    keys = rows(vals)
    if not keys:
        for k in MEASURED_KEYS:
            if k in pc.values:
                add("CFG-AERODB-024", Severity.WARNING, f"{k} is only read with aero_derivativeN rows; it is ignored.", k,
                    f"remove the {k} line")
        return
    model, mode = str(vals.get("model")), vals.get("mode")
    use = MEASURED_USERS.get(model, ())
    if use is not None and mode not in use:
        for k in keys:
            add("CFG-KEY-003", Severity.WARNING, f"{k} is not used by this run (model {model}, mode {mode}).", k,
                f"remove the {k} line")
        return
    if model in ("ase", "freeplay") and str(vals.get("structure", "section")) in ("section", "goland_flap"):
        for k in keys:
            add("CFG-KEY-003", Severity.WARNING, f"{k} is not used: this built-in model has its own aerodynamics.", k,
                f"remove the {k} line")
        return
    am = str(vals.get("aero_method", "auto")).lower()
    if am not in METHODS or vals.get("tsd_increment"):
        add("CFG-AERODB-022", Severity.ERROR, "Given stability derivatives need an aerodynamic method with one pressure "
            f"per box: {', '.join(METHODS)}, without a TSD increment.", keys[0], "aero_method auto")
    if "mach_list" in pc.values:
        add("CFG-AERODB-022", Severity.ERROR, "The given stability derivatives belong to one Mach number; they cannot be "
            "used with a list of Mach numbers.", "mach_list", "remove mach_list and run one Mach number at a time")
    if mode == "survey" and str(vals.get("survey_mach", "flight")).lower() == "flight":
        add("CFG-AERODB-023", Severity.WARNING, "The same given stability derivatives are used for every flight case, "
            "also where the Mach number differs.", keys[0], "survey_mach fixed")
    if vals.get("dynamic_derivatives") in (True, "true"):
        add("CFG-AERODB-023", Severity.WARNING, "The frequency-dependent rate derivatives (dynamic_derivatives) stay the "
            "computed ones; the given derivatives are not in them.", "dynamic_derivatives", "dynamic_derivatives false")
    seen: dict = {}
    for k in keys:
        try:
            s = derivative_spec(vals[k], k)
        except ValueError as exc:
            add("CFG-AERODB-021", Severity.ERROR, f"{k}: {exc}.", k, f"{k} variable=alpha, lift=5.2, pitch=-0.9")
            continue
        for c in (*s["given"], *(("CD",) if s["drag"] is not None else ())):
            if (s["variable"], c) in seen:
                add("CFG-AERODB-021", Severity.ERROR, f"{k} gives {c} of {s['variable']} again "
                    f"({seen[s['variable'], c]} has it).", k, "give each derivative once")
            seen[s["variable"], c] = k
        if s["drag"] is not None and not path_equation(vals):
            add("CFG-AERODB-025", Severity.WARNING, f"{k}: drag= is only used by the force along the flight path of a static "
                "trim; it is ignored here.", k, "rigid_body_axes plunge, pitch, surge (trim / static or survey)")
        if s["variable"] == ZERO and s["given"] and mode not in ZERO_USERS.get(model, ()):
            add("CFG-AERODB-023", Severity.WARNING, f"{k}: the loads at zero incidence do not act in this run (motion about "
                "the steady state); the row is ignored.", k, f"remove the {k} line")
        sym = str(vals.get("symmetry", "")).lower()
        off = {"symmetric": ("CY", "Cl", "Cn"), "antisymmetric": ("CL", "Cm")}.get(sym, ())
        lost = [c for c in s["given"] if c in off]
        if lost:
            add("CFG-AERODB-023", Severity.WARNING, f"{k}: {', '.join(lost)} is zero on a {sym} half model and is not used.",
                k, "symmetry none")
    for k in ("aero_derivative_area", "aero_derivative_chord", "aero_derivative_span"):
        x = vals.get(k)
        if isinstance(x, (int, float)) and x <= 0:
            add("CFG-AERODB-024", Severity.ERROR, f"{k} must be more than 0.", k)
    p = vals.get("aero_derivative_point")
    if p is not None:
        try:
            ok = len([float(x) for x in p]) == 3
        except (TypeError, ValueError):
            ok = False
        if not ok:
            add("CFG-AERODB-024", Severity.ERROR, "aero_derivative_point needs three numbers x, y, z.",
                "aero_derivative_point", "aero_derivative_point 0.65, 0, 0")


def register(routes: dict) -> None:
    """The (model, mode) use of the reference keys, as ``RouteSpec.mode_keys``."""
    for name, spec in routes.items():
        use = MEASURED_USERS.get(name, ())
        if use is not None:
            for k in MEASURED_KEYS:
                if k in spec.known_keys:
                    spec.mode_keys.setdefault(k, tuple(use))
