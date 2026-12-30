"""Keys of the trim extensions: applied (non-aerodynamic) forces, control schedules, load / hinge-moment constraints,
dynamic stability derivatives and the flight-envelope load survey (``mode survey``).

Counterparts: applied forces and thrust as a trim variable = Nastran AEFORCE + AEPARM / FORCE in SOL 144, ZAERO thrust
in TRIM; ``control_scheduleN`` = Nastran CSSCHD; ``trim_constraints`` = ZAERO TRIMCON; ``mode survey`` = the multi-
subcase load survey of MSC FlightLoads (V-n diagram corner points -> trimmed flexible loads -> critical load cases).

Runtime: :mod:`flaap.launcher.trim_ext` and :mod:`flaap.launcher.survey_routes`; physics: :mod:`flaap.trim`,
:mod:`flaap.vn_diagram`.
"""
from __future__ import annotations

import re

from ..trim_objective import OBJECTIVES, is_element_label, label_problem
from . import words_spec as W
from .diagnostics import Severity
from .transient_spec import DOFS, _floats, _one, _where, parse_fields

FORCE_FIELDS = ("node", "at", "dof", "dir", "mdir", "amp", "name")
FORCE_FORMAT = ("field=value ... [fields: name=label (a trim variable name); node=ID | at=x,y,z (nearest node); "
                "dof=fx|fy|fz|mx|my|mz | dir=dx,dy,dz (force direction) | mdir=mx,my,mz (moment axis); amp=F [N or N m] "
                "(not given when the name is listed in trim_free: its magnitude is solved)]")
SCHEDULE_VARS = {"alpha": "deg", "mach": "", "q": "Pa", "eas": "m/s"}
SCHEDULE_FORMAT = ("control, variable, x1, deg1, x2, deg2 [, ...] (piecewise linear, held at the ends; variable: alpha "
                   "[deg] | mach | q [Pa] | eas [m/s])")
CASE_FIELDS = ("name", "velocity", "eas", "nz", "altitude", "density", "mach", "pitch_rate", "pitch_accel", "roll_rate",
               "roll_accel", "yaw_rate", "yaw_accel", "ny", "nx", "beta")
CASE_FORMAT = ("field=value ... [fields: name=label; the speed: velocity=V [m/s TAS], eas=V [m/s EAS] or mach=M with an "
               "altitude; nz=n; altitude=h [m] or density=rho; "
               "pitch_rate, roll_rate, yaw_rate [deg/s]; pitch_accel, roll_accel, yaw_accel [deg/s^2]; ny; nx (needs "
               "rigid_body_axes surge); beta [deg]]")

# the trim modes that read each family of rows
ROW_MODES = {"applied_force": ("static", "survey"), "control_schedule": ("static", "survey"), "flight_case": ("survey",)}
TRIM_EXT_INDEXED = {
    "applied_force": (re.compile(r"^applied_force(\d+)$"), FORCE_FORMAT),
    "control_schedule": (re.compile(r"^control_schedule(\d+)$"), SCHEDULE_FORMAT),
    "flight_case": (re.compile(r"^flight_case(\d+)$"), CASE_FORMAT),
}

TRIM_EXT_KEYS: dict[str, tuple[str, str]] = {
    "trim_links": ("trim static / survey: trim variables that follow others: follower, variable, ratio, ... The follower "
                   "(a control or an applied force) is ratio x variable (alpha, beta, a rate or another control; deg, "
                   "deg/s, N), so a flap can move with the incidence and a rudder with the ailerons; the same follower "
                   "listed again adds up. The aerodynamics of the follower count with those of the variable it "
                   "follows (ZAERO TRIMLNK)", "list"),
    "trim_constraints": ("trim static / survey: bounds of loads that the trim must respect: load, min, max, ... [N, N m]; a "
                         "load is a station load (root.Mx), the aerodynamic hinge moment of a control "
                         "(elevator.hinge) or an element result (element110.sa1, in Pa; the names of "
                         "element_stress.txt). With more free variables than equations the minimum-deflection trim "
                         "stays inside; a determined trim that violates one is refused", "list"),
}
STRESS_KEYS: dict[str, tuple[str, str]] = {
    "element_stress": ("trim static / loads / survey, gust discrete / continuous, maneuver, transient force / eject, ase "
                       "force: element stresses of the net loads (aerodynamic + inertia + applied) from the static solution "
                       "of the full FE model: von Mises and principal stresses of shells and solids, ply stresses of "
                       "laminates, forces and extreme fibre stress of bars (element_stress.txt). In a response over time "
                       "every element at the instant of its largest stress, in turbulence U_sigma x RMS; these are "
                       "increments to the steady flight, total stresses with initial_trim. Structures with elements: a "
                       "Nastran bulk deck, the plate, a shell or solid mesh (default false)", "bool"),
    "stress_allowable": ("with element_stress: allowable stress [Pa] for the margin of safety (allowable / stress - 1)", "float"),
}
STRESS_STRUCTURES = ("nastran", "plate", "agard445", "gmsh", "stl", "geometry")


def element_labels(vals) -> dict[str, str]:
    """``{elementID.result: key}`` of the element results that the trim constraints and the objective name."""
    out = {}
    for key, n in (("trim_load_weights", 2), ("trim_constraints", 3)):
        x = vals.get(key)
        for lab in (list(x)[::n] if isinstance(x, (list, tuple)) else []):
            if is_element_label(lab):
                out.setdefault(str(lab), key)
    return out


def drag_rules(pc, vals, rep):
    """trim_drag: a known word, the equation it belongs to, and a drag that the aerodynamic method has."""
    from ..trim_objective import PATH_DRAGS as DRAGS
    from .measured_spec import path_equation, specs as derivative_rows
    if vals.get("mode") not in ("static", "survey"):
        return
    key = "trim_drag"
    kind = str(vals.get(key) or "none").lower()
    surge = path_equation(vals)
    if kind not in DRAGS:
        rep.add("CFG-VALUE-001", Severity.ERROR, W.choice_message(key, kind, DRAGS), field_name=key,
                location=pc.location(key))
        return
    if kind != "none" and not surge:
        rep.add("CFG-TRIM-016", Severity.WARNING, "The drag is not used: this trim has no force equation along the flight "
                "path.", field_name=key, location=pc.location(key),
                hint="add surge to rigid_body_axes, and the thrust as an applied_forceN in trim_free")
    if kind == "induced" and surge:
        why = None
        if vals.get("mode") == "static" and _num(vals.get("mach")) and vals["mach"] >= 1.0:
            why = "it is defined for subsonic flow only"
        elif str(vals.get("aero_method", "")).lower() == "strip":
            why = "strip theory has no wake"
        if why:
            rep.add("CFG-TRIM-015", Severity.ERROR, f"The induced drag is not available here: {why}.",
                    field_name=key, location=pc.location(key), hint="trim_drag pressure")
    if surge and kind == "none":
        try:
            given = any(s["drag"] is not None for s in derivative_rows(vals)) or any(
                "base_cp=" in str(x).lower() for k, x in vals.items() if str(k).startswith("body_flow"))
        except ValueError:
            return                                              # reported with the row
        if not given:
            rep.add("CFG-TRIM-016", Severity.WARNING, "The force equation along the flight path has no drag: thrust and "
                    "mass alone set the acceleration.", field_name="rigid_body_axes", location=pc.location("rigid_body_axes"),
                    hint="aero_derivative1 variable=zero, drag=0.02 for the zero-lift drag, trim_drag induced for the drag "
                         "due to lift; or leave surge out of rigid_body_axes")


def objective_rules(pc, vals, rep):
    """trim_objective: a known word, and a drag that the aerodynamic method has; element results of the trim."""
    key = "trim_objective"
    kind = str(vals.get(key) or "deflection").lower()
    if kind not in OBJECTIVES:
        rep.add("CFG-VALUE-001", Severity.ERROR, W.choice_message(key, kind, OBJECTIVES), field_name=key,
                location=pc.location(key))
    elif kind == "induced_drag":
        why = None
        if vals.get("mode") == "static" and _num(vals.get("mach")) and vals["mach"] >= 1.0:
            why = "it is defined for subsonic flow only"
        elif str(vals.get("aero_method", "")).lower() == "strip":
            why = "strip theory has no wake"
        if why:
            rep.add("CFG-TRIM-015", Severity.ERROR, f"The trim cannot minimise the induced drag here: {why}.",
                    field_name=key, location=pc.location(key), hint="trim_objective pressure_drag")
    labels = element_labels(vals)
    for lab, k in labels.items():
        why = label_problem(lab)
        if why:
            rep.add("CFG-VALUE-001", Severity.ERROR, f"{k} {why}.", field_name=k, location=pc.location(k))
    if labels:
        why = _no_elements(pc, vals)
        if why:
            lab, k = next(iter(labels.items()))
            rep.add("CFG-STRESS-001", Severity.ERROR, f"{k} {lab} needs a structure with shell, solid or bar elements; "
                    f"{why}. Use a Nastran bulk deck, the plate, or a shell / solid mesh.", field_name=k,
                    location=pc.location(k))


def _no_elements(pc, vals) -> str | None:
    """Why the structure of the case has no elements with stresses (None: it has)."""
    from .import_spec import IMPORT_STRUCTURES, modal_stresses
    s = str(vals.get("structure"))
    if modal_stresses(vals):
        return None
    if s not in STRESS_STRUCTURES:
        return f"the structure {s} has no such elements" + (
            " (give the stresses of its modes in mode_stress_file)" if s in IMPORT_STRUCTURES else "")
    if s == "nastran":
        from .builder import nastran_fe_deck
        if not nastran_fe_deck(vals, pc.base_dir):
            return "this structure file holds only modes, no elements (give their stresses in mode_stress_file)"
    return None


def stress_rules(pc, vals, rep):
    """CFG-STRESS-001: element_stress on a structure without elements; a useless or negative allowable."""
    allow = vals.get("stress_allowable")
    if allow is not None:
        try:
            good = float(allow) > 0
        except (TypeError, ValueError):
            good = False
        if not good:
            rep.add("CFG-VALUE-001", Severity.ERROR, f"{W.label('stress_allowable')} must be greater than 0.",
                    field_name="stress_allowable", location=pc.location("stress_allowable"), hint="stress_allowable 2.8e8")
    if not vals.get("element_stress"):
        return
    why = _no_elements(pc, vals)
    if why:
        rep.add("CFG-STRESS-001", Severity.ERROR, f"{W.label('element_stress')} needs a structure with shell, solid or bar "
                f"elements; {why}. Use a Nastran bulk deck, the plate, or a shell / solid mesh.",
                field_name="element_stress", location=pc.location("element_stress"), hint="element_stress false")
DYNAMIC_KEYS: dict[str, tuple[str, str]] = {
    "dynamic_derivatives": ("trim derivatives: also the unsteady derivatives of plunge, pitch and the controls (C_L and C_m "
                            "with respect to alpha_dot, pitch rate q, control rate) from the low-frequency GAFs of the "
                            "subsonic doublet lattice, with bodies the wing-body panels; aic_correction acts on them too (default false)", "bool"),
    "dynamic_k": ("trim derivatives with dynamic_derivatives: reduced frequency k = omega bref / V at which the "
                  "unsteady derivatives are read (default 0.02; they depend weakly on k in three-dimensional flow)",
                  "float"),
}
SURVEY_KEYS: dict[str, tuple[str, str]] = {
    "survey_source": ("trim survey: where the flight cases come from: vn (the maneuver and gust V-n diagram of the keys "
                      "below), cases (only the flight_caseN rows) or both (default: cases when flight_caseN rows are "
                      "given without vn speeds, else vn)", "str"),
    "vn_mass": ("trim survey: aircraft mass [kg] of the V-n diagram (whole aircraft, also on a half model; default: the "
                "mass of the structural model)", "float"),
    "vn_wing_area": ("trim survey: wing reference area [m^2] of the V-n diagram (whole aircraft; default: the area of the "
                     "modelled wing, both sides)", "float"),
    "vn_chord": ("trim survey: mean geometric chord [m] of the gust alleviation factor (default: area / span of the "
                 "modelled wing)", "float"),
    "vn_cl_max": ("trim survey: maximum normal-force coefficient of the aircraft, flaps up (stall boundary)", "float"),
    "vn_cl_min": ("trim survey: largest negative normal-force coefficient (a negative number; default -0.6 vn_cl_max)",
                  "float"),
    "vn_lift_slope": ("trim survey: airplane normal-force slope a [1/rad] of the gust load factor (default: the flexible "
                      "lift-curve slope computed by this model at V_C)", "float"),
    "vn_nz_max": ("trim survey: positive limit maneuver load factor (default: 14 CFR 25.337(b), 2.1 + 24000 / (W + 10000) "
                  "with W in lb, between 2.5 and 3.8)", "float"),
    "vn_nz_min": ("trim survey: negative limit maneuver load factor (default -1, 25.337(c))", "float"),
    "vn_vc": ("trim survey: design cruising speed V_C [m/s EAS]", "float"),
    "vn_vd": ("trim survey: design diving speed V_D [m/s EAS] (default 1.25 V_C)", "float"),
    "vn_altitudes": ("trim survey: altitudes of the V-n diagram [m] (default: altitude, else 0)", "list"),
    "vn_gusts": ("trim survey: gust lines of the V-n diagram by the Pratt gust load factor (U_de 50 ft/s at V_C and 25 ft/s "
                 "at V_D up to 20000 ft, then falling linearly to 25 and 12.5 ft/s at 50000 ft; default true)", "bool"),
    "vn_gust_vc": ("trim survey: derived gust velocity U_de at V_C [m/s EAS], replaces the 50 ft/s law", "float"),
    "vn_gust_vd": ("trim survey: derived gust velocity U_de at V_D [m/s EAS], replaces the 25 ft/s law", "float"),
    "vn_pull_up_rate": ("trim survey: the maneuver points carry the pitch rate (n - 1) g / V of the steady pull-up (the "
                        "balanced maneuver of 25.331(b)); the gust points none (default true)", "bool"),
    "survey_mach": ("trim survey: Mach number of the aerodynamics of each case: flight (V / speed of sound at the case "
                    "altitude, rounded to survey_mach_step, default) or fixed (the key mach for every case)", "str"),
    "survey_mach_step": ("trim survey: Mach step of survey_mach flight; cases in one step share one aerodynamic matrix "
                         "(default 0.05)", "float"),
}
SURVEY_SOURCES = ("vn", "cases", "both")
SURVEY_MACH = ("flight", "fixed")


def numbered(vals: dict, kind: str) -> list[str]:
    rx = TRIM_EXT_INDEXED[kind][0]
    return sorted((k for k in vals if rx.match(k)), key=lambda k: int(rx.match(k).group(1)))


def force_spec(value, key: str) -> dict:
    """Checked fields of one ``applied_forceN`` row."""
    f = parse_fields(value)
    bad = [k for k in f if k not in FORCE_FIELDS]
    if bad:
        raise ValueError(f"unknown field(s) {', '.join(bad)}; fields: {', '.join(FORCE_FIELDS)}")
    out: dict = {"name": _one(f, "name") if "name" in f else key, "key": key}
    _where(f, out, "force")
    if "dof" in f and ("dir" in f or "mdir" in f):
        raise ValueError("give dof=... or dir= / mdir=, not both")
    if "dof" in f:
        out["dof"] = _one(f, "dof").lower()
        if out["dof"] not in DOFS:
            raise ValueError(f"dof={out['dof']}: use one of {', '.join(DOFS)}")
    for k in ("dir", "mdir"):
        if k in f:
            out[k] = _floats(f, k, 3, "three")
            if not any(out[k]):
                raise ValueError(f"{k} must not be the zero vector")
    if not any(k in out for k in ("dof", "dir", "mdir")):
        raise ValueError("the force needs a direction: dof=fx|fy|fz|mx|my|mz, dir=dx,dy,dz or mdir=mx,my,mz")
    if "dir" in out and "mdir" in out:
        raise ValueError("give a force (dir=) or a moment (mdir=), one row each")
    out["amp"] = _floats(f, "amp", 1)[0] if "amp" in f else None
    return out


def force_specs(vals: dict) -> list[dict]:
    out = []
    for k in numbered(vals, "applied_force"):
        try:
            out.append(force_spec(vals[k], k))
        except ValueError as exc:
            raise ValueError(f"{k}: {exc}") from None
    return out


def schedule_spec(value, key: str) -> dict:
    """``control, variable, x1, d1, x2, d2, ...`` -> {control, variable, x, deg}."""
    x = list(value) if isinstance(value, (list, tuple)) else [value]
    if len(x) < 6 or len(x) % 2:
        raise ValueError(f"needs {SCHEDULE_FORMAT}")
    var = str(x[1]).lower()
    if var not in SCHEDULE_VARS:
        raise ValueError(f"variable {x[1]}: use one of {', '.join(SCHEDULE_VARS)}")
    try:
        nums = [float(y) for y in x[2:]]
    except (TypeError, ValueError):
        raise ValueError("the table needs numbers: x1, deg1, x2, deg2, ...") from None
    xs, ds = nums[0::2], nums[1::2]
    if any(b <= a for a, b in zip(xs, xs[1:])):
        raise ValueError(f"the {var} values must increase")
    return {"control": str(x[0]), "variable": var, "x": xs, "deg": ds, "key": key}


def schedule_specs(vals: dict) -> list[dict]:
    out = []
    for k in numbered(vals, "control_schedule"):
        try:
            out.append(schedule_spec(vals[k], k))
        except ValueError as exc:
            raise ValueError(f"{k}: {exc}") from None
    return out


def case_spec(value, key: str, altitude=None) -> dict:
    """Checked fields of one ``flight_caseN`` row (``altitude``: the altitude key, for rows without their own)."""
    f = parse_fields(value)
    bad = [k for k in f if k not in CASE_FIELDS]
    if bad:
        raise ValueError(f"unknown field(s) {', '.join(bad)}; fields: {', '.join(CASE_FIELDS)}")
    out = {"name": _one(f, "name") if "name" in f else key, "key": key}
    for k in CASE_FIELDS[1:]:
        if k in f:
            out[k] = _floats(f, k, 1)[0]
    if "velocity" in out and "eas" in out:
        raise ValueError("give velocity= (true airspeed) or eas= (equivalent airspeed), not both")
    speed = next((k for k in ("velocity", "eas", "mach") if k in out), None)
    if speed is None:
        raise ValueError("the speed is missing: velocity=V [m/s], eas=V [m/s] or mach=M with an altitude")
    if out[speed] <= 0:
        raise ValueError(f"{speed} must be positive")
    if speed == "mach" and ("density" in out or ("altitude" not in out and altitude is None)):
        raise ValueError("mach= alone gives the speed only with an altitude: add altitude=h [m], or velocity=V [m/s]")
    if "altitude" in out and "density" in out:
        raise ValueError("give altitude= or density=, not both")
    if out.get("density", 1.0) <= 0:
        raise ValueError("density must be positive")
    if not re.fullmatch(r"[A-Za-z0-9_.+-]+", out["name"]):
        raise ValueError(f"name={out['name']}: letters, digits and _ . + - only (it names the result folder)")
    return out


def case_specs(vals: dict) -> list[dict]:
    out, seen = [], set()
    for k in numbered(vals, "flight_case"):
        try:
            c = case_spec(vals[k], k, vals.get("altitude"))
        except ValueError as exc:
            raise ValueError(f"{k}: {exc}") from None
        if c["name"] in seen:
            raise ValueError(f"{k}: the case name {c['name']} is used twice")
        seen.add(c["name"])
        out.append(c)
    return out


def survey_source(vals: dict) -> str:
    s = vals.get("survey_source")
    if s:
        return str(s).lower()
    return "cases" if numbered(vals, "flight_case") and "vn_vc" not in vals else "vn"


def _num(x) -> bool:
    return isinstance(x, (int, float)) and not isinstance(x, bool)


def link_specs(v) -> dict:
    """``{follower: [(variable, ratio), ...]}`` of ``trim_links``; ValueError on a malformed list."""
    x = v.get("trim_links")
    if x in (None, "", "none", []):
        return {}
    x = list(x) if isinstance(x, (list, tuple)) else [x]
    if len(x) % 3 or not all(_num(r) for r in x[2::3]):
        raise ValueError("trim_links needs triples: follower, variable, ratio, ...")
    res = {}
    for d, i, r in (x[k:k + 3] for k in range(0, len(x), 3)):
        res.setdefault(str(d), []).append((str(i), float(r)))
    for d, pairs in res.items():
        for i, _ in pairs:
            if i in res:
                raise ValueError(f"trim_links: {d} follows {i}, which " + ("is the same variable" if i == d else
                                 "follows another variable itself; name that variable directly"))
    return res


def _link_rules(vals, free, scheduled, add):
    """CFG-TRIM-014: trim_links."""
    try:
        links = link_specs(vals)
    except ValueError as exc:
        add("CFG-TRIM-014", Severity.ERROR, f"{exc}.", "trim_links", hint="trim_links flap, alpha, 0.5")
        return
    held = {str(y) for key in ("deflections", "trim_fixed") if isinstance(vals.get(key), list) for y in vals[key][::2]}
    for d in links:
        if d in ("alpha", "beta", "pitch_rate", "roll_rate", "yaw_rate"):
            add("CFG-TRIM-014", Severity.ERROR, f"trim_links: {d} cannot follow another variable; let a control or an "
                f"applied force follow {d}.", "trim_links", hint="trim_links flap, alpha, 0.5")
        for where, names in (("a free trim variable", free), ("held at a given value", held),
                             ("moved by a control schedule", scheduled)):
            if d in names:
                add("CFG-TRIM-014", Severity.ERROR, f"trim_links: {d} follows another variable and is also {where}.",
                    "trim_links", hint=f"Remove {d} from one of the two.")


def trim_ext_rules(pc, vals, rep) -> None:
    """applied_forceN, control_scheduleN, trim_constraints, dynamic derivatives and the survey keys."""
    def add(code, sev, msg, key, hint=None):
        rep.add(code, sev, msg, field_name=key, location=pc.location(key), hint=hint)

    mode = vals.get("mode")
    rows = {k: numbered(pc.values, k) for k in TRIM_EXT_INDEXED}
    use = ROW_MODES
    for kind, keys in rows.items():
        if keys and mode not in use[kind]:
            add("CFG-KEY-003", Severity.WARNING, f"{W.row_label(keys[0])} is only used by "
                + " and ".join(f"'{m}'" for m in use[kind]) + " of the trim task; it is ignored here.", keys[0])
    if mode not in ("static", "survey"):
        return
    free = vals.get("trim_free")
    free = [str(x) for x in (free if isinstance(free, (list, tuple)) else [free] if free else [])]
    ctrl = {str(v[0]) for k, v in vals.items() if re.match(r"^control(_link)?\d+$", k) and isinstance(v, list) and v}
    known_ctrl = ctrl or None                      # demo_aircraft / deck controls are known only after the build
    names = set()
    try:
        linked = link_specs(vals)
    except ValueError:                             # reported by _link_rules
        linked = {}
    for k in rows["applied_force"]:
        try:
            f = force_spec(vals[k], k)
        except ValueError as exc:
            add("CFG-TRIM-010", Severity.ERROR, f"{W.row_label(k)}: {exc}.", k,
                hint="applied_force1 name=thrust node=12 dir=-1,0,0.05 amp=5000")
            continue
        if f["name"] in names:
            add("CFG-TRIM-010", Severity.ERROR, f"{W.row_label(k)}: the name {f['name']} is used twice.", k)
        names.add(f["name"])
        if f["amp"] is None and f["name"] not in free and f["name"] not in linked:
            add("CFG-TRIM-010", Severity.ERROR, f"{W.row_label(k)}: amp=<force [N] or moment [N m]> is missing.", k,
                hint=f"Give the force or moment a magnitude, or add {f['name']} to the free trim variables to solve for it. "
                     "(config line: amp=5000)")
        if f["amp"] is not None and f["name"] in free:
            add("CFG-TRIM-010", Severity.NOTICE, f"{W.row_label(k)}: {f['name']} is a free trim variable, so its "
                f"amp {f['amp']:g} is not used.", k)
    seen = set()
    for k in rows["control_schedule"]:
        try:
            s = schedule_spec(vals[k], k)
        except ValueError as exc:
            add("CFG-TRIM-011", Severity.ERROR, f"{W.row_label(k)}: {exc}.", k,
                hint="control_schedule1 flap, alpha, 0, 0, 10, 8")
            continue
        c = s["control"]
        if c in seen:
            add("CFG-TRIM-011", Severity.ERROR, f"{W.row_label(k)}: {c} has two schedules.", k)
        seen.add(c)
        if known_ctrl is not None and c not in known_ctrl:
            add("CFG-TRIM-011", Severity.ERROR, f"{W.row_label(k)}: {c} is not a control surface of this case "
                f"({', '.join(sorted(known_ctrl))}).", k)
        if c in free:
            add("CFG-TRIM-011", Severity.ERROR, f"{W.row_label(k)}: {c} is a free trim variable and cannot follow a "
                "schedule.", k)
        for key in ("deflections", "trim_fixed"):
            x = vals.get(key)
            if isinstance(x, list) and c in [str(y) for y in x[::2]]:
                add("CFG-TRIM-011", Severity.ERROR, f"{c} is both scheduled ({k}) and held by "
                    f"{W.label(key).lower()}.", k)
    _link_rules(vals, free, seen, add)
    x = vals.get("trim_constraints")
    if x not in (None, "", "none"):
        x = list(x) if isinstance(x, (list, tuple)) else [x]
        if len(x) % 3 or not all(_num(y) for i, y in enumerate(x) if i % 3):
            add("CFG-VALUE-005", Severity.ERROR, "trim_constraints needs triples: load, min, max, ... (N, N m, Pa).",
                "trim_constraints", hint="trim_constraints elevator.hinge, -200, 200, root.Mx, -1e5, 1e5")
        else:
            for n, lo, hi in (x[i:i + 3] for i in range(0, len(x), 3)):
                if lo > hi:
                    add("CFG-VALUE-001", Severity.ERROR, f"trim_constraints {n}: min {lo:g} is above max {hi:g}.",
                        "trim_constraints")
                if "." not in str(n):
                    add("CFG-VALUE-001", Severity.ERROR, f"trim_constraints {n}: name a station load (root.Mx), a "
                        "hinge moment (elevator.hinge) or an element result (element110.sa1).", "trim_constraints")
    if mode == "survey":
        _survey_rules(vals, rows, add)


def _survey_rules(vals, rows, add):
    src = survey_source(vals)
    if src not in SURVEY_SOURCES:
        add("CFG-VALUE-001", Severity.ERROR, W.choice_message("survey_source", src, SURVEY_SOURCES), "survey_source")
        return
    if str(vals.get("survey_mach", "flight")).lower() not in SURVEY_MACH:
        add("CFG-VALUE-001", Severity.ERROR, W.choice_message("survey_mach", vals.get("survey_mach"), SURVEY_MACH),
            "survey_mach")
    if src in ("cases", "both") and not rows["flight_case"]:
        add("CFG-TRIM-012", Severity.ERROR, "The load survey needs at least one flight case.", "flight_case1",
            hint="flight_case1 name=pullup velocity=120 nz=2.5 altitude=3000")
    seen = {}
    for k in rows["flight_case"]:
        try:
            c = case_spec(vals[k], k, vals.get("altitude"))
            if c["name"] in seen:
                raise ValueError(f"the case name {c['name']} is used twice")
            seen[c["name"]] = k
        except ValueError as exc:
            add("CFG-TRIM-012", Severity.ERROR, f"{W.row_label(k)}: {exc}.", k,
                hint="flight_case1 name=pullup velocity=120 nz=2.5 altitude=3000")
    if src in ("vn", "both"):
        for key in ("vn_mass", "vn_wing_area", "vn_cl_max", "vn_vc"):
            if key not in vals and key in ("vn_mass", "vn_wing_area"):
                continue
            if key not in vals:
                add("CFG-REQ-002", Severity.ERROR, W.required_message(key, SURVEY_KEYS[key][0]), key)
            elif _num(vals[key]) and vals[key] <= 0:
                add("CFG-VALUE-001", Severity.ERROR, f"{W.label(key)} must be positive.", key)
        vc, vd = vals.get("vn_vc"), vals.get("vn_vd")
        if _num(vc) and _num(vd) and vd < vc:
            add("CFG-VALUE-001", Severity.ERROR, f"{W.label('vn_vd')} must not be below {W.label('vn_vc')}.",
                "vn_vd")
        m, s, cl = (vals.get(k) for k in ("vn_mass", "vn_wing_area", "vn_cl_max"))
        if all(_num(x) and x > 0 for x in (m, s, cl, vc)):
            stall = (2.0 * m * 9.80665 / (1.225 * s * cl)) ** 0.5
            if stall >= vc:
                add("CFG-VALUE-001", Severity.ERROR, f"{W.label('vn_vc')} {vc:g} m/s is not above the 1-g stall speed "
                    f"{stall:.4g} m/s (from the mass, the wing area and the largest lift coefficient).", "vn_vc",
                    hint=f"vn_vc {2 * stall:.3g}")
        for key, bad, txt in (("vn_cl_min", lambda x: x >= 0, "must be negative"),
                              ("vn_nz_max", lambda x: x <= 1, "must be above 1"),
                              ("vn_nz_min", lambda x: x > 0, "must not be positive"),
                              ("vn_chord", lambda x: x <= 0, "must be positive"),
                              ("vn_lift_slope", lambda x: x <= 0, "must be positive")):
            if _num(vals.get(key)) and bad(vals[key]):
                add("CFG-VALUE-001", Severity.ERROR, f"{W.label(key)} {txt}.", key)
    st = vals.get("survey_mach_step")
    if _num(st) and not 0 < st <= 0.5:
        add("CFG-VALUE-001", Severity.ERROR, f"{W.label('survey_mach_step')} must be between 0 and 0.5.",
            "survey_mach_step")


def dynamic_rules(pc, vals, rep) -> None:
    k = vals.get("dynamic_k")
    if _num(k) and not 0 < k <= 0.2:
        rep.add("CFG-VALUE-001", Severity.ERROR, f"{W.label('dynamic_k')} must be above 0 and at most 0.2 (the derivatives "
                "are the low-frequency limit).", field_name="dynamic_k", location=pc.location("dynamic_k"))
    if vals.get("dynamic_derivatives") is True and str(vals.get("aero_method", "auto")).lower() not in ("auto", "dlm", "zona6"):
        rep.add("CFG-VALUE-001", Severity.ERROR, "The unsteady derivatives are computed with the subsonic doublet "
                "lattice (aero_method dlm; zona6 with bodies).", field_name="aero_method", location=pc.location("aero_method"))
    if vals.get("dynamic_derivatives") is True and _num(vals.get("mach")) and vals["mach"] >= 1:
        rep.add("CFG-VALUE-001", Severity.ERROR, "The unsteady derivatives need a subsonic Mach number.",
                field_name="mach", location=pc.location("mach"))
