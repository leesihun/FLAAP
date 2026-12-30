"""Keys, indexed-key grammar and diagnostics of nonlinear flutter / LCO on any structure (``model freeplay``).

``model freeplay`` runs on the two built-in plants (``structure section | goland_flap``, original code) and, on
any builder structure (goland, plate, nastran, calculix, ...), on the plant the other routes use: the case's
modal model + GAF / Roger RFA with one or several concentrated nonlinear elements::

    nonlinearN  <type> <location> [field=value ...]

    type      freeplay | bilinear | preloaded | cubic | table | damper
    location  control=NAME                  rotation of a hinge_dof control (hinge_frequency / hinge_stiffness)
              node=ID [node2=ID] comp=1..6  relative displacement of one DOF of two grids (or to ground)
              celas=EID                     the CELAS1 / CELAS2 element of a Nastran deck
    fields    gap offset preload inner k knom k3 scale table friction kstick c c2 initial steady name   (see NL_FORMAT)

The same rows give the elements of a time response (RESPONSE_MODES below; :mod:`flaap.launcher.response_elements`).

Only parsing and checks live here; :mod:`flaap.launcher.nonlinear_routes` builds and runs the model.
"""
from __future__ import annotations

import re

import numpy as np

from .diagnostics import Severity
from . import words_spec as W
from .transient_spec import _floats, _tok, parse_fields

NL_PLANTS = ("section", "goland_flap")
NL_TYPES = ("freeplay", "bilinear", "preloaded", "cubic", "table", "damper")
NL_FIELDS = ("name", "control", "node", "node2", "comp", "celas", "gap", "offset", "preload", "inner", "k", "knom",
             "k3", "scale", "table", "friction", "kstick", "c", "c2", "initial", "steady")
_TYPE_FIELDS = {
    "freeplay": ("gap", "offset"),
    "bilinear": ("gap", "inner"),
    "preloaded": ("gap", "preload"),
    "cubic": ("k3", "scale"),
    "table": ("table",),
    "damper": ("scale",),
}
_COMMON = ("name", "control", "node", "node2", "comp", "celas", "k", "knom", "friction", "kstick", "c", "c2",
           "initial", "steady")

NL_FORMAT = (
    "type location [field=value ...] ... type: freeplay (gap=, offset=) | bilinear (gap=, inner= = stiffness "
    "inside / k) | preloaded (gap=, preload=) | cubic (k3= [N m/rad^3 or N/m^3], scale= typical amplitude) | "
    "table (table=x1,f1,x2,f2,... joined by straight lines, end slopes continued) | damper (c= and / or c2=; its spring "
    "stays linear and may be zero); location: control=NAME (a "
    "hinge_dof control; rotation) | node=ID [node2=ID] comp=1..6 (relative displacement of one DOF of grid node "
    "and grid node2, or of node to ground; the DOF of a Nastran deck is in the deck's basic axes) | celas=EID "
    "(the CELAS1 / CELAS2 of a Nastran deck: grids, component and stiffness are read from the deck); gap, "
    "offset, preload, scale, table x and initial are in deg for rotations (control, comp 4-6) and in m "
    "for translations; k = outer stiffness [N m/rad or N/m] (default: the nominal stiffness), knom = linear "
    "stiffness already contained in the plant (control: from hinge_frequency; celas: from the deck; node: 0), "
    "friction = dry friction [N m or N] in parallel with the law (every type): a Coulomb slider of this limit behind "
    "a spring kstick [N m/rad or N/m] (default: the outer stiffness), so the element sticks up to the deflection "
    "friction / kstick and then slips with a hysteresis loop (freeplay gap=0 friction=... is a linear spring with "
    "friction), c = viscous damping [N m s/rad or N s/m] and c2 = quadratic (hydraulic) damping [N m s^2/rad^2 or "
    "N s^2/m^2] of the element, every type: the force c v + c2 v |v| at the rate v, added to the damping of the model, "
    "initial = initial deflection of the element (nonlinear flutter only; default 3 x the characteristic "
    "scale), steady = load the element carries in steady flight [N m or N] (time response only; default 0), name= "
    "label")

NL_INDEXED = {"nonlinear": (re.compile(r"^nonlinear(\d+)$"), NL_FORMAT)}

NL_FE_KEYS: dict[str, tuple[str, str]] = {
    "structure": ("section | goland_flap (built-in plants), or any builder structure (goland, plate, nastran, "
                  "calculix, ...): the nonlinear element(s) nonlinearN act on the case's modal model", "str"),
    "nonlinear_residual": ("node / celas elements on a Nastran bulk deck: add the static (residual) vector K^-1 a of "
                           "every element to the modes (Rayleigh-Ritz, needs the FE matrices) so that the "
                           "flexibility of the element is exact.  auto (default) = when the FE matrices are "
                           "available | true | false", "str"),
    "nonlinear_check_tol": ("modal-basis check: warn when the flexibility of the free element changes by more than "
                            "this fraction (default 0.05)", "float"),
    "nonlinear_scan": ("flutter speed versus element stiffness: ratio start, stop, count of the outer stiffness k "
                       "(default 0, 1.2, 13), or none", "list"),
    "scan_velocities": ("speed range start, stop, count [m/s] of the V_f(stiffness) scan (default: velocities, "
                        "else 0.2 to 3 x velocity)", "list"),
    "alpha0": ("steady angle of attack [deg] of the whole structure against the flow (positive nose-up): the "
               "nonlinear elements are measured from the position of zero angle, so a freeplay gap sits "
               "around it and the steady aerodynamic load (aerodynamic preload) pushes the elements off it.  "
               "Needs piecewise-linear elements (not cubic).  The time marching starts from the steady state of the "
               "plant; mode describing_function uses harmonic balance (default 0)",
               "float"),
    "probe_node": ("grid id of a structural point whose rms displacement and velocity are reported in the "
                   "limit-cycle result (mode time | bifurcation), e.g. a wing tip", "int"),
    "probe_comp": ("component 1..6 of the probe grid (default 3 = z)", "int"),
}
NL_DEFAULTS_GENERAL = {"nonlinear_residual": "auto", "nonlinear_check_tol": 0.05, "nonlinear_scan": [0.0, 1.2, 13],
                       "alpha0": 0.0, "probe_comp": 3}

LCO_HARMONICS, LCO_HARMONICS_MAX = 7, 25                   # lco_harmonics: default of the harmonic balance, limit

# built-in typical section (structure section): which coordinate carries the freeplay, and the 2-DOF variant
SECTION_FREEPLAY_DOFS = ("beta", "alpha")
SECTION_FREEPLAY_KEYS: dict[str, tuple[str, str]] = {
    "freeplay_dof": ("structure section: coordinate with the freeplay spring: beta = flap hinge (default) | alpha = "
                     "pitch (freeplay_deg, initial_deflection_deg and the hinge amplitudes then refer to the pitch)",
                     "str"),
    "section_flap": ("structure section: the section has the trailing-edge flap beta (default true); false = 2-DOF "
                     "plunge-pitch section [h, alpha] (needs freeplay_dof alpha; section_zeta then plunge, pitch)",
                     "bool"),
}


def section_freeplay_rules(pc, vals: dict, rep) -> None:
    """CFG-NL-018: ``freeplay_dof`` / ``section_flap`` of the built-in section plant."""
    if vals.get("model") != "freeplay":
        return
    if vals.get("structure", "section") in NL_PLANTS and vals.get("freeplay_deg") == 0:
        rep.add("CFG-NL-026", Severity.ERROR, "The half-gap of the freeplay is 0: there is no limit cycle to look for "
                "and the amplitudes are given relative to the gap. Without a gap the case is linear (model flutter).",
                field_name="freeplay_deg", location=pc.location("freeplay_deg"), hint="freeplay_deg 0.5")
    given = [k for k in SECTION_FREEPLAY_KEYS if k in vals]
    if not given:
        return

    def add(code, sev, msg, key, hint=None, strict=False):
        rep.add(code, sev, msg, field_name=key, location=pc.location(key), hint=hint, promote_in_strict=strict)

    struct = str(vals.get("structure", "section"))
    if struct != "section":
        add("CFG-NL-018", Severity.WARNING, f"{', '.join(given)}: only apply to structure section (the plant is "
            f"{struct}).", given[0], hint="Remove the key, or use structure section.", strict=True)
        return
    dof = str(vals.get("freeplay_dof", "beta"))
    if dof not in SECTION_FREEPLAY_DOFS:
        add("CFG-NL-018", Severity.ERROR, f"freeplay_dof {dof!r} is not an available choice. Choose one of: "
            f"{', '.join(SECTION_FREEPLAY_DOFS)}.", "freeplay_dof", hint="freeplay_dof alpha")
        return
    flap = vals.get("section_flap", True)
    flap = flap if isinstance(flap, bool) else str(flap).strip().lower() not in ("false", "no", "0", "off", "none")
    if not flap and dof == "beta":
        add("CFG-NL-018", Severity.ERROR, "section_flap false removes the flap, but the freeplay is on the flap hinge "
            "(freeplay_dof beta, the default).", "section_flap",
            hint="freeplay_dof alpha   # pitch freeplay of the 2-DOF plunge-pitch section")
    if not flap:
        flap_keys = [k for k in ("section_c", "section_x_beta", "section_r_beta2", "section_f_beta") if k in vals]
        if flap_keys:
            add("CFG-NL-018", Severity.WARNING, f"{', '.join(flap_keys)}: describe the flap, which section_flap "
                "false removes; they are not used.", flap_keys[0], strict=True)

_FE_ONLY = tuple(k for k in NL_FE_KEYS if k != "structure")

# time responses that march with the elements: model -> modes (flaap.launcher.response_elements)
RESPONSE_MODES: dict[str, tuple[str, ...]] = {"transient": ("force", "eject"), "gust": ("discrete",),
                                         "ase": ("gla", "response", "force", "matched_filter")}
NL_RESPONSE_KEYS: dict[str, tuple[str, str]] = {k: NL_FE_KEYS[k] for k in ("nonlinear_residual", "nonlinear_check_tol")}


def _numbered(vals: dict) -> list[str]:
    rx = NL_INDEXED["nonlinear"][0]
    return sorted((k for k in vals if rx.match(k)), key=lambda k: int(rx.match(k).group(1)))


def _split(value):
    items = value if isinstance(value, (list, tuple)) else [value]
    text = re.sub(r"\s*=\s*", "=", " ".join(_tok(x) for x in items))
    toks = [t for t in re.split(r"[\s,;]+", text) if t]
    i = 0
    while i < len(toks) and "=" not in toks[i]:
        i += 1
    return toks[:i], (parse_fields(toks[i:]) if i < len(toks) else {})


def _one(fields, key, cast=float):
    if len(fields[key]) != 1:
        raise ValueError(f"{key} needs one value (got {len(fields[key])}: {' '.join(fields[key]) or 'none'})")
    try:
        return cast(fields[key][0])
    except ValueError:
        raise ValueError(f"{key}={fields[key][0]}: a {'number' if cast is float else 'integer'} is expected") from None


def element_spec(value, key: str = "nonlinear") -> dict:
    """``nonlinearN`` -> dict of the raw (user-unit) fields; raises ValueError on a malformed value."""
    pos, f = _split(value)
    if not pos:
        raise ValueError(f"the first item is the type ({', '.join(NL_TYPES)})")
    kind = pos[0].lower()
    if kind not in NL_TYPES:
        raise ValueError(f"unknown type {pos[0]!r} (one of {', '.join(NL_TYPES)})")
    if len(pos) > 1:
        raise ValueError(f"unexpected item {pos[1]!r}: everything after the type is field=value")
    bad = sorted(set(f) - set(NL_FIELDS))
    if bad:
        raise ValueError(f"unknown field(s) {', '.join(bad)} (allowed: {', '.join(NL_FIELDS)})")
    wrong = sorted(set(f) & set(NL_FIELDS) - set(_TYPE_FIELDS[kind]) - set(_COMMON))
    if wrong:
        raise ValueError(f"field(s) {', '.join(wrong)} do not apply to type {kind} "
                         f"(it takes {', '.join(_TYPE_FIELDS[kind] + _COMMON)})")
    d = dict(key=key, type=kind, name=None, control=None, node=None, node2=None, comp=None, celas=None, gap=None,
             offset=0.0, preload=0.0, inner=0.3, k=None, knom=None, k3=None, scale=None, table=None, initial=None,
             friction=0.0, kstick=None, c=0.0, c2=0.0, steady=0.0)
    for fld in ("control", "name"):
        if fld in f:
            d[fld] = _one(f, fld, str)
    for fld in ("node", "node2", "comp", "celas"):
        if fld in f:
            d[fld] = _one(f, fld, int)
    for fld in ("gap", "offset", "preload", "inner", "k", "knom", "k3", "scale", "friction", "kstick", "c", "c2",
                "initial", "steady"):
        if fld in f:
            d[fld] = _one(f, fld)
    if "table" in f:
        d["table"] = _floats(f, "table")
        if len(d["table"]) < 4 or len(d["table"]) % 2:
            raise ValueError("table needs x1, f1, x2, f2, ... (at least two points)")
    where = [n for n, on in (("control", d["control"]), ("node", d["node"]), ("celas", d["celas"])) if on is not None]
    if len(where) != 1:
        raise ValueError("give exactly one location: control=NAME, node=ID comp=N, or celas=EID"
                         + (f" (got {', '.join(where)})" if where else ""))
    if d["node"] is not None:
        if d["comp"] is None or not 1 <= d["comp"] <= 6:
            raise ValueError("node=ID needs comp=1..6 (1-3 translation, 4-6 rotation)")
        if d["node2"] is not None and d["node2"] == d["node"]:
            raise ValueError("node2 must differ from node")
    elif d["node2"] is not None or d["comp"] is not None:
        raise ValueError("node2 / comp belong to a node=ID location")
    if kind in ("freeplay", "bilinear", "preloaded"):
        if d["gap"] is None:
            raise ValueError(f"type {kind} needs gap= (half-gap)")
        if d["gap"] < 0:
            raise ValueError("gap must be >= 0")
        if kind != "freeplay" and d["gap"] == 0:
            raise ValueError(f"type {kind} needs gap > 0")
    if kind == "bilinear" and d["inner"] < 0:
        raise ValueError("inner must be >= 0")
    if kind == "cubic" and d["k3"] is None:
        raise ValueError("type cubic needs k3=")
    if kind == "table" and d["table"] is None:
        raise ValueError("type table needs table=x1,f1,x2,f2,...")
    if d["k"] is not None and d["k"] <= 0:
        raise ValueError("k must be > 0")
    if d["friction"] < 0:
        raise ValueError("friction must be >= 0 (0 = no friction)")
    if d["kstick"] is not None and d["kstick"] <= 0:
        raise ValueError("kstick must be > 0")
    if d["kstick"] is not None and not d["friction"]:
        raise ValueError("kstick is the stiffness of the stuck friction contact: it needs friction=")
    for fld in ("c", "c2"):
        if not (np.isfinite(d[fld]) and d[fld] >= 0):
            raise ValueError(f"{fld} must be >= 0 (0 = no damper)")
    if kind == "damper":
        if not (d["c"] > 0 or d["c2"] > 0):
            raise ValueError("type damper needs c= (viscous) or c2= (quadratic), more than 0")
        if d["scale"] is not None and d["scale"] <= 0:
            raise ValueError("scale must be > 0")
        if d["node"] is not None and not ((d["k"] or 0.0) > 0 or (d["knom"] or 0.0) > 0):      # no spring at all
            if d["steady"]:
                raise ValueError("a damper without a spring carries no steady load: leave out steady=, or give k=")
            if d["friction"] and d["kstick"] is None:
                raise ValueError("friction= on a damper without a spring needs kstick= (stiffness of the stuck contact)")
    return d


def hinge_controls(vals: dict) -> list[str]:
    """Names selected by ``hinge_dof`` (``all`` = every controlN)."""
    from .ase_spec import control_names
    h = vals.get("hinge_dof")
    if h in (None, "none", "", []):
        return []
    items = [str(x).strip() for x in (h if isinstance(h, (list, tuple)) else [h])]
    items = [x for t in items for x in t.split(",") if x.strip()]
    if len(items) == 1 and items[0].lower() == "all":
        return control_names(vals)
    return items


def element_specs(vals: dict) -> list[dict]:
    """All elements of the config: ``nonlinearN`` (raises ``ValueError('nonlinearN: ...')``), or the one built
    from the single-hinge keys (``nonlinearity``, ``freeplay_deg``, ...) when there is exactly one hinge_dof
    control and no nonlinearN."""
    out = []
    for k in _numbered(vals):
        try:
            out.append(element_spec(vals[k], k))
        except ValueError as e:
            raise ValueError(f"{k}: {e}") from None
    if out:
        return out
    ctrl = hinge_controls(vals)
    if len(ctrl) == 1 and "freeplay_deg" in vals:
        kind = str(vals.get("nonlinearity", "freeplay"))
        d = dict(key="nonlinearity", type=kind, name=ctrl[0], control=ctrl[0], node=None, node2=None, comp=None,
                 celas=None, gap=float(vals["freeplay_deg"]), offset=0.0,
                 preload=float(vals.get("preload_deg", 0.0)), inner=float(vals.get("inner_stiffness_ratio", 0.3)),
                 k=None, knom=None, k3=None, scale=None, table=None, friction=0.0, kstick=None, c=0.0, c2=0.0,
                 steady=0.0, initial=float(vals["initial_deflection_deg"]) if "initial_deflection_deg" in vals else None)
        if d["type"] not in ("freeplay", "bilinear", "preloaded"):
            raise ValueError(f"nonlinearity {kind!r}: freeplay, bilinear or preloaded")
        return [d]
    return []


def law_from_spec(d: dict, K: float, rotation: bool):
    """:class:`flaap.nonlinear.HingeNonlinearity` of the element dict ``d`` with outer stiffness ``K`` [SI];
    ``rotation``: gap / offset / preload / scale / table x are in deg (else m)."""
    from ..nonlinear_fe import make_law
    u = np.radians(1.0) if rotation else 1.0
    tab = None
    if d["table"] is not None:
        t = np.asarray(d["table"], float).reshape(-1, 2)
        tab = np.column_stack([t[:, 0] * u, t[:, 1]])
    return make_law(d["type"], K, gap=(d["gap"] or 0.0) * u, offset=d["offset"] * u, preload=d["preload"] * u,
                    inner=d["inner"], k3=d["k3"] or 0.0, scale=(d["scale"] * u) if d["scale"] else None,
                    table=tab)


# ----------------------------------------------------------------- diagnostics
def _time_grid_rule(vals: dict, struct: str, mode, add) -> None:
    """CFG-NL-016: the time step and the simulation end time must leave at least 2 steps (the run refuses the same)."""
    from ..nonlinear import time_grid_problem
    if mode == "describing_function" and "tm_velocities" not in vals:
        return                                    # its time-marching check runs at speeds found during the run
    t_end, dt = vals.get("t_end"), vals.get("dt")
    if struct in NL_PLANTS:                       # the built-in plants fill what the user left out
        from .ext_routes import PLANT_DEFAULTS
        d = PLANT_DEFAULTS.get(struct, {}).get("freeplay", {})
        t_end = d.get("t_end") if t_end is None else t_end
        dt = d.get("dt") if dt is None else dt
    else:                                         # a builder structure: 8 s, and a step that is derived from the modes
        t_end = 8.0 if t_end is None else t_end
        if dt is None:
            return
    if t_end is None or dt is None:
        return
    try:
        if float(t_end) <= 0 or float(dt) <= 0:
            return                                # CFG-VALUE-002 already names a value that is not positive
    except (TypeError, ValueError):
        return
    bad = time_grid_problem(t_end, dt)
    if bad:
        add("CFG-NL-016", Severity.ERROR, bad[1], bad[0],
            hint=f"{bad[0]} {float(t_end) / (100 if 'too long' in bad[1] else 1e5):.3g}" if bad[0] == "dt" else "t_end 8.0")


def lco_harmonics(vals: dict, symmetric: bool) -> int:
    """Harmonics of mode describing_function: the key, else 1 (``symmetric``: one element with a symmetric law and no
    steady angle of attack: the describing function) or 7 (harmonic balance)."""
    n = vals.get("lco_harmonics")
    return int(n) if n is not None else (1 if symmetric else LCO_HARMONICS)


def _harmonics_rule(vals: dict, mode, add) -> None:
    n = vals.get("lco_harmonics")
    if n is None or mode != "describing_function":
        return
    if isinstance(n, bool) or not isinstance(n, (int, float)) or n != int(n) or not 1 <= n <= LCO_HARMONICS_MAX:
        add("CFG-NL-021", Severity.ERROR, f"{W.label('lco_harmonics')} must be a whole number from 1 to "
            f"{LCO_HARMONICS_MAX}.", "lco_harmonics", hint=f"lco_harmonics {LCO_HARMONICS}")


_BUILDER_ONLY: set[str] = set()


def builder_only() -> set[str]:
    """The keys of ase / freeplay that only a structure of the builder reads (goland, plate, nastran, ...): the built-in
    plants section and goland_flap have a hinge, aerodynamics and an air density of their own."""
    if not _BUILDER_ONLY:
        from . import specs as S
        own = {"structure", *S.NL_PLANT_KEYS, *S.SECTION_KEYS, *S.NONLINEAR_KEYS, *S.ANIM_KEYS, *S.COMMON_KEYS}
        for group in (S.STRUCTURE_KEYS, S.AERO_KEYS, S.FLIGHT_KEYS, S.HINGE_KEYS, NL_FE_KEYS, NL_INDEXED):
            _BUILDER_ONLY.update(k for k in group if k not in own)
    return _BUILDER_ONLY


def plant_unused(pc, vals: dict, struct: str, rep) -> list[str]:
    """The keys given in the config that the built-in plant ``struct`` does not read, without those that have a warning
    of their own; numbered rows (control, surface, station and the nonlinear elements) included."""
    named = {d.field for d in rep.diagnostics if d.severity is not Severity.NOTICE}
    out = [k for k in pc.values if k in vals and k not in named
           and (k in builder_only() or (k in ("nmodes", "damping") and struct == "section")
                or re.match(r"^(control|surface|station)\d+$", k))]
    if vals.get("model") == "freeplay":
        out += [k for k in _numbered(vals) if k in vals and k not in out]
    return sorted(out)


def nonlinear_rules(pc, vals: dict, rep) -> None:
    """CFG-NL-0xx: nonlinear elements, their location and law, and what the mode needs."""
    if vals.get("model") != "freeplay":
        return

    def add(code, sev, msg, key, hint=None, strict=False):
        rep.add(code, sev, msg, field_name=key, location=pc.location(key), hint=hint, promote_in_strict=strict)

    struct = str(vals.get("structure", "section"))
    mode = vals.get("mode")
    builtin = struct in NL_PLANTS
    _time_grid_rule(vals, struct, mode, add)
    _harmonics_rule(vals, mode, add)
    nums = _numbered(vals)
    if builtin:
        general = plant_unused(pc, vals, struct, rep)
        if general:
            add("CFG-NL-001", Severity.WARNING,
                f"{', '.join(general)}: only apply to a builder structure (goland, plate, nastran, "
                f"...); the built-in plant {struct} has its own hinge and aerodynamics.", general[0],
                hint="Use structure goland / plate / nastran ... with controlN + hinge_dof, or remove the key.",
                strict=True)
        return

    # general plant
    specs = []
    for k in nums:
        try:
            specs.append(element_spec(vals[k], k))
        except ValueError as e:
            add("CFG-NL-002", Severity.ERROR, f"{W.row_label(k)}: {W.plain_row_error(e)}", k,
                hint=W.syntax_hint(NL_FORMAT))
    if not nums:
        try:
            specs = element_specs(vals)
        except ValueError as e:
            add("CFG-NL-002", Severity.ERROR, str(e), "nonlinearity")
        if not specs:
            add("CFG-NL-003", Severity.ERROR,
                f"The case has no nonlinear element: define one on a control hinge or between two structural "
                f"nodes (structure model {struct}).", "nonlinear1",
                hint="Config syntax: nonlinear1 freeplay control=<name> gap=0.5 (with control1, hinge_dof and "
                     "hinge_frequency), or nonlinear1 freeplay node=<id> comp=3 gap=0.001; the single-hinge "
                     "freeplay amplitude (freeplay_deg) needs exactly one hinge control.")
    _element_checks(pc, vals, rep, specs, struct, add)
    for d in specs:
        if d["steady"]:
            add("CFG-NL-023", Severity.ERROR, f"{W.row_label(d['key'])}: steady= belongs to a time response; in nonlinear "
                f"flutter the steady load of the elements comes from {W.label('alpha0')}.", d["key"], hint="alpha0 1.0")
    for key in ("nonlinear_scan", "scan_velocities"):
        x = vals.get(key)
        if x is None or (key == "nonlinear_scan" and str(x).lower() in ("none", "off", "false")):
            continue
        ok = isinstance(x, list) and len(x) == 3 and all(isinstance(t, (int, float)) for t in x) and x[1] > x[0] \
            and x[2] >= 2
        if not ok:
            add("CFG-NL-014", Severity.ERROR, f"{key} needs start, stop, count (stop > start, count >= 2).", key)
    a0 = vals.get("alpha0")
    cubic = [d["key"] for d in specs if d["type"] == "cubic"]
    if isinstance(a0, (int, float)) and float(a0) != 0.0 and cubic:
        add("CFG-NL-019", Severity.ERROR, f"{W.label('alpha0')} works with elements of straight-line pieces "
            f"(freeplay, bilinear, preloaded, table); {W.row_label(cubic[0])} is cubic.", "alpha0",
            hint="Set alpha0 0, or give the hardening as a table of straight lines (type table).")
    pcomp = vals.get("probe_comp")
    if pcomp is not None and not (isinstance(pcomp, int) and 1 <= pcomp <= 6):
        add("CFG-NL-020", Severity.ERROR, "probe_comp is the component of the probe grid: 1 .. 6.", "probe_comp")
    if pcomp is not None and "probe_node" not in vals:
        add("CFG-NL-020", Severity.WARNING, "probe_comp is not used without probe_node.", "probe_comp", strict=True)
    if mode in ("describing_function", "bifurcation") and "velocities" not in pc.values:
        add("CFG-NL-007", Severity.ERROR, f"mode {mode} on structure {struct} needs velocities (start, stop, "
            "count [m/s]): the general plant has no default speed range.", "velocities",
            hint="e.g. velocities 100, 250, 31")
    if mode == "time" and "velocity" not in pc.values:
        add("CFG-NL-007", Severity.ERROR, "mode time needs velocity [m/s].", "velocity")
    axes = vals.get("rigid_body_axes")
    if axes not in (None, "none", "", []):
        add("CFG-NL-016", Severity.ERROR, f"{W.label('rigid_body_axes')} turns the model into a free-flying one with "
            "body-axis coordinates (plunge, pitch, ...); the nonlinear flutter route does not support that and "
            "stops at the model build.", "rigid_body_axes",
            hint="Remove the rigid_body_axes line: the structure is then taken with its own modes (restrained, or "
                 "free-free with the rigid modes as coordinates of zero stiffness).")
    free_free = vals.get("rigid_modes") is True or str(vals.get("clamp", "")).lower() == "none"
    _ground_check(specs, free_free, add)


def _ground_check(specs, free_free: bool, add) -> None:
    to_ground = [d["key"] for d in specs if d["node"] is not None and d["node2"] is None]
    if free_free and to_ground:
        add("CFG-NL-017", Severity.WARNING, f"{', '.join(to_ground)}: the element acts between a grid and ground, "
            "but the structure is free-free (its rigid-body modes, called rigid 1, 2, 3 ..., are coordinates "
            "with zero stiffness): the rigid-body motion moves the grid freely and the element has no finite "
            "flexibility in the model basis (the modal-basis check reports nan).", to_ground[0],
            hint="Use node2= (relative displacement of two grids), restrain the model, or give the element a "
                 "restrained structure.")


def response_rules(pc, vals: dict, rep) -> None:
    """The ``nonlinearN`` rows outside ``model freeplay``: the checks of a time response with elements, or CFG-NL-022
    where the method does not read them."""
    model, mode = vals.get("model"), vals.get("mode")
    nums = _numbered(vals)
    if model == "freeplay" or not nums:
        return

    def add(code, sev, msg, key, hint=None, strict=False):
        rep.add(code, sev, msg, field_name=key, location=pc.location(key), hint=hint, promote_in_strict=strict)

    if mode not in RESPONSE_MODES.get(model, ()):
        add("CFG-NL-022", Severity.WARNING, f"{', '.join(W.row_label(k) for k in nums)}: this method is linear and does "
            "not read nonlinear elements; a hinge with its own degree of freedom keeps its normal stiffness.", nums[0],
            hint="Take the nonlinear flutter method or a time response (force history, store ejection, discrete gust, closed-loop response), "
                 "or remove the row.", strict=True)
        return
    if model == "gust" and str(vals.get("gust_method", "rfa")).lower() == "direct":
        add("CFG-NL-025", Severity.ERROR, f"{', '.join(W.row_label(k) for k in nums)}: the frequency-domain gust solution is "
            "linear; nonlinear elements need the time integration.", "gust_method", hint="gust_method rfa")
    struct = str(vals.get("structure", ""))
    specs = []
    for k in nums:
        try:
            specs.append(element_spec(vals[k], k))
        except ValueError as e:
            add("CFG-NL-002", Severity.ERROR, f"{W.row_label(k)}: {W.plain_row_error(e)}", k,
                hint=W.syntax_hint(NL_FORMAT))
    _element_checks(pc, vals, rep, specs, struct, add)
    from ..nonlinear_response import equilibrium_deflection
    for d in specs:
        if d["initial"] is not None:
            add("CFG-NL-022", Severity.WARNING, f"{W.row_label(d['key'])}: initial= is not used in a time response, which "
                "starts from steady flight.", d["key"], hint="steady= gives the load of the element in steady flight.",
                strict=True)
        if d["steady"]:
            try:
                rot = d["control"] is not None or (d["comp"] or 0) >= 4
                equilibrium_deflection(law_from_spec(d, d["k"] or 1.0, rot), d["steady"])
            except ValueError as e:
                add("CFG-NL-005", Severity.ERROR, f"{W.row_label(d['key'])}: {e}.", d["key"])
            except Exception:                                         # noqa: BLE001  (a faulty law: reported above)
                pass
    axes = vals.get("rigid_body_axes")
    free = axes not in (None, "none", "", []) or struct == "demo_aircraft"
    if free:
        celas = [d["key"] for d in specs if d["celas"] is not None]
        if celas:
            add("CFG-NL-024", Severity.ERROR, f"{W.row_label(celas[0])}: celas= needs the deck's own modes, and "
                f"{W.label('rigid_body_axes')} gives a free-flying model with body axes.", celas[0],
                hint="Name the two grids of the spring: node=ID node2=ID comp=N knom=<stiffness in the deck>.")
    _ground_check(specs, free or vals.get("rigid_modes") is True or str(vals.get("clamp", "")).lower() == "none", add)


def _element_checks(pc, vals: dict, rep, specs, struct: str, add) -> None:
    """Location, law and modal-basis keys of the elements (nonlinear flutter and time response)."""
    from .ase_spec import control_names
    ctrls = control_names(vals)
    hinges = hinge_controls(vals)
    names_seen = {}
    for d in specs:
        k = d["key"]
        nm = d["name"] or d["control"] or d["key"]
        if nm in names_seen:
            add("CFG-NL-010", Severity.ERROR, f"{k}: the name {nm!r} is already used by {names_seen[nm]}.", k,
                hint="Give name= to each element.")
        names_seen[nm] = k
        if d["control"] is not None:
            if d["control"] not in ctrls:
                add("CFG-NL-004", Severity.ERROR, f"{W.row_label(k)}: {d['control']!r} is not one of the control surfaces "
                    f"of this case (control surfaces: {', '.join(ctrls) or 'none'}).", k,
                    hint="control1 aileron, goland, 0.75, 0.5, 0.8333   # name, surface, hinge, eta0, eta1")
            elif d["control"] not in hinges:
                rep.add("CFG-NL-004", Severity.ERROR,
                        f"{W.row_label(k)} sits on the hinge of control {d['control']!r}, but the rotation of that "
                        f"control is not an elastic degree of freedom: switch on {W.label('hinge_dof')} for it.",
                        field_name="hinge_dof", location=pc.location(k),
                        hint=f"hinge_dof {d['control']}   # then hinge_frequency 10 and control_mass 3.7 (or "
                             "hinge_inertia); the nominal hinge spring is replaced by the nonlinear element")
        elif d["celas"] is not None and struct != "nastran":
            add("CFG-NL-008", Severity.ERROR, f"{k}: celas=EID reads the spring from a Nastran deck "
                f"(structure {struct}).", k, hint="Use node=ID comp=N, or structure nastran with a bulk deck.")
        try:
            rot = d["control"] is not None or (d["comp"] or 0) >= 4
            law_from_spec(d, d["k"] or 1.0, rot)
        except Exception as e:                                        # noqa: BLE001
            add("CFG-NL-005", Severity.ERROR, f"{k}: {e}", k, hint=NL_FORMAT)
        if d["node"] is not None and d["type"] in ("freeplay", "bilinear", "preloaded") \
                and not ((d["k"] or 0.0) > 0 or (d["knom"] or 0.0) > 0):
            add("CFG-NL-015", Severity.ERROR, f"{k}: a {d['type']} node element needs the outer stiffness k= "
                "(or knom=, the stiffness already in the plant): the law has no stiffness otherwise.", k,
                hint="e.g. k=150 [N m/rad or N/m]; for a spring that is a CELAS of a Nastran deck use celas=EID.")
    if "nonlinear_residual" in vals and str(vals["nonlinear_residual"]).lower() not in (
            "auto", "true", "false", "yes", "no", "1", "0", "on", "off"):
        add("CFG-NL-011", Severity.ERROR, W.choice_message("nonlinear_residual", vals["nonlinear_residual"]),
            "nonlinear_residual", hint="nonlinear_residual auto")
    res = str(vals.get("nonlinear_residual", "auto")).lower() in ("true", "yes", "1", "on")
    if res:
        if struct != "nastran" or str(vals.get("structure_file", "")).lower().endswith((".f06", ".op2", ".pch")):
            add("CFG-NL-012", Severity.ERROR, "nonlinear_residual true needs structure nastran with a bulk / run "
                "deck (.bdf / .dat / .nas): the residual vectors come from its stiffness and mass matrices.",
                "structure_file" if struct == "nastran" else "structure",
                hint="With modes only (f06, CalculiX, ...) the modal-basis convergence check is reported "
                     "instead; more modes (nmodes) improve it.")
        if any(d["control"] is not None for d in specs):
            add("CFG-NL-012", Severity.ERROR, "nonlinear_residual cannot be combined with a control= element "
                "(its hinge DOF is already an explicit coordinate).", "nonlinear_residual")
    tol = vals.get("nonlinear_check_tol")
    if tol is not None and not (isinstance(tol, (int, float)) and tol > 0):
        add("CFG-NL-013", Severity.ERROR, "nonlinear_check_tol must be a positive fraction.", "nonlinear_check_tol")
    for d in specs:
        if d["node"] is not None and "nmodes" in vals and isinstance(vals["nmodes"], int) and vals["nmodes"] < 2:
            add("CFG-NL-009", Severity.WARNING, "a node element on fewer than two modes cannot represent the "
                "element.", "nmodes")
            break


def friction_note(ranges: list, ranges_free: list, V_lo: float, V_hi: float) -> str:
    """What the friction does to the limit cycle: stable ranges with it (``ranges``) and without it
    (``ranges_free``; both of :func:`flaap.launcher.ext_routes.lco_ranges`) in the swept ``V_lo .. V_hi`` [m/s]."""
    def span(rs):
        return " and ".join(f"{r['V_from']:g} to {r['V_to']:g} m/s" for r in rs)
    rng = f"{V_lo:.4g} .. {V_hi:.4g} m/s"
    if not ranges_free:
        return f"No stable limit cycle in {rng} without the friction either." if not ranges else (
            f"Stable limit cycle from {span(ranges)}; none was found without the friction in {rng}.")
    if not ranges:
        return (f"No limit cycle in {rng}: the friction removes the one that exists without it from "
                f"{span(ranges_free)}.")
    return (f"Stable limit cycle from {span(ranges)} with the friction, from {span(ranges_free)} without it. "
            "Small motions are stuck, so below V_f_stuck the cycle starts only after a disturbance larger than the "
            "unstable amplitude of the curve.")


def decay_note(V: float, A: float, A_unstable: float | None, unit: str) -> str:
    """Time marching decayed at ``V`` although the describing function has a stable cycle of amplitude ``A``
    there (element with friction); ``A_unstable`` is the amplitude of the unstable cycle below it."""
    s = f"The response decays from this initial deflection, but a stable limit cycle of {A:.3g} {unit} exists at {V:g} m/s"
    if A_unstable is not None:
        s += f": the motion must first exceed about {A_unstable:.3g} {unit} in the shape of the cycle"
    return s + ". The describing-function method shows the speed range and starts its time marching next to the cycle."


def lco_note(V_f0: float, V_fK: float, V_lo: float, V_hi: float) -> str:
    """One sentence for the describing-function result that has no stable LCO in ``V_lo .. V_hi`` [m/s]:
    which of the two linear flutter speeds (``V_f0`` zero hinge stiffness = inside the freeplay gap, ``V_fK``
    nominal stiffness = outside it) is lower and what that means.  A freeplay limit cycle can exist only between
    them, when the zero-stiffness speed is the lower one."""
    f0, fk = np.isfinite(V_f0), np.isfinite(V_fK)
    rng = f"{V_lo:.4g} .. {V_hi:.4g} m/s"
    if f0 and fk and V_f0 >= V_fK:
        return (f"No limit cycle in {rng}: the flutter speed with zero hinge stiffness ({V_f0:.4g} m/s) is not "
                f"below the one with the nominal stiffness ({V_fK:.4g} m/s), so the freeplay does not make the wing "
                "flutter below its nominal flutter speed.")
    if f0 and fk:
        return (f"No stable limit cycle in {rng}: the flutter speed with zero hinge stiffness ({V_f0:.4g} m/s) is "
                f"below the one with the nominal stiffness ({V_fK:.4g} m/s), so a limit cycle is expected between "
                "them; widen the speed range to include that band.")
    which = ("zero hinge stiffness" if not f0 else "nominal stiffness") if (f0 != fk) else "either stiffness"
    return (f"No limit cycle in {rng}: no flutter speed was found for {which} in that range, so the freeplay "
            "cannot be compared with the nominal flutter speed; widen the speed range.")
