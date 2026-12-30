"""Keys, validation and mode use of the flutter-parameter options of the ``flutter`` route: flight paths
(``sweep``: matched altitude, Mach, speed-density pairs), boundary versus Mach, design-speed margin, per-mode /
tabulated structural damping, assumed-damping read-off, mode selection, participation, parametric variations
(``variationN``) and analytic sensitivities.

Registered in :mod:`flaap.launcher.specs` (flutter ``_route``)::

    INDEXED_PATTERNS.update(FLUTTER_INDEXED)              # variationN
    groups ... + (FLUTTER_PARAM_KEYS,), validators=(..., flutter_param_rules), mode_keys={..., **FLUTTER_MODE_KEYS}

None of these keys has a default: a config without them runs the unchanged flutter route
(:func:`flaap.launcher.runner.route_flutter`); with any of them the route continues in
:func:`flaap.launcher.flutter_ext.route_flutter_ext`.  The numerics are in :mod:`flaap.flutter_param`.
"""
from __future__ import annotations

import re

from ..atmosphere import active_table, limits
from .diagnostics import Severity
from . import words_spec as W

SWEEPS = ("speed", "altitude", "mach", "pairs")
ALL_METHODS = ("pk", "k", "p", "g")          # what mode all can compare (runner.route_flutter)
DEFAULT_LEVELS = (0.0, 0.01, 0.02, 0.03, 0.04)
VARIATION_KINDS = ("mode_frequency", "mode_mass", "point_mass", "damping", "density")
VARIATION_FORMAT = ("kind, values [, ...]: mode_frequency, MODE, hz|factor, v1, v2, ... | mode_mass, MODE, f1, f2, "
                    "... | point_mass, x, y, z, m1, m2, ... [kg] | damping, g|zeta, v1, v2, ... | density, rho1, rho2, "
                    "... (MODE = 1-based structural mode number; two variations give a grid)")

FLUTTER_INDEXED = {"variation": (re.compile(r"^variation(\d+)$"), VARIATION_FORMAT)}

FLUTTER_PARAM_KEYS: dict[str, tuple[str, str]] = {
    "sweep": ("flight path of the flutter solution: speed (default: velocities at constant density) | altitude "
              "(fixed mach, matched altitude: V = M a(h), rho(h) over altitudes; one GAF table) | mach (fixed "
              "altitude / density, matched point over mach_list; a GAF table per Mach) | pairs (sweep_pairs of "
              "speed with density or altitude at fixed mach)", "str"),
    "altitudes": ("sweep altitude: altitude start, stop, count [m] (ISA + isa_delta_temp)", "list"),
    "mach_list": ("flutter boundary versus Mach: per Mach V_f, f_f, q_f at the density (mach_densities) and the "
                  "matched altitude (V_f = M a(h)); one GAF table per Mach (curves_machlist_<method>.txt)", "list"),
    "mach_densities": ("densities [kg/m^3] of the mach_list entries, one per Mach (default: density / altitude for "
                       "all; sweep mach: the density of altitude / density)", "list"),
    "zona7_fixed_cylinder": ("experimental stationary cylindrical wall for zona7 flutter. x start, axis z, "
                              "radius, length [m], axial count, full circumference count. No gust column", "list"),
    "refine_matched_mach": ("sweep mach: rebuild GAFs and solve again inside one same-mode Mach bracket", "bool"),
    "matched_alt_range": ("altitude range lo, hi [m] of the matched-point search of mach_list / sweep mach (V_f = "
                          "M a(h) on ISA + isa_delta_temp; default -1000, 20000); a matched point outside it is "
                          "reported as 'no matched altitude' in matched_status and names this range", "list"),
    "sweep_pairs": ("sweep pairs: V1, d1, V2, d2, ... speed [m/s] with density [kg/m^3] or altitude [m] "
                    "(pair_type), solved in the given order, linear between pairs", "list"),
    "pair_type": ("second value of the sweep_pairs: density (default) | altitude", "str"),
    "isa_delta_temp": ("ISA temperature offset [K] for altitude -> density and speed of sound (default 0)", "float"),
    "design_speed": ("design dive speed V_D as equivalent airspeed [m/s]: margin check V_f,EAS >= margin_factor "
                     "V_D (CS/FAR 25.629)", "float"),
    "margin_factor": ("required flutter margin factor on design_speed (default 1.15)", "float"),
    "damping_levels": ("assumed structural damping levels g_s of the read-off (lowest crossing of g = g_s on the "
                       "V-g curves; default 0, 0.01, 0.02, 0.03, 0.04)", "list"),
    "mode_damping": ("damping of each structural mode (one value per mode, or one for all), type damping_type; "
                     "replaces the scalar damping", "list"),
    "damping_table": ("damping versus frequency: f1 v1, f2 v2, ... [Hz, value of damping_type]; linear "
                      "interpolation at each mode's frequency, constant beyond the ends (TABDMP1)", "list"),
    "damping_type": ("type of mode_damping / damping_table: g (structural, stiffness K (1 + i g); default) | zeta "
                     "(viscous, fraction of critical)", "str"),
    "modes_select": ("structural modes used in the solution, 1-based numbers, body motions first (the others leave "
                     "M, K, C, the GAFs and the mode files); only the rigid-body modes = rigid aircraft", "list"),
    "modes_omit": ("structural modes left out of the solution, 1-based numbers", "list"),
    "participation": ("participation of each mode in the flutter / divergence motion at the identified points "
                      "(default true with the flutter-parameter options)", "bool"),
    "sensitivity": ("analytic sensitivities of V_f and f_f to the generalized mass, frequency and damping of each "
                    "mode, the density and the variation parameters (sensitivity_<method>.txt)", "bool"),
    "sensitivity_fd": ("check of the analytic sensitivities: newton (default: central differences of the Newton "
                       "re-solution) | sweep (re-run of the method's speed sweep per step; slow, interpolation "
                       "limited) | none", "str"),
}

MODE_USE_KEYS = {k: FLUTTER_PARAM_KEYS[k] for k in ("modes_select", "modes_omit")}   # also gust, transient, ase, maneuver
_UNSTEADY = ("pk", "k", "p", "g", "all")
FLUTTER_MODE_KEYS: dict[str, tuple[str, ...]] = {k: _UNSTEADY for k in FLUTTER_PARAM_KEYS}

SUBSONIC = ("dlm", "auto", "zona6", "strip")
SUPERSONIC = ("machbox", "piston", "zona7")


def _lst(x) -> list:
    if x is None:
        return []
    if isinstance(x, (list, tuple)):
        out = []
        for e in x:
            out += str(e).split() if isinstance(e, str) else [e]
        return out
    return str(x).split() if isinstance(x, str) else [x]


def _f(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def variation_tokens(value) -> list:
    """``variationN`` value as a flat token list (a list element may hold several blank-separated tokens)."""
    return _lst(value)


def check_variation(tokens) -> str | None:
    """Syntax of one variation; None when it is fine, else the message."""
    if not tokens:
        return "empty variation"
    kind = str(tokens[0]).lower()
    nums = lambda xs: all(_f(x) is not None for x in xs)                     # noqa: E731
    if kind == "mode_frequency":
        if len(tokens) < 4 or str(tokens[2]).lower() not in ("hz", "factor") or not nums([tokens[1], *tokens[3:]]):
            return "mode_frequency needs MODE, hz|factor, then the values"
    elif kind == "mode_mass":
        if len(tokens) < 3 or not nums(tokens[1:]):
            return "mode_mass needs MODE, then the mass factors"
    elif kind == "point_mass":
        if len(tokens) < 5 or not nums(tokens[1:]):
            return "point_mass needs x, y, z [m], then the masses [kg]"
        if any(_f(x) < 0 for x in tokens[4:]):
            return "point_mass: the masses must not be negative"
    elif kind == "damping":
        if len(tokens) < 3 or str(tokens[1]).lower() not in ("g", "zeta") or not nums(tokens[2:]):
            return "damping needs g or zeta, then the values"
    elif kind == "density":
        if len(tokens) < 2 or not nums(tokens[1:]) or any(_f(x) <= 0 for x in tokens[1:]):
            return "density needs positive densities [kg/m^3]"
    else:
        return f"unknown kind {tokens[0]!r}; kinds: {', '.join(VARIATION_KINDS)}"
    return None


def variation_keys(vals) -> list[str]:
    rx = FLUTTER_INDEXED["variation"][0]
    return sorted((k for k in vals if rx.match(k)), key=lambda k: int(rx.match(k).group(1)))


def mode_use_rules(pc, vals, rep) -> None:
    """``modes_select`` / ``modes_omit`` (flutter, gust, transient, ase, maneuver)."""
    def add(code, sev, msg, key, hint=None):
        rep.add(code, sev, msg, field_name=key, location=pc.location(key), hint=hint)

    if "modes_select" in vals and "modes_omit" in vals:
        add("CFG-CONFLICT-002", Severity.ERROR, "Give either the modes to use or the modes to leave out, not both.", "modes_omit",
            hint="keep only one of: modes_select 1, 2, 4  or  modes_omit 3, 5")
    for k in ("modes_select", "modes_omit"):
        if k in vals:
            x = _lst(vals[k])
            if not x or any(_f(y) is None or _f(y) != int(_f(y)) or _f(y) < 1 for y in x):
                add("CFG-VALUE-005", Severity.ERROR, f"{W.label(k)} needs mode numbers counted from 1 (for example 1, 2, 4), not a count.", k,
                    hint=W.KEY_SYNTAX.get(k))
            elif isinstance(vals.get("nmodes"), int) and vals.get("structure") != "demo_aircraft" \
                    and not vals.get("rigid_modes") and not vals.get("rigid_body_axes") \
                    and max(int(_f(y)) for y in x) > vals["nmodes"]:
                add("CFG-VALUE-001", Severity.ERROR, f"{W.label(k)}: mode {max(int(_f(y)) for y in x)} does not exist, the model has "
                    f"{vals['nmodes']} modes.", k, hint=f"nmodes {max(int(_f(y)) for y in x)}   # or choose lower mode numbers")
            elif len(set(int(_f(y)) for y in x)) != len(x):
                add("CFG-VALUE-005", Severity.ERROR, f"{W.label(k)}: a mode number is repeated.", k, hint=W.KEY_SYNTAX.get(k))


def flutter_param_rules(pc, vals, rep) -> None:
    """Preflight of the flutter-parameter keys (every refused combination names the keys and the reason)."""
    def add(code, sev, msg, key, hint=None):
        rep.add(code, sev, msg, field_name=key, location=pc.location(key), hint=hint)

    mode = vals.get("mode")
    if "zona7_fixed_cylinder" in vals:
        from ..aero.fixed_cylinder import cylinder_parameters
        key = "zona7_fixed_cylinder"
        try:
            cylinder_parameters(vals[key])
            # without the key an aero_deck sets the symmetry (AEROS / AEROZ); the run checks the mesh
            deck_sym = "symmetry" not in vals and "aero_deck" in vals
            if vals.get("aero_method")!="zona7" or not (deck_sym or vals.get("symmetry") in ("symmetric","antisymmetric")):
                raise ValueError("zona7_fixed_cylinder requires zona7 and a symmetric or antisymmetric half mesh")
            if (any(k.startswith("body") and k[4:].isdigit() for k in vals) or "thickness_section" in vals
                    or vals.get("aic_correction") not in (None,"none") or "qhh_file" in vals):
                raise ValueError("fixed cylinder cannot be combined with bodyN, thickness, AIC correction or QHH")
        except (ValueError,TypeError) as exc:
            add("CFG-ZONA7-008",Severity.ERROR,str(exc),key)
    var = variation_keys(pc.values)
    if mode == "gaf":
        for k in var:
            add("CFG-KEY-003", Severity.WARNING, f"{k} is not used by flutter/gaf (no flutter solution); it is "
                "ignored.", k, hint=f"remove the {k} line")
        return
    if mode not in _UNSTEADY:
        return
    methods = [str(m) for m in _lst(vals.get("methods"))] if mode == "all" else [mode]
    if mode == "all":
        bad = [m for m in methods if m not in ALL_METHODS]
        if bad:
            add("CFG-VALUE-001", Severity.ERROR, W.choice_message("methods", ", ".join(bad), ALL_METHODS), "methods",
                hint="methods pk, k, p")
    sweep = str(vals.get("sweep", "speed")).lower()
    am = str(vals.get("aero_method", "auto")).lower()
    if sweep not in SWEEPS:
        add("CFG-VALUE-001", Severity.ERROR, W.choice_message("sweep", vals.get("sweep"), SWEEPS),
            "sweep", hint="sweep speed")
        return
    # ---- paths
    if sweep == "altitude":
        a = _lst(vals.get("altitudes"))
        if "altitudes" not in vals:
            add("CFG-REQ-002", Severity.ERROR, "sweep altitude needs altitudes start, stop, count [m] (matched-"
                "altitude sweep at the fixed mach).", "altitudes", hint="altitudes 0, 12000, 25")
        elif len(a) != 3 or any(_f(x) is None for x in a) or _f(a[2]) < 2 or _f(a[0]) == _f(a[1]):
            add("CFG-VALUE-005", Severity.ERROR, "altitudes needs start, stop, count (count >= 2, start != stop).",
                "altitudes")
        elif min(_f(a[0]), _f(a[1])) < limits()[0] or max(_f(a[0]), _f(a[1])) > limits()[1]:
            what = "ISA model" if active_table() is None else "atmosphere table"
            add("CFG-RANGE-012", Severity.ERROR, f"altitudes {_f(a[0]):g} to {_f(a[1]):g} m leave the {what} "
                f"({limits()[0]:g} .. {limits()[1]:g} m).", "altitudes")
        for k in ("velocities", "density"):
            if k in pc.values:
                add("CFG-KEY-003", Severity.WARNING, f"{k} is not used by sweep altitude: the speed is M a(h) and "
                    "the density rho(h).", k, hint=f"remove the {k} line")
    elif "altitudes" in pc.values:
        add("CFG-KEY-003", Severity.WARNING, f"altitudes is only read with sweep altitude (here {sweep}).",
            "altitudes")
    if sweep == "pairs":
        p = _lst(vals.get("sweep_pairs"))
        if "sweep_pairs" not in vals:
            add("CFG-REQ-002", Severity.ERROR, "sweep pairs needs sweep_pairs V1, d1, V2, d2, ...", "sweep_pairs",
                hint="sweep_pairs 100, 1.225, 150, 1.0, 200, 0.8")
        elif len(p) < 4 or len(p) % 2 or any(_f(x) is None for x in p) or any(_f(x) <= 0 for x in p[0::2]):
            add("CFG-VALUE-005", Severity.ERROR, "sweep_pairs needs at least two pairs of speed [m/s] > 0 and "
                "density or altitude.", "sweep_pairs")
        elif str(vals.get("pair_type", "density")).lower() == "density" and any(_f(x) <= 0 for x in p[1::2]):
            add("CFG-VALUE-001", Severity.ERROR, "sweep_pairs: densities must be positive (pair_type altitude for "
                "altitudes).", "sweep_pairs")
        if "velocities" in pc.values:
            add("CFG-KEY-003", Severity.WARNING, "velocities is not used by sweep pairs (sweep_pairs gives the "
                "speeds).", "velocities")
    else:
        for k in ("sweep_pairs", "pair_type"):
            if k in pc.values:
                add("CFG-KEY-003", Severity.WARNING, f"{k} is only read with sweep pairs (here {sweep}).", k)
    if str(vals.get("pair_type", "density")).lower() not in W.values("pair_type"):
        add("CFG-VALUE-001", Severity.ERROR, W.choice_message("pair_type", vals.get("pair_type")), "pair_type",
            hint="pair_type density")
    if vals.get("refine_matched_mach") and (sweep!="mach" or "gaf_file" in vals):
        add("CFG-ROUTE-003",Severity.ERROR,"refine_matched_mach requires sweep mach and computed aerodynamics.",
            "refine_matched_mach")
    if sweep == "mach" and "mach_list" not in vals:
        add("CFG-REQ-002", Severity.ERROR, "sweep mach needs mach_list (the Mach numbers of the fixed-altitude "
            "sweep).", "mach_list", hint="mach_list 0.5, 0.6, 0.7, 0.8")
    ml = _lst(vals.get("mach_list"))
    if "mach_list" in vals:
        if not ml or any(_f(x) is None or _f(x) <= 0 for x in ml):
            add("CFG-VALUE-005", Severity.ERROR, "mach_list needs positive Mach numbers.", "mach_list")
        else:
            m = [_f(x) for x in ml]
            if am in ("tsd", "uvlm"):
                add("CFG-ROUTE-003", Severity.ERROR, f"mach_list / sweep mach with aero_method {am}: a GAF table "
                    "per Mach is not offered for this method (TSD / UVLM solves are too costly to repeat per "
                    "Mach); run one config per Mach.", "mach_list")
            elif am == "sonic" and any(x != 1.0 for x in m):       # auto: dlm below, sonic at, zona7 above 1
                add("CFG-ROUTE-003", Severity.ERROR, "aero_method sonic is for Mach 1 exactly; mach_list has other "
                    "Mach numbers.", "mach_list", hint="aero_method auto   # DLM below, sonic at, zona7 above Mach 1")
            elif am in SUBSONIC and am != "auto" and max(m) >= 1:
                add("CFG-ROUTE-003", Severity.ERROR, f"mach_list has M >= 1 but aero_method {am} is subsonic "
                    "(M < 1).", "mach_list", hint="Choose the automatic method, or a supersonic one for a list above Mach 1. "
                    "(config line: aero_method auto)")
            elif am in SUPERSONIC and min(m) <= 1:
                add("CFG-ROUTE-003", Severity.ERROR, f"mach_list has M <= 1 but aero_method {am} is supersonic "
                    "(M > 1).", "mach_list")
            if sweep == "mach" and len(m) < 2:
                add("CFG-VALUE-005", Severity.ERROR, "sweep mach needs at least two Mach numbers.", "mach_list")
            if sweep == "mach" and m != sorted(m):
                add("CFG-VALUE-005", Severity.ERROR, "sweep mach: mach_list must increase.", "mach_list")
    if "mach_densities" in vals:
        md = _lst(vals["mach_densities"])
        if "mach_list" not in vals:
            add("CFG-KEY-003", Severity.WARNING, "mach_densities is only read with mach_list.", "mach_densities")
        elif len(md) != len(ml) or any(_f(x) is None or _f(x) <= 0 for x in md):
            add("CFG-VALUE-005", Severity.ERROR, f"mach_densities needs {len(ml)} positive densities (one per "
                "mach_list entry).", "mach_densities")
        if sweep == "mach":
            add("CFG-CONFLICT-002", Severity.ERROR, "sweep mach is at one altitude: mach_densities would give each "
                "Mach another density; give altitude (or density) instead.", "mach_densities")
    if "matched_alt_range" in vals:
        r = _lst(vals["matched_alt_range"])
        fr = [_f(x) for x in r]
        if "mach_list" not in vals:
            add("CFG-KEY-003", Severity.WARNING, "matched_alt_range is only read with mach_list / sweep mach (the "
                "matched-point search).", "matched_alt_range")
        if len(r) != 2 or any(x is None for x in fr) or not fr[0] < fr[1]:
            add("CFG-VALUE-005", Severity.ERROR, "matched_alt_range needs two altitudes lo, hi [m] with lo < hi.",
                "matched_alt_range", hint="matched_alt_range -1000, 20000")
        elif fr[0] < limits()[0] or fr[1] > limits()[1]:
            lo, hi = limits()
            what = "ISA model" if active_table() is None else "atmosphere table"
            add("CFG-VALUE-005", Severity.ERROR, f"matched_alt_range must lie inside the {what} ({lo:g} .. {hi:g} m).",
                "matched_alt_range")
    for k in ("design_speed", "margin_factor"):
        if k in vals and not (_f(vals[k]) is not None and _f(vals[k]) > 0):
            add("CFG-VALUE-001", Severity.ERROR, f"{k} must be positive.", k)
    if "margin_factor" in pc.values and "design_speed" not in vals:
        add("CFG-KEY-003", Severity.WARNING, "margin_factor is only read with design_speed.", "margin_factor")
    # ---- damping
    dtyp = str(vals.get("damping_type", "g")).lower()
    if dtyp not in W.values("damping_type"):
        add("CFG-VALUE-001", Severity.ERROR, W.choice_message("damping_type", vals.get("damping_type")),
            "damping_type", hint="damping_type g")
    has_md, has_tab = "mode_damping" in vals, "damping_table" in vals
    if has_md and has_tab:
        add("CFG-CONFLICT-002", Severity.ERROR, "give mode_damping or damping_table, not both.", "damping_table")
    if has_md and any(_f(x) is None or _f(x) < 0 for x in _lst(vals["mode_damping"])):
        add("CFG-VALUE-005", Severity.ERROR, "mode_damping needs non-negative numbers.", "mode_damping")
    if has_tab:
        t = _lst(vals["damping_table"])
        if len(t) < 2 or len(t) % 2 or any(_f(x) is None for x in t) or any(_f(x) < 0 for x in t):
            add("CFG-VALUE-005", Severity.ERROR, "damping_table needs pairs f [Hz], value (non-negative), e.g. "
                "damping_table 0 0.01, 20 0.02, 60 0.03.", "damping_table")
        else:
            f = [_f(x) for x in t[0::2]]
            if any(b <= a for a, b in zip(f, f[1:])):
                add("CFG-VALUE-005", Severity.ERROR, "damping_table: the frequencies must increase.",
                    "damping_table")
    if (has_md or has_tab) and "damping" in pc.values:
        add("CFG-CONFLICT-002", Severity.WARNING, "damping (scalar zeta) is replaced by "
            f"{'mode_damping' if has_md else 'damping_table'}; it is ignored.", "damping")
    if "damping_type" in pc.values and not (has_md or has_tab):
        add("CFG-KEY-003", Severity.WARNING, "damping_type is only read with mode_damping / damping_table.",
            "damping_type")
    if has_md or has_tab:
        if "k" in methods and dtyp == "zeta":
            add("CFG-FLUTP-001", Severity.NOTICE, "method k has no viscous damping: the viscous zeta enters as the "
                "equivalent structural g = 2 zeta (equal energy loss per cycle at the natural frequency).",
                "damping_type")
        if "p" in methods and dtyp == "g":
            add("CFG-FLUTP-001", Severity.NOTICE, "method p (state space) cannot carry hysteretic damping: g enters "
                "as the equivalent viscous C_ii = g_i K_ii / omega_i (equal at omega = omega_i).", "damping_type")
    lv = _lst(vals.get("damping_levels"))
    if "damping_levels" in vals and (not lv or any(_f(x) is None for x in lv)):
        add("CFG-VALUE-005", Severity.ERROR, "Damping levels need numbers (structural damping values g).", "damping_levels",
            hint="damping_levels 0, 0.01, 0.02")
    # ---- modes
    mode_use_rules(pc, vals, rep)
    # ---- sensitivity / variations
    fd = str(vals.get("sensitivity_fd", "newton")).lower()
    if fd not in W.values("sensitivity_fd"):
        add("CFG-VALUE-001", Severity.ERROR, W.choice_message("sensitivity_fd", vals.get("sensitivity_fd")),
            "sensitivity_fd", hint="sensitivity_fd newton")
    if "sensitivity_fd" in pc.values and vals.get("sensitivity") is not True:
        add("CFG-KEY-003", Severity.WARNING, "The sensitivity check method is only used when the sensitivity analysis is switched on.",
            "sensitivity_fd", hint="sensitivity true")
    if (vals.get("sensitivity") is True or var) and sweep != "speed":
        todo = {"altitude": "run this sweep first, then a second config with sweep speed and altitude = the "
                            "altitude of its flutter_<method>_boundary (and the same mach)",
                "pairs": "run a second config with sweep speed at the density (or altitude) of the critical "
                         "sweep_pairs point (flutter_<method>_boundary density)",
                "mach": "run one config per Mach of interest with sweep speed, mach M and the same altitude / "
                        "density"}.get(sweep, "use sweep speed")
        add("CFG-ROUTE-003", Severity.ERROR, f"sensitivity / variationN need sweep speed (here sweep {sweep}): "
            "the derivatives and repeats are taken on the constant-density speed sweep (V_f at fixed rho and "
            f"Mach); along a {sweep} path V and rho change together and that derivative is not implemented. To do: "
            f"{todo}.", "sensitivity" if vals.get("sensitivity") is True else var[0],
            hint="sweep speed")
    if (vals.get("sensitivity") is True or var) and vals.get("structure") == "demo_aircraft":
        add("CFG-ROUTE-003", Severity.ERROR, "sensitivity / variationN need a modal structure (generalized masses "
            "and frequencies per mode); demo_aircraft is a coupled model.",
            "sensitivity" if vals.get("sensitivity") is True else var[0])
    if len(var) > 2:
        add("CFG-VALUE-005", Severity.ERROR, f"at most two variations (a grid); got {len(var)}.", var[2])
    for k in var:
        msg = check_variation(variation_tokens(pc.values[k]))
        if msg:
            add("CFG-VALUE-005", Severity.ERROR, f"{k}: {msg}.", k, hint="e.g. variation1 point_mass, 0.9, 6.0, 0, "
                "0, 5, 10, 20")
        elif str(variation_tokens(pc.values[k])[0]).lower() == "point_mass" and vals.get("structure") in (
                "demo_aircraft", "legacy"):
            add("CFG-ROUTE-003", Severity.ERROR, f"{k}: point_mass needs mode shapes at structural nodes "
                "(modal-file structure, goland, plate, gmsh, ...).", k)
