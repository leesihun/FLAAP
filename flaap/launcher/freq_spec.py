"""Keys, rules and registration of the transient mode ``frequency`` (frequency response, :mod:`flaap.freqresp`).

Registered at the end of :mod:`flaap.launcher.specs`::

    from .freq_spec import register as _freq_register
    _freq_register(ROUTES)

The excitation is given by ``loadN`` rows (:mod:`flaap.launcher.transient_spec`)::

    load1 node=24 dof=fz amp=1000 phase=0 t0=0.2            nodal force: amplitude, phase [deg], delay [s]
    load2 control=aile amp=1.0 shape=table points=0,1,5,1,5,0,10,0    control rotation [deg], amplitude vs f [Hz]
    load3 node=12 motion=ry amp=-1.0 shape=table col=1      prescribed motion of one DOF (Lagrange multiplier)

The solution is in :func:`flaap.launcher.freq_routes.route_frequency`.
"""
from __future__ import annotations

import dataclasses

from .diagnostics import Severity
from . import words_spec as W

FREQ_MODE = "frequency"

FREQ_KEYS: dict[str, tuple[str, str]] = {
    "frequency_range": ("frequency response: lines f_first, f_last, step [Hz] (evenly spaced, as Nastran FREQ1 "
                        "f1, df, n)", "list"),
    "frequency_list": ("frequency response: explicit list of frequencies [Hz], increasing (as Nastran FREQ)", "list"),
    "structural_damping_g": ("frequency response: hysteretic structural damping g as the complex stiffness "
                             "K (1 + i g) (Nastran PARAM G / TABDMP1 type G, constant), on top of the viscous "
                             "damping ratio (damping) and the viscous dampers of the deck (nastran_dampers); "
                             "default 0", "float"),
    "gaf_interp": ("frequency response: interpolation of the tabulated Q(k) in the reduced frequency: cubic "
                   "(default; cubic spline) | linear.  Above the last tabulated k the last value is held (reported)",
                   "str"),
    "reaction_dofs": ("frequency response: constraint (SPC) forces as outputs: node, component pairs (e.g. 11, fz, "
                      "11, my, 11, mz; components fx .. mz, ux .. rz or 1 .. 6; deck basic axes; N / N m): "
                      "K u (1 + i g) + M u'' at that DOF of the Nastran FE deck (structure nastran with a bulk "
                      "deck), NASTRAN's SPCF without an applied load there", "list"),
    "control_mass": ("control-surface mass [kg] (modelled half), spread over its boxes.  hinge_dof: gives the hinge "
                     "inertia and static moment.  Control moved by control= or commandN rows: the inertial coupling of the "
                     "control acceleration to the modes; none of the three: no coupling (one value, or one per "
                     "control / row)", "list"),
    "hinge_inertia": ("control inertia about its hinge [kg m^2], replaces the one from control_mass (hinge_dof, or control= / "
                      "commandN rows)", "list"),
    "hinge_static_moment": ("static moment of the control about its hinge [kg m], c.g. aft positive, replaces the "
                            "one from control_mass (hinge_dof, or control= / commandN rows)", "list"),
}
FREQ_ONLY = tuple(k for k in FREQ_KEYS if k not in ("control_mass", "hinge_inertia", "hinge_static_moment"))
#: keys of the time-domain modes that a frequency response does not read
TIME_ONLY = ("t_end", "dt")
GAF_INTERPS = ("cubic", "linear")
MAX_LINES = 20000


def frequency_lines(vals: dict):
    """Frequencies [Hz] of the run from ``frequency_range`` or ``frequency_list`` (ValueError with the sentence)."""
    import numpy as np
    r, l = vals.get("frequency_range"), vals.get("frequency_list")
    if r not in (None, "", []) and l not in (None, "", []):
        raise ValueError("give frequency_range or frequency_list, not both")
    if r not in (None, "", []):
        r = r if isinstance(r, list) else [r]
        try:
            a, b, d = (float(x) for x in r)
        except (TypeError, ValueError):
            raise ValueError("frequency_range needs three numbers: first and last frequency and the step [Hz]") from None
        if not (a >= 0 and b > a and d > 0):
            raise ValueError("frequency_range needs 0 <= first < last and a positive step")
        n = int(round((b - a) / d)) + 1
        if n > MAX_LINES:
            raise ValueError(f"frequency_range gives {n} lines (more than {MAX_LINES}): use a larger step")
        return a + d * np.arange(n)
    if l not in (None, "", []):
        l = l if isinstance(l, list) else [l]
        try:
            f = np.array([float(x) for x in l])
        except (TypeError, ValueError):
            raise ValueError("frequency_list needs numbers [Hz]") from None
        if f.size > MAX_LINES or (f < 0).any() or (np.diff(f) <= 0).any():
            raise ValueError("frequency_list needs increasing frequencies, all 0 or more (at most %d)" % MAX_LINES)
        return f
    raise ValueError("The frequencies of the response are missing")


def freq_rules(pc, vals, rep) -> None:
    """CFG-FREQ-00x (mode frequency only)."""
    if vals.get("mode") != FREQ_MODE:
        return

    def add(code, key, msg, sev=Severity.ERROR, hint=None):
        rep.add(code, sev, msg, field_name=key, location=pc.location(key), hint=hint)

    try:
        frequency_lines(vals)
    except ValueError as e:
        key = "frequency_list" if "frequency_list" in pc.values and "frequency_range" not in pc.values else "frequency_range"
        add("CFG-FREQ-001", key, f"{e}.", hint="frequency_range 0.0, 5.0, 0.1")
    from .transient_spec import _numbered, load_spec
    rows = []
    for k in _numbered(vals, "load"):
        try:
            rows.append(dict(load_spec(vals[k], k), key=k))
        except ValueError:
            continue                                  # CFG-TRANS-002 already says what is wrong
    if not rows:
        add("CFG-TRANS-003", "load1", "Nothing excites the aircraft yet: add a force, a control rotation or a "
            "prescribed motion.",
            hint="Each load row is one excitation   (config line: load1 node=24 dof=fz amp=1000 phase=0   # or "
                 "control=NAME amp=1 [deg], or node=24 motion=ry amp=1)")
    vac = vals.get("in_vacuo") is True
    for ld in rows:
        if ld["shape"] not in ("step", "table"):
            add("CFG-FREQ-002", ld["key"], f"{ld['key']}: shape={ld['shape']} is a time history; a frequency response "
                "takes a constant amplitude (no shape) or shape=table with the amplitude against frequency.",
                hint="shape=table points=0,1,5,1")
        if "t0" in ld and ld["t0"] < 0:
            add("CFG-FREQ-002", ld["key"], f"{ld['key']}: t0 is a time delay [s] (phase -w t0) and cannot be negative.")
        if "control" in ld and vac:
            add("CFG-FREQ-003", ld["key"], f"{ld['key']}: a control-surface rotation needs aerodynamics (in_vacuo is "
                "true); use a force or a prescribed motion.", hint="in_vacuo false")
    if "structural_damping_g" in pc.values:
        try:
            g = float(vals.get("structural_damping_g"))
            bad = not g >= 0
        except (TypeError, ValueError):
            bad, g = True, 0.0
        if bad:
            add("CFG-FREQ-004", "structural_damping_g", "The structural damping g must be a number of 0 or more.",
                hint="structural_damping_g 0.03")
        elif g > 0.5:
            add("CFG-FREQ-004", "structural_damping_g", f"The structural damping g = {g:g} is unusually large "
                "(g = 2 zeta; typical values 0.01 .. 0.06).", Severity.WARNING)
    if "gaf_interp" in pc.values and str(vals.get("gaf_interp")).lower() not in GAF_INTERPS:
        add("CFG-FREQ-005", "gaf_interp", W.choice_message("gaf_interp", vals.get("gaf_interp"), GAF_INTERPS),
            hint="gaf_interp cubic")
    if "reaction_dofs" in pc.values:
        from ..gust_shapes import reaction_pairs
        try:
            reaction_pairs(vals.get("reaction_dofs"))
        except ValueError as e:
            add("CFG-FREQ-006", "reaction_dofs", str(e), hint="reaction_dofs 11, fz")
        if str(vals.get("structure", "")).lower() != "nastran":
            add("CFG-FREQ-006", "reaction_dofs", "Constraint forces need the FE matrices of a Nastran bulk deck "
                "(structure nastran with a .bdf / .dat).", hint="structure nastran")
    if any("control" in ld for ld in rows):
        if not any(k in pc.values for k in ("control_mass", "hinge_inertia", "hinge_static_moment")):
            add("CFG-FREQ-007", "control_mass", "No control inertia is given (control_mass / hinge_inertia / "
                "hinge_static_moment): the acceleration of the control surface does not load the structure; the "
                "aerodynamic part of the control rotation is complete.", Severity.NOTICE)


FREQ_ESSENTIAL = ("structure", "velocity", "mach", "altitude", "in_vacuo", "frequency_range", "frequency_list",
                  "load_file", "response_nodes", "reaction_dofs", "structural_damping_g", "damping", "nmodes")


def register(routes: dict) -> None:
    """Add the mode ``frequency`` to the transient route: its keys (FREQ_KEYS, only read by this mode), the rules, the
    essential keys; the time-domain keys ``t_end`` and ``dt`` become mode force / eject only."""
    spec = routes.get("transient")
    if spec is None or "frequency_range" in spec.known_keys:
        return
    mk = dict(spec.mode_keys)
    for k in FREQ_ONLY:
        mk[k] = (FREQ_MODE,)
    for k in TIME_ONLY:
        mk[k] = ("force", "eject")
    for k in ("store_node", "store_at", "store_mass", "store_cg", "store_inertia", "release_time", "store_in_model",
              "nz"):
        mk[k] = ("eject",)
    ess = dict(spec.essential)
    ess[FREQ_MODE] = FREQ_ESSENTIAL
    routes["transient"] = dataclasses.replace(
        spec, key_groups=tuple(spec.key_groups) + (FREQ_KEYS,),
        validators=tuple(spec.validators) + (freq_rules,), mode_keys=mk, essential=ess,
        required_by_mode={**spec.required_by_mode, FREQ_MODE: ()})
