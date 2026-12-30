"""Keys, mode use and validation of ``model aero``, mode ``heating``: aerodynamic heating of lifting surfaces and
bodies in supersonic and hypersonic flow (:mod:`flaap.aero.heating`).  Route in :mod:`flaap.launcher.heating_routes`.
"""
from __future__ import annotations

import dataclasses
import re

from . import words_spec as W
from .diagnostics import Severity

FLOWS = ("laminar", "turbulent", "transition")
WALLS = ("given", "radiation")

HEATING_KEYS: dict[str, tuple[str, str]] = {
    "heating_flow": ("mode heating: state of the boundary layer: turbulent (from the leading edge or nose), laminar, or "
                     "transition (laminar up to transition_reynolds)", "str"),
    "transition_reynolds": ("heating_flow transition: Reynolds number of the local edge flow and the running length "
                            "where the layer turns turbulent", "float"),
    "heating_wall": ("mode heating: wall temperature: given (wall_temperature) or radiation (each point where the heat "
                     "taken up equals the heat radiated, emissivity)", "str"),
    "wall_temperature": ("heating_wall given: wall temperature [K]", "float"),
    "emissivity": ("heating_wall radiation: emissivity of the wall, 0 to 1", "float"),
    "leading_edge_radius": ("mode heating: nose radius of the leading edges normal to the edge [m], one value or name, "
                            "value per surface: adds the heating of the attachment line (Fay-Riddell); default: from "
                            "a round-nosed thickness_section", "list"),
    "freestream_pressure": ("mode heating: static pressure of the free stream [Pa], with freestream_temperature: wind "
                            "tunnel conditions instead of altitude", "float"),
    "freestream_temperature": ("mode heating: static temperature of the free stream [K]", "float"),
    "isa_delta_temp": ("mode heating: temperature offset from the standard atmosphere [K]", "float"),
    "thickness_section": ("mode heating: section of every lifting surface (naca00tt, wedge, bevel, diamond, biconvex or a "
                          "section file as for zona7); default: flat plate", "list"),
}
HEATING_DEFAULTS = {"heating_flow": "turbulent", "transition_reynolds": 5e5, "heating_wall": "given",
                    "wall_temperature": 300.0, "emissivity": 0.8}
# steady keys the heating does not read: no lift, forces or drag polar, no incompressible corrections
UNREAD = ("alphas", "cd0", "density", "velocity", "ground_height", "x_ref", "body_n_axial", "body_n_circ")
ESSENTIAL = ("mach", "altitude", "freestream_pressure", "freestream_temperature", "alpha", "deflections",
             "heating_flow", "transition_reynolds", "heating_wall", "wall_temperature", "emissivity",
             "thickness_section", "leading_edge_radius", "nchord", "nspan")

W.FIELD_LABELS.update({
    "heating_flow": "Boundary layer", "transition_reynolds": "Transition Reynolds number",
    "heating_wall": "Wall temperature from", "wall_temperature": "Wall temperature", "emissivity": "Emissivity",
    "leading_edge_radius": "Leading-edge radius", "freestream_pressure": "Static pressure",
    "freestream_temperature": "Static temperature"})
W.KEY_SYNTAX.update({
    "heating_flow": "heating_flow turbulent", "transition_reynolds": "transition_reynolds 5e5",
    "heating_wall": "heating_wall radiation", "wall_temperature": "wall_temperature 300", "emissivity": "emissivity 0.8",
    "leading_edge_radius": "leading_edge_radius wing, 0.005", "freestream_pressure": "freestream_pressure 132",
    "freestream_temperature": "freestream_temperature 47"})
W.CHOICE_DESC.update({
    "heating_flow": {"turbulent": "Turbulent from the leading edge or nose: the higher heating.",
                     "laminar": "Laminar everywhere.",
                     "transition": "Laminar first, turbulent past the transition Reynolds number."},
    "heating_wall": {"given": "One temperature for the whole surface.",
                     "radiation": "Each point heats up until it radiates what it takes up."}})
W.VALUE_SOURCES.update({"heating_flow": "launcher.heating_spec:FLOWS", "heating_wall": "launcher.heating_spec:WALLS"})
W.SHOWN_WHEN.update({"transition_reynolds": {"heating_flow": ["transition"]},
                     "wall_temperature": {"heating_wall": ["given"]}, "emissivity": {"heating_wall": ["radiation"]}})
W.KEY_GROUP.update({k: "Aerodynamic heating" for k in HEATING_KEYS
                    if k not in ("isa_delta_temp", "thickness_section", "freestream_pressure", "freestream_temperature")})
W.KEY_TIP.update({
    "heating_flow": "The state of the layer next to the wall. A turbulent layer heats the wall several times more.",
    "transition_reynolds": "Where the layer turns turbulent, as the Reynolds number of the local flow and the distance from "
                           "the leading edge or nose.",
    "heating_wall": "Give one wall temperature, or let every point settle where it radiates the heat it takes up.",
    "wall_temperature": "Temperature of the whole surface. A cooler wall takes up more heat.",
    "emissivity": "How well the wall radiates: 1 for a black surface, about 0.8 for oxidised metal or ceramic tiles.",
    "leading_edge_radius": "Radius of the rounded leading edge, measured in the plane normal to the edge. Adds the heating "
                           "of the edge itself. Empty: taken from a round-nosed section.",
    "freestream_pressure": "Static pressure of the free stream in a wind tunnel. Give it with the static temperature; "
                           "both replace the altitude.",
    "freestream_temperature": "Static temperature of the free stream in a wind tunnel, not the stagnation temperature."})
W.MODE_TIP["aero"]["heating"] = ("Heat flux and wall temperature of wings, fins and bodies in supersonic and hypersonic "
                                 "flight.")


def register(routes: dict) -> None:
    """Add the mode ``heating`` to the aero route."""
    spec = routes["aero"]
    if "heating" in spec.modes:
        return
    modes = dict(spec.modes)
    modes["heating"] = ("aerodynamic heating at Mach 1.2 and above: heat flux, film coefficient, recovery and wall "
                        "temperature on both sides of the lifting surfaces and on the bodies (shock-expansion or tangent "
                        "cone edge flow, integral boundary layer along streamlines)")
    ess = dict(spec.essential)
    ess["heating"] = ESSENTIAL
    mk = dict(spec.mode_keys)
    for k in HEATING_KEYS:
        mk[k] = ("heating",)
    for k in spec.known_keys:
        if k in UNREAD or k.startswith("elastica_"):
            mk[k] = tuple(m for m in mk.get(k, tuple(modes)) if m != "heating")
    routes["aero"] = dataclasses.replace(
        spec, modes=modes, key_groups=tuple(spec.key_groups) + (HEATING_KEYS,),
        defaults={**spec.defaults, **HEATING_DEFAULTS},
        validators=tuple(spec.validators) + (heating_rules,), mode_keys=mk, essential=ess)


def radii(value, names) -> dict:
    """``leading_edge_radius`` -> {surface: radius}; ``names``: the lifting surfaces (None: not known, no check)."""
    tok = [t for t in (value if isinstance(value, (list, tuple)) else [value])]
    if len(tok) == 1:
        r = float(tok[0])
        if not r > 0:
            raise ValueError("the radius must be larger than 0")
        return {n: r for n in (names or [])}
    if len(tok) % 2:
        raise ValueError("give one radius, or a surface name and a radius for each surface")
    out = {}
    for n, r in zip(tok[::2], tok[1::2]):
        if names is not None and str(n) not in names:
            raise ValueError(f"there is no surface {n!r} (surfaces: {', '.join(names)})")
        if not float(r) > 0:
            raise ValueError("the radius must be larger than 0")
        out[str(n)] = float(r)
    return out


def heating_rules(pc, vals, rep) -> None:
    """Preflight of the mode ``heating``."""
    if vals.get("model") != "aero" or vals.get("mode") != "heating":
        return
    from ..aero.heating import MACH_MIN

    def add(code, msg, key, hint=None, sev=Severity.ERROR):
        rep.add(code, sev, msg, field_name=key, location=pc.location(key), hint=hint or W.KEY_SYNTAX.get(key))

    def num(k):
        x = vals.get(k)
        return float(x) if isinstance(x, (int, float)) and not isinstance(x, bool) else None

    m = num("mach")
    if m is None or m < MACH_MIN:
        add("CFG-HEAT-001", f"Aerodynamic heating needs a Mach number of {MACH_MIN:g} or more"
            + ("." if m is None else f", {m:g} is given."), "mach", hint="mach 6")
    elif m > 15:
        add("CFG-HEAT-002", f"Mach {m:g}: the gas is taken as perfect air. Above about Mach 10 in flight the real air behind "
            "a strong shock is cooler and denser; in a cold wind tunnel the limit does not apply.", "mach",
            sev=Severity.NOTICE, hint="compare with a real-gas method for flight conditions")
    pt = [k for k in ("freestream_pressure", "freestream_temperature") if vals.get(k) is not None]
    if len(pt) == 1:
        other = "freestream_temperature" if pt[0] == "freestream_pressure" else "freestream_pressure"
        add("CFG-HEAT-003", f"{W.label(pt[0])} is given without {W.label(other)}: the free stream needs both.", other)
    elif not pt and "altitude" not in pc.values:
        add("CFG-HEAT-003", "The free stream is missing: give the altitude, or the static pressure and temperature of a wind "
            "tunnel.", "altitude", hint="altitude 25000")
    elif pt and "altitude" in pc.values:
        add("CFG-HEAT-004", "The static pressure and temperature replace the altitude, which is not used.", "altitude",
            sev=Severity.WARNING, hint="remove altitude")
    for k, lo, hi in (("freestream_pressure", 0.0, None), ("freestream_temperature", 0.0, None),
                      ("wall_temperature", 0.0, None), ("emissivity", 0.0, 1.0), ("transition_reynolds", 0.0, None)):
        x = num(k)
        if x is not None and (x <= lo or (hi is not None and x > hi)):
            add("CFG-HEAT-005", f"{W.label(k)} {x:g} is out of range: give a value larger than {lo:g}"
                + (f", at most {hi:g}." if hi is not None else "."), k)
    if vals.get("leading_edge_radius") is not None:
        names = [str((v if isinstance(v, list) else [v])[0]) for k, v in vals.items() if re.match(r"surface\d+$", k)]
        try:
            radii(vals["leading_edge_radius"], names or None)
        except (TypeError, ValueError) as exc:
            add("CFG-HEAT-006", f"{W.label('leading_edge_radius')}: {exc}.", "leading_edge_radius",
                hint=f"leading_edge_radius {names[0]}, 0.005" if names else None)
    if str(vals.get("symmetry", "none")).lower() == "antisymmetric":
        add("CFG-HEAT-007", "Heating belongs to one flow state: give symmetry symmetric or none.", "symmetry",
            hint="symmetry symmetric")
