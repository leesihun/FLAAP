"""Keys, mode use and validation of ``model modal``, mode ``static``: the linear static solution of a Nastran bulk /
run deck under its own loads (FORCE / MOMENT / GRAV combined by LOAD cards; the SUBCASE's LOAD and SPC), with the
element stresses of :mod:`flaap.stress`.  Route in :mod:`flaap.launcher.static_routes`.

The SUBCASE is chosen with the structure key ``subcase`` (:mod:`flaap.launcher.specs`); ``load_set`` replaces its
LOAD.
"""
from __future__ import annotations

import dataclasses

from . import words_spec as W
from .diagnostics import Severity

STATIC_KEYS: dict[str, tuple[str, str]] = {
    "load_set": ("mode static: load set id of the deck to apply (FORCE / MOMENT / GRAV cards, or a LOAD combination); "
                 "default: the LOAD of the SUBCASE given by subcase (the first one).", "int"),
}
STATIC_MODE_KEYS = {k: ("static",) for k in STATIC_KEYS}
# modal keys the static solution never reads (static_routes.route_static: no modes, no damping, no rigid-body set-up,
# no .f06 / GRID companion files, displacements in the deck's basic axes): CFG-KEY-003 in a config, hidden in Studio
STATIC_UNREAD = ("nmodes", "damping", "rigid_modes", "nastran_dampers", "nastran_reduction",
                 "rigid_body_axes", "rigid_body_ref", "rigid_hz",
                 "rigid_body_shapes", "allow_negative_damping", "experimental_frequencies", "modal_mass",
                 "elastic_min_hz", "grid_force_balance", "mode_files", "frequency_file", "bulk_file",
                 "struct_mirror", "struct_rotate", "struct_translate")
W.FIELD_LABELS.update({"load_set": "Load set of the deck"})
W.KEY_SYNTAX.update({"load_set": "load_set 1"})
W.KEY_GROUP.update({"load_set": "Static solution"})


def register(routes: dict) -> None:
    """Add the mode ``static`` to the modal route."""
    spec = routes["modal"]
    if "static" in spec.modes:
        return
    modes = dict(spec.modes)
    modes["static"] = ("structure-only static solution of a Nastran bulk / run deck under its own loads (FORCE, "
                       "MOMENT, GRAV, LOAD; the SUBCASE's LOAD and SPC): displacements and element stresses")
    ess = dict(spec.essential)
    ess["static"] = ("structure", "structure_file", "subcase", "load_set")
    mk = dict(spec.mode_keys)
    mk.update(STATIC_MODE_KEYS)
    for k in STATIC_UNREAD:
        if k in spec.known_keys:
            mk[k] = tuple(m for m in mk.get(k, tuple(modes)) if m != "static")
    # the mode analysis draws the modes on the aerodynamic mesh and computes no air loads; the others have no mesh
    from .specs import AERO_KEYS, AERO_METHOD_KEYS
    mesh = {"align_wakes", "body_auto", "body_n_axial", "body_n_circ", "body_caps", "body_method"}
    for k in AERO_KEYS:
        if k in spec.known_keys and k not in mk:
            load = (k in AERO_METHOD_KEYS and k not in mesh) or k in ("kmax", "nk", "k_list")
            mk[k] = () if load else ("analysis",)
    mk["damping"] = ()
    routes["modal"] = dataclasses.replace(
        spec, modes=modes, key_groups=tuple(spec.key_groups) + (STATIC_KEYS,),
        validators=tuple(spec.validators) + (static_rules,), mode_keys=mk, essential=ess)


def static_rules(pc, vals, rep) -> None:
    """Preflight of the mode ``static``: a Nastran bulk / run deck, a positive load set."""
    if vals.get("model") != "modal" or vals.get("mode") != "static":
        return
    from .gvt_spec import is_deck

    def add(code, msg, key, hint=None):
        rep.add(code, Severity.ERROR, msg, field_name=key, location=pc.location(key),
                hint=hint or W.KEY_SYNTAX.get(key))

    if not is_deck(vals):
        add("CFG-ROUTE-003", "The static solution needs structure nastran with a bulk or run deck (.bdf, .dat, .nas): "
            "FLAAP builds the stiffness from the deck and applies its loads.", "structure",
            hint="structure_file wing.bdf   # with structure nastran")
    ls = vals.get("load_set")
    try:
        bad = ls is not None and int(ls) < 1
    except (TypeError, ValueError):
        bad = True
    if bad:
        add("CFG-RANGE-012", f"{W.label('load_set')} {ls} is out of range: give a load set id of the deck (1 or more).",
            "load_set")
