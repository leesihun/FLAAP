"""Keys and preflight rules of the net structural loads output (:mod:`flaap.loads_net`).

Registered at the end of :mod:`flaap.launcher.specs`::

    from .loads_spec import register as _loads_register
    _loads_register(ROUTES)

The keys carry no entry in ``RouteSpec.defaults`` (the defaults are applied where the keys are read), so a
config without them resolves exactly as before (``config_resolved.txt`` unchanged).
"""
from __future__ import annotations

import dataclasses

from .diagnostics import Severity

LOADS_METHODS = ("fsm", "mdm", "mam", "all")

LOADS_KEYS: dict[str, tuple[str, str]] = {
    "loads_hull_sets": ("export external net loads at bending/torsion hull vertices of discrete gust or maneuver histories", "bool"),
    "loads_all_sets": ("export external net loads at all discrete gust or maneuver peaks of every method and component", "bool"),
    "loads_all_gradients": ("recover net loads for all sampled discrete gust gradients", "bool"),
    "loads_output": ("net structural loads files (flaap.loads_net): gust -> loads_gust.txt / loads_turbulence.txt "
                     "(station load histories of every method, peaks with their time and the correlated loads, "
                     "+/- envelope, sigma / N0 / correlation coefficients / equal-probability ellipses), trim -> "
                     "loads_trim.txt (aero + inertia nodal loads, equilibrium residual), maneuver / transient -> "
                     "loads_<run>.txt (peaks and correlated loads of every loads_method, method comparison). Net = aerodynamic + inertia (-M Phi eta'', "
                     "rigid-body and n_z g included) from the FE mass of the structure (FLAAP FE, re-oriented FE, "
                     "Nastran bulk-deck FE with CONM2); a modal-only import (.f06) gives the aerodynamic part, "
                     "labelled aero (default false)", "bool"),
    "loads_method": ("loads_output: load recovery of the new files: fsm (force summation: box forces + nodal "
                     "inertia) | mdm (mode displacement T K Phi eta) | mam (mode acceleration: static solution with "
                     "the full stiffness + modal inertia; inertia relief on a free-free model) | all; several "
                     "may be listed (default fsm). Gust, maneuver and transient: one station-output group per method in the "
                     "route's state-space system (outputs <station>.<comp>.<method>; transient without FE: aero); "
                     "mam needs a structure splined to the aero mesh", "str"),
    "critical_load_sets": ("loads_output: write net nodal load sets loads_set_<station>_<Fz|Mb|Mt>_<max|min>.bdf "
                           "(Nastran FORCE/MOMENT, structure nastran) or .inp (ccx *CLOAD) at the time of each "
                           "extreme (gust discrete or maneuver; continuous: the correlated equal-probability set); trim: "
                           "loads_set_net_static. The inertia part is written as explicit nodal forces (no GRAV "
                           "card). Needs a structure with nodal mass (default false; trim true)", "bool"),
    "monitor_points": ("Nastran monitor points of the structure / aero deck (structure nastran bulk deck, aero_deck): "
                       "auto computes every MONPNT1 with its AECOMP / AECOMPL (SET1 grids: box forces moved onto the "
                       "grids by the spline transpose + inertia of the grids; CAERO / AELIST: box forces) about the "
                       "monitor point in its CD frame, written as <name>.<comp>.aero / .inertia / .total to the time "
                       "histories and monitors_<run>.txt (gust, maneuver, trim static); off skips them. MONPNT2 remains unsupported. "
                       "structural MONPNT3 (SMAD) / MONDSP1 use separate CSV files (default auto)", "str"),
}
MONITOR_CHOICES = ("auto", "off", "on", "true", "false", "none", "no", "yes")    # on / true / yes = auto
# (model) -> modes that read the keys
LOADS_USE = {"gust": ("discrete", "continuous"), "trim": ("static", "loads", "survey"),
             "maneuver": ("checked", "abrupt", "command"), "transient": ("force", "eject")}
# the keys only some of those modes can use (loads_rules): the peaks of a deterministic history, the gust lengths,
# the monitor points (not computed by the transient route: CFG-LOADS-006)
_HISTORY = {"gust": ("discrete",), "maneuver": LOADS_USE["maneuver"]}
_ONLY = {"loads_hull_sets": _HISTORY, "loads_all_sets": _HISTORY, "loads_all_gradients": {"gust": ("discrete",)},
         "monitor_points": {k: m for k, m in LOADS_USE.items() if k != "transient"}}
_MODAL_ONLY = ("ansys", "openradioss", "openradioss_eig", "legacy")


def loads_rules(pc, vals, rep):
    """CFG-LOADS-00x."""
    given = [k for k in LOADS_KEYS if k in pc.values]
    if not given:
        return

    def add(code, key, msg, sev=Severity.ERROR, hint=None):
        rep.add(code, sev, msg, field_name=key, location=pc.location(key), hint=hint)
    if "monitor_points" in pc.values and str(vals.get("monitor_points")).strip().lower() not in MONITOR_CHOICES:
        add("CFG-LOADS-005", "monitor_points", f"monitor_points {vals.get('monitor_points')!r}: give auto or off.")
    if "monitor_points" in pc.values and str(vals.get("model")) == "transient":
        add("CFG-LOADS-006", "monitor_points", "monitor_points: the transient route does not compute Nastran monitor "
            "points yet (gust, maneuver and trim static do); the key is ignored.", Severity.WARNING)
    m = str(vals.get("loads_method", "fsm")).lower().replace(",", " ").split()
    if "loads_method" in pc.values and (not m or any(x not in LOADS_METHODS for x in m)):
        add("CFG-LOADS-001", "loads_method", f"loads_method {vals.get('loads_method')!r}: give fsm, mdm, mam or all.")
    on = bool(vals.get("loads_output", False)) or str(vals.get("initial_trim") or "none").lower() != "none"
    deterministic = vals.get("model") == "maneuver" or (
        vals.get("model") == "gust" and vals.get("mode") == "discrete")
    for key, code in (("loads_hull_sets", "CFG-LOADS-009"), ("loads_all_sets", "CFG-LOADS-008")):
        if vals.get(key) and (not on or not deterministic or not vals.get("critical_load_sets")):
            add(code, key, "Use discrete gust or maneuver with loads_output and critical_load_sets true.")
    if vals.get("loads_all_gradients") and (not on or vals.get("model")!="gust" or vals.get("mode")!="discrete"):
        add("CFG-LOADS-007","loads_all_gradients","Use loads_output true with discrete gust.")
    for k in ("loads_method", "critical_load_sets"):
        if k in pc.values and not on:
            add("CFG-LOADS-002", k, f"{k} is only read with loads_output true; it is ignored.", Severity.WARNING,
                hint="loads_output true")
    if not on:
        return
    st = [k for k in vals if k.startswith("station") and k[7:].isdigit()]
    if not st and vals.get("model") in ("gust", "maneuver", "transient"):
        add("CFG-LOADS-003", "station1", "loads_output without stationN: no station loads to recover (only "
            "the trim nodal loads need no station).", Severity.WARNING,
            hint="station1 root, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0   # name, point, normal (torsion axis)")
    s = str(vals.get("structure", "goland")).lower()
    sf = str(vals.get("structure_file", "")).lower()
    modal_only = s in _MODAL_ONLY or (s == "nastran" and sf.endswith(".f06")) or (s == "calculix" and sf.endswith(".frd"))
    if vals.get("loads_hull_sets") and (modal_only or not st):
        add("CFG-LOADS-010", "loads_hull_sets", "Provide a station and FE mass model for hull load sets.")
    if modal_only:
        add("CFG-LOADS-004", "structure", f"structure {s} ({sf or 'modal data'}) carries no nodal mass: the "
            "loads files hold the aerodynamic part only (labelled aero, not net); mdm / mam and the nodal load "
            "sets need the FE matrices.", Severity.WARNING,
            hint="a Nastran bulk deck (.bdf / .dat) or a ccx .inp gives the FE mass and stiffness")


def register(routes: dict) -> None:
    """Add LOADS_KEYS, their (model, mode) use and loads_rules to the routes of LOADS_USE."""
    for name, modes in LOADS_USE.items():
        spec = routes.get(name)
        if spec is None or any(k in spec.known_keys for k in LOADS_KEYS):
            continue
        mk = dict(spec.mode_keys)
        if set(modes) != set(spec.modes):
            mk.update({k: tuple(modes) for k in LOADS_KEYS})
        mk.update({k: tuple(use.get(name, ())) for k, use in _ONLY.items()})
        routes[name] = dataclasses.replace(spec, key_groups=tuple(spec.key_groups) + (LOADS_KEYS,),
                                           validators=tuple(spec.validators) + (loads_rules,), mode_keys=mk)
