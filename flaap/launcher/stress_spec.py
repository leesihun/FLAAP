"""Keys ``element_stress``, ``stress_allowable`` and ``stress_outputs`` of the routes that compute a response over time (gust,
maneuver, transient, ase / force) and their checks; the trim uses the first two (:mod:`flaap.launcher.trim_ext_spec`).
Runtime: :mod:`flaap.stress_history`."""
from __future__ import annotations

import dataclasses

from . import words_spec as W
from .diagnostics import Severity
from .trim_ext_spec import STRESS_KEYS, stress_rules

USE = {"gust": ("discrete", "continuous"), "maneuver": ("checked", "abrupt", "command"), "transient": ("force", "eject"),
       "ase": ("force",)}
OUTPUTS_KEY: dict[str, tuple[str, str]] = {
    "stress_outputs": ("with element_stress in gust / maneuver / transient / ase force: results of single elements written over "
                       "time to timehist_element_stress.txt (in turbulence: RMS and zero crossings), as elementID.result: "
                       "element110.von_mises, element7.sx_top, element12.sa1; the names are the columns of "
                       "element_stress.txt (default: the largest stress of each kind of element)", "list"),
}


def history_rules(pc, vals, rep) -> None:
    """CFG-STRESS-002 stress_outputs that is not elementID.result, 003 parts of the case without element stresses."""
    from ..stress_history import LABEL, UNSIGNED
    from .import_spec import modal_stresses
    if vals.get("mode") not in USE.get(str(vals.get("model")), ()):
        return
    asked = vals.get("stress_outputs")
    if asked not in (None, "", "none"):
        for a in asked if isinstance(asked, (list, tuple)) else [asked]:
            if not LABEL.match(str(a).strip()) and not modal_stresses(vals):
                rep.add("CFG-STRESS-002", Severity.ERROR, f"{W.label('stress_outputs')}: {a} is not elementID.result.",
                        field_name="stress_outputs", location=pc.location("stress_outputs"),
                        hint="stress_outputs element110.sx_top")
                return
            if vals.get("mode") == "continuous" and str(a).strip().split(".")[-1].lower() in UNSIGNED:
                rep.add("CFG-STRESS-002", Severity.ERROR, f"{W.label('stress_outputs')}: {a} has no sign and so no RMS or zero "
                        "crossings in turbulence; its design value is in element_stress.txt.", field_name="stress_outputs",
                        location=pc.location("stress_outputs"), hint="a stress component, such as element110.sx_top")
                return
        if not vals.get("element_stress"):
            rep.add("CFG-STRESS-002", Severity.WARNING, f"{W.label('stress_outputs')} is only read with element_stress true; it "
                    "is ignored.", field_name="stress_outputs", location=pc.location("stress_outputs"), hint="element_stress true")
    if vals.get("element_stress") and any(k.startswith("nonlinear") and k[9:].isdigit() for k in vals):
        rep.add("CFG-STRESS-003", Severity.ERROR, f"{W.label('element_stress')} is not available with nonlinear elements: their "
                "forces are not part of the static solution of the linear model.", field_name="element_stress",
                location=pc.location("element_stress"), hint="element_stress false")


def register(routes: dict) -> None:
    for name, modes in USE.items():
        spec = routes[name]
        mk = dict(spec.mode_keys)
        if set(modes) != set(spec.modes):
            mk.update({k: modes for k in (*STRESS_KEYS, *OUTPUTS_KEY)})
        routes[name] = dataclasses.replace(spec, key_groups=tuple(spec.key_groups) + (STRESS_KEYS, OUTPUTS_KEY),
                                           validators=tuple(spec.validators) + (stress_rules, history_rules), mode_keys=mk)
