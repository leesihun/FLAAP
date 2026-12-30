"""Keys, mode use and validation of ``model ase``, ``mode synthesis`` (LQR / LQG / H-infinity controller design on
the RFA state space of the chosen plant; numerics in :mod:`flaap.control_synthesis`, route in
:mod:`flaap.launcher.synthesis_routes`).

Registered into the ase route by :func:`register` (called from :mod:`flaap.launcher.specs`): the mode, its keys
(limited to this mode, any other ase mode gives CFG-KEY-003), the keys of the other modes that synthesis reads
too (``velocity`` = design speed, ``velocities`` = comparison sweep) and :func:`synthesis_rules`.
"""
from __future__ import annotations

import dataclasses
import math

from . import words_spec as W
from .diagnostics import Severity

METHODS = ("lqr", "lqg", "hinf")

SYNTHESIS_DEFAULTS = {"synthesis_method": "lqr", "synthesis_q": 1.0, "synthesis_r": 1.0, "synthesis_gamma": "auto",
                      "synthesis_process_noise": 1.0, "synthesis_measurement_noise": 1e-4}
SYNTHESIS_KEYS: dict[str, tuple[str, str]] = {
    "synthesis_method": ("Which controller to design: lqr (state feedback that balances sensor response against "
                         "actuator effort), lqg (lqr plus an estimator that works from the sensors alone) or hinf "
                         "(state feedback that is robust against a disturbance at the actuator).", "str"),
    "synthesis_q": ("How strongly the design penalises motion seen by each sensor (no unit; larger = tighter "
                    "control, typically 1 to 1000). Give one value for all sensors, or one per sensor in the "
                    "order of 'sensors'.", "list"),
    "synthesis_r": ("How strongly the design penalises actuator effort, per command in rad (larger = gentler, "
                    "smaller gains, typically 1 to 100). Give one value for all actuators or one per actuator; "
                    "it must be above 0.", "list"),
    "synthesis_gamma": ("Disturbance-attenuation level of the H-infinity design (no unit; smaller = more robust, "
                        "but it must stay above the best achievable value). 'auto' takes 1.05 times that best "
                        "value.", "str"),
    "synthesis_process_noise": ("Strength of the disturbance assumed at the actuator commands when the estimator "
                                "is designed (no unit, typically 1). Larger values make the estimator trust the "
                                "sensors more and bring lqg close to lqr. One value or one per actuator.", "list"),
    "synthesis_measurement_noise": ("Strength of the noise assumed on each sensor when the estimator is designed "
                                    "(sensor unit squared, typically 1e-6 to 1e-2). Smaller values make the "
                                    "estimator trust the sensors more. One value or one per sensor.", "list"),
}
SYNTHESIS_MODE_KEYS = {k: ("synthesis",) for k in SYNTHESIS_KEYS}
# keys of the other ase modes that synthesis reads too
_SHARED = ("velocity", "velocities")
SYNTHESIS_DESCRIPTION = ("LQR / LQG / H-infinity controller design on the RFA state space at 'velocity'; the "
                         "gain, closed-loop poles and damping, and the open- vs closed-loop flutter speed over "
                         "'velocities'")
SYNTHESIS_ESSENTIAL = ("structure", "sensors", "actuator_frequency", "velocity", "velocities", "synthesis_method",
                       "synthesis_q", "synthesis_r", "synthesis_gamma")

W.FIELD_LABELS.update({
    "synthesis_method": "Synthesis method", "synthesis_q": "State weight (per sensor)",
    "synthesis_r": "Control weight (per actuator)", "synthesis_gamma": "H-infinity level gamma",
    "synthesis_process_noise": "Process noise (LQG)", "synthesis_measurement_noise": "Sensor noise (LQG)",
})
W.KEY_SYNTAX.update({
    "synthesis_method": "synthesis_method lqr   # lqr | lqg | hinf",
    "synthesis_q": "synthesis_q 400, 0.1, 1100, 0.1   # one weight per sensor, or one value for all",
    "synthesis_r": "synthesis_r 10   # weight on the actuator command [1/rad^2 scale]",
    "synthesis_gamma": "synthesis_gamma auto   # or a number above the optimal level",
    "synthesis_process_noise": "synthesis_process_noise 1",
    "synthesis_measurement_noise": "synthesis_measurement_noise 1e-4",
})


def _f(x):
    try:
        v = float(x)
    except (TypeError, ValueError):
        return None
    return v if math.isfinite(v) else None


def _list(x):
    if x is None or x == "":
        return []
    return list(x) if isinstance(x, (list, tuple)) else [x]


def synthesis_rules(pc, vals, rep) -> None:
    """Preflight of ``mode synthesis``: method, weights, gamma."""
    if vals.get("model") != "ase" or vals.get("mode") != "synthesis":
        return

    def add(code, msg, key, hint=None, sev=Severity.ERROR):
        rep.add(code, sev, msg, field_name=key, location=pc.location(key), hint=hint)

    m = str(vals.get("synthesis_method", "lqr")).lower()
    if m not in METHODS:
        add("CFG-VALUE-001", W.choice_message("synthesis_method", vals.get("synthesis_method"), METHODS), "synthesis_method",
            hint="synthesis_method lqr")
    for k, strict in (("synthesis_q", False), ("synthesis_r", True), ("synthesis_process_noise", True),
                      ("synthesis_measurement_noise", True)):
        for x in _list(vals.get(k)):
            f = _f(x)
            if f is None:
                add("CFG-TYPE-002", f"{W.label(k)}: {x!r} is not a number.", k, hint=W.KEY_SYNTAX.get(k))
            elif f < 0 or (strict and f == 0.0):
                add("CFG-RANGE-012", f"{W.label(k)} {f:g} is out of range: it must be "
                    f"{'larger than 0' if strict else '0 or larger'}.", k, hint=W.KEY_SYNTAX.get(k))
    g = vals.get("synthesis_gamma")
    if g not in (None, "", []):
        g = g[0] if isinstance(g, list) and len(g) == 1 else g
        if str(g).strip().lower() != "auto":
            f = _f(g)
            if f is None or f <= 0:
                add("CFG-RANGE-012", f"{W.label('synthesis_gamma')} {g!r} must be 'auto' or a number above 0.",
                    "synthesis_gamma", hint=W.KEY_SYNTAX.get("synthesis_gamma"))
            elif m != "hinf":
                add("CFG-KEY-003", f"{W.label('synthesis_gamma')} is read only by synthesis_method hinf.",
                    "synthesis_gamma", sev=Severity.WARNING)
    if m != "lqg":
        for k in ("synthesis_process_noise", "synthesis_measurement_noise"):
            if k in pc.values:
                add("CFG-KEY-003", f"{W.label(k)} is read only by synthesis_method lqg.", k, sev=Severity.WARNING)
    sens = _list(vals.get("sensors"))
    q = _list(vals.get("synthesis_q"))
    if sens and len(q) > 1 and len(q) != len(sens):
        add("CFG-VALUE-005", f"{W.label('synthesis_q')} has {len(q)} values but sensors lists {len(sens)}: give one "
            "value, or one per sensor.", "synthesis_q", hint=f"synthesis_q {q[0]}   # the same weight for every sensor")


def register(routes: dict) -> None:
    """Add the mode ``synthesis`` to the ase route."""
    spec = routes.get("ase")
    if spec is None or "synthesis" in spec.modes:
        return
    mk = dict(spec.mode_keys)
    for k in _SHARED:
        mk[k] = tuple(mk.get(k, ())) + ("synthesis",)
    mk.update(SYNTHESIS_MODE_KEYS)
    # the design replaces the static gains: feedback_gains is read by every other ase mode, not by synthesis
    # (given there it is CFG-KEY-003)
    mk["feedback_gains"] = tuple(m for m in spec.modes if m != "synthesis")
    modes = dict(spec.modes)
    modes["synthesis"] = SYNTHESIS_DESCRIPTION
    ess = dict(spec.essential)
    ess["synthesis"] = SYNTHESIS_ESSENTIAL
    defaults = dict(spec.defaults)
    defaults.update(SYNTHESIS_DEFAULTS)
    routes["ase"] = dataclasses.replace(
        spec, modes=modes, defaults=defaults, key_groups=tuple(spec.key_groups) + (SYNTHESIS_KEYS,),
        validators=tuple(spec.validators) + (synthesis_rules,), mode_keys=mk, essential=ess)
