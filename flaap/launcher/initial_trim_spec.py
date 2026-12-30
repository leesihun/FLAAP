"""Key ``initial_trim`` (gust / discrete, maneuver, transient) and its check; runtime: :mod:`flaap.launcher.initial_trim`."""
from __future__ import annotations

import dataclasses
from pathlib import Path

from . import words_spec as W
from .diagnostics import Severity
from .ref_config import error_text, first_error

KEY = "initial_trim"
USE = {"gust": ("discrete",), "maneuver": ("checked", "abrupt", "command"), "transient": ("force", "eject")}
INITIAL_TRIM_KEYS: dict[str, tuple[str, str]] = {
    KEY: ("config file of the trimmed flight before the response (model trim, mode static; the same aircraft, speed, density, "
          "Mach number and symmetry). It is run with the stations of this case and its station loads are added to the "
          "loads of the response, which are increments: total loads in loads_total_<run>.txt and "
          "timehist_loads_total_<run>.txt, for a discrete gust with both signs. Switches loads_output on (default none)", "path"),
}


def initial_trim_rules(pc, vals, rep) -> None:
    name = vals.get(KEY)
    if name in (None, "", "none") or vals.get("mode") not in USE.get(str(vals.get("model")), ()):
        return

    def add(msg, hint=None, code="CFG-LOADS-011"):
        rep.add(code, Severity.ERROR, msg, field_name=KEY, location=pc.location(KEY), hint=hint)
    lab = W.label(KEY)
    if vals.get("in_vacuo"):
        add(f"{lab}: a response without air has no trimmed flight before it.", "in_vacuo false, or leave this key out")
    if not any(k.startswith("station") and k[7:].isdigit() for k in vals):
        add(f"{lab}: total loads need at least one load station.",
            "station1 root, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0   # name, point, normal")
    p = Path(str(name)).expanduser()
    p = p if p.is_absolute() else pc.base_dir / p
    if not p.is_file():
        add(f"{lab} does not exist: {p}", code="CFG-PATH-001")
        return
    from .parser import parse_config
    try:
        o = parse_config(p).values
    except Exception as exc:                              # noqa: BLE001
        add(f"{lab}: {p.name} cannot be read as a config file ({exc}).")
        return
    if o.get("model") != "trim" or str(o.get("mode", "static")) != "static":
        add(f"{lab}: {p.name} is not a static trim (model {o.get('model', 'not given')}, mode {o.get('mode', 'static')}).",
            "model trim, mode static in that file")
        return
    d = first_error(p, drop=("trim_other_half", *(k for k in o if k.startswith("station") and k[7:].isdigit())))
    if d is not None:
        add(f"{lab}: {error_text(p, d)}", d.hint)
        return
    a, b = vals.get("velocity"), o.get("velocity")
    try:
        if a is not None and b is not None and abs(float(a) - float(b)) > 1e-4 * abs(float(a)):
            add(f"{lab}: speed {float(a):g} m/s here, {float(b):g} m/s in {p.name}.", "the same speed in both files")
    except (TypeError, ValueError):
        pass


def register(routes: dict) -> None:
    for name, modes in USE.items():
        spec = routes[name]
        mk = dict(spec.mode_keys)
        if set(modes) != set(spec.modes):
            mk[KEY] = modes
        routes[name] = dataclasses.replace(spec, key_groups=tuple(spec.key_groups) + (INITIAL_TRIM_KEYS,),
                                           validators=tuple(spec.validators) + (initial_trim_rules,), mode_keys=mk)
