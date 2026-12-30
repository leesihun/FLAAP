"""Key ``trim_other_half`` (trim static) and its check; runtime: :mod:`flaap.launcher.trim_halves`."""
from __future__ import annotations

from pathlib import Path

from . import words_spec as W
from .diagnostics import Severity
from .ref_config import error_text, first_error

KEY = "trim_other_half"
OTHER = {"symmetric": "antisymmetric", "antisymmetric": "symmetric"}

HALVES_KEYS: dict[str, tuple[str, str]] = {
    KEY: ("trim static with symmetry symmetric or antisymmetric: config file of the other half of an asymmetric flight "
          "condition (the same aircraft, speed, density and Mach number with the other symmetry). It is trimmed too, and "
          "the sum and the difference of the two half models give the right and the left side of the aircraft: control "
          "angles, hinge moments, station and spanwise loads (trim_sides.txt), with loads_output the net nodal loads "
          "(nodal_loads_sides.txt), with element_stress the stresses of both sides (element_stress_right / _left.txt)", "path"),
}


def halves_rules(pc, vals, rep) -> None:
    name = vals.get(KEY)
    if name in (None, "", "none"):
        return

    def add(code, msg, hint=None):
        rep.add(code, Severity.ERROR, msg, field_name=KEY, location=pc.location(KEY), hint=hint)

    sym = str(vals.get("symmetry", "symmetric"))
    if vals.get("mode") != "static":
        return                                            # CFG-KEY-003 says that it is not used
    if sym not in OTHER:
        add("CFG-TRIM-013", f"{W.label(KEY)}: this case models both sides (symmetry {sym}), so there is no other half to add.",
            "symmetry symmetric, or leave this key out")
        return
    p = Path(str(name)).expanduser()
    p = p if p.is_absolute() else pc.base_dir / p
    if not p.is_file():
        add("CFG-PATH-001", f"{W.label(KEY)} does not exist: {p}")
        return
    from .parser import parse_config
    try:
        o = parse_config(p).values                        # read only: the two files may name each other
    except Exception as exc:                              # noqa: BLE001
        add("CFG-TRIM-013", f"{W.label(KEY)}: {p.name} cannot be read as a config file ({exc}).")
        return
    if o.get("model") != "trim" or str(o.get("mode", "static")) != "static":
        add("CFG-TRIM-013", f"{W.label(KEY)}: {p.name} is not a static trim (model {o.get('model', 'not given')}, mode "
                            f"{o.get('mode', 'static')}).", "model trim, mode static in that file")
    elif str(o.get("symmetry", "symmetric")) != OTHER[sym]:
        add("CFG-TRIM-013", f"{W.label(KEY)}: {p.name} has symmetry {o.get('symmetry', 'symmetric')}; this case is {sym}, so "
                            f"the other one must be {OTHER[sym]}.", f"symmetry {OTHER[sym]} in that file")
    else:
        d = first_error(p, drop=(KEY,))
        if d is not None:
            add("CFG-TRIM-013", f"{W.label(KEY)}: {error_text(p, d)}", d.hint)
