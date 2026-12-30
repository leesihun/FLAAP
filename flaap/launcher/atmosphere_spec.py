"""Key ``atmosphere_file``: the air of the run from a table instead of the standard atmosphere
(:mod:`flaap.atmosphere_table`).  Every route that reads an altitude takes it."""
from __future__ import annotations

import dataclasses
from contextlib import contextmanager
from pathlib import Path

from ..atmosphere import using
from ..errors import InputError
from .diagnostics import Severity

KEY = "atmosphere_file"
ATMOSPHERE_KEYS: dict[str, tuple[str, str]] = {
    KEY: ("atmosphere table read instead of the standard atmosphere: text file with one line per altitude (altitude "
          "[m], speed of sound [m/s], density [kg/m^3], temperature [K]; at least two, altitude rising), or a ZAERO "
          "deck with one ATMOS card. Speed of sound and temperature are linear between the lines, the density in its "
          "logarithm; altitudes outside the table are refused. isa_delta_temp shifts the table temperature at "
          "constant pressure. The equivalent airspeed keeps the standard sea-level density. density and "
          "speed_of_sound, when given, still take precedence (default: standard atmosphere)", "path"),
}
_READERS = ("altitude", "altitudes", "isa_delta_temp")


def load(values: dict, base):
    """The table of a run, None without the key; :class:`~flaap.errors.InputError` when it cannot be read."""
    f = values.get(KEY)
    if f is None or str(f).strip().lower() in ("", "none"):
        return None
    from ..atmosphere_table import read_atmosphere
    p = Path(str(f))
    return read_atmosphere(p if p.is_absolute() else Path(base) / p)


@contextmanager
def air_of(values: dict, base):
    """The air of this run: its table, or the standard atmosphere also when an enclosing run has a table."""
    table = load(values, base)
    with using(table):
        yield table


def check(resolve_case, pc, report):
    """``resolve_case(pc, report)`` with the air of the config; an unreadable table is an error on its key."""
    try:
        table, err = load(pc.values, pc.base_dir), None
    except InputError as exc:
        table, err = None, exc
    with using(table):
        vals, rep = resolve_case(pc, report)
    if err is not None and KEY in vals and _read_by(vals):
        rep.add("CFG-ATMOS-001", Severity.ERROR, str(err), field_name=KEY, location=pc.location(KEY), hint=err.hint)
    if table is not None and _read_by(vals):
        gap, h = table.gas_law_gap()
        if abs(gap) > 0.03:
            rep.add("CFG-ATMOS-002", Severity.WARNING,
                    f"The speed of sound at {h:g} m differs by {gap:+.0%} from that of air at the temperature in the "
                    "same row (sqrt(1.4 R T)).", field_name=KEY, location=pc.location(KEY), promote_in_strict=True,
                    hint="check the order and the units of the columns: altitude [m], speed of sound [m/s], density "
                         "[kg/m^3], temperature [K]")
    return vals, rep


def _read_by(vals) -> bool:
    from .specs import ROUTES
    r = ROUTES.get(vals.get("model"))
    return r is not None and KEY in r.known_keys and vals.get("mode") in r.mode_keys.get(KEY, (vals.get("mode"),))


def register(routes: dict) -> None:
    """Add the key to every route with an altitude, for the modes that read one."""
    for name, spec in list(routes.items()):
        keys = [k for k in _READERS if k in spec.known_keys]
        if not keys or KEY in spec.known_keys:
            continue
        mk = dict(spec.mode_keys)
        if all(k in mk for k in keys):
            used = {m for k in keys for m in mk[k]}
            mk[KEY] = tuple(m for m in spec.modes if m in used)
        routes[name] = dataclasses.replace(spec, key_groups=tuple(spec.key_groups) + (ATMOSPHERE_KEYS,), mode_keys=mk)
