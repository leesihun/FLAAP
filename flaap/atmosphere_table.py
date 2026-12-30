"""A measured or specified atmosphere in place of the standard one (config key ``atmosphere_file``).

The file is a plain table, one altitude per line::

    # altitude[m]  speed_of_sound[m/s]  density[kg/m^3]  temperature[K]
    0       349.0    1.146    303.1
    2000    341.2    0.958    289.7

or a ZAERO deck with one ATMOS card (altitude, speed of sound, density and temperature in the units that the card
names; converted to SI here).  Between the rows the temperature and the speed of sound are linear in the altitude
and the density is linear in its logarithm; outside the rows nothing is extrapolated.  Give a row at every altitude
where the temperature gradient changes: rows every 2 km without one at the tropopause (11 km) are 1.6 percent low in
density and 1.5 percent high in temperature there, and within 0.2 percent below 10 km and from 12 to 20 km (tests/test_atmosphere_reference.py).

A temperature offset (``isa_delta_temp``) shifts the temperature at constant pressure, as for the standard
atmosphere: density by T / (T + dT), speed of sound by sqrt((T + dT) / T).
"""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np

from .atmosphere import Atmosphere, R_AIR
from .errors import InputError

FIELD = "atmosphere_file"
_LENGTH = {"IN": 0.0254, "FT": 0.3048, "M": 1.0, "MM": 1e-3, "CM": 1e-2, "KM": 1e3}
_LBM = 0.45359237
_SLUG = _LBM * 9.80665 / 0.3048
_MASS = {"SLIN": 12.0 * _SLUG, "SLINCH": 12.0 * _SLUG, "SLUG": _SLUG, "LBM": _LBM, "G": 1e-3, "KG": 1.0}
_TEMP = {"K": lambda t: t, "R": lambda t: t / 1.8, "C": lambda t: t + 273.15, "F": lambda t: (t + 459.67) / 1.8}
_EXAMPLE = "one line per altitude: altitude [m], speed of sound [m/s], density [kg/m^3], temperature [K]"


class AtmosphereTable:
    """Atmosphere of table rows (SI, altitude rising)."""

    def __init__(self, rows, source: str = ""):
        a = np.asarray(rows, float)
        where = f"The atmosphere table {source}".rstrip()
        if a.ndim != 2 or a.shape[1] != 4 or len(a) < 2:
            raise InputError(f"{where} needs at least two rows of four numbers.", field_name=FIELD, hint=_EXAMPLE)
        if not np.all(np.isfinite(a)):
            raise InputError(f"{where} has a value that is not a number.", field_name=FIELD, hint=_EXAMPLE)
        if np.any(np.diff(a[:, 0]) <= 0):
            i = int(np.argmax(np.diff(a[:, 0]) <= 0))
            raise InputError(f"{where}: the altitudes must rise from row to row ({a[i + 1, 0]:g} m follows {a[i, 0]:g} m).",
                             field_name=FIELD, hint=_EXAMPLE)
        for j, name in ((1, "speed of sound"), (2, "density"), (3, "temperature")):
            if np.any(a[:, j] <= 0):
                i = int(np.argmax(a[:, j] <= 0))
                raise InputError(f"{where}: the {name} at {a[i, 0]:g} m is {a[i, j]:g}; it must be positive "
                                 "(the temperature is absolute, in kelvin).", field_name=FIELD, hint=_EXAMPLE)
        if np.any(np.diff(a[:, 2]) >= 0):
            i = int(np.argmax(np.diff(a[:, 2]) >= 0))
            raise InputError(f"{where}: the density must fall with the altitude ({a[i + 1, 2]:g} kg/m^3 at "
                             f"{a[i + 1, 0]:g} m, {a[i, 2]:g} at {a[i, 0]:g} m).", field_name=FIELD,
                             hint="the columns are altitude, speed of sound, density, temperature")
        self.rows, self.source = a, source
        self.limits = (float(a[0, 0]), float(a[-1, 0]))

    def at(self, altitude: float, delta_temp: float = 0.0) -> Atmosphere:
        h = float(altitude)
        lo, hi = self.limits
        if not lo <= h <= hi:
            raise InputError(f"The altitude {h:g} m is outside the atmosphere table ({lo:g} to {hi:g} m).",
                             field_name="altitude", hint="give an altitude inside the table, or add rows to it")
        x = self.rows[:, 0]
        a = float(np.interp(h, x, self.rows[:, 1]))
        rho = math.exp(float(np.interp(h, x, np.log(self.rows[:, 2]))))
        t = float(np.interp(h, x, self.rows[:, 3]))
        t1 = t + float(delta_temp)
        if t1 <= 0:
            raise ValueError("the temperature offset makes the absolute temperature negative")
        rho, a = rho * t / t1, a * math.sqrt(t1 / t)
        return Atmosphere(h, t1, rho * R_AIR * t1, rho, a, 1.458e-6 * t1 ** 1.5 / (t1 + 110.4))

    def gas_law_gap(self) -> tuple[float, float]:
        """Largest relative difference of the speed of sound from sqrt(1.4 R T) of air, and its altitude."""
        d = self.rows[:, 1] / np.sqrt(1.4 * R_AIR * self.rows[:, 3]) - 1.0
        i = int(np.argmax(np.abs(d)))
        return float(d[i]), float(self.rows[i, 0])


def _numbers(line: str):
    try:
        return [float(x) for x in line.replace(",", " ").split()]
    except ValueError:
        return None


def _atmos_cards(path: Path) -> list[list[str]]:
    from .io.nastran import _cards
    return [d for name, d in _cards(str(path)) if name.upper() == "ATMOS"]


def read_atmosphere(path) -> AtmosphereTable:
    """Table of a text file or of the ATMOS card of a ZAERO deck; an :class:`~flaap.errors.InputError` names what
    is wrong."""
    p = Path(path)
    if not p.is_file():
        raise InputError(f"The atmosphere file {p} does not exist.", field_name=FIELD, hint=_EXAMPLE)
    text = p.read_text(encoding="utf-8", errors="replace")
    if any(ln[:5].upper() == "ATMOS" and not ln[5:6].isalnum() for ln in text.splitlines()):
        return _from_card(p)
    rows = []
    for n, raw in enumerate(text.splitlines(), 1):
        line = raw.split("#")[0].split("%")[0].strip()
        if not line:
            continue
        x = _numbers(line)
        if x is None and not rows:              # a heading line without '#'
            continue
        if x is None or len(x) != 4:
            raise InputError(f"The atmosphere table {p.name}, line {n}: four numbers are needed, found '{line[:60]}'.",
                             field_name=FIELD, hint=_EXAMPLE)
        rows.append(x)
    return AtmosphereTable(rows if rows else np.zeros((0, 4)), p.name)


def _from_card(p: Path) -> AtmosphereTable:
    cards = _atmos_cards(p)
    if len(cards) != 1:
        ids = ", ".join(str(c[0]) for c in cards)
        raise InputError(f"The deck {p.name} has {len(cards)} ATMOS cards ({ids}); the one to use is not known.",
                         field_name=FIELD, hint="write the rows of the wanted card into a table file: " + _EXAMPLE)
    c = [str(x or "").strip() for x in cards[0]]
    mass, length, temp = (c + [""] * 4)[1:4]
    mass, length, temp = mass.upper(), length.upper(), temp.upper()
    for name, val, table in (("mass", mass, _MASS), ("length", length, _LENGTH), ("temperature", temp, _TEMP)):
        if val not in table:
            raise InputError(f"ATMOS {c[0]} of {p.name}: the {name} unit '{val}' is not converted (known: "
                             f"{', '.join(table)}).", field_name=FIELD, hint="write a table file in SI units: " + _EXAMPLE)
    from .io.nastran import _f
    vals = c[8:]
    while vals and not vals[-1]:
        vals.pop()
    if not vals or len(vals) % 4:
        raise InputError(f"ATMOS {c[0]} of {p.name}: the altitude, speed of sound, density and temperature do not "
                         f"come in fours ({len(vals)} values).", field_name=FIELD, hint=_EXAMPLE)
    try:
        x = np.array([_f(s) for s in vals], float).reshape(-1, 4)
    except (TypeError, ValueError):
        raise InputError(f"ATMOS {c[0]} of {p.name}: a value of the table is not a number.", field_name=FIELD,
                         hint=_EXAMPLE) from None
    L, M = _LENGTH[length], _MASS[mass]
    rows = np.column_stack([x[:, 0] * L, x[:, 1] * L, x[:, 2] * M / L ** 3, [_TEMP[temp](t) for t in x[:, 3]]])
    return AtmosphereTable(rows, f"ATMOS {c[0]} of {p.name}")
