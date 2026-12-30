"""International Standard Atmosphere (ISA 1976, 0-86 km geometric approx.), or a table in its place (:func:`using`).

Replaces the Fortran ``air_properties`` / ``altitute`` routines (module
``ATMOS``) which read ``atmosphere_input.txt`` and produced the density
``RHO`` and speed of sound.
"""
from __future__ import annotations

from contextlib import contextmanager
from contextvars import ContextVar
from dataclasses import dataclass
import math

R_AIR = 287.05287       # J/(kg K)
GAMMA = 1.4
G0 = 9.80665            # m/s^2
R_EARTH = 6356766.0     # m (for geopotential altitude)

# (base geopotential altitude [m], base temperature [K], lapse rate [K/m])
_LAYERS = [
    (0.0, 288.15, -0.0065),
    (11000.0, 216.65, 0.0),
    (20000.0, 216.65, 0.001),
    (32000.0, 228.65, 0.0028),
    (47000.0, 270.65, 0.0),
    (51000.0, 270.65, -0.0028),
    (71000.0, 214.65, -0.002),
    (84852.0, 186.946, 0.0),
]
_P0 = 101325.0


def _base_pressures():
    p = [_P0]
    for i in range(1, len(_LAYERS)):
        h0, t0, lapse = _LAYERS[i - 1]
        h1 = _LAYERS[i][0]
        if lapse == 0.0:
            p.append(p[-1] * math.exp(-G0 * (h1 - h0) / (R_AIR * t0)))
        else:
            t1 = t0 + lapse * (h1 - h0)
            p.append(p[-1] * (t1 / t0) ** (-G0 / (lapse * R_AIR)))
    return p


_PB = _base_pressures()


@dataclass(frozen=True)
class Atmosphere:
    altitude: float      # geometric altitude [m]
    temperature: float   # K
    pressure: float      # Pa
    density: float       # kg/m^3
    speed_of_sound: float  # m/s
    viscosity: float     # Pa s (Sutherland)

    def velocity(self, mach: float) -> float:
        return mach * self.speed_of_sound

    def dynamic_pressure(self, velocity: float) -> float:
        return 0.5 * self.density * velocity ** 2


_TABLE: ContextVar = ContextVar("flaap_atmosphere_table", default=None)     # flaap.atmosphere_table.AtmosphereTable


@contextmanager
def using(table):
    """The run inside this context takes its air from ``table`` (key ``atmosphere_file``), None: the standard
    atmosphere."""
    token = _TABLE.set(table)
    try:
        yield
    finally:
        _TABLE.reset(token)


def active_table():
    """The table in use, None for the standard atmosphere."""
    return _TABLE.get()


def limits() -> tuple[float, float]:
    """Altitude range [m] of the atmosphere in use."""
    t = _TABLE.get()
    return t.limits if t is not None else (-4900.0, 85000.0)


def name() -> str:
    """What messages call the atmosphere in use."""
    return "standard atmosphere" if _TABLE.get() is None else "given atmosphere table"


def isa(altitude: float = 0.0, delta_temp: float = 0.0) -> Atmosphere:
    """Atmosphere of the run at geometric altitude ``altitude`` [m]: the standard one, or the table of
    :func:`using`."""
    t = _TABLE.get()
    return standard(altitude, delta_temp) if t is None else t.at(altitude, delta_temp)


def standard(altitude: float = 0.0, delta_temp: float = 0.0) -> Atmosphere:
    """Standard atmosphere, whatever table is in use (sea-level reference of the equivalent airspeed)."""
    h = R_EARTH * altitude / (R_EARTH + altitude)  # geopotential
    if h < -5000 or h > 86000:
        raise ValueError("altitude outside ISA model range (-5..86 km)")
    i = 0
    for j in range(len(_LAYERS)):
        if h >= _LAYERS[j][0]:
            i = j
    h0, t0, lapse = _LAYERS[i]
    pb = _PB[i]
    t = t0 + lapse * (h - h0)
    if lapse == 0.0:
        p = pb * math.exp(-G0 * (h - h0) / (R_AIR * t0))
    else:
        p = pb * (t / t0) ** (-G0 / (lapse * R_AIR))
    t_real = t + delta_temp
    rho = p / (R_AIR * t_real)
    a = math.sqrt(GAMMA * R_AIR * t_real)
    mu = 1.458e-6 * t_real ** 1.5 / (t_real + 110.4)
    return Atmosphere(altitude, t_real, p, rho, a, mu)


MACH_TOL = 0.05        # flight and aerodynamic Mach match when sqrt|1 - M^2| agrees within 5 % ...
MACH_TOL_SONIC = 0.005  # ... and next to Mach 1, where that factor goes to zero, when the Mach numbers do


def mach_gap(flight: float, aero: float) -> tuple:
    """``(matched, difference)`` of a flight and an aerodynamic Mach number.  ``difference`` is the relative
    difference of the compressibility factor ``sqrt|1 - M^2|``; None when one of the two is within 0.02 of Mach 1:
    the factor goes to zero there and measures nothing."""
    f, a = abs(float(flight)), abs(float(aero))              # a negative entry is reported by the range check
    if min(abs(1.0 - f), abs(1.0 - a)) < 0.02:
        return abs(f - a) <= MACH_TOL_SONIC, None
    diff = abs(math.sqrt(abs(1.0 - f * f)) / math.sqrt(abs(1.0 - a * a)) - 1.0)
    return (f >= 1.0) == (a >= 1.0) and diff <= MACH_TOL, diff


def altitude_from_density(rho: float) -> float:
    """Altitude [m] of density ``rho`` in the atmosphere of the run (bisection)."""
    t = _TABLE.get()
    lo, hi = (-4990.0, 85000.0) if t is None else t.limits     # geometric; standard() checks -5..86 km geopotential
    if not (isa(hi).density <= rho <= isa(lo).density):
        raise ValueError("density outside ISA range" if t is None else "density outside the atmosphere table")
    for _ in range(200):
        mid = 0.5 * (lo + hi)
        if isa(mid).density > rho:
            lo = mid
        else:
            hi = mid
    return 0.5 * (lo + hi)
