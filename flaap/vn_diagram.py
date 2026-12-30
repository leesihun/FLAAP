"""Maneuver and gust V-n diagram (flight envelope) and its corner points as trim cases.

Speeds are equivalent airspeeds (EAS) in SI units; load factors are dimensionless.

* stall boundary ``n = rho0 V^2 S C_N,max / (2 W)`` (and ``C_N,min`` for negative load factors);
* limit maneuver load factors: given, or 14 CFR 25.337(b) ``2.1 + 24000 / (W + 10000)`` (W in lb), not below 2.5 and
  not above 3.8; negative ``-1`` up to V_C, varying linearly to 0 at V_D (25.333(b), 25.337(c));
* gust lines by the Pratt formula (NACA TR 1206; 14 CFR 23.341(c) before amendment 23-64)::

      n = 1 +/- K_g rho0 U_de V a / (2 W/S),   K_g = 0.88 mu_g / (5.3 + mu_g),   mu_g = 2 (W/S) / (rho c a g)

  with the derived gust velocities of 23.333(c): 50 ft/s at V_C and 25 ft/s at V_D up to 20 000 ft, decreasing
  linearly to 25 and 12.5 ft/s at 50 000 ft.

The Pratt gust load factor is a static equivalent of a rigid airplane in a 1-cos gust of 12.5 chords gradient; the dynamic
discrete gust of CS-25 / 14 CFR 25.341 is ``model gust``.  The diagram supplies load cases; it is not a compliance finding.
"""
from __future__ import annotations

import math
from dataclasses import dataclass, field

import numpy as np

from .atmosphere import isa, standard
from .errors import InputError

G0 = 9.80665
FT = 0.3048
LB = 0.45359237
RHO0 = standard(0.0).density


def limit_load_factor(mass: float) -> float:
    """Positive limit maneuver load factor of 14 CFR 25.337(b) for the design weight ``mass`` [kg]."""
    w = mass / LB
    return float(min(max(2.1 + 24000.0 / (w + 10000.0), 2.5), 3.8))


def derived_gust(altitude: float, at_vd: bool = False) -> float:
    """Derived gust velocity U_de [m/s EAS] at V_C (or V_D) of 23.333(c)."""
    h = altitude / FT
    f = 1.0 if h <= 20000.0 else max(0.5, 1.0 - 0.5 * (h - 20000.0) / 30000.0)
    return (25.0 if at_vd else 50.0) * FT * f


def gust_alleviation(wing_loading: float, rho: float, chord: float, slope: float) -> float:
    mu = 2.0 * wing_loading / (rho * chord * slope * G0)
    return 0.88 * mu / (5.3 + mu)


@dataclass
class VnPoint:
    name: str
    v_eas: float
    nz: float
    kind: str                     # 'maneuver' | 'gust' | 'level'


@dataclass
class VnDiagram:
    altitude: float
    density: float
    speed_of_sound: float
    speeds: dict                  # VS1, VA, VC, VD, VG (EAS)
    n_max: float
    n_min: float
    points: list = field(default_factory=list)
    curves: dict = field(default_factory=dict)       # {label: (V, n)}
    gust: dict = field(default_factory=dict)
    notes: list = field(default_factory=list)

    def tas(self, v_eas: float) -> float:
        return v_eas * math.sqrt(RHO0 / self.density)


def vn_diagram(mass: float, area: float, chord: float, cl_max: float, vc: float, vd: float | None = None, *,
               cl_min: float | None = None, n_max: float | None = None, n_min: float | None = None,
               slope: float | None = None, altitude: float = 0.0, gusts: bool = True, ude_c: float | None = None,
               ude_d: float | None = None) -> VnDiagram:
    """The V-n diagram at one altitude; ``mass`` [kg] and ``area`` [m^2] of the whole aircraft, speeds EAS [m/s]."""
    for name, x in (("mass", mass), ("area", area), ("cl_max", cl_max), ("vc", vc)):
        if not x > 0:
            raise ValueError(f"V-n diagram: {name} must be positive")
    vd = 1.25 * vc if vd is None else float(vd)
    if vd < vc:
        raise ValueError("V-n diagram: V_D is below V_C")
    cl_min = -0.6 * cl_max if cl_min is None else float(cl_min)
    if cl_min >= 0:
        raise ValueError("V-n diagram: cl_min must be negative")
    n_max = limit_load_factor(mass) if n_max is None else float(n_max)
    n_min = -1.0 if n_min is None else float(n_min)
    if not n_max > 1.0 or n_min > 0:
        raise ValueError("V-n diagram: n_max must be above 1 and n_min must not be positive")
    at = isa(altitude)
    ws = mass * G0 / area
    stall = lambda n, cl: math.sqrt(2.0 * n * ws / (RHO0 * cl))                         # noqa: E731
    vs1, va = stall(1.0, cl_max), stall(n_max, cl_max)
    vg = stall(n_min, cl_min) if n_min < 0 else 0.0
    d = VnDiagram(float(altitude), at.density, at.speed_of_sound, {"VS1": vs1, "VA": va, "VG": vg, "VC": vc, "VD": vd},
                  n_max, n_min)
    if vs1 >= vc:
        raise InputError(f"V-n diagram: the 1-g stall speed {vs1:.4g} m/s EAS is not below V_C {vc:.4g} m/s",
                         field_name="vn_vc", hint=f"vn_vc {2 * vs1:.3g}   # [m/s EAS]")
    P = d.points
    P.append(VnPoint("level_VC", vc, 1.0, "level"))
    if va <= vd:
        P.append(VnPoint("A_VA", va, n_max, "maneuver"))
    else:
        d.notes.append(f"V_A = {va:.4g} m/s is above V_D: the limit load factor is not reached (stall boundary)")
    for nm, v in (("VC", vc), ("VD", vd)):
        if v > va:
            P.append(VnPoint(f"pos_{nm}", v, n_max, "maneuver"))
        else:
            P.append(VnPoint(f"pos_{nm}", v, v * v / va ** 2 * n_max, "maneuver"))
            d.notes.append(f"{nm}: the positive load factor is limited by C_N,max to {P[-1].nz:.4g}")
    if n_min < 0:
        if vg <= vc:
            P.append(VnPoint("G_VG", vg, n_min, "maneuver"))
            P.append(VnPoint("neg_VC", vc, n_min, "maneuver"))
        else:
            P.append(VnPoint("neg_VC", vc, vc * vc / vg ** 2 * n_min, "maneuver"))
            d.notes.append(f"VC: the negative load factor is limited by C_N,min to {P[-1].nz:.4g}")
    P.append(VnPoint("E_VD", vd, 0.0, "maneuver"))
    v1 = np.linspace(0.0, min(va, vd), 60)
    d.curves["positive stall"] = (v1, v1 ** 2 / va ** 2 * n_max)
    if vd > va:
        d.curves["positive limit"] = (np.array([va, vd, vd]), np.array([n_max, n_max, 0.0]))
    if n_min < 0:
        v2 = np.linspace(0.0, min(vg, vc), 60)
        d.curves["negative stall"] = (v2, v2 ** 2 / vg ** 2 * n_min)
        d.curves["negative limit"] = (np.array([min(vg, vc), vc, vd]), np.array([d_n(d, "neg_VC"), d_n(d, "neg_VC"), 0.0]))
    if gusts:
        if slope is None or not slope > 0 or not chord > 0:
            raise ValueError("V-n diagram: the gust lines need the lift-curve slope and the mean chord (positive)")
        kg = gust_alleviation(ws, at.density, chord, slope)
        d.gust = {"K_g": kg, "mu_g": 2.0 * ws / (at.density * chord * slope * G0), "slope": slope}
        for nm, v, u, hi in (("VC", vc, ude_c, False), ("VD", vd, ude_d, True)):
            u = derived_gust(altitude, hi) if u is None else float(u)
            dn = kg * RHO0 * u * v * slope / (2.0 * ws)
            d.gust[f"U_de_{nm}"], d.gust[f"delta_n_{nm}"] = u, dn
            P.append(VnPoint(f"gust_up_{nm}", v, 1.0 + dn, "gust"))
            P.append(VnPoint(f"gust_down_{nm}", v, 1.0 - dn, "gust"))
            for s, lab in ((1.0, "up"), (-1.0, "down")):
                d.curves[f"gust {lab} {nm}"] = (np.array([0.0, v]), np.array([1.0, 1.0 + s * dn]))
            if 1.0 + dn > v * v / va ** 2 * n_max:
                d.notes.append(f"gust at {nm}: the load factor {1 + dn:.4g} is above the stall boundary "
                               f"{v * v / va ** 2 * n_max:.4g} (kept, the linear model does not stall)")
    return d


def d_n(d: VnDiagram, name: str) -> float:
    return next(p.nz for p in d.points if p.name == name)
