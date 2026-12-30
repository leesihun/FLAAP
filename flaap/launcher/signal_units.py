"""One table of signal units for the ``timehist_*.txt`` files (key ``units``).

``signal_unit(name)`` gives the unit of a time-history column from its name, or None when the name does not
settle it; ``fill_units(series, given)`` returns ``(units, unknown)`` for a whole file.  Nothing is guessed: a
column whose unit the name does not state stays out of ``units`` and is listed in ``unknown`` (the writer puts
that list into the file as ``meta.units_unknown`` and into the log).

What states a unit:

* a bracket in the signal part of the label (before the first ``:``), ``wg [m/s]``, ``flap [deg]:closed loop``,
  ``a [g]:box 67 ...``: the label itself says it;
* station loads ``<station>.<Fx|Fy|Fz>[.method]`` in N and ``<station>.<Mx|My|Mz|Mb|Mt>[.method]`` in N m
  (``root.Mx.fsm``, ``finroot.Fy.aero``, ``root.Fz:closed loop``);
* the transient route's own labels ``F:`` (N, N m for a moment), ``disp:`` / ``vel:`` / ``acc:`` (m, m/s, m/s^2;
  rad, rad/s, rad/s^2 for a rotation ``.r*``) and ``dnz`` (g);
* ``n_z`` (g), the UVLM columns ``CL`` ``CD`` ``Cm`` (-), ``L`` ``D`` (N), ``My`` (N m) and the gust increments
  ``dCL_gust`` (-), ``dL_gust`` (N), ``dMy_gust`` (N m); the time column ``t`` (s).

The modal coordinates ``eta:`` / ``etad:`` / ``etadd:`` have no unit in their name: it follows from the model.
``coordinate_units(case)`` gives it: a rigid plunge / lateral / surge coordinate is a length (m), a pitch / roll /
yaw coordinate an angle (rad), a control coordinate a rotation (rad); an elastic coordinate of a mass-normalised
mode (generalised mass 1) is in kg^0.5 m (kinetic energy = 1/2 eta'^2), and one of a unit-amplitude mode (largest
translation 1) in m.  A model that is neither stays unknown, and ``unknown_reason`` says why in words.  The sensor
and command outputs of the ASE state-space models and the free-play coordinates get their unit from the route
(``sensor_unit``, the section model) and are passed as ``units``.
"""
from __future__ import annotations

import re

_BRACKET = re.compile(r"\[([^\]]+)\]")
_FORCE = re.compile(r"\.F[xyz](\.|$)")
_MOMENT = re.compile(r"\.M[xyzbt](\.|$)")

# whole-name units (the head of the label, before the first ':')
_EXACT = {
    "t": "s",
    "n_z": "g", "dnz": "g", "n_y": "g", "dny": "g",
    "CL": "-", "CD": "-", "Cm": "-", "L": "N", "D": "N", "My": "N m",
    "dCL_gust": "-", "dL_gust": "N", "dMy_gust": "N m",
}


def signal_unit(name: str):
    """Unit string of the time-history column ``name``, or None when the name does not state it."""
    name = str(name)
    head, _, tail = name.partition(":")
    m = _BRACKET.search(head)
    if m:
        return m.group(1).strip()
    if head == "F":
        return "N (N m for a moment)"
    if head in ("disp", "vel", "acc"):
        rot = tail.rsplit(".", 1)[-1].startswith("r")
        base = {"disp": "m", "vel": "m/s", "acc": "m/s^2"}[head]
        return {"m": "rad", "m/s": "rad/s", "m/s^2": "rad/s^2"}[base] if rot else base
    if head in ("eta", "etad", "etadd"):
        return None
    if head in _EXACT:
        return _EXACT[head]
    if _MOMENT.search(head):
        return "N m"
    if _FORCE.search(head):
        return "N"
    return None


_TRANSLATION = {"plunge", "lateral", "surge", "h"}
_ROTATION = {"pitch", "roll", "yaw", "alpha", "beta", "theta", "flap"}
_TAGS = (("eta", ""), ("etad", "/s"), ("etadd", "/s^2"))


def _with_rate(unit: str, rate: str) -> str:
    """``unit`` of the coordinate -> unit of its first / second time derivative ('kg^0.5 m' -> 'kg^0.5 m/s')."""
    return unit + rate


def coordinate_units(case) -> dict:
    """``{'eta:<name>': unit, 'etad:<name>': ..., 'etadd:<name>': ...}`` of the coordinates of ``case`` (see the
    module text); coordinates whose unit the model does not settle are left out."""
    import numpy as np
    names = list(getattr(case, "names", None) or [])
    ctrl = set(getattr(case, "controls", None) or [])
    gm = None
    try:
        gm = np.diag(np.asarray(case.M, float))
    except Exception:                                                     # noqa: BLE001
        g = getattr(getattr(case, "modal", None), "gen_mass", None)
        gm = None if g is None else np.asarray(g, float)
    shapes = getattr(getattr(case, "modal", None), "shapes", None)
    amp = None
    try:
        amp = np.array([np.abs(shapes[:, :3, i]).max() for i in range(shapes.shape[2])])
    except Exception:                                                     # noqa: BLE001
        pass
    out = {}

    def put(n, u):
        for tag, rate in _TAGS:
            out[f"{tag}:{n}"] = _with_rate(u, rate)
    for i, n in enumerate(names):
        if n in _TRANSLATION:
            put(n, "m")
        elif n in _ROTATION:
            put(n, "rad")
        elif gm is not None and len(gm) == len(names) and abs(gm[i] - 1.0) < 1e-6 * max(1.0, abs(gm[i])):
            put(n, "kg^0.5 m")                          # mass-normalised mode: eta' ^2 / 2 is the kinetic energy
        elif amp is not None and len(amp) == len(names) and abs(amp[i] - 1.0) < 1e-6:
            put(n, "m")                                 # unit-amplitude mode (largest translation 1 per unit eta)
    for c in ctrl | {"flap"}:
        out.setdefault(f"eta:{c}", "rad")               # control deflection coordinate: a rotation
        out.setdefault(f"etad:{c}", "rad/s")
        out.setdefault(f"etadd:{c}", "rad/s^2")
    return out


COORDINATE_REASON = ("the unit of a modal coordinate follows from the mode-shape normalisation of the structure "
                     "model, which this model does not state (mass-normalised: kg^0.5 m; unit amplitude: m)")


def sensor_unit(kind: str, signal: str = "") -> str | None:
    """Unit of an ASE sensor of type ``kind`` (``disp`` m, ``rate`` m/s, ``acc`` m/s^2) with unit gain; None for
    other kinds (their unit depends on the sensor definition)."""
    return {"disp": "m", "rate": "m/s", "acc": "m/s^2"}.get(str(kind))


def fill_units(series, given=None):
    """``(units, unknown)`` for the columns ``series`` (names).  ``given`` (the route's own units) wins; the table
    fills the rest; ``unknown`` lists the columns left without a unit, in column order."""
    units = dict(given or {})
    unknown = []
    for k in series:
        if units.get(k):
            continue
        u = signal_unit(k)
        if u:
            units[k] = u
        else:
            unknown.append(str(k))
    return units, unknown
