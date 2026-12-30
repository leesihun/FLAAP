"""Air that flows through a body (engine inlet to exhaust) and the pressure on its blunt base (config ``body_flowN``).

A closed panel body turns all the air aside.  When air enters at a lip ``x_i`` and leaves at ``x_e``, the body also has to
carry this air along sideways.  With the mass flow ``m rho U A`` (``m``: mass-flow ratio, ``A``: capture area) and the
free-stream speed inside, the air in the duct has the mass per length ``rho m A`` and the lateral velocity ``U W`` of the
moving duct, ``W = h' + i (k/b) h`` (the normalwash of the body models).  Its momentum gives the force per length::

    f / q = -2 m A (i k/b + d/dx) W         x_i < x < x_e
    F / q = -2 m A W(x_i)                   at the lip: the air outside has no lateral velocity, inside it has U W(x_i)

At the exit the air leaves along the duct: no force there.  A steady incidence gives the normal force ``2 m A alpha`` at
the lip, the normal force of an inlet in the momentum theory; with ``m = 1`` and a blunt front (``2 A alpha`` of slender-body
theory for the flow outside) the sum ``4 A alpha`` is the slender ring wing.  A gust enters as ``W = -w_g / U``.

The forces go to the body panels of the ring as pressures, as those of :mod:`flaap.aero.slender_body`, and so into every
result that uses the body pressures.  Not modelled: the change of the outside flow when the inlet spills (``m < 1``), the
thrust and drag of the inlet flow (thrust is an ``applied_forceN``) and the exhaust behind the body.

``base_cp`` is a pressure on the blunt base: the drag ``-q base_cp A_base`` along the body axis, used by a trim with the
equation along the flight path (``surge``)."""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

from .slender_body import SlenderZona6Model, _strips

FIELDS = ("inlet", "area", "x", "exit", "base_cp", "base_area")
EXAMPLE = "inlet=0.8 area=0.3 x=0 exit=8"


@dataclass
class Flow:
    """``body_flowN`` of one body; ``x`` and ``exit`` from the nose of the body."""

    inlet: float = 0.0                   # mass-flow ratio
    area: float | None = None            # capture area (whole section)
    x: float = 0.0
    exit: float | None = None
    base_cp: float | None = None
    base_area: float | None = None


def parse_flow(value) -> Flow:
    """``inlet=0.8 area=0.3 ...`` (text or list of tokens) -> :class:`Flow`; ValueError on anything else."""
    toks = [t for x in (value if isinstance(value, (list, tuple)) else [value]) for t in str(x).split()]
    got: dict = {}
    for t in toks:
        name, eq, num = t.partition("=")
        name = name.strip().lower()
        if not eq or name not in FIELDS:
            raise ValueError(f"'{t}' is not one of {', '.join(f + '=' for f in FIELDS)}")
        if name in got:
            raise ValueError(f"{name}= is given twice")
        try:
            got[name] = float(num)
        except ValueError:
            raise ValueError(f"{name}= needs a number, not '{num}'") from None
        if not np.isfinite(got[name]):
            raise ValueError(f"{name}= needs a finite number")
    if "inlet" not in got and "base_cp" not in got:
        raise ValueError("give inlet= (mass-flow ratio) or base_cp= (pressure coefficient of the base)")
    if not 0.0 <= got.get("inlet", 0.0) <= 1.0:
        raise ValueError(f"inlet= is the share of the air ahead of the inlet that enters, 0 to 1, not {got['inlet']:g}")
    for f in ("area", "base_area"):
        if got.get(f, 1.0) <= 0.0:
            raise ValueError(f"{f}= must be positive")
    if "inlet" not in got and set(got) & {"area", "x", "exit"}:
        raise ValueError("area=, x= and exit= belong to inlet=")
    if "base_area" in got and "base_cp" not in got:
        raise ValueError("base_area= belongs to base_cp=")
    return Flow(**got)


def section_areas(sec: dict) -> np.ndarray:
    """Area of the whole section at every station of a body section dict."""
    if sec.get("points") is None:
        return np.pi * np.asarray(sec["ry"], float) * np.asarray(sec["rz"], float)
    out = []
    for p in sec["points"]:
        y, z = np.asarray(p, float).T
        a = 0.5 * abs(float(np.sum(y * np.roll(z, -1) - np.roll(y, -1) * z)))
        out.append(2.0 * a if sec.get("half") else a)              # half contour: closed along the plane y = 0
    return np.array(out)


def resolve_flow(flow: Flow, sec: dict, name: str) -> Flow:
    """The defaults of ``flow`` from the sections of its body: capture area = section at the lip, exit = rear end,
    base = rear section less the air that leaves there.  ValueError where the body does not fit."""
    xs = np.asarray(sec["xs"], float)
    L, S = float(xs[-1] - xs[0]), section_areas(sec)
    x, x_e = flow.x, L if flow.exit is None else flow.exit
    area = flow.area
    if flow.inlet > 0.0:
        if not -1e-9 * L <= x < x_e <= L * (1.0 + 1e-6):
            raise ValueError(f"the air enters at x = {x:g} and leaves at {x_e:g}; body {name} runs from 0 to {L:g} and the "
                             "exit lies behind the inlet")
        if area is None:
            area = float(np.interp(x, xs - xs[0], S))
            if area <= 1e-6 * S.max():
                raise ValueError(f"body {name} is pointed at x = {x:g}: give the capture area as area=")
        elif area > 1.001 * S.max():
            raise ValueError(f"area={area:g} is larger than the largest section of body {name} ({S.max():.4g})")
    base = flow.base_area
    if flow.base_cp is not None and base is None:
        base = float(S[-1]) - (area if flow.inlet > 0.0 and x_e >= L * (1.0 - 1e-6) else 0.0)
        if base <= 1e-6 * S.max():
            raise ValueError(f"body {name} has no blunt base left for base_cp: give its area as base_area=")
    return Flow(flow.inlet, area, x, x_e, flow.base_cp, base)


class InletFlow:
    """Forces of the air inside the bodies for the columns of ``body_modes``; ``flows``: one resolved :class:`Flow` or
    None per body."""

    _setup_bodies = SlenderZona6Model._setup_bodies
    _strip_index = SlenderZona6Model._strip_index
    _ring_means = SlenderZona6Model._ring_means
    _panel_pressure = SlenderZona6Model._panel_pressure

    def __init__(self, bodies, body_modes, flows, bref: float, x_gust0: float):
        self.bodies, self.bref, self.x_gust0 = bodies, float(bref), float(x_gust0)
        self._st = _strips(bodies)
        self._setup_bodies(bodies)
        self.flows = list(flows)
        self.D, self.DX = self._ring_means(body_modes.d), self._ring_means(body_modes.dx)

    def forces(self, k: float, gust: bool) -> np.ndarray:
        """Strip forces per q (nstrip, 3, columns)."""
        wu, nm = float(k) / self.bref, self.D.shape[2]
        F = np.zeros((self._st["nstrip"], 3, nm + bool(gust)), complex)
        for b, (fl, s) in enumerate(zip(self.flows, self._sta)):
            if fl is None or fl.inlet <= 0.0:
                continue
            xs, k0 = s["x"], self._strip_index(b)
            sl = slice(k0, k0 + xs.size - 1)
            lo, hi = np.maximum(xs[:-1], xs[0] + fl.x), np.minimum(xs[1:], xs[0] + fl.exit)
            on = hi > lo
            lip = int(np.argmax(on))
            for c in self._comps[b]:
                w = self.DX[sl, c] + 1j * wu * self.D[sl, c]
                W = [_linear(x, 0.5 * (xs[:-1] + xs[1:]), w) for x in (lo, hi)]
                if gust:
                    W = [np.hstack([a, (-np.exp(-1j * wu * (x - self.x_gust0)) * (c == 2))[:, None]])
                         for a, x in zip(W, (lo, hi))]
                f = 0.5j * wu * (W[0] + W[1]) * (hi - lo)[:, None] + W[1] - W[0]
                f[~on] = 0.0
                f[lip] += W[0][lip]
                F[sl, c] = -2.0 * self._facs[b] * fl.inlet * fl.area * f
        return F

    def add(self, k: float, gust: bool):
        """``(Q, Cp)``: generalized forces (modes, columns) and pressures of the body panels (panels, columns)."""
        F = self.forces(k, gust)
        return np.einsum("skm,skc->mc", self.D, F), self._panel_pressure(F)


def base_drag_area(bodies, flows) -> float:
    """``sum(-base_cp A_base)`` of the modelled half or whole aircraft: the drag per dynamic pressure."""
    half = bodies.symmetry in ("symmetric", "antisymmetric")
    out = 0.0
    for sec, fl in zip(bodies.sections, flows):
        if fl is not None and fl.base_cp is not None:
            yc = np.abs(np.asarray(sec["yc"], float)).max()
            centre = half and yc <= 1e-6 * max(float(np.ptp(sec["xs"])), 1e-300)
            out -= fl.base_cp * fl.base_area * (0.5 if centre else 1.0)
    return out


def _linear(x, xp, V):
    """Rows of ``V`` at ``xp``, linear between them and beyond the ends."""
    if xp.size == 1:
        return np.repeat(V, x.size, axis=0)
    i = np.clip(np.searchsorted(xp, x) - 1, 0, xp.size - 2)
    t = ((x - xp[i]) / (xp[i + 1] - xp[i]))[:, None]
    return (1.0 - t) * V[i] + t * V[i + 1]
