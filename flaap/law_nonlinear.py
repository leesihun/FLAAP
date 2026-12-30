"""Nonlinear elements of a control law: static relations between the signals of the law.

==========  ====================================================================================================
``limit``    ``y = clip(x, lo, hi)``, optionally with a largest rate of ``y``
``deadband`` ``y = 0`` for ``|x| <= width``, else ``x -/+ width``
``table``    ``y = f(x)``, linear between the points; held or extended beyond them
``scale``    ``y = f(z) x``: a gain that follows another signal ``z`` of the loop
``product``  ``y = k a b``
==========  ====================================================================================================

The signals are changes from trimmed flight, so every relation passes through zero.  A time marching breaks the loop at
each element (:class:`Held`): the system then reads the output ``law:<name>__in`` and gives the input(s)
``law:<name>__out`` (``__out2``), and the relation is solved at every sample together with the direct feed-through of
the loop.  Linear analyses (flutter, margins, turbulence) see the element as the gain :attr:`LawElement.gains`.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

LAW_TYPES = ("limit", "deadband", "table", "scale", "product")


@dataclass
class LawElement:
    """One relation ``output = f(inputs)``.  ``p``: ``lo``, ``hi`` (limit), ``width`` (deadband), ``x``, ``y`` and
    ``extend`` (table, scale), ``k`` (product), ``rate`` (limit; per second).  ``slope`` replaces the gain that linear
    analyses use (first input)."""

    name: str
    kind: str
    inputs: list
    output: str
    p: dict = field(default_factory=dict)
    slope: float | None = None

    def __post_init__(self):
        if self.kind not in LAW_TYPES:
            raise ValueError(f"nonlinear control element {self.kind!r}: one of {', '.join(LAW_TYPES)}")
        need = 2 if self.kind in ("scale", "product") else 1
        if len(self.inputs) != need:
            raise ValueError(f"{self.kind} {self.name!r}: {need} input signal(s) expected")
        p = self.p
        if self.kind == "limit" and not p["lo"] <= 0.0 <= p["hi"]:
            raise ValueError(f"limit {self.name!r}: the range {p['lo']:g} ... {p['hi']:g} must contain 0 (the signals are "
                             "changes from trimmed flight)")
        if self.kind == "limit" and not p["lo"] < p["hi"]:
            raise ValueError(f"limit {self.name!r}: the lower limit must be below the upper one")
        if self.kind == "deadband" and not p["width"] > 0:
            raise ValueError(f"deadband {self.name!r}: width must be above 0")
        if self.kind in ("table", "scale"):
            x, y = np.asarray(p["x"], float), np.asarray(p["y"], float)
            if x.size != y.size or x.size < 2:
                raise ValueError(f"{self.kind} {self.name!r}: x and {'y' if self.kind == 'table' else 'f'} need the same "
                                 "number of values, at least two")
            if np.any(np.diff(x) <= 0):
                raise ValueError(f"{self.kind} {self.name!r}: x must increase")
            p["x"], p["y"] = x, y
            if self.kind == "table":
                y0 = self._curve(0.0)[0]
                if abs(y0) > 1e-9 * max(np.max(np.abs(y)), 1e-300):
                    raise ValueError(f"table {self.name!r}: y is {y0:g} at x = 0, but must be 0 there (the signals are "
                                     "changes from trimmed flight); for a gain that follows a signal use type scale")

    # ------------------------------------------------------------------ the relation
    def _curve(self, x: float) -> tuple:
        """Value and slope of the table at ``x``."""
        xs, ys = self.p["x"], self.p["y"]
        if not xs[0] <= x <= xs[-1] and not self.p.get("extend"):
            return float(ys[0] if x < xs[0] else ys[-1]), 0.0
        i = int(np.clip(np.searchsorted(xs, x, side="right") - 1, 0, xs.size - 2))
        s = float((ys[i + 1] - ys[i]) / (xs[i + 1] - xs[i]))
        return float(ys[i] + s * (x - xs[i])), s

    def value(self, d) -> tuple:
        """Output and its derivative by every input."""
        x = float(d[0])
        if self.kind == "limit":
            lo, hi = self.p["lo"], self.p["hi"]
            return (hi, (0.0,)) if x > hi else (lo, (0.0,)) if x < lo else (x, (1.0,))
        if self.kind == "deadband":
            w = self.p["width"]
            return (x - w, (1.0,)) if x > w else (x + w, (1.0,)) if x < -w else (0.0, (0.0,))
        if self.kind == "table":
            y, s = self._curve(x)
            return y, (s,)
        z = float(d[1])
        if self.kind == "scale":
            f, s = self._curve(z)
            return f * x, (f, s * x)
        k = self.p.get("k", 1.0)
        return k * x * z, (k * z, k * x)

    def reference(self, x: float) -> bool:
        """Is the element held (limit) or without output (deadband) at the input ``x``?"""
        if self.kind == "limit":
            return bool(x > self.p["hi"] or x < self.p["lo"])
        return self.kind == "deadband" and bool(abs(x) <= self.p["width"])

    # ------------------------------------------------------------------ linear analyses
    @property
    def gains(self) -> list:
        """Gain from every input in linear analyses: the slope at zero (at a kink the mean of both sides), 1 for a
        dead band; ``slope`` when given."""
        if self.slope is not None:
            g = float(self.slope)
        elif self.kind == "table":
            tiny = 1e-9 * float(np.max(np.abs(self.p["x"])))
            g = 0.5 * (self._curve(-tiny)[1] + self._curve(tiny)[1])
        elif self.kind == "scale":
            g = self._curve(0.0)[0]
        else:
            g = 0.0 if self.kind == "product" else 1.0
        return [g] + [0.0] * (len(self.inputs) - 1)

    # ------------------------------------------------------------------ names of the broken loop
    @property
    def cut_in(self) -> str:
        return f"law:{self.name}__in"

    @property
    def cut_out(self) -> list:
        return [f"law:{self.name}__out{'' if i == 0 else i + 1}" for i in range(len(self.inputs))]


class Held:
    """Signals of a loop that a time marching solves at every sample: actuator ``commands`` behind their limits
    (``limit``, ``rate``: one value or one per command, ``None``: none) and the ``law`` elements.

    ``inputs`` / ``outputs``: the names the broken system has for them (its inputs, one per signal; its outputs, one
    per demand); ``limit``, ``rate`` (n): largest value and rate of each signal."""

    def __init__(self, commands=(), limit=None, rate=None, law=()):
        self.commands, self.law = list(commands), list(law)
        nc = len(self.commands)
        self.inputs = [f"{c}__in" for c in self.commands] + [e.cut_in for e in self.law]
        self.outputs = [f"{c}__out" for c in self.commands]
        self.first = list(range(nc))                       # demand that stands for each signal in the results
        self.rows = []
        for e in self.law:
            self.first.append(len(self.outputs))
            self.rows.append(range(len(self.outputs), len(self.outputs) + len(e.inputs)))
            self.outputs += e.cut_out
        full = lambda a: np.broadcast_to(np.asarray(np.inf if a is None else a, float), (nc,))   # noqa: E731
        self.limit = np.r_[full(limit), np.full(len(self.law), np.inf)]
        self.rate = np.r_[full(rate), [float(e.p.get("rate") or np.inf) for e in self.law]]

    @property
    def n(self) -> int:
        return len(self.inputs)

    def _relations(self, d):
        """Values the demands ask for and their derivatives (n, demands), before the rate bounds."""
        nc = len(self.commands)
        w, J = np.empty(self.n), np.zeros((self.n, len(d)))
        w[:nc] = d[:nc]
        J[range(nc), range(nc)] = 1.0
        for i, (e, r) in enumerate(zip(self.law, self.rows)):
            w[nc + i], J[nc + i, list(r)] = e.value(d[r.start:r.stop])
        return w, J

    def solve(self, c, D, lo, hi):
        """``w = clip(f(c + D w), lo, hi)``: the signals ``w``, the demand of each and which are held (at a bound, at
        the limit or inside the dead band of an element)."""
        from .ase import limited_command
        if not self.law:
            return limited_command(c, D, lo, hi)
        nc = len(self.commands)

        def residual(w):
            d = c + D @ w
            f, J = self._relations(d)
            out = (f > hi) | (f < lo)
            J[out] = 0.0
            return w - np.clip(f, lo, hi), J, d, out
        w = np.clip(self._relations(np.asarray(c, float))[0], lo, hi)
        r, J, d, out = residual(w)
        for _ in range(60):
            size = 1e-12 * np.maximum(1e-3, np.maximum(np.abs(w), np.abs(w - r)))
            if np.all(np.abs(r) <= size):
                break
            step = np.linalg.solve(np.eye(self.n) - J @ D, -r)
            a, old = 1.0, float(np.linalg.norm(r))
            while True:                                    # the relations have kinks: shorten a step that makes it worse
                new = residual(w + a * step)
                if np.linalg.norm(new[0]) <= (1.0 - 1e-4 * a) * old or a < 1e-3:
                    break
                a *= 0.5
            w = w + a * step
            r, J, d, out = new
        else:
            raise ValueError("the nonlinear elements of the control law (" + ", ".join(e.name for e in self.law)
                             + ") have no unique value at one time step: the direct feed-through of the loop is too large; "
                             "put a lag (lowpass) in the loop or use a shorter time step")
        held = np.array(out)
        for i, (e, k) in enumerate(zip(self.law, self.first[nc:])):
            held[nc + i] |= e.reference(d[k])
        return w, d[self.first], held

    def facts(self, r) -> dict:
        """``{element: {type, linear_gain, input_peak, output_peak, time_share}}`` of the marched result ``r`` (``demand``,
        ``command``, ``saturated``: a column per signal; ``time_share`` when the samples are not equally spaced).
        ``time_share``: at the limit (limit), inside the dead band (deadband); ``None`` for the other types."""
        nc = len(self.commands)
        o = {}
        for i, e in enumerate(self.law):
            j = nc + i
            f = {"type": e.kind, "linear_gain": e.gains[0], "input_peak": float(np.max(np.abs(r["demand"][:, j]))),
                 "output_peak": float(np.max(np.abs(r["command"][:, j]))), "time_share": None}
            if e.kind in ("limit", "deadband"):
                f["time_share"] = float(r["time_share"][j] if "time_share" in r else np.mean(r["saturated"][:, j]))
            o[e.name] = f
        return o
