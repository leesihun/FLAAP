"""Cranked half wing for the TSD solvers: adjoining coplanar trapezoids joined into one planform.

The TSD grid is sheared with the leading edge and the chord (``x = a(y) + b(y) u``).  On a cranked wing ``a`` and
``b`` are continuous and piecewise linear, their slopes jump at the kinks.  :class:`JoinedWing` keeps the trapezoids
and presents them as one :class:`flaap.geometry.Surface` with the span stations ``breaks``; the solver puts a grid
node on every kink.
"""
from __future__ import annotations

from dataclasses import dataclass, field

import numpy as np

from ..geometry import Surface

#: largest gap between two adjoining panels (fraction of the inboard root chord) that is closed without a message
JOIN_TOL = 1e-3


@dataclass
class JoinedWing(Surface):
    """Adjoining trapezoids ``panels`` (root to tip).  Root / tip values are those of the whole half wing."""

    panels: list = field(default_factory=list)

    @property
    def breaks(self) -> np.ndarray:
        """(n + 1, 3) rows ``y, x_LE, chord`` at the root, the kinks and the tip."""
        p = self.panels
        rows = [(p[0].root_le[1], p[0].root_le[0], p[0].root_chord)]
        return np.array(rows + [(s.tip_le[1], s.tip_le[0], s.tip_chord) for s in p], float)

    @property
    def area(self) -> float:
        return float(sum(s.area for s in self.panels))

    @property
    def has_jig(self) -> bool:
        return any(s.has_jig for s in self.panels)

    def _camber_pair(self):
        return next((c for c in (s._camber_pair() for s in self.panels) if c is not None), None)

    def _twist_table(self):
        return next((t for t in (s._twist_table() for s in self.panels) if t is not None), None)

    def jig_slope(self, xi, eta) -> np.ndarray:
        """Jig slope of the panel at span fraction ``eta`` of the whole half wing (mean of both panels on a kink)."""
        xi, eta = np.broadcast_arrays(np.asarray(xi, float), np.asarray(eta, float))
        yb = self.breaks[:, 0]
        y = yb[0] + eta * (yb[-1] - yb[0])
        tol = 1e-9 * (yb[-1] - yb[0])
        total, count = np.zeros(xi.shape), np.zeros(xi.shape)
        for k, s in enumerate(self.panels):
            lo = -np.inf if k == 0 else yb[k] - tol
            hi = np.inf if k == len(self.panels) - 1 else yb[k + 1] + tol
            on = (y >= lo) & (y <= hi)
            total += np.where(on, s.jig_slope(xi, np.clip((y - yb[k]) / (yb[k + 1] - yb[k]), 0.0, 1.0)), 0.0)
            count += on
        return total / count


def join_surfaces(surfaces) -> Surface:
    """One planform from adjoining panels (any order).  A single surface is returned as it is.  Raises ``ValueError``
    with the pair that does not fit."""
    surfs = sorted(surfaces, key=lambda s: float(s.root_le[1]))
    if len(surfs) == 1:
        return surfs[0]
    tol = JOIN_TOL * float(surfs[0].root_chord)
    for s in surfs:
        if s.tip_le[1] - s.root_le[1] <= tol or abs(s.tip_le[2] - s.root_le[2]) > tol:
            raise ValueError(f"surface '{s.name}' does not run flat along +y from its root to its tip. "
                             "TSD joins only horizontal panels of one half wing.")
    for a, b in zip(surfs[:-1], surfs[1:]):
        gap = [b.root_le[i] - a.tip_le[i] for i in range(3)] + [b.root_chord - a.tip_chord]
        if max(abs(g) for g in gap) > tol:
            raise ValueError(
                f"the root of '{b.name}' (LE {b.root_le[0]:g}, {b.root_le[1]:g}, {b.root_le[2]:g}, chord "
                f"{b.root_chord:g}) does not meet the tip of '{a.name}' (LE {a.tip_le[0]:g}, {a.tip_le[1]:g}, "
                f"{a.tip_le[2]:g}, chord {a.tip_chord:g}). TSD needs one continuous half wing: the panels must share "
                "their edges. A tail or a second wing cannot be part of it.")
    r, t = surfs[0], surfs[-1]
    return JoinedWing("+".join(s.name for s in surfs), r.root_le, r.root_chord, t.tip_le, t.tip_chord,
                      nchord=max(s.nchord for s in surfs), nspan=sum(s.nspan for s in surfs), panels=surfs)


def span_breaks(surface) -> np.ndarray:
    """Rows ``y, x_LE, chord`` of a surface: root and tip, and the kinks of a :class:`JoinedWing`."""
    rows = getattr(surface, "breaks", None)
    if rows is not None:
        return np.asarray(rows, float)
    return np.array([(surface.root_le[1], surface.root_le[0], surface.root_chord),
                     (surface.tip_le[1], surface.tip_le[0], surface.tip_chord)], float)


def span_nodes(y_breaks, n: int) -> tuple[np.ndarray, list]:
    """``n`` wing nodes from the root to half a cell inside the tip, one on every kink: ``(y, kink indices)``.
    Equal spacing inside each panel, close to the spacing of a wing without kinks."""
    yb = np.asarray(y_breaks, float)
    m = len(yb) - 1
    if n < m + 1:
        raise ValueError(f"TSD nspan is {n}; a half wing of {m} panels needs at least {m + 1} spanwise nodes")
    dy = yb[-1] / (n - 0.5)
    kinks, last = [], 0
    for k in range(1, m):
        # keep one interval for every panel that still follows
        last = min(max(int(round(yb[k] / dy)), last + 1), n - 1 - (m - k))
        kinks.append(last)
    edges = [0] + kinks
    y = np.empty(n)
    for k in range(m):
        end = edges[k + 1] if k + 1 < m else None
        count = (end - edges[k]) if end is not None else n - 0.5 - edges[k]
        h = (yb[k + 1] - yb[k]) / count
        idx = np.arange(edges[k], n if end is None else end + 1)
        y[idx] = yb[k] + (idx - edges[k]) * h
    return y, kinks
