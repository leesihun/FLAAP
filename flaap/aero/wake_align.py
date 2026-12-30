"""Span divisions of a surface that lies in the wake of another one: box edges on the upstream trailing lines.

Every strip of a panel method sheds its trailing vortices along its two edges.  Between the lines the downwash of the
wake is right only at the middle of a strip; at a distance ``d`` from the middle (strip width ``w``) the error is about
``dGamma/dy tan(pi d / w) / 2`` and does not get smaller with more boxes.  A tail whose strips do not match those of
the wing in front of it therefore gets a load that depends on the box counts: on the wing-body-tail models of NACA
Report 1307 (tests 107 to 111) equal divisions gave -51 to +165 % of the measured lift, matched ones -9 to 0 %.

:func:`align` moves the span divisions of the downstream surface onto the lines (some boxes more or fewer).
"""
from __future__ import annotations

import numpy as np

from .wake_check import near_wake_boxes

FAR = 1.0            # lines farther from the plane of the surface than this x its mean box width are left out
GROW = 1.5           # boxes outside the wake: each at most this x its neighbour, until they have the given width
SLIVER = 0.4         # an end piece narrower than this x the next box is joined to it


def _edges(sf) -> np.ndarray:
    from ..geometry import _spacing
    return np.asarray(_spacing(sf.nspan, sf.span_spacing), float)


def _lines(sf) -> np.ndarray:
    r, t = np.asarray(sf.root_le, float), np.asarray(sf.tip_le, float)
    return r + _edges(sf)[:, None] * (t - r)


def crossing(surfaces, k: int) -> np.ndarray:
    """Span fractions (0 .. 1) of surface ``k`` at which trailing lines of the others pass close to its plane."""
    d = surfaces[k]
    r, t = np.asarray(d.root_le, float), np.asarray(d.tip_le, float)
    s = (t - r)[1:]
    L = float(np.hypot(*s))
    if not L > 0.0:
        return np.zeros(0)
    width, out = L / max(int(d.nspan), 1), []
    for j, u in enumerate(surfaces):
        if j == k:
            continue
        P = _lines(u)
        eta = (P[:, 1:] - r[1:]) @ s / L ** 2
        off = np.abs((P[:, 1] - r[1]) * s[1] - (P[:, 2] - r[2]) * s[0]) / L
        middle = r[0] + eta * (t[0] - r[0]) + 0.5 * (d.root_chord + eta * (d.tip_chord - d.root_chord))
        out.append(eta[(off < FAR * width) & (P[:, 0] < middle) & (eta > -1e-6) & (eta < 1.0 + 1e-6)])
    return np.unique(np.round(np.concatenate(out), 9)) if out else np.zeros(0)


def _outside(box: float, gap: float, want: float) -> np.ndarray:
    """Box edges 0 .. ``gap`` next to a box of width ``box``: widths grow (or shrink) towards ``want``."""
    w, now = [], box
    while sum(w) < gap - 1e-12:
        now = min(max(want, now / GROW), now * GROW)
        w.append(now)
    if len(w) > 1 and sum(w) - gap > 0.5 * w[-1]:
        w.pop()
    return np.r_[0.0, np.cumsum(w) * gap / sum(w)]


def divisions(lines, n: int, fixed=()) -> list[float] | None:
    """Span divisions 0 .. 1 with edges on ``lines`` and ``fixed`` (control ends), box widths near 1 / ``n``."""
    want, eps = 1.0 / max(int(n), 1), 0.05 / max(int(n), 1)
    keep = [0.0, *sorted(float(f) for f in fixed if eps < f < 1.0 - eps), 1.0]
    held, cut = np.array(keep), []
    for v in sorted(float(v) for v in lines):                      # a line next to an end or a control end: that end
        near = int(np.argmin(np.abs(held - v)))
        v = keep[near] if abs(held[near] - v) <= eps else v
        if not cut or v - cut[-1] > eps:
            cut.append(v)
    if not any(0.0 < v < 1.0 for v in cut):
        return None
    out = [0.0]
    for a, b in zip(keep[:-1], keep[1:]):
        inner = [v for v in cut if a <= v <= b]
        # boxes between two lines: one per wake strip; an odd number of narrow strips together (the middle of the box is
        # then the middle of a strip); an odd number of boxes in a wide strip
        core, i = inner[:1], 0
        while i < len(inner) - 1:
            w = inner[i + 1] - inner[i]
            m = 1
            while i + m + 2 < len(inner) and inner[i + m + 2] - inner[i] <= 1.25 * want and \
                    np.ptp(np.diff(inner[i:i + m + 3])) < 0.2 * w:
                m += 2
            part = 1 if w < 2.0 * want else 2 * (int(round(w / want)) // 2) + 1
            core += [float(v) for v in np.linspace(inner[i], inner[i + m], part + 1)[1:]]
            i += m
        if core:
            for end in (0, 1):                                     # the piece between the outer line and the end
                q = core if end else [-v for v in core[::-1]]
                stop = b if end else -a
                if stop - q[-1] < 1e-9:
                    continue
                box = q[-1] - q[-2] if len(q) > 1 else min(want, stop - q[-1])
                gap = stop - q[-1]
                if gap < SLIVER * box and len(q) > 1:
                    q = q[:-1] + [stop]
                else:
                    q += [float(q[-1] + v) for v in _outside(box, gap, want)[1:]]
                core = q if end else [-v for v in q[::-1]]
            out += core[1:]
        else:
            m = max(1, int(round((b - a) / want)))
            out += [float(v) for v in np.linspace(a, b, m + 1)[1:]]
    return [round(v, 9) for v in out[:-1]] + [1.0]


def align(surfaces, symmetry: str = "none", always: bool = False, given=(), log=print) -> list[str]:
    """Change ``nspan`` / ``span_spacing`` of the surfaces that lie in the wake of others; returns their names.

    ``always`` False: only where a trailing line passes close to control points (``near_wake_boxes``).  Surfaces named
    in ``given`` have divisions of the user and stay as they are."""
    done, order = [], sorted(range(len(surfaces)), key=lambda i: float(surfaces[i].root_le[0]))
    if len(surfaces) < 2:
        return done
    from ..geometry import build_mesh
    for k in order:                                               # from the front: a changed surface sheds new lines
        sf = surfaces[k]
        if sf.name in given:
            continue
        if not always and not any(h["to"] == sf.name for h in near_wake_boxes(build_mesh(surfaces, symmetry))):
            continue
        fixed = getattr(sf, "span_lines", ())                      # control ends that box edges were moved to
        new = divisions(crossing(surfaces, k), sf.nspan, fixed)
        if new is None or (len(new) == sf.nspan + 1 and np.allclose(new, _edges(sf), atol=1e-6)):
            continue
        before = sf.nspan
        sf.span_spacing, sf.nspan = new, len(new) - 1
        done.append(sf.name)
        log(f"  align_wakes: {sf.name} lies in the wake of another surface: its span divisions follow the strips in "
            f"front of it ({before} -> {sf.nspan} boxes along the span; align_wakes no keeps the given ones)")
    return done
