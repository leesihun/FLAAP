"""Mesh check: trailing vortex lines of one lifting surface passing next to collocation points of another.

In the doublet-lattice (and the ZONA6-type wing-body) model every box sheds two trailing vortex legs along +x from
the ends of its quarter-chord line, so a surface sheds line vortices at its strip edges.  When such a line passes
a downstream collocation point of ANOTHER surface at a small fraction of that box's width, the box sees a nearly
singular normalwash ``Gamma / (2 pi d)`` and its load is not converged: it changes by a large factor when the
boxes are refined or shifted.  The usual cure (MSC / ZAERO practice) is to put the span divisions of the downstream
surface on the upstream trailing lines (then the collocation points lie half a box width away from them).

Seen on the ZAERO F-16 MA41 model (validation/research/run_2026-12-14/fix_zona6_body): with uniform span division
the AIM-9 canard tip vortex passed 1.8 mm (2 % of the box width) from the fin collocation points, the fin load
reversed sign and, amplified by the missile body (zona6), the missile-pitch mode diverged at q 82 kPa; with the
ZAERO AEFACT division (fin edge on the canard tip line) q_D is far above the analysed range, as in ZAERO.
"""
from __future__ import annotations

import numpy as np

RATIO_WARN = 0.2      # distance / box width below which a receiving box is reported (aligned meshes give >= 0.5);
NARROW_WARN = 0.35    # the same between two inner lines closer together than the box: distance / distance of the lines
#                       (0.5 is the middle of the strip, where the downwash is right; the error grows like
#                       tan(pi (0.5 - ratio)) / 2 x the circulation gradient, 0.25 at 0.35)


def trailing_lines(mesh, k: int):
    """(x0, y, z) of the trailing vortex lines of surface ``k``: the ends of the quarter-chord line of the leading
    box of each strip (one line per strip edge, duplicates merged)."""
    idx = np.where((mesh.surface_id == k) & (mesh.chord_index == 0))[0]
    if idx.size == 0:
        return np.zeros((0, 3))
    P = np.vstack([mesh.A[idx], mesh.B[idx]])
    tol = 1e-9 * max(1.0, float(np.ptp(mesh.corners[..., 1:], axis=(0, 1)).max()))
    keep = []
    for p in P:
        if not any(abs(p[1] - q[1]) <= tol and abs(p[2] - q[2]) <= tol for q in keep):
            keep.append(p)
    return np.asarray(keep)


def near_wake_boxes(mesh, ratio: float = RATIO_WARN) -> list[dict]:
    """Collocation points that lie closer than ``ratio`` x (their box width) to a trailing vortex line of another
    surface, downstream of the line's start.  Between two inner lines closer together than the box the middle of the
    strip is fine (the downwash there is that of the smooth wake) and ``NARROW_WARN`` x their distance counts instead;
    a line of the tip or root always counts with the box width.  One dict per (shedding surface, receiving surface):
    ``{"from", "to", "boxes", "min_ratio", "min_distance"}`` (distance perpendicular to x)."""
    if mesh is None or mesh.n == 0 or len(mesh.surfaces) < 2:
        return []
    width = 2.0 * mesh.e
    out = []
    sym = mesh.symmetry in ("symmetric", "antisymmetric")
    for k, sf in enumerate(mesh.surfaces):
        L = trailing_lines(mesh, k)
        if sym and L.size:
            scale = max(float(np.ptp(mesh.corners[..., 1])), 1e-12)
            L = L[np.abs(L[:, 1]) > 1e-9 * scale]           # a root on the plane: cancelled by the image
        if L.size == 0:
            continue
        other = np.where(mesh.surface_id != k)[0]
        if other.size == 0:
            continue
        C = mesh.colloc[other]
        d = np.hypot(C[:, None, 1] - L[None, :, 1], C[:, None, 2] - L[None, :, 2])
        d = np.where(C[:, None, 0] > L[None, :, 0], d, np.inf)
        dmin = d.min(axis=1)
        w = width[other]
        hit = dmin < ratio * w
        if len(L) > 1:                                  # the two nearest lines, when the point lies between them
            two = np.argsort(d, axis=1)[:, :2]
            gap = np.hypot(*(L[two[:, 0], 1:] - L[two[:, 1], 1:]).T)
            far = np.take_along_axis(d, two[:, 1:], axis=1)[:, 0]
            hit = np.where((dmin + far < 1.1 * gap) & (gap < w), dmin < NARROW_WARN * gap, hit)
        r = dmin / np.maximum(w, 1e-300)
        ends = np.array([np.asarray(sf.root_le, float)[1:], np.asarray(sf.tip_le, float)[1:]])
        tol = 1e-6 * max(float(np.ptp(ends, axis=0).max()), 1e-12)
        end = (np.hypot(L[:, None, 1] - ends[None, :, 0], L[:, None, 2] - ends[None, :, 1]) < tol).any(axis=1)
        if end.any():
            hit = hit | (d[:, end].min(axis=1) < ratio * w)
        if not hit.any():
            continue
        for t in np.unique(mesh.surface_id[other][hit]):
            m = hit & (mesh.surface_id[other] == t)
            j = np.argmin(np.where(m, r, np.inf))
            out.append({"from": sf.name, "to": mesh.surfaces[int(t)].name, "boxes": int(m.sum()),
                        "min_ratio": float(r[j]), "min_distance": float(dmin[j])})
    return out


def report_lines(hazards: list[dict], limit: int = 6) -> list[str]:
    """Log lines for :func:`near_wake_boxes` (empty when there is nothing to report)."""
    if not hazards:
        return []
    hz = sorted(hazards, key=lambda h: h["min_ratio"])
    lines = [f"  notice: {len(hz)} surface pair(s) have collocation points next to another surface's trailing "
             "vortex line (near-singular normalwash; their loads are not converged and may even change sign):"]
    for h in hz[:limit]:
        lines.append(f"    {h['from']} -> {h['to']}: {h['boxes']} box(es), closest {h['min_distance']:.3g} "
                     f"= {100 * h['min_ratio']:.1f} % of the box width")
    if len(hz) > limit:
        lines.append(f"    ... and {len(hz) - limit} more pair(s)")
    lines.append("    align_wakes yes puts the span divisions of the downstream surface on the upstream trailing lines "
                 "(auto does it for surfaces without a span_spacingN row of their own)")
    return lines
