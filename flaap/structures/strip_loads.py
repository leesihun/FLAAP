"""Transfer measured strip resultants to a line of structural grids.

All points and forces use one Cartesian frame and consistent length and
force units. The transpose of the rigid-arm interpolation also carries
moments at the ends, including loads outside the grid interval.
"""
from __future__ import annotations

import numpy as np


def transfer_strips(nodes, application_points, forces, moments=None, *, span_axis=1):
    """Return (N,6) nodal loads in original node order.

    Use linear interpolation in the span coordinate within the grid range.
    Overhangs act through rigid arms at the nearest endpoint. The load at an
    application point therefore does the same work as the nodal loads for
    translations and infinitesimal rotations interpolated by these arms.
    """
    nodes, points, f = [np.asarray(x, float) for x in (nodes, application_points, forces)]
    m = np.zeros_like(f) if moments is None else np.asarray(moments, float)
    if (nodes.ndim != 2 or nodes.shape[1] != 3 or len(nodes) < 2 or points.ndim != 2
            or points.shape[1] != 3 or f.shape != points.shape or m.shape != points.shape
            or span_axis not in (0, 1, 2) or not all(np.isfinite(x).all() for x in (nodes, points, f, m))):
        raise ValueError("Expected finite 3D grids, application points, forces and moments")
    idx = np.argsort(nodes[:, span_axis])
    y = nodes[idx, span_axis]
    if (np.diff(y) <= 0).any():
        raise ValueError("One grid per span station is required")
    yp = points[:, span_axis]
    j = np.clip(np.searchsorted(y, yp), 1, len(y)-1)
    r = np.clip((yp-y[j-1])/(y[j]-y[j-1]), 0., 1.)
    out = np.zeros((len(nodes), 6))
    for i, weight in ((idx[j-1], 1-r), (idx[j], r)):
        np.add.at(out[:, :3], i, weight[:, None]*f)
        np.add.at(out[:, 3:], i, weight[:, None]*(m + np.cross(points - nodes[i], f)))
    return out
