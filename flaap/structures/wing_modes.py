"""Screen real cantilever modes using spanwise section reference grids.

Intended for an unswept, untwisted, rectangular wing along +y, with the
chord along +x and out-of-plane bending along z. The grid motion includes
rotations in radians. A family label is not an experimental MAC estimate.
"""
import numpy as np


def section_modes(xyz, modes, *, x_le, chord, min_share=.80, zero_fraction=.01):
    """Return dominant component and number of lobes, independent of frequency.

    Compare chordwise translation, midchord heave and the leading-to-
    trailing half-difference in heave from the pitch angle. The squared
    fractions describe motions at stations, not modal mass or energy.
    One reference grid per spanwise station. Use the same units for
    translations, node coordinates, leading edge and chord.
    """
    x, u = np.asarray(xyz), np.asarray(modes)
    if (x.ndim != 2 or x.shape[1] != 3 or len(x) < 3 or u.ndim != 3
            or u.shape[:2] != (len(x), 6) or np.iscomplexobj(u) or np.iscomplexobj(x)
            or not np.isfinite(u).all() or not np.isfinite(x).all()
            or not np.isfinite([chord, x_le]).all() or chord <= 0
            or not .5 < min_share <= 1 or not 0 <= zero_fraction < 1):
        raise ValueError("Expected finite real section nodes, six-DOF shapes and a positive chord")
    order = np.argsort(x[:, 1])
    x, u = x[order], u[order]
    if np.any(np.diff(x[:, 1]) <= 0):
        raise ValueError("Provide one reference grid per station")
    dx = (x_le + .5*chord - x[:, 0])[:, None]
    components = np.stack((u[:, 0], u[:, 2] - dx*u[:, 4], .5*chord*u[:, 4], u[:, 1]))
    families = ("chordwise", "bending", "torsion", "axial")
    results = []
    for vec in components.transpose(2, 0, 1):
        scale = np.abs(vec).max()
        if scale == 0:
            results.append(dict(family="unobserved", order=None, shares={}))
            continue
        power = np.sum((vec/scale)**2, axis=1)
        share = power / power.sum()
        j = np.argmax(share)
        v = vec[j]
        signs = np.sign(v[np.abs(v) > zero_fraction*np.abs(v).max()])
        dominant = share[j] >= min_share
        results.append(dict(family=families[j] if dominant else "mixed",
                            order=1+int(np.count_nonzero(np.diff(signs))) if dominant else None,
                            shares=dict(zip(families, share.tolist()))))
    return results


def match_families(descriptors, requested):
    """Return zero-based shape matches. Require unique, unambiguous matches."""
    keys = [(d["family"], d["order"]) for d in descriptors]
    selected = []
    for key in requested:
        if key[1] is None or keys.count(key) != 1:
            raise ValueError(f"Expected exactly one observable mode matching {key}")
        idx = keys.index(key)
        if idx in selected:
            raise ValueError(f"Repeated reference mode {key}")
        selected.append(idx)
    return np.array(selected, dtype=int)
