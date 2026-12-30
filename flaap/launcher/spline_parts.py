"""Structural parts that touch along a hinge line get a spline each.

A flap or aileron of an FE model that hangs on the wing by springs, bushes or hinge links is a separate part: the
slope of the skin jumps at the hinge.  One plate spline (IPS / TPS / RBF) over both parts turns that jump into a
smooth wave whose slope overshoots on the boxes near the hinge, and the overshoot is resolved, not removed, by a
finer mesh.  :func:`find_parts` finds such parts from the element connectivity of a Nastran bulk deck, and the
splines of :mod:`flaap.launcher.builder` then use, for the boxes over a part, only the nodes of that part
(notice CFG-SPLINE-004).  ``spline_parts joined`` keeps one spline over all parts.

* Two elements belong to the same part when they share a grid; a rigid element that ties all six components
  (RBE2 123456, RBAR of full rank) joins parts as well.  Springs, bushes, RBE3 and RBE2 with a free component do not.
* Two parts are separated by a hinge line when they lie in one plane, overlap in span, follow each other in x at
  every station and the gap between them is small against their chord.  The smaller one is the control part.
* A model without such parts (every connected model) is splined exactly as before.
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np

MAX_GAP = 0.15          # gap at the hinge line / chord of both parts
MAX_LAP = 0.25          # overlap at the hinge line (nose balance) / chord of the control part
MIN_OVERLAP = 0.5       # common span / span of the control part
_PLANE = np.radians(1.0)


@dataclass
class Region:
    """Control part: the points beyond ``x = slope s + mid(s)`` (``side`` +1 aft, -1 forward) for s0 <= s <= s1."""
    gam: float
    n0: float           # height of the plane
    tol: float          # accepted distance from it
    slope: float
    s: np.ndarray
    mid: np.ndarray
    s0: float
    s1: float
    side: int
    nodes: int
    gap: float

    def contains(self, P, gamma=None):
        s, n = _plane(P, self.gam)
        out = ((s >= self.s0) & (s <= self.s1) & (np.abs(n - self.n0) <= self.tol)
               & (self.side * (P[:, 0] - self.slope * s - np.interp(s, self.s, self.mid)) > 0))
        if gamma is not None:
            d = np.abs((np.asarray(gamma) - self.gam + np.pi / 2) % np.pi - np.pi / 2)
            out &= d <= _PLANE
        return out


@dataclass
class Parts:
    regions: list       # smallest first; label r + 1, 0 = the rest
    node_label: np.ndarray      # -1: hinged part of the half without aerodynamics

    def boxes(self, mesh):
        """Part label of each aero box (box centre)."""
        P = 0.5 * (np.asarray(mesh.colloc, float) + np.asarray(mesh.force_point, float))
        return _label(self.regions, P, mesh.gamma)


def _plane(P, gam):
    c, s = np.cos(gam), np.sin(gam)
    return P[:, 1] * c + P[:, 2] * s, -P[:, 1] * s + P[:, 2] * c


def _label(regions, P, gamma=None):
    lab = np.zeros(len(P), int)
    for r, reg in enumerate(regions):
        lab[(lab == 0) & reg.contains(P, gamma)] = r + 1
    return lab


def element_parts(deck, node_ids):
    """Part number of each grid from the element connectivity of ``deck`` (-1: grid of no element)."""
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    pos = {int(g): i for i, g in enumerate(node_ids)}
    n = len(pos)
    used = np.zeros(n, bool)
    a, b = [], []

    def join(grids, element=True):
        p = [pos[int(g)] for g in grids if g and int(g) in pos]
        if element:
            used[p] = True
        a.extend(p[:1] * (len(p) - 1))
        b.extend(p[1:])

    for kind in ("quad", "tri"):
        for e in deck.shells.get(kind, ()):
            join(e[2])
    for e in deck.solids:
        join(e[3])
    for e in deck.shear:
        join(e[2])
    for e in deck.bars + deck.rods:
        join((e["ga"], e["gb"]))
    for _eid, gn, comps, gm in deck.rbe2:
        if set("123456") <= set(str(comps)):
            join([gn, *gm], element=False)
    for _eid, ga, gb, cna, cnb, _cma, _cmb in deck.rbar:
        if set("123456") <= set(str(cna or "") + str(cnb or "")):
            join((ga, gb), element=False)
    _, lab = connected_components(coo_matrix((np.ones(len(a)), (a, b)), shape=(n, n)), directed=False)
    return np.where(used, lab, -1)


def _edges(s, x, bins, last):
    """Per span strip: (s, x) of the last (or first) node in x; nan where the strip has no node."""
    out = np.full((len(bins) - 1, 2), np.nan)
    k = np.clip(np.digitize(s, bins) - 1, 0, len(bins) - 2)
    ok = (s >= bins[0] - 1e-9) & (s <= bins[-1] + 1e-9)
    for i in np.unique(k[ok]):
        j = np.where(ok & (k == i))[0]
        m = j[np.argmax(x[j]) if last else np.argmin(x[j])]
        out[i] = s[m], x[m]
    return out


def _pair(PA, PB, gam):
    """Hinge line between part A and the control part B, or None."""
    (sa, na), (sb, nb) = _plane(PA, gam), _plane(PB, gam)
    lo, hi = max(sa.min(), sb.min()), min(sa.max(), sb.max())
    span = np.ptp(sb)
    if span <= 0 or hi - lo < MIN_OVERLAP * span:
        return None
    n_st = int(np.clip(len(np.unique(np.round(sb / span, 3))) // 2, 3, 24))
    bins = np.linspace(lo, hi, n_st + 1)
    near = (sa >= lo) & (sa <= hi)
    if near.sum() < 4:
        return None
    side = 1 if np.median(PB[:, 0]) > np.median(PA[near, 0]) else -1
    m = 0.0
    for _ in range(4):                                       # sweep of the hinge line
        eb = _edges(sb, side * (PB[:, 0] - m * sb), bins, last=False)
        ok = np.isfinite(eb[:, 0])
        if ok.sum() < 3 or np.ptp(eb[ok, 0]) <= 0:
            return None
        dm = side * np.polyfit(eb[ok, 0], eb[ok, 1], 1)[0]
        m += dm
        if abs(dm) < 1e-6:
            break
    xa, xb = side * (PA[:, 0] - m * sa), side * (PB[:, 0] - m * sb)
    ea, eb = _edges(sa, xa, bins, last=True), _edges(sb, xb, bins, last=False)
    ok = np.isfinite(ea[:, 0]) & np.isfinite(eb[:, 0])
    if ok.sum() < max(3, 0.6 * n_st):
        return None
    cb = float(np.nanmedian(_edges(sb, xb, bins, True)[:, 1] - eb[:, 1]))
    ca = float(np.nanmedian(ea[:, 1] - _edges(sa, xa, bins, False)[:, 1]))
    gap = eb[ok, 1] - ea[ok, 1]
    if cb <= 0 or ca <= 0 or gap.max() > MAX_GAP * (ca + cb) or gap.min() < -MAX_LAP * cb:
        return None
    if abs(np.median(na[near]) - np.median(nb)) > 0.1 * (ca + cb):
        return None
    s = 0.5 * (bins[1:] + bins[:-1])[ok]
    mid = side * 0.5 * (ea[ok, 1] + eb[ok, 1])
    ends = [float(sb.min()), float(sb.max())]
    beyond = xa > np.median(side * mid)                      # wing nodes behind the hinge line, beside the flap
    for i, e in enumerate((float(sa.min()), float(sa.max()))):
        out = (sa < ends[0]) if i == 0 else (sa > ends[1])
        if abs(e - ends[i]) <= 0.05 * span and not (beyond & out).any():
            ends[i] = (min if i == 0 else max)(e, ends[i]) + (-0.05, 0.05)[i] * span
    return Region(gam, float(np.median(nb)), 0.5 * (ca + cb), float(m), s, mid, ends[0], ends[1], side, len(PB),
                  float(np.median(gap)))


def find_parts(extra, modal, mesh, tol: float = 0.15):
    """:class:`Parts` of the case, or None when no hinge line separates parts of its FE model."""
    fe = (extra or {}).get("nastran_fe")
    ids = getattr(modal, "node_ids", None)
    surfs = getattr(mesh, "surfaces", None) or []
    if fe is None or ids is None or not surfs:
        return None
    from .builder import panel_node_mask
    lab = element_parts(fe.deck, ids)
    X = np.asarray(modal.nodes, float)
    regions = []
    done = []
    for k, sf in enumerate(surfs):
        bm = mesh.surface_id == k
        if not bm.any():
            continue
        gam = float(np.median(mesh.gamma[bm]))
        if any(abs((gam - g + np.pi / 2) % np.pi - np.pi / 2) <= _PLANE for g in done):
            continue
        done.append(gam)
        on = np.zeros(len(X), bool)
        for j, sj in enumerate(surfs):
            b = mesh.surface_id == j
            if b.any() and abs((np.median(mesh.gamma[b]) - gam + np.pi / 2) % np.pi - np.pi / 2) <= _PLANE:
                on |= panel_node_mask(sj, X, tol)[0]
        parts = []
        for p in np.unique(lab[on & (lab >= 0)]):
            m = lab == p
            if m.sum() >= 4 and on[m].mean() >= 0.5:
                P = X[m & on]
                s, _ = _plane(P, gam)
                parts.append((np.ptp(s) * np.ptp(P[:, 0] - (np.polyfit(s, P[:, 0], 1)[0] if np.ptp(s) > 0 else 0) * s),
                              P))
        parts.sort(key=lambda t: t[0])
        for i, (_a, PB) in enumerate(parts):
            found = [r for _b, PA in parts[i + 1:] if (r := _pair(PA, PB, gam)) is not None]
            if found:
                regions.append(min(found, key=lambda r: abs(r.gap)))
    if not regions:
        return None
    node_label = _label(regions, X)
    boxes = _label(regions, 0.5 * (mesh.colloc + mesh.force_point), mesh.gamma)
    keep = [r for r in range(len(regions)) if (node_label == r + 1).sum() >= 4 and (boxes == r + 1).any()]
    if not keep:
        return None
    regions = [regions[r] for r in keep]
    node_label = _label(regions, X)
    if str(getattr(mesh, "symmetry", "none")) != "none":
        # full-span structure with half-span aerodynamics: the flap of the other half has no boxes, and its nodes must
        # not fall back into the spline of the wing (label -1: used by no spline)
        other = _label(regions, X * [1.0, -1.0, 1.0])
        for p in np.unique(lab[(lab >= 0) & (other > 0)]):
            m = lab == p
            if (other[m] > 0).mean() > 0.5 > (node_label[m] > 0).mean():
                node_label[m] = -1
    return Parts(regions, node_label)


def _hinge_fractions(reg, sf):
    """(chord fraction of the hinge line or None, its variation, span fractions of the part ends) on ``sf``."""
    r, t = np.asarray(sf.root_le, float), np.asarray(sf.tip_le, float)
    (sr, st), n = _plane(np.array([r, t]), reg.gam)
    if sr == st or abs(np.mean(n) - reg.n0) > reg.tol:
        return None, 0.0, []
    lo, hi = max(min(sr, st), reg.s0), min(max(sr, st), reg.s1)
    if hi <= lo:
        return None, 0.0, []
    s = np.linspace(lo, hi, 9)
    eta = (s - sr) / (st - sr)
    x = reg.slope * s + np.interp(s, reg.s, reg.mid)
    f = (x - r[0] - eta * (t[0] - r[0])) / (sf.root_chord + eta * (sf.tip_chord - sf.root_chord))
    if f.max() <= 0.02 or f.min() >= 0.98:
        return None, 0.0, []
    return float(f.mean()), float(np.ptp(f)), [float(e) for e in sorted((eta[0], eta[-1])) if 0.01 < e < 0.99]


def align_boxes(surfs, v, extra, modal, log=print):
    """Put a row of box edges on the hinge line of each part of the FE model (and on its ends): a box that lies on
    both sides of the hinge has one slope for two parts, and the flutter speed then depends on where the boxes
    happen to end.  Surfaces with explicit spacing and body plates are left alone."""
    from ..geometry import build_mesh
    from .auto_aero import aligned_spacing
    if (extra or {}).get("nastran_fe") is None or not surfs:
        return
    parts = find_parts(extra, modal, build_mesh(surfs, v.get("symmetry", "none")), float(v.get("spline_tol", 0.15)))
    for sf in surfs if parts is not None else ():
        if getattr(sf, "kind", None) == "body" or (sf.chord_spacing != "linear" and not sf.control_surfaces):
            continue
        chord, span = [], []
        for reg in parts.regions:
            f, var, ends = _hinge_fractions(reg, sf)
            if f is None:
                continue
            if var > 0.03:
                from .spline_guard import _notice
                _notice("CFG-SPLINE-005", f"the hinge line of the structure crosses the boxes of surface {sf.name} "
                        f"(its chord fraction changes by {var:.2f} along the span): give the wing and the flap as "
                        "two surfaces that meet at the hinge line, else the result depends on the mesh", log)
                continue
            chord.append(f)
            span += ends
        if chord:
            n = sf.nchord, sf.nspan
            sf.chord_spacing, sf.span_spacing = aligned_spacing(sf, chord, span)
            log(f"  {sf.name}: box edges on the hinge line of the structure (chord fraction "
                f"{', '.join(f'{c:.3f}' for c in chord)}), {n[0]} x {n[1]} -> {sf.nchord} x {sf.nspan} boxes "
                "(align_controls no: equal boxes)")


def split(parts, box_label, idx):
    """Boxes and nodes of the splines for one set of boxes: list of (label, box mask within the set, nodes).

    ``idx``: candidate nodes; a part with fewer than 4 of them is splined with the largest one."""
    labs, cnt = np.unique(box_label, return_counts=True)
    order = labs[np.argsort(-cnt)]
    nl = parts.node_label[idx]
    good = [r for r in order if (nl == r).sum() >= 4]
    if not good:
        return [(int(order[0]), np.ones(len(box_label), bool), idx)]
    out = []
    for i, r in enumerate(good):
        m = box_label == r
        if i == 0:
            m |= ~np.isin(box_label, good)
        out.append((int(r), m, idx[nl == r]))
    return out


def summary(parts, mesh, one_spline: bool) -> dict:
    """What a GUI shows of the parts: span, hinge position at mid span, nodes, gap and the distance from the hinge
    line to the nearest row of box edges in box chords (0: the rows are on it)."""
    rows = []
    C = np.asarray(mesh.corners, float)
    for r in parts.regions:
        sm = 0.5 * (r.s0 + r.s1)
        xh = float(r.slope * sm + np.interp(sm, r.s, r.mid))
        s = _plane(C.reshape(-1, 3), r.gam)[0].reshape(-1, 4)
        off = []
        for k in np.nonzero((s.min(1) <= sm) & (s.max(1) >= sm))[0]:
            for i, j in ((0, 1), (3, 2)):                       # leading and trailing edge of the box
                t = (sm - s[k, i]) / (s[k, j] - s[k, i]) if s[k, j] != s[k, i] else 0.5
                off.append(abs(C[k, i, 0] + t * (C[k, j, 0] - C[k, i, 0]) - xh) / float(mesh.chord[k]))
        rows.append({"nodes": int(r.nodes), "s0": float(r.s0), "s1": float(r.s1), "x": xh, "gap": float(r.gap),
                     "edge_off": float(min(off)) if off else None})
    return {"joined": bool(one_spline), "parts": rows}


def notice_text(parts, one_spline: bool) -> str:
    what = "; ".join(f"{r.nodes} nodes over span {r.s0:.3g} to {r.s1:.3g} m, gap {r.gap:.3g} m at x = "
                     f"{r.slope * r.s[0] + r.mid[0]:.3g} m" for r in parts.regions)
    n = len(parts.regions)
    head = (f"{n} part{'s' if n > 1 else ''} of the structure hang{'' if n > 1 else 's'} on the rest along a hinge "
            f"line ({what})")
    if one_spline:
        return (f"{head}; one spline over the hinge line was asked for (spline_parts joined): the slope there is "
                "smeared and the result depends on the mesh")
    return f"{head}: the boxes over each part follow the nodes of that part only; no action needed"
