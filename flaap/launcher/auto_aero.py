"""Aero panel model generated from a full-aircraft FE mesh: body, wing, tails and control surfaces.

The shell elements (quads / tris) are split into connected components; FE models of aircraft mesh every part
(fuselage, wing box, tail, each control surface) as its own skin, joined to the rest by RBEs / CBUSHes / hinge
springs only, so each component is one part.  Each component is classified by its principal axes:

* **body**: not flat and elongated along x, straddling y = 0 (fuselage).  Other parts lying inside the body's
  y-extent along its length (canopy / hatch skins, internal decks) are merged into it.  It becomes a flat
  horizontal plate (the classic DLM fuselage) at the wing-root height, out to the body half-width at the wing.
* **lifting part**: flat (thickness << chord).  Horizontal-ish (dihedral < 50 deg) parts span along y, the
  others (fins) along z.  A small part touching a bigger lifting part aft of its mid-chord, inside its span and
  in nearly the same plane, is a **control surface** of it: the planform of the parent is taken over parent +
  controls, the hinge chord fraction from the control's leading edge and the span range from its extent;
  a surface is split into trapezoids only where its planform kinks; a control surface is a hinge line and eta range
  inside one trapezoid, whose box edges are moved onto the hinge and the control ends (explicit spacing).
* Lifting parts are clipped where they enter the body (root at the body side / top); the role (wing, tail,
  canard, fin, ventral; a tail is flat (elevator) or V (ruddervator)) follows from size, dihedral and position.  With symmetry the y >= 0 half is
  used; a fin on y = 0 has no symmetric load and is left out (antisymmetric / none keep it).

Each resulting :class:`Surface` carries ``kind`` (role) and ``struct_nodes`` (node indices of its part and
controls, for per-surface splining).  Returns None when the mesh does not split into several parts (a single
wing): the caller then uses the plain spanwise-station planform.
"""
from __future__ import annotations

import numpy as np

FLAT = 0.30          # flat part: thickness / chord-wise extent below this
VERT_DEG = 50.0      # dihedral above this: span along z


def _components(n, elements):
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    r, c = [], []
    for k in ("quads", "tris"):
        for e in elements.get(k, ()) or ():
            e = list(e)
            for a, b in zip(e, e[1:] + e[:1]):
                r.append(int(a)); c.append(int(b))
    if not r:
        return None, None
    A = coo_matrix((np.ones(len(r)), (r, c)), shape=(n, n))
    _, lab = connected_components(A, directed=False)
    used = np.zeros(n, bool)
    used[r] = True
    lab = np.where(used, lab, -1)
    return lab, used


def _pid_split(idx, X, elements, nmin):
    """Split one part at a hinge: a control surface meshed in the same skin as its parent, joined only by the
    elements of one property (hinge fittings).  Each property id whose removal disconnects the part into a
    main piece and a smaller piece aft of it is a candidate; the pieces (node index arrays) are returned, the
    main piece first, or [idx] when there is no such hinge."""
    qp, tp = elements.get("quad_pid"), elements.get("tri_pid")
    if qp is None and tp is None:
        return [idx]
    from scipy.sparse import coo_matrix
    from scipy.sparse.csgraph import connected_components
    inp = np.zeros(len(X), bool)
    inp[idx] = True
    els, pids = [], []
    for k, pk in (("quads", qp), ("tris", tp)):
        if pk is None:
            continue
        for e, p in zip(elements.get(k, ()), pk):
            if inp[e[0]]:
                els.append(list(e)); pids.append(int(p))
    if len(els) < 8:
        return [idx]
    pids = np.asarray(pids)
    loc = {int(g): i for i, g in enumerate(idx)}
    n = len(idx)
    edges = [(loc[a], loc[b], j) for j, e in enumerate(els) for a, b in zip(e, e[1:] + e[:1])
             if a in loc and b in loc]
    ea = np.array([e[0] for e in edges]); eb = np.array([e[1] for e in edges]); ej = np.array([e[2] for e in edges])
    P = X[idx]
    xlo, xhi = P[:, 0].min(), P[:, 0].max()
    u, pk, cnt = np.unique(pids, return_inverse=True, return_counts=True)
    # property graph (two properties adjacent when their elements share a node): only a property whose removal
    # disconnects this small graph can disconnect the mesh, so the element-level test runs for those only
    ni = np.array([loc[g] for e in els for g in e if g in loc])
    pi = np.array([pk[j] for j, e in enumerate(els) for g in e if g in loc])
    B = coo_matrix((np.ones(len(ni)), (ni, pi)), shape=(n, len(u))).tocsr()
    G = ((B.T @ B) > 0).astype(np.int8).tocsr()
    cand = []
    for k in range(len(u)):
        if cnt[k] > 0.1 * len(els):                    # a hinge property is a small set of elements
            continue
        rest = np.r_[0:k, k + 1:len(u)]
        if len(rest) and connected_components(G[rest][:, rest], directed=False)[0] > 1:
            cand.append(k)
    best = None
    for k in cand:
        p = u[k]
        keep = pids[ej] != p
        A = coo_matrix((np.ones(keep.sum()), (ea[keep], eb[keep])), shape=(n, n))
        nc, lab = connected_components(A, directed=False)
        touched = np.zeros(n, bool)
        touched[ea[keep]] = True
        sizes = np.bincount(lab[touched], minlength=nc)
        big = [c_ for c_ in np.argsort(-sizes) if sizes[c_] >= nmin]
        if len(big) < 2:
            continue
        main = big[0]
        pieces = []
        for c_ in big[1:]:
            q = P[(lab == c_) & touched]
            if q[:, 0].mean() > P[(lab == main) & touched][:, 0].mean() and np.ptp(q[:, 0]) < 0.6 * (xhi - xlo):
                pieces.append(c_)
        if pieces and (best is None or len(pieces) > len(best[1])):
            best = (lab, pieces, touched, main)
    if best is None:
        return [idx]
    lab, pieces, touched, main = best
    out = [idx[~np.isin(lab, pieces) | ~touched]]
    out += [idx[(lab == c_) & touched] for c_ in pieces]
    return out


def _axes(P):
    """Principal axes (rows, largest extent first) and the extents along them."""
    Q = P - P.mean(0)
    _, _, vt = np.linalg.svd(Q, full_matrices=False)
    ext = np.ptp(Q @ vt.T, axis=0)
    o = np.argsort(-ext)
    return vt[o], ext[o]


def _dp(y, cols, tol, fixed=()):
    from .builder import _dp_breaks
    keep = sorted({0, len(y) - 1} | {int(i) for i in fixed})
    out = set(keep)
    for a, b in zip(keep[:-1], keep[1:]):
        if b - a > 1:
            out.update(a + i for i in _dp_breaks(y[a:b + 1], [c[a:b + 1] for c in cols], tol))
    return sorted(out)


def _merge_short(brk, ys, minlen, fixed=()):
    """Drop breaks so that no piece is shorter than ``minlen`` (breaks in ``fixed`` and the ends stay)."""
    brk = list(brk)
    keep = {brk[0], brk[-1], *fixed}
    while len(brk) > 2:
        L = np.diff(ys[brk])
        k = int(np.argmin(L))
        if L[k] >= minlen:
            break
        cand = [b for b in (brk[k], brk[k + 1]) if b not in keep]
        if not cand:                                  # both ends fixed: try the next shortest
            L[k] = np.inf
            rest = [i for i in np.argsort(L) if np.isfinite(L[i]) and L[i] < minlen
                    and any(b not in keep for b in (brk[i], brk[i + 1]))]
            if not rest:
                break
            k = int(rest[0])
            cand = [b for b in (brk[k], brk[k + 1]) if b not in keep]
        # remove the break whose removal leaves the shorter merged piece
        def merged(b):
            i = brk.index(b)
            return ys[brk[min(i + 1, len(brk) - 1)]] - ys[brk[max(i - 1, 0)]]
        brk.remove(min(cand, key=merged))
    return brk


class _Part:
    def __init__(self, idx, X, kind):
        self.idx = idx
        self.P = X[idx]
        self.kind = kind            # 'body' | 'lift'
        self.controls = []
        self.lo, self.hi = self.P.min(0), self.P.max(0)


def _stations(P, a, o, s0, s1, ns, extra=()):
    """Leading / trailing edge and off-span coordinate at spanwise stations.  ``P`` is one point array or a list
    of parts (parent first, then its controls): at each station every part whose span range covers it gives
    its nodes from a band widened until it has some, so a coarse parent mesh next to a finer control mesh
    does not leave stations seen by the control only."""
    parts = [np.asarray(q, float) for q in (P if isinstance(P, (list, tuple)) else [P])]
    ys = np.linspace(s0, s1, ns + 1)
    ds = (s1 - s0) / ns
    add = [e for e in extra if s0 + 0.3 * ds < e < s1 - 0.3 * ds and np.min(np.abs(ys - e)) > 0.3 * ds]
    ys = np.sort(np.r_[ys, add]) if add else ys
    h = 0.5 * ds
    le, te, oo = (np.full(len(ys), np.nan) for _ in range(3))
    ok = np.zeros(len(ys), bool)
    rng = [(q[:, a].min(), q[:, a].max()) for q in parts]
    for i, yk in enumerate(ys):
        got, main = [], None
        for k, q in enumerate(parts):
            lo, hi = rng[k]
            if k and not (lo - 0.25 * h <= yk <= hi + 0.25 * h):
                continue
            hk = h
            for _ in range(6):
                sel = np.abs(q[:, a] - yk) <= hk * (1 + 1e-9)
                if sel.any() or not (lo - hk <= yk <= hi + hk):
                    break
                hk *= 1.5
            if sel.any():
                got.append(q[sel])
                if k == 0:
                    main = q[sel]
        if got:
            g = np.vstack(got)
            le[i], te[i], ok[i] = g[:, 0].min(), g[:, 0].max(), True
            oo[i] = np.median((main if main is not None else g)[:, o])
    if ok.sum() < 2:
        return None
    for c in (le, te, oo):
        c[~ok] = np.interp(ys[~ok], ys[ok], c[ok])
    return ys, le, te, oo


BOX_PER_WAVE = 0.08  # box chord <= 0.08 x shortest wavelength 2 pi b / kmax (about 12 boxes per wavelength)
BOX_AR = 2.0         # target box aspect ratio width / chord with automatic sizing (rule of thumb: at most 3)
BOX_AR_MAX = 3.0     # ... and no box wider than 3 x its chord (the tip boxes of a tapered piece)


def box_size(mean_chord, kmax=2.0, bref=None):
    """Target box chord of the automatic panel sizing: ``BOX_PER_WAVE`` x the shortest wavelength 2 pi b / kmax
    (b = ``bref`` or half the wing mean chord), kept between 1/25 and 1/6 of the wing mean chord."""
    b = float(bref) if bref else 0.5 * float(mean_chord)
    dx = BOX_PER_WAVE * 2.0 * np.pi * b / max(float(kmax or 2.0), 1e-6)
    return float(np.clip(dx, mean_chord / 25.0, mean_chord / 6.0))


def decompose(nodes, elements, symmetry="none", nchord=None, nspan=None, log=None, kmax=2.0, bref=None):
    """Split a shell FE mesh into body / lifting / control parts and return their aero Surfaces.

    ``nchord`` / ``nspan`` (boxes of the wing; the other parts follow its box size) are optional: when not given
    the boxes are sized from the wing chord, ``kmax`` and ``bref`` (:func:`box_size`, aspect ratio ``BOX_AR``),
    so a large aircraft is not panelled with the 8 x 12 boxes of a small wing.
    """
    from ..geometry import ControlSurface, Surface
    X = np.asarray(nodes, float)
    if X.ndim != 2 or X.shape[0] < 8 or not elements:
        return None
    lab, used = _components(len(X), elements)
    if lab is None:
        return None
    say = log or (lambda *_a, **_k: None)
    sym = str(symmetry or "none") != "none"
    L = float(np.ptp(X[used], axis=0).max())
    cnt = np.bincount(lab[used])
    nmin = max(12, int(0.003 * used.sum()))
    comps = [np.where(lab == c)[0] for c in np.argsort(-cnt) if cnt[c] >= nmin]
    if len(comps) < 2:
        return None
    tol_y = 0.02 * L

    # ---- classify
    bodies, flats, other = [], [], []
    for idx in comps:
        P = X[idx]
        straddle = P[:, 1].min() < -tol_y and P[:, 1].max() > tol_y
        Ph = P[P[:, 1] >= 0] if straddle else P            # half of a symmetric part
        V, e = _axes(Ph if len(Ph) >= 8 else P)
        # flat: thin against the chord-wise extent, or a slender spanwise part (control surface wedge)
        flat = e[2] < FLAT * e[1] or (e[2] < 0.12 * e[0] and abs(V[0, 0]) < 0.8)
        if e[2] >= FLAT * e[1] and abs(V[0, 0]) > 0.8 and e[0] > 2.5 * e[1] and straddle:
            flat = False
            bodies.append(idx)
        elif flat:
            flats.append((idx, V[2], straddle))
        else:
            other.append(idx)
    body = None
    if bodies:
        body = _Part(bodies[0], X, "body")
        merged = []
        for lst in (bodies[1:], other, [f[0] for f in flats]):
            for idx in lst:
                P = X[idx]
                if any(idx is f[0] for f in flats):
                    nrm = next(f[1] for f in flats if f[0] is idx)
                    if abs(nrm[1]) > 0.8:                       # fin on the centreline: not a body part
                        continue
                yb = 1.05 * max(abs(body.lo[1]), abs(body.hi[1]))
                if (np.abs(P[:, 1]).max() <= yb and P[:, 0].min() >= body.lo[0] - 0.02 * L
                        and P[:, 0].max() <= body.hi[0] + 0.02 * L):
                    merged.append(idx)
        if merged:
            body = _Part(np.concatenate([body.idx] + merged), X, "body")
            flats = [f for f in flats if not any(f[0] is m for m in merged)]
            other = [o for o in other if not any(o is m for m in merged)]
        say(f"  auto aero: body = {len(body.idx)} nodes, x {body.lo[0]:.4g}..{body.hi[0]:.4g}, "
            f"half-width {max(abs(body.lo[1]), abs(body.hi[1])):.4g}"
            + (f" ({len(merged)} attached skin part(s) merged)" if merged else ""))
    for idx in other:
        P = X[idx]
        say(f"  auto aero: part of {len(idx)} nodes at x {P[:, 0].mean():.4g}, y {P[:, 1].mean():.4g}, "
            f"z {P[:, 2].mean():.4g} is neither flat nor a fuselage: left out of the aero model")

    # ---- control surfaces meshed in the same skin as their parent, joined by hinge-fitting elements only
    split = []
    hinged = np.zeros(len(X), bool)                     # nodes of pieces split off at a hinge property
    for idx, nrm, straddle in flats:
        parts = _pid_split(idx, X, elements, nmin)
        split.append((parts[0], nrm, straddle))
        for q in parts[1:]:
            Q = X[q]
            hinged[q] = True
            split.append((q, nrm, Q[:, 1].min() < -tol_y and Q[:, 1].max() > tol_y))
            say(f"  auto aero: hinge found by property id: part of {len(q)} nodes at x {Q[:, 0].mean():.4g}, "
                f"y {Q[:, 1].mean():.4g}, z {Q[:, 2].mean():.4g} split off its parent")
    flats = split

    # ---- lifting items (halves) with span axis
    items = []
    for idx, nrm, straddle in flats:
        P = X[idx]
        vert = np.degrees(np.arctan2(abs(nrm[1]), abs(nrm[2]))) > VERT_DEG
        if vert:
            if sym and abs(P[:, 1].mean()) < tol_y and P[:, 1].max() - P[:, 1].min() < 0.1 * np.ptp(P[:, 2]) + tol_y:
                say(f"  auto aero: vertical part on y = 0 (x {P[:, 0].mean():.4g}, z {P[:, 2].mean():.4g}) "
                    f"left out: no load in a symmetric half model")
                continue
            if sym and P[:, 1].max() <= tol_y:
                continue
            it = _Part(idx, X, "lift"); it.a, it.o = 2, 1; items.append(it)
            continue
        if sym:
            keep = idx[X[idx, 1] >= -1e-9 * L]
            if X[idx, 1].max() <= tol_y or len(keep) < 8:
                continue                                     # mirror image of a y > 0 part
            it = _Part(keep, X, "lift"); it.a, it.o = 1, 2; items.append(it)
        elif straddle and body is not None:
            for k in (X[idx, 1] >= 0, X[idx, 1] <= 0):
                it = _Part(idx[k], X, "lift"); it.a, it.o = 1, 2; it.left = not k[np.argmax(X[idx, 1])]
                items.append(it)
        else:
            it = _Part(idx, X, "lift"); it.a, it.o = 1, 2
            it.left = (not straddle) and P[:, 1].mean() < -tol_y      # separate left-hand part
            items.append(it)
    if not items:
        return None

    # ---- control surfaces: small part touching a bigger one, aft of its mid-chord, same plane
    from scipy.spatial import cKDTree
    items.sort(key=lambda it: -len(it.idx))
    trees = {}
    ctrl_of = {}
    for j in range(len(items) - 1, 0, -1):
        C = items[j]
        for i in range(j):
            Pp = items[i]
            if Pp.a != C.a or i in ctrl_of:
                continue
            a = Pp.a
            ext = Pp.hi[a] - Pp.lo[a]
            if C.lo[a] < Pp.lo[a] - 0.02 * ext or C.hi[a] > Pp.hi[a] + 0.02 * ext:
                continue
            band = Pp.P[(Pp.P[:, a] >= C.lo[a]) & (Pp.P[:, a] <= C.hi[a])]
            if len(band) < 4:
                continue
            le, te = band[:, 0].min(), band[:, 0].max()
            chord = max(te - le, 1e-9)
            if C.P[:, 0].mean() < le + 0.5 * chord or np.ptp(C.P[:, 0]) > 0.7 * chord:
                continue
            Vc, _ = _axes(C.P)
            Vp, _ = _axes(band)
            if abs(Vc[2] @ Vp[2]) < np.cos(np.radians(30)):
                continue
            if i not in trees:
                trees[i] = cKDTree(Pp.P)
            # a piece split off at a hinge property is separated from its parent by the fitting elements
            gap = 0.2 if hinged[C.idx].all() else 0.05
            if trees[i].query(C.P, k=1)[0].min() > gap * chord:
                continue
            ctrl_of[j] = i
            Pp.controls.append(C)
            break
    for j in sorted(ctrl_of, reverse=True):
        items.pop(j)

    # ---- body plate width / height
    wing = max(items, key=lambda it: (it.a == 1, not getattr(it, "left", False),
                                      (it.hi[1] - it.lo[1]) * np.ptp(it.P[:, 0])))
    # left-hand item -> its mirror image on the right (same role, wing spacing for the wing)
    rights = [it for it in items if not getattr(it, "left", False)]
    for it in items:
        it.mirror = None
        if getattr(it, "left", False) and rights:
            cm = it.P.mean(0) * (1, -1, 1)
            d = [np.linalg.norm(r.P.mean(0) - cm) for r in rights]
            k = int(np.argmin(d))
            if d[k] < 0.05 * L:
                it.mirror = rights[k]
    zplate = w_plate = None
    if body is not None:
        B = body.P
        xr = (wing.lo[0], wing.hi[0])
        inb = B[(B[:, 0] >= xr[0]) & (B[:, 0] <= xr[1])]
        w_plate = float(np.abs(inb[:, 1]).max()) if len(inb) else float(np.abs(B[:, 1]).max())
        root = wing.P[np.abs(np.abs(wing.P[:, 1]) - w_plate) <= 0.05 * max(w_plate, tol_y)]
        zplate = float(np.median(root[:, 2])) if len(root) and xr[0] < body.hi[0] and xr[1] > body.lo[0] \
            else float(np.median(B[:, 2]))

    wing_span = max(wing.hi[1] - max(wing.lo[1], w_plate or 0.0), 1e-9) if wing.a == 1 else np.ptp(wing.P[:, 2])
    # automatic box size from the wing mean chord (stations over wing + controls)
    wst = _stations([wing.P] + [c.P for c in wing.controls], wing.a, wing.o,
                    float(max(wing.lo[wing.a], w_plate or -np.inf) if wing.a == 1 else wing.lo[wing.a]),
                    float(wing.hi[wing.a]), 20)
    c_mean = float(np.mean(wst[2] - wst[1])) if wst is not None else float(np.ptp(wing.P[:, 0]))
    dx = box_size(c_mean, kmax, bref)
    auto_c, auto_s = nchord is None, nspan is None
    nc = int(nchord) if not auto_c else int(np.clip(np.ceil(c_mean / dx), 4, 40))
    nsp = int(nspan) if not auto_s else int(np.clip(np.ceil(wing_span / (BOX_AR * c_mean / nc)), 4, 80))
    box_w = wing_span / nsp
    if auto_c or auto_s:
        say(f"  auto aero: box size from the wing mean chord {c_mean:.4g} m, kmax {float(kmax or 2.0):g}"
            f"{'' if not bref else f', bref {float(bref):g}'}: box chord <= {dx:.4g} m "
            f"({BOX_PER_WAVE:g} x 2 pi b / kmax), width about {BOX_AR:g} x chord -> wing {nc} x {nsp} boxes "
            f"(give nchord / nspan to override)")

    # ---- roles
    xw = wing.P[:, 0].mean()
    zw = np.median(wing.P[:, 2])
    roles = {}
    for it in items:
        if it is wing or it.mirror is wing:
            r = "wing"
        elif it.a == 2:
            r = "ventral" if (body is not None and it.P[:, 2].mean() < np.median(body.P[:, 2])) or \
                (body is None and it.P[:, 2].mean() < zw) else "fin"
        else:
            V, _ = _axes(it.P)
            dih = np.degrees(np.arctan2(abs(V[2][1]), abs(V[2][2])))
            it.sub = "htail" if dih < 20 else "vtail"            # flat or V tail: elevator / ruddervator
            r = "canard" if it.P[:, 0].mean() < xw else "tail"
        if getattr(it, "left", False):
            r += "_l"
        roles[id(it)] = r

    def lift_surfaces(it, base):
        a, o = it.a, it.o
        P = np.vstack([it.P] + [c.P for c in it.controls])
        s0, s1 = float(P[:, a].min()), float(P[:, a].max())
        if body is not None and it.lo[0] < body.hi[0] and it.hi[0] > body.lo[0]:
            B = body.P
            inb = B[(B[:, 0] >= it.lo[0]) & (B[:, 0] <= it.hi[0])]
            if len(inb):
                if a == 1:
                    w = max(float(np.abs(inb[:, 1]).max()), w_plate or 0.0)
                    if not getattr(it, "left", False) and s0 < w < s1:
                        s0 = w
                    if getattr(it, "left", False) and s0 < -w < s1:
                        s1 = -w
                else:
                    near = inb[np.abs(inb[:, 1] - it.P[:, 1].mean()) <= 0.25 * np.ptp(B[:, 1]) + tol_y]
                    if len(near):
                        if it.P[:, 2].mean() >= np.median(B[:, 2]):
                            zt = float(near[:, 2].max())
                            if s0 < zt < s1:
                                s0 = zt
                        else:
                            zb = float(near[:, 2].min())
                            if s0 < zb < s1:
                                s1 = zb
        if s1 - s0 <= 1e-9:
            return []
        raw = sorted(float(np.clip(e, s0, s1)) for c in it.controls for e in (c.lo[a], c.hi[a]))
        edges = []                                   # neighbouring control edges (hinge gap) -> one break
        for e in raw:
            if edges and e - edges[-1][-1] < 0.25 * box_w:
                edges[-1].append(e)
            else:
                edges.append([e])
        edges = [float(np.mean(g)) for g in edges]
        ns = int(np.clip(round((s1 - s0) / (0.02 * L) + 1), 8, 60))
        st = _stations([it.P] + [c.P for c in it.controls], a, o, s0, s1, ns, edges)
        if st is None:
            return []
        ys, le, te, oo = st
        chord = te - le
        if float(chord.max()) <= 1e-3 * (s1 - s0):
            return []
        chord = np.maximum(chord, 0.02 * float(chord.max()))
        te = le + chord
        # Pieces only where the planform really kinks (leading / trailing edge or dihedral): a control surface
        # does not split its parent, it is a hinge line + eta range inside one piece, and the box edges of the
        # piece are aligned to its hinge and span ends (explicit spacing, see aligned_spacing).
        brk = _dp(ys, (le, te, oo), 0.04 * float(np.mean(chord)))
        span = s1 - s0
        brk = _merge_short(brk, ys, max(1.5 * box_w, 0.2 * span))
        nsurf = nsp if (it is wing or it.mirror is wing) else max(2, int(round(span / box_w)))
        out = []
        cnames = _control_names(it, roles[id(it)])
        for k, (ia, ib) in enumerate(zip(brk[:-1], brk[1:])):
            n = max(1, int(round(nsurf * (ys[ib] - ys[ia]) / span))) if len(brk) > 2 else nsurf
            ncp = nc
            if auto_c:                               # every piece: box chord <= dx at its longest chord
                ncp = int(np.clip(np.ceil(max(chord[ia], chord[ib]) / dx), 4, 40))
            if auto_s:          # box width about BOX_AR x the mean box chord, and <= BOX_AR_MAX x the tip box chord
                bc = 0.5 * (chord[ia] + chord[ib]) / ncp
                bmin = min(chord[ia], chord[ib]) / ncp
                lp = float(np.hypot(ys[ib] - ys[ia], oo[ib] - oo[ia]))      # true span (dihedral / V-tail)
                n = int(np.clip(max(np.ceil(lp / (BOX_AR * bc)), np.ceil(lp / (BOX_AR_MAX * bmin))), 1, 120))
            pt = lambda i: ((float(le[i]), float(ys[i]), float(oo[i])) if a == 1
                            else (float(le[i]), float(oo[i]), float(ys[i])))
            sf = Surface(base if len(brk) == 2 else f"{base}{k + 1}", pt(ia), float(chord[ia]), pt(ib),
                         float(chord[ib]), nchord=ncp, nspan=n)
            ya, yb = ys[ia], ys[ib]
            for c, cn in zip(it.controls, cnames):
                ca, cb = max(c.lo[a], ya), min(c.hi[a], yb)
                if cb - ca < 0.1 * min(yb - ya, c.hi[a] - c.lo[a]):
                    continue
                m = (ys >= ca - 1e-12) & (ys <= cb + 1e-12)
                hx = []
                for yk in ys[m]:
                    q = c.P[np.abs(c.P[:, a] - yk) <= 0.5 * (s1 - s0) / ns]
                    if len(q):
                        hx.append((q[:, 0].min() - le[ys == yk][0]) / chord[ys == yk][0])
                hinge = float(np.clip(np.mean(hx) if hx else 0.75, 0.3, 0.98))
                e0, e1 = (ca - ya) / (yb - ya), (cb - ya) / (yb - ya)
                sf.control_surfaces.append(ControlSurface(cn, round(hinge, 4),
                                                          (round(float(max(e0, 0.0)), 4), round(float(min(e1, 1.0)), 4))))
            sf.chord_spacing, sf.span_spacing = aligned_spacing(sf)
            mg = 0.1 * (yb - ya)
            sel = (P[:, a] >= ya - mg) & (P[:, a] <= yb + mg)
            allidx = np.concatenate([it.idx] + [c.idx for c in it.controls])
            sf.kind = roles[id(it)].replace("_l", "")
            sf.struct_nodes = allidx[sel]
            # nodes of each control part: its boxes get their own spline (a spline across the hinge would
            # smear the control rotation over the main surface)
            sf.control_nodes = {cs.name: c.idx for c, cn in zip(it.controls, cnames)
                                for cs in sf.control_surfaces if cs.name == cn}
            out.append(sf)
        return out

    lifts, used_names = [], {}
    order = sorted(items, key=lambda it: ({"wing": 0, "wing_l": 0}.get(roles[id(it)], 1), it.P[:, 0].mean(),
                                          bool(getattr(it, "left", False))))
    for it in order:
        r = roles[id(it)]
        used_names[r] = used_names.get(r, 0) + 1
        base = r if used_names[r] == 1 else f"{r}{used_names[r]}"
        lifts.extend(lift_surfaces(it, base))
    wroot = [sf for sf in lifts if sf.kind == "wing" and abs(abs(sf.root_le[1]) - (w_plate or 0.0)) < 1e-6]
    if body is not None and wroot and wing.lo[0] < body.hi[0] and wing.hi[0] > body.lo[0]:
        zplate = float(wroot[0].root_le[2])           # body plate continues the wing root plane

    surfs = []
    if body is not None:
        B = body.P
        if sym:
            Bp = B[B[:, 1] >= -1e-9 * L]
            s0, s1 = 0.0, w_plate
        else:
            Bp, s0, s1 = B, -w_plate, w_plate
        st = _stations(np.c_[Bp[:, 0], Bp[:, 1], np.full(len(Bp), zplate)], 1, 2, s0, s1,
                       int(np.clip(round((s1 - s0) / (0.01 * L)), 4, 20)))
        if st is not None and s1 - s0 > 1e-9:
            ys, le, te, _ = st
            chord = np.maximum(te - le, 0.02 * float((te - le).max()))
            brk = _dp(ys, (le, le + chord), 0.03 * float(np.mean(chord)))
            if auto_c:
                ncb = int(np.clip(np.ceil(float(chord.max()) / dx), 4, 100))
            else:
                hc = float(np.mean(np.ptp(wing.P[:, 0]))) / nc
                ncb = int(np.clip(round(float(np.mean(chord)) / max(hc, 1e-9)), 4, 30))
            for k, (ia, ib) in enumerate(zip(brk[:-1], brk[1:])):
                n = max(2, int(round((ys[ib] - ys[ia]) / box_w)))
                if auto_s:
                    bc = 0.5 * (chord[ia] + chord[ib]) / ncb
                    n = int(np.clip(np.ceil((ys[ib] - ys[ia]) / (BOX_AR * bc)), 1, 40))
                sf = Surface("body" if len(brk) == 2 else f"body{k + 1}", (float(le[ia]), float(ys[ia]), zplate),
                             float(chord[ia]), (float(le[ib]), float(ys[ib]), zplate), float(chord[ib]),
                             nchord=ncb, nspan=n)
                sf.kind = "body"
                sf.struct_nodes = body.idx[X[body.idx, 1] >= -1e-9 * L] if sym else body.idx
                surfs.append(sf)
    surfs = surfs + lifts
    if not surfs:
        return None
    for it in order:
        if it.controls:
            say(f"  auto aero: {roles[id(it)]}: {len(it.controls)} control surface part(s) found: "
                + ", ".join(_control_names(it, roles[id(it)])))
    return surfs


def _snap(n, targets, lo=0.0, hi=1.0):
    """About ``n`` divisions of [lo, hi] with the interior ``targets`` as division points: each interval between
    consecutive targets is split into equal boxes of about (hi - lo) / n, so no box next to a hinge line is
    stretched or squeezed (moving the nearest equal point onto the target gave 1.4x / 0.6x boxes)."""
    t0 = sorted(float(x) for x in targets if lo + 1e-6 < x < hi - 1e-6)
    if not t0:
        return None
    d = (hi - lo) / n
    t = []                                            # targets closer than half a division -> their mean
    for grp in _clusters(t0, 0.5 * d):
        t.append(round(float(np.mean(grp)), 6))
    t = [x for x in t if lo + 0.25 * d < x < hi - 0.25 * d]
    if not t:
        return None
    edges = [lo] + t + [hi]
    out = [lo]
    for a, b in zip(edges[:-1], edges[1:]):
        m = max(1, int(round((b - a) / d)))
        out += [float(v) for v in np.linspace(a, b, m + 1)[1:]]
    return [round(v, 9) for v in out]


def _clusters(vals, gap):
    out = []
    for v in sorted(vals):
        if out and v - out[-1][-1] < gap:
            out[-1].append(v)
        else:
            out.append([v])
    return out


def aligned_spacing(sf, chord=(), span=()):
    """Explicit (chord_spacing, span_spacing) of a Surface so that every control's hinge line and eta ends lie on
    box edges ("linear" where there is nothing to align). nchord / nspan are updated to the division counts.
    ``chord`` / ``span``: further chord and span fractions to put on box edges."""
    cs = list(sf.control_surfaces or [])
    ch = _snap(int(sf.nchord), [c.hinge for c in cs] + list(chord))
    sp = _snap(int(sf.nspan), [e for c in cs for e in c.eta] + list(span))
    if ch is not None:
        sf.nchord = len(ch) - 1
    if sp is not None:
        sf.nspan = len(sp) - 1
        sf.span_lines = [e for c in cs for e in c.eta] + list(span)       # wake_align keeps box edges there
    return (ch if ch is not None else "linear"), (sp if sp is not None else "linear")


def _control_names(it, role):
    """Control names from the parent role, inboard to outboard (wing: flap1.., outermost aileron)."""
    a = it.a
    cs = sorted(it.controls, key=lambda c: abs(c.P[:, a].mean()))
    it.controls[:] = cs
    r = role.replace("_l", "")
    sfx = "_l" if role.endswith("_l") else ""
    n = len(cs)
    if r == "wing":
        names = ([f"flap{i + 1}" for i in range(n - 1)] if n > 2 else (["flap"] if n == 2 else [])) + ["aileron"]
    else:
        if r == "tail":
            r = getattr(it, "sub", "vtail")
        base = {"htail": "elevator", "vtail": "ruddervator", "fin": "rudder", "ventral": "ventral_rudder",
                "canard": "canard_flap"}.get(r, f"{r}_ctrl")
        names = [base] if n == 1 else [f"{base}{i + 1}" for i in range(n)]
    return [nm + sfx for nm in names[:n]]


AUTO_SUPERSONIC = "zona7"


def auto_method_for_mach(mach: float) -> str:
    """Flat lifting-surface method of ``aero_method auto`` by Mach number (the builder makes it ``zona6`` below Mach 1
    when there are bodies; the methods from Mach 1 up take the bodies themselves): ``dlm`` for M < 1, ``sonic`` (the same panels with the M -> 1 limit of the
    influence functions) for M = 1 exactly, ``zona7`` (supersonic constant-pressure panels) for M > 1."""
    m = float(mach)
    if m > 1.0:
        return AUTO_SUPERSONIC
    if m == 1.0:
        return "sonic"
    return "dlm"


def auto_method_note(mach: float) -> str:
    if float(mach) == 1.0:
        return ("aero_method auto -> sonic (M = 1 exactly: constant-pressure panels with the sonic limit of the linear "
                "theory, no shocks and no thickness; for a thick wing of large aspect ratio use aero_method tsd "
                "with tsd_flux_scheme eo at Mach 0.95 to 0.99)")
    return (f"aero_method auto -> zona7 (M = {float(mach):g} > 1: supersonic constant-pressure panels, with the "
            "bodies when there are any; set aero_method dlm / machbox / piston / zona7 explicitly to override)")
