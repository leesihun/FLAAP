"""Supersonic aero panels of a Nastran deck: CAERO5 / PAERO5 (piston theory) and CAERO3 / PAERO3 (Mach box).

The formats are those of the MSC Nastran Quick Reference Guide (entries CAERO3, CAERO5, PAERO3, PAERO5).
:func:`flaap.io.nastran_aero.read_aero_deck` calls the readers below when the aerodynamic method can use the card:

* ``aero_method piston``: every CAERO5 becomes one FLAAP surface of NSPAN strips with :data:`STRIP_BOXES` boxes along
  the chord.  A spline that names strip EID + j drives all boxes of that strip.  Thickness comes from the integrals
  of NTHICK > 0 or from the section LXIS / LTAUS of the PAERO5 (:func:`section_integrals`), the mean incidence from
  LALPHA, the leading-edge sweep from the corners, and NTHRY gives ``piston_coefficients``.
* ``aero_method machbox`` / ``zona7`` / ``sonic`` / ``auto`` (Mach 1 and above): every CAERO3 becomes one FLAAP
  surface, or several across the span when PAERO3 gives a cranked edge.  The AEFACT points of LISTW are only the
  interpolation points of the Nastran Mach-box method: a spline that names point EID + i drives the boxes that lie
  nearest to that point.

Control surfaces: CAOC > 0 of the PAERO5 puts a box edge on the hinge of a strip, and SPLINE3 COMP 6 turns the boxes
behind it.  NCTRL 1 / 2 of the PAERO3 cuts the panel at the hinge line and at the side edges; the boxes behind the hinge
follow only the points of LISTC1 / LISTC2, which are numbered after those of LISTW.

SPLINE3 on a CAERO3 gives the normal displacement of single points; a surface spline through the points of the wing or
of the control carries it to the boxes (:func:`flaap.io.nastran_aero.point_spline_modes`).
"""
from __future__ import annotations

import numpy as np

STRIP_BOXES = 8                     # chordwise boxes of a CAERO5 strip (rigid chord in Nastran)
NTHRY_COEFFICIENTS = {0: "piston", 1: "van_dyke", 2: "van_dyke_sweep"}


def box_ids(box_index: dict, bid) -> list:
    """FLAAP boxes of one Nastran box / strip / point id (one box of a CAERO1, a list for CAERO3 / CAERO5)."""
    b = box_index[bid]
    return list(b) if isinstance(b, (list, tuple, np.ndarray)) else [b]


def _corners(card, d, frames):
    from .nastran import _f
    from .nastran_aero import AeroDeckError, _i
    eid, cp = _i(d[0]), _i(d[2])
    if cp not in frames:
        raise AeroDeckError(f"{card} {eid}: CP {cp} not defined")
    fr = frames[cp]
    p1 = np.asarray(fr.to_basic([_f(x) for x in d[8:11]]), float)
    p4 = np.asarray(fr.to_basic([_f(x) for x in d[12:15]]), float)
    c12, c43 = _f(d[11]), _f(d[15])
    if min(c12, c43) < 0.0 or max(c12, c43) <= 0.0:
        raise AeroDeckError(f"{card} {eid}: X12 {c12:g} and X43 {c43:g} must not be negative or both zero")
    if np.hypot(p4[1] - p1[1], p4[2] - p1[2]) <= 0.0:
        raise AeroDeckError(f"{card} {eid}: points 1 and 4 have no distance across the flow")
    return eid, p1, c12, p4, c43


def _list(aefact, sid, what):
    from .nastran_aero import AeroDeckError
    if sid not in aefact:
        raise AeroDeckError(f"{what} AEFACT {sid} not found")
    return [float(x) for x in aefact[sid]]


# ------------------------------------------------------------------------------------------------ CAERO5
def section_integrals(xm: float, xh: float, tm: float, th: float, tt: float, start: float = 0.0) -> np.ndarray:
    """``I1 .. I6`` of the PAERO5 section: half-thickness from 0 at the leading edge to ``tm / 2`` at ``xm`` (parabola
    with zero slope there), straight to ``th / 2`` at ``xh`` and to ``tt / 2`` at the trailing edge (all / chord).
    ``I1, I2, I3 = int g xi^n``, ``I4, I5, I6 = int g^2 xi^n`` (n = 0, 1, 2) with ``g`` = half-thickness slope.
    With ``start`` = hinge / chord the integrals begin there: ``J1 .. J6`` of a control surface."""
    t, w = np.polynomial.legendre.leggauss(6)
    out = np.zeros(6)
    for a, b, g in ((0.0, xm, lambda s: tm / xm * (1.0 - s / xm)),
                    (xm, xh, lambda s: np.full_like(s, 0.5 * (th - tm) / (xh - xm))),
                    (xh, 1.0, lambda s: np.full_like(s, 0.5 * (tt - th) / (1.0 - xh)))):
        a = max(a, start)
        if b - a <= 1e-9:
            continue
        s, ws = a + 0.5 * (b - a) * (t + 1.0), 0.5 * (b - a) * w
        gs = g(s)
        out += [np.sum(ws * gs * s ** n) for n in range(3)] + [np.sum(ws * gs * gs * s ** n) for n in range(3)]
    return out


def box_means(moments, n: int, a: float = 0.0, b: float = 1.0) -> np.ndarray:
    """Means over ``n`` equal chordwise boxes of the quadratic whose moments ``int f xi^m`` (m = 0, 1, 2) over
    ``a`` .. ``b`` are ``moments``: a rigid chord sees the pressure factor through these three moments only (a chord
    with a control surface through those of the part before and of the part behind the hinge)."""
    H = np.array([[1.0 / (i + j + 1) for j in range(3)] for i in range(3)])
    m0, m1, m2 = np.asarray(moments, float)
    w = b - a                                               # moments in s = (xi - a) / w over 0 .. 1
    c = np.linalg.solve(H, [m0 / w, (m1 - a * m0) / w ** 2, (m2 - 2.0 * a * m1 + a * a * m0) / w ** 3])
    e = np.linspace(0.0, 1.0, n + 1)
    return n * sum(c[j] * (e[1:] ** (j + 1) - e[:-1] ** (j + 1)) / (j + 1) for j in range(3))


def control_boxes(ratio: float, n: int = STRIP_BOXES) -> int:
    """How many of the ``n`` boxes of a strip lie on its control surface (control chord / strip chord ``ratio``)."""
    return int(np.clip(round(n * ratio), 2, n - 2)) if ratio > 0.0 else 0


def caero5_panels(by, frames, aefact, surfaces, caero, box_index, first, unsupported) -> list:
    """CAERO5 ``EID PID CP NSPAN LSPAN NTHRY NTHICK - / X1 Y1 Z1 X12 X4 Y4 Z4 X43`` with PAERO5 ``PID NALPHA LALPHA
    NXIS LXIS NTAUS LTAUS - / CAOC1 CAOC2 ...``: surfaces appended to ``surfaces`` / ``caero`` / ``box_index``; the
    list returned holds the piston data of each card (:func:`piston_mesh` puts them on the boxes).

    CAOC = control chord / strip chord.  Such a strip gets a box edge on the hinge (one FLAAP surface per run of strips
    with the same CAOC) and ``caero["flap"]`` lists the boxes behind it, which SPLINE3 COMP 6 turns.  NTHICK then
    needs twelve integrals: ``I1 .. I6`` of the whole chord and ``J1 .. J6`` from the hinge to the trailing edge."""
    from ..geometry import Surface
    from .nastran import _f
    from .nastran_aero import AeroDeckError, _division_list, _i
    prop = {_i(d[0]): d for d in by.get("PAERO5", []) if d and d[0]}
    out, nc = [], STRIP_BOXES
    for d in sorted(by.get("CAERO5", []), key=lambda d: _i(d[0])):
        d = d + [""] * (16 - len(d))
        eid, p1, c12, p4, c43 = _corners("CAERO5", d, frames)
        pid, ns, lspan, nthry, nthick = _i(d[1]), _i(d[3]), _i(d[4]), _i(d[5]), _i(d[6])
        if pid not in prop:
            raise AeroDeckError(f"CAERO5 {eid}: PAERO5 {pid} not found")
        if nthry not in NTHRY_COEFFICIENTS:
            raise AeroDeckError(f"CAERO5 {eid}: NTHRY {nthry} must be 0, 1 or 2")
        span_sp = "linear"
        if ns < 0:
            raise AeroDeckError(f"CAERO5 {d[0]}: NSPAN is {ns}; it must be 1 or more, or blank with LSPAN given")
        if not ns:
            span_sp, (a, b) = _division_list(_list(aefact, lspan, f"CAERO5 {eid}: LSPAN"),
                                             f"CAERO5 {eid} LSPAN AEFACT {lspan}")
            ns = len(span_sp) - 1
            if (a, b) != (0.0, 1.0):
                p1, p4 = p1 + a * (p4 - p1), p1 + b * (p4 - p1)
                c12, c43 = c12 + a * (c43 - c12), c12 + b * (c43 - c12)
        pa = prop[pid] + [""] * (8 - len(prop[pid]))
        nalpha, lalpha, nxis, lxis, ntaus, ltaus = (_i(pa[k]) for k in range(1, 7))
        caoc = [_f(x) if x.strip() else 0.0 for x in pa[8:]]
        caoc = np.array((caoc + [0.0] * ns)[:ns])
        if caoc.min() < 0.0 or caoc.max() >= 1.0:
            j = int(np.flatnonzero((caoc < 0.0) | (caoc >= 1.0))[0])
            raise AeroDeckError(f"PAERO5 {pid}: CAOC {caoc[j]:g} of strip {j + 1} (control chord / strip chord) must be "
                                "0 or more and below 1")
        # thickness integrals I1 .. I6 per strip, J1 .. J6 of its control surface
        J = np.zeros((ns, 6))
        if nthick:
            val = _list(aefact, nthick, f"CAERO5 {eid}: NTHICK")
            if len(val) < 6:
                raise AeroDeckError(f"CAERO5 {eid}: AEFACT {nthick} (NTHICK) needs the six integrals I1 .. I6 "
                                    f"(got {len(val)})")
            I, how = np.tile(val[:6], (ns, 1)), f"integrals of AEFACT {nthick}"
            if caoc.any():
                if len(val) < 12 and np.any(I != 0.0):
                    raise AeroDeckError(f"CAERO5 {eid}: AEFACT {nthick} (NTHICK) needs twelve integrals, I1 .. I6 and "
                                        f"J1 .. J6 from the hinge on, for strips with a control surface (got {len(val)})")
                J = np.tile((val + [0.0] * 6)[6:12], (ns, 1))
                if lxis:
                    xis = _list(aefact, lxis, f"PAERO5 {pid}: LXIS")
                    xis = np.broadcast_to(xis[:ns] if nxis == ns and len(xis) >= ns else xis[:1], (ns,))
                    if np.any(np.abs(xis - (1.0 - caoc))[caoc > 0] > 2e-3):
                        unsupported[f"PAERO5 {pid} LXIS (the hinge of the integrals J is not at 1 - CAOC)"] = 1
        elif ltaus:
            tau = _list(aefact, ltaus, f"PAERO5 {pid}: LTAUS")
            xis = _list(aefact, lxis, f"PAERO5 {pid}: LXIS")
            rows = []
            for name, v, cnt, m in (("LTAUS", tau, ntaus, 3), ("LXIS", xis, nxis, 2)):
                k = ns if cnt == ns and cnt > 1 else 1
                if len(v) < k * m:
                    raise AeroDeckError(f"PAERO5 {pid}: {name} needs {k * m} numbers ({m} per strip, got {len(v)})")
                rows.append(np.broadcast_to(np.reshape(v[:k * m], (k, m)), (ns, m)))
            for (tm, th, tt), (xm, xh) in zip(*rows):
                if not 0.0 <= xm <= xh <= 1.0 or min(tm, th, tt) < 0.0:
                    raise AeroDeckError(f"PAERO5 {pid}: the section needs 0 <= xi_m <= xi_h <= 1 and thickness "
                                        f"ratios of zero or more (xi {xm:g}, {xh:g}; tau {tm:g}, {th:g}, {tt:g})")
            I = np.array([section_integrals(xm, xh, *t3) for t3, (xm, xh) in zip(*rows)])
            J = np.array([section_integrals(xm, xh, *t3, start=1.0 - c) for t3, (xm, xh), c in zip(*rows, caoc)])
            how = f"section of AEFACT {ltaus} / {lxis} (parabolic front to the maximum thickness, then straight)"
        else:
            I, how = np.zeros((ns, 6)), "no thickness"
        # mean incidence: groups (Mach, alpha) or (Mach, alpha_1 .. alpha_NSPAN), degrees
        alpha = None
        if lalpha:
            val = _list(aefact, lalpha, f"PAERO5 {pid}: LALPHA")
            na = nalpha if nalpha > 1 else 1
            if na not in (1, ns):
                raise AeroDeckError(f"PAERO5 {pid}: NALPHA {nalpha} must be 1 or the number of strips ({ns})")
            if not val or len(val) % (na + 1):
                raise AeroDeckError(f"PAERO5 {pid}: AEFACT {lalpha} (LALPHA) needs groups of a Mach number and "
                                    f"{na} angle(s) (got {len(val)} numbers)")
            g = np.reshape(val, (-1, na + 1))
            g = g[np.argsort(g[:, 0], kind="stable")]
            alpha = (g[:, 0], np.broadcast_to(g[:, 1:], (len(g), ns)).copy())
        eta = np.linspace(0.0, 1.0, ns + 1) if isinstance(span_sp, str) else np.asarray(span_sp, float)
        cut = [0] + [j for j in range(1, ns) if abs(caoc[j] - caoc[j - 1]) > 1e-9] + [ns]
        for k, (i, j) in enumerate(zip(cut[:-1], cut[1:])):
            a, b = (0.0, 1.0) if len(cut) == 2 else (eta[i], eta[j])
            c, nf = float(caoc[i]), control_boxes(caoc[i], nc)
            surfaces.append(Surface(
                f"caero{eid}" + (f"_{k + 1}" if len(cut) > 2 else ""), tuple(p1 + a * (p4 - p1)), c12 + a * (c43 - c12),
                tuple(p1 + b * (p4 - p1)), c12 + b * (c43 - c12), nchord=nc, nspan=j - i,
                span_spacing=span_sp if isinstance(span_sp, str) else [float(x) for x in (eta[i:j + 1] - a) / (b - a)],
                **({"chord_spacing": [*np.linspace(0.0, 1.0 - c, nc - nf + 1).tolist(),
                                      *np.linspace(1.0 - c, 1.0, nf + 1)[1:].tolist()]} if nf else {})))
        flap = {}
        for j in range(ns):
            if eid + j in box_index:
                raise AeroDeckError(f"CAERO5 {eid}: strip id {eid + j} is already used by another panel")
            box_index[eid + j] = list(range(first + j * nc, first + (j + 1) * nc))
            if caoc[j]:
                flap[eid + j] = box_index[eid + j][nc - control_boxes(caoc[j], nc):]
        caero.append({"eid": eid, "nspan": ns, "nchord": nc, "first": first, "nbox": ns * nc, "card": "CAERO5",
                      "flap": flap})

        def means(s, s_flap, c):
            nf = control_boxes(c, nc)
            return box_means(s, nc) if not nf else np.concatenate([
                box_means(s - s_flap, nc - nf, 0.0, 1.0 - c), box_means(s_flap, nf, 1.0 - c, 1.0)])
        if flap:
            how += f"; control surface on {len(flap)} strip(s)"
        out.append({"eid": eid, "first": first, "nbox": ns * nc, "nthry": nthry, "how": how,
                    "slope": np.array([means(r[:3], q[:3], c) for r, q, c in zip(I, J, caoc)]).ravel(),
                    "slope_sq": np.array([means(r[3:], q[3:], c) for r, q, c in zip(I, J, caoc)]).ravel(),
                    "tan": float((p4[0] - p1[0]) / np.hypot(p4[1] - p1[1], p4[2] - p1[2])),
                    "alpha": alpha, "per_strip": nc})
        first += ns * nc
    return out


def prepare_piston(deck, v, log, warn):
    """Defaults of the piston keys from the CAERO5 cards, and what a reader of the results must know."""
    if not deck.piston:
        return
    eids = [r["eid"] for r in deck.piston]
    kinds = sorted({r["nthry"] for r in deck.piston})
    if "piston_coefficients" not in v and 0 in kinds and len(kinds) > 1:
        from .nastran_aero import AeroDeckError
        raise AeroDeckError("aero_deck: the CAERO5 cards mix NTHRY 0 with NTHRY " + ", ".join(map(str, kinds[1:]))
                            + "; FLAAP uses one set of piston coefficients (piston_coefficients piston | van_dyke | "
                            "van_dyke_sweep chooses it)")
    say = []
    if v.get("piston_sides") == 1 and "piston_order" not in v:
        say.append("piston_sides 1 is linear theory: the thickness, mean incidence and NTHRY of the cards are not used")
    else:
        v.setdefault("piston_order", 3)
        if int(v["piston_order"]) != 3:
            say.append(f"piston_order {v['piston_order']} is given: the thickness, mean incidence and NTHRY of the "
                       "cards are not used (piston_order 3 uses them)")
        elif "piston_coefficients" not in v:
            v["piston_coefficients"] = NTHRY_COEFFICIENTS[kinds[-1]]
            say.append(f"piston_order 3, piston_coefficients {v['piston_coefficients']} (NTHRY "
                       f"{', '.join(map(str, kinds))})")
    if any(k in (0, 1) for k in kinds):
        say.append("NTHRY 0 is read as piston theory and 1 as Van Dyke without sweep correction (field table of the "
                   "CAERO5 entry; its remark 4 states them the other way round)")
    if any(r["alpha"] is not None and np.any(r["alpha"][1] != 0.0) for r in deck.piston):
        say.append("LALPHA angles are read in degrees (PAERO5 entry)")
    say.append(f"each strip has {STRIP_BOXES} boxes along the chord that follow the structure, chordwise bending "
               "included (Nastran keeps the chord of a strip rigid)")
    msg = f"aero_deck: CAERO5 {', '.join(map(str, eids))}: " + "; ".join(say)
    log("  NOTE " + msg)
    warn(msg, notice=True)
    for r in deck.piston:
        log(f"  aero_deck: CAERO5 {r['eid']}: {r['how']}, half-thickness slope {r['slope'].min():.4g} .. "
            f"{r['slope'].max():.4g}, leading-edge sweep {np.degrees(np.arctan(r['tan'])):.4g} deg")


def piston_mesh(deck, mesh, v, log=print):
    """Put the CAERO5 thickness, sweep and mean incidence on the boxes (order 3 only).  ``thickness_section`` of the
    config replaces the thickness of the deck, ``thickness_alpha`` its incidence."""
    if not getattr(deck, "piston", None) or int(v.get("piston_order", 2)) != 3:
        return mesh
    from ..aero.section_thickness import box_tan_sweep
    tan = box_tan_sweep(mesh)
    own = getattr(mesh, "thickness_slope", None) is not None
    ys, y2, alpha = np.zeros(mesh.n), np.zeros(mesh.n), []
    for r in deck.piston:
        s = slice(r["first"], r["first"] + r["nbox"])
        ys[s], y2[s] = r["slope"], r["slope_sq"]
        tan[s] = 0.0 if r["nthry"] == 1 and v.get("piston_coefficients") == "van_dyke_sweep" and \
            any(q["nthry"] == 2 for q in deck.piston) else r["tan"]
        if r["alpha"] is not None:
            alpha.append((r["first"], r["per_strip"], *r["alpha"]))
    mesh.piston_tan_sweep = tan
    if own:
        log("  aero_deck: thickness_section replaces the thickness of the CAERO5 / PAERO5 cards")
    else:
        mesh.thickness_slope, mesh.thickness_slope_sq = ys, y2
    if alpha and "thickness_alpha" not in v:
        mesh.piston_alpha_table = alpha
    elif alpha:
        log("  aero_deck: thickness_alpha replaces the incidence of the PAERO5 cards")
    return mesh


def piston_alpha(mesh, mach: float, log=print) -> np.ndarray:
    """Mean incidence per box [rad] of the PAERO5 LALPHA tables at ``mach`` (linear in the Mach number, the end value
    outside the table)."""
    out, seen = np.zeros(mesh.n), set()
    for first, nc, machs, al in mesh.piston_alpha_table:
        a = np.array([np.interp(mach, machs, al[:, j]) for j in range(al.shape[1])])
        out[first:first + nc * a.size] = np.repeat(np.radians(a), nc)
        if np.abs(machs - mach).min() > 1e-6 and np.any(al != 0.0) and tuple(machs) not in seen:
            seen.add(tuple(machs))
            log(f"  NOTE PAERO5 LALPHA has no Mach {mach:g} (it has {', '.join(f'{m:g}' for m in machs)}): incidence "
                + ("interpolated" if machs[0] < mach < machs[-1] else "of the nearest Mach number"))
    return out


# ------------------------------------------------------------------------------------------------ CAERO3
def _control_lines(pid, q, nctrl, fte, ymax):
    """``(controls, side edges, skew)`` of the PAERO3 points 7 .. 12 (rows of ``q``).

    A control is ``(y inboard, y outboard, (x0, y0, dx/dy of the hinge), side edges)``, a side edge ``(x, y)`` of its
    hinge end and ``(x, y)`` where its line reaches the trailing edge ``fte(y)``.  An edge within 0.5 % of the span of
    the flow direction is placed along the flow, at the mean of its ends; ``skew`` is the largest such change."""
    from scipy.optimize import brentq
    from .nastran_aero import AeroDeckError
    edges, skew = [], 0.0
    for i in range(nctrl + 1):
        (xa, ya), (xb, yb) = q[2 * i:2 * i + 2]
        what = f"PAERO3 {pid}: points {7 + 2 * i} and {8 + 2 * i}"
        if not -1e-6 * ymax <= ya <= (1 + 1e-6) * ymax:
            raise AeroDeckError(f"{what}: Y{7 + 2 * i} {ya:g} lies outside the panel (span {ymax:g})")
        if not xb > xa:
            raise AeroDeckError(f"{what} give a side edge of a control: X{8 + 2 * i} {xb:g} must lie behind "
                                f"X{7 + 2 * i} {xa:g}")
        s = (yb - ya) / (xb - xa)
        far = max(float(fte(y)) for y in np.linspace(0.0, ymax, 201)) + 1e-9 * ymax
        if xa >= fte(ya):
            raise AeroDeckError(f"PAERO3 {pid}: the hinge line leaves the panel at point {7 + 2 * i}")
        xt = brentq(lambda x: x - float(fte(ya + s * (x - xa))), xa, far)
        yt = ya + s * (xt - xa)
        if not -5e-3 * ymax <= yt <= (1 + 5e-3) * ymax:
            raise AeroDeckError(f"{what}: this side edge leaves the panel before the trailing edge (y {yt:g}, span "
                                f"{ymax:g})")
        if abs(yt - ya) <= 5e-3 * ymax:
            skew = max(skew, abs(yt - ya))
            ya = yt = 0.5 * (ya + yt)
        ya, yt = (min(max(y, 0.0), ymax) for y in (ya, yt))
        edges.append((xa, ya, xt, yt))
    ctl = []
    for i in range(nctrl):
        a, b = edges[i], edges[i + 1]
        if not (b[1] > a[1] and b[3] > a[3]):
            raise AeroDeckError(f"PAERO3 {pid}: control {i + 1} from Y {a[1]:g} to {b[1]:g} at the hinge and {a[3]:g} to "
                                f"{b[3]:g} at the trailing edge: points {7 + 2 * i} and {8 + 2 * i} must lie inboard")
        ctl.append((a[1], b[1], (a[0], a[1], (b[0] - a[0]) / (b[1] - a[1])), (a, b)))
    return ctl, edges, skew


def _strip_pieces(pid, name, ctl, edges, y, xl, xt, nc):
    """The trapezoids of one spanwise strip from the leading to the trailing edge, cut by the hinge lines and the side
    edges that cross it: ``[(surface name, x front (2,), x rear (2,), chordwise boxes, 0 = wing or control number)]``."""
    from .nastran_aero import AeroDeckError
    y, ym = np.asarray(y, float), 0.5 * (y[0] + y[1])
    cuts = []
    for i, (y0, y1, (xh, yh, m), _) in enumerate(ctl):
        if y0 < ym < y1:
            h = xh + m * (y - yh)
            if np.any(h <= xl) or np.any(h > xt * (1 + 1e-12)):
                raise AeroDeckError(f"PAERO3 {pid}: the hinge line of control {i + 1} leaves the panel between "
                                    f"y {y[0]:g} and {y[1]:g}")
            cuts.append(h)
    for xa, ya, xe, ye in edges:
        if min(ya, ye) < ym < max(ya, ye):
            cuts.append(np.minimum(xa + (y - ya) * (xe - xa) / (ye - ya), xt))
    rows = [xl, *sorted(cuts, key=np.sum), xt]
    tol = 1e-9 * float(np.max(xt - xl))

    def owner(x):
        for i, (y0, y1, (xh, yh, m), sides) in enumerate(ctl):
            at = [ya + (x - xa) * (ye - ya) / (xe - xa) for xa, ya, xe, ye in sides]
            # beside the hinge line (a side edge that spreads outwards) the control starts behind the end of the hinge
            front = xh + m * (min(max(ym, y0), y1) - yh)
            if x > front and at[0] < ym < at[1]:
                return i + 1
        return 0

    parts = []
    for a, b in zip(rows[:-1], rows[1:]):
        if np.any(b - a < -tol):
            raise AeroDeckError(f"PAERO3 {pid}: the hinge line or a side edge of a control leaves the panel between y "
                                f"{y[0]:g} and {y[1]:g}")
        if np.sum(b - a) <= 2e-6 * np.sum(xt - xl):
            continue
        g = owner(0.25 * float(np.sum(a + b)))
        if parts and parts[-1][2] == g:
            parts[-1] = (parts[-1][0], b, g)
        else:
            parts.append((a, b, g))
    n = [int(np.clip(round(nc * float(np.sum(b - a) / np.sum(xt - xl))), 2, nc - 2)) for a, b, _ in parts]
    n[0] = max(2, nc - sum(n[1:]))
    out, used = [], set()
    for (a, b, g), k in zip(parts, n):
        nm = name + ("_control" if g else "_aft" if used else "")
        while nm in used:
            nm += "_2"
        used.add(nm)
        out.append((nm, a, b, k, g))
    return out


def caero3_panels(by, frames, aefact, surfaces, caero, box_index, first, unsupported) -> list:
    """CAERO3 ``EID PID CP LISTW LISTC1 LISTC2 - - / X1 Y1 Z1 X12 X4 Y4 Z4 X43`` with PAERO3 ``PID NBOX NCTRL - X5 Y5
    X6 Y6 / X7 Y7 ...``.  Points 5 and 6 (leading / trailing edge crank) split the panel into up to three surfaces.

    Control 1 has its hinge line from point 7 to point 9 and its side edges through 7, 8 and 9, 10; control 2 (NCTRL 2)
    the hinge line 9 to 11 and the edges 9, 10 and 11, 12.  The controls are trailing-edge surfaces (MSC Nastran
    Aeroelastic Analysis User's Guide, Mach Box Method): a side edge runs along the line through its two points to the
    trailing edge, wherever the second point lies on it (QRG CAERO3: "usually at trailing edge").  A side edge that is
    not along the flow cuts the panel into more trapezoids (:func:`_control_lines`)."""
    from ..geometry import Surface
    from .nastran import _f
    from .nastran_aero import AeroDeckError, _i
    prop = {_i(d[0]): d for d in by.get("PAERO3", []) if d and d[0]}
    out = []
    for d in sorted(by.get("CAERO3", []), key=lambda d: _i(d[0])):
        d = d + [""] * (16 - len(d))
        eid, p1, c12, p4, c43 = _corners("CAERO3", d, frames)
        pid, listw = _i(d[1]), _i(d[3])
        if pid not in prop:
            raise AeroDeckError(f"CAERO3 {eid}: PAERO3 {pid} not found")
        pa = prop[pid] + [""] * (8 - len(prop[pid]))
        nbox, nctrl = _i(pa[1]), _i(pa[2])
        if not 0 < nbox < 50:
            raise AeroDeckError(f"PAERO3 {pid}: NBOX {nbox} must be 1 .. 49")
        if nctrl not in (0, 1, 2):
            raise AeroDeckError(f"PAERO3 {pid}: NCTRL {nctrl} must be 0, 1 or 2")
        lists = [("LISTW", listw)] + [(f"LISTC{i}", _i(d[3 + i])) for i in range(1, nctrl + 1)]
        for i in range(nctrl + 1, 3):
            if _i(d[3 + i]):
                raise AeroDeckError(f"CAERO3 {eid}: LISTC{i} is given, but PAERO3 {pid} has NCTRL {nctrl}")
        groups, n_pts = [], 0                               # (number of the first point, points) of wing and controls
        for what, sid in lists:
            pts = _list(aefact, sid, f"CAERO3 {eid}: {what}")
            if len(pts) < 6 or len(pts) % 2:
                raise AeroDeckError(f"CAERO3 {eid}: AEFACT {sid} ({what}) needs three or more x, y pairs "
                                    f"(got {len(pts)} numbers)")
            groups.append((n_pts, np.reshape(pts, (-1, 2))))
            n_pts += len(pts) // 2
        for i in range(n_pts):
            if eid + i in box_index:
                raise AeroDeckError(f"CAERO3 {eid}: point id {eid + i} is already used by another panel")
            box_index[eid + i] = []
        # element plane: x along the flow from point 1, y along the span direction of the panel
        e = np.array([0.0, p4[1] - p1[1], p4[2] - p1[2]])
        ymax = float(np.linalg.norm(e))
        e /= ymax
        x5, y5, x6, y6 = (_f(t) if t.strip() else 0.0 for t in pa[4:8])
        le, te = {0.0: 0.0, ymax: p4[0] - p1[0]}, {0.0: c12, ymax: p4[0] - p1[0] + c43}
        for what, x, y, edge in (("5", x5, y5, le), ("6", x6, y6, te)):
            if y > 0.0:
                if y >= ymax:
                    raise AeroDeckError(f"PAERO3 {pid}: Y{what} {y:g} lies outside the panel (span {ymax:g})")
                edge[y] = x
        fle = lambda y: np.interp(y, sorted(le), [le[t] for t in sorted(le)])          # noqa: E731
        fte = lambda y: np.interp(y, sorted(te), [te[t] for t in sorted(te)])          # noqa: E731
        ctl, edges, skew = [], [], 0.0
        if nctrl:
            q = pa[8:] + [""] * 16
            q = np.reshape([_f(t) if t.strip() else 0.0 for t in q[:16]], (-1, 2))       # points 7 .. 12
            ctl, edges, skew = _control_lines(pid, q, nctrl, fte, ymax)
        ys = []
        for y in sorted({*le, *te, *(y for c in ctl for y in c[:2]), *(e[3] for e in edges)}):
            if not ys or y - ys[-1] > 1e-6 * ymax:
                ys.append(y)
        ys[-1] = ymax
        xl, xt = fle(ys), fte(ys)
        if np.any(xt - xl < -1e-9 * ymax) or np.any((xt - xl)[:-1] + (xt - xl)[1:] <= 0.0):
            raise AeroDeckError(f"PAERO3 {pid}: the edge points 5 / 6 give the panel a negative chord")
        chord = np.maximum(xt - xl, 0.0)
        nc = int(np.clip(nbox, 6, 12))
        ntot = float(np.clip(np.ceil(ymax * nc / chord.max()), 6, 30))
        start, names, parts = first, [], []
        for k in range(len(ys) - 1):
            ns = max(2, int(round(ntot * (ys[k + 1] - ys[k]) / ymax)))
            name = f"caero{eid}" + (f"_{k + 1}" if len(ys) > 2 else "")
            pieces = _strip_pieces(pid, name, ctl, edges, ys[k:k + 2], xl[k:k + 2], xt[k:k + 2], nc)
            for nm, xa, xb, n, g in pieces:
                a = p1 + ys[k] * e + np.array([xa[0], 0.0, 0.0])
                b = p1 + ys[k + 1] * e + np.array([xa[1], 0.0, 0.0])
                c = np.maximum(xb - xa, 0.0)
                surfaces.append(Surface(nm, tuple(a), float(c[0]), tuple(b), float(c[1]), nchord=n, nspan=ns))
                names.append(nm)
                # box centres in the element plane -> nearest interpolation point of the wing or of the control
                eta = (np.repeat(np.arange(ns), n) + 0.5) / ns
                xi = (np.tile(np.arange(n), ns) + 0.5) / n
                cx = (1 - eta) * (xa[0] + xi * c[0]) + eta * (xa[1] + xi * c[1])
                cy = (1 - eta) * ys[k] + eta * ys[k + 1]
                i0, pts = groups[g]
                near = np.argmin((cx[:, None] - pts[:, 0]) ** 2 + (cy[:, None] - pts[:, 1]) ** 2, axis=1)
                for i in range(len(pts)):
                    box_index[eid + i0 + i].extend((first + np.nonzero(near == i)[0]).tolist())
                parts += [g] * (ns * n)
                first += ns * n
        caero.append({"eid": eid, "nspan": (first - start) // nc, "nchord": nc, "first": start,
                      "nbox": first - start, "card": "CAERO3",
                      # interpolation points (deck units) and boxes of the wing and of each control: SPLINE3
                      "groups": [{"ids": [eid + i0 + i for i in range(len(p))],
                                  "xyz": p1 + np.outer(p[:, 0], [1.0, 0.0, 0.0]) + np.outer(p[:, 1], e),
                                  "boxes": [start + i for i, h in enumerate(parts) if h == g]}
                                 for g, (i0, p) in enumerate(groups)]})
        out.append({"eid": eid, "nbox_card": nbox, "points": n_pts, "surfaces": names, "cranked": len(ys) > 2,
                    "controls": [(c[0], c[1], len(g[1])) for c, g in zip(ctl, groups[1:])], "skew": skew,
                    "first": start, "parts": parts})
    return out


def machbox_mesh(deck, mesh):
    """Tell the Mach box which boxes belong to a control surface: ``mesh.motion_part``
    (:func:`flaap.aero.supersonic.motion_parts`)."""
    rows = [r for r in getattr(deck, "machbox", None) or [] if r["controls"]]
    if rows:
        part = np.zeros(mesh.n, int)
        for n, r in enumerate(rows):
            p = np.asarray(r["parts"], int)
            part[r["first"]:r["first"] + p.size] = np.where(p > 0, 10 * n + p, 0)
        mesh.motion_part = part
    return mesh


def prepare_machbox(deck, v, log, warn):
    """``machbox_nx`` from NBOX, and the notice on how the CAERO3 cards are used."""
    if not deck.machbox:
        return
    eids = ", ".join(str(r["eid"]) for r in deck.machbox)
    msg = (f"aero_deck: CAERO3 {eids}: the planform and splines are read; a spline point moves the boxes nearest to it, "
           "the points of LISTW are not used for anything else")
    if any(r["controls"] for r in deck.machbox):
        msg += ("; the boxes behind a hinge line follow the points of LISTC1 / LISTC2 ("
                + ", ".join(f"CAERO3 {r['eid']}: control {i + 1} from y {a:g} to {b:g}" for r in deck.machbox
                            for i, (a, b, _) in enumerate(r["controls"])) + ")")
        if any(r["skew"] > 0.0 for r in deck.machbox):
            msg += ("; side edges of a control within 0.5 % of the span of the flow direction are placed along it")
    if str(v.get("aero_method", "")).lower() == "machbox":
        nb = max(r["nbox_card"] for r in deck.machbox)
        if "machbox_nx" in v:
            msg += f"; machbox_nx {v['machbox_nx']} replaces NBOX {nb}"
        else:
            v["machbox_nx"] = nb
            msg += f"; machbox_nx {nb} (NBOX of PAERO3)" + (
                " - a coarse grid (the error falls as 1 / machbox_nx): give machbox_nx 60 for FLAAP's own default"
                if nb < 30 else "")
    log("  NOTE " + msg)
    warn(msg, notice=True)
