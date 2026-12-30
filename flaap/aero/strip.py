"""Theodorsen strip-theory aerodynamics for beam (stick) models.

Used as an independent check of the flutter solvers (the classical Goland
wing result 137 m/s / 70.7 rad/s is a strip-theory result) and as a cheap
aerodynamic option.  For mode shapes given by the bending deflection
``w(y)`` (up) and twist ``th(y)`` (nose-up) about an elastic axis located
at ``a`` semichords aft of mid-chord::

    L/q = 2 pi b [k^2 w/b + i k th + a k^2 th]
        + 4 pi b C(k) [-i k w/b + th + (1/2 - a) i k th]
    M/q = 2 pi b^2 [a k^2 w/b - (1/2 - a) i k th + (1/8 + a^2) k^2 th]
        + 4 pi b^2 (a + 1/2) C(k) [-i k w/b + th + (1/2 - a) i k th]

and ``Q_ij = Int (L_j w_i + M_j th_i) dy`` (``q`` = dynamic pressure).
Compressibility can be approximated with a Prandtl-Glauert factor on the
circulatory lift slope.  Gusts use the Sears function.

Unswept wings only: the strips are streamwise sections of a straight
elastic axis along ``y`` and the formulas above carry no sweep terms (the
swept-wing strip formulation of Barmby, Cunningham & Garrick, NACA Report
1014, is not implemented).  A swept wing goes through the lifting-surface
methods (DLM / VLM / UVLM), whose beam spline carries the bend-twist coupling
of a swept elastic axis (``flaap.structures.spline.beam_spline``,
``build_beam_model(sweep_deg)``).

``aero_method strip`` of the launcher (flutter, static aeroelasticity, response routes) uses
:func:`strip_mesh_table`: every spanwise row of boxes of the aero mesh is one
strip, the splined mode shape on its boxes is reduced to the heave and nose-up
pitch of a rigid chord (the deformation of a box row along the chord is not
seen by strip theory), and the circulation function is Theodorsen's or an
exponential approximation (:func:`circulation`; W. P. Jones' constants as in
MSC Nastran PAERO4 CIRC = 2).  A trailing-edge control surface on a strip adds
its rotation and hinge moment (Theodorsen, NACA Report 496, hinge at the
control leading edge, sealed gap, no aerodynamic balance; :func:`_flap_loads`).
A column that prescribes the flow angle of the boxes instead of a motion (incidence,
rates, twist and camber of the static trim) keeps its variation along the chord:
thin-aerofoil theory of the section (:func:`_chordwise_loads`).
"""
from __future__ import annotations

import numpy as np
from scipy.special import hankel2

from .gaf import GAFTable


def theodorsen(k):
    """Theodorsen function C(k) (C(0) = 1)."""
    k = np.asarray(k, float)
    ks = np.where(k > 0, k, 1.0)
    H1, H0 = hankel2(1, ks), hankel2(0, ks)
    C = H1 / (H1 + 1j * H0)
    return np.where(k > 0, C, 1.0 + 0j)


def sears(k):
    """Sears function referenced to mid-chord (gust front at mid-chord)."""
    k = np.asarray(k, float)
    ks = np.where(k > 0, k, 1.0)
    from scipy.special import jv
    C = theodorsen(ks)
    S = C * (jv(0, ks) - 1j * jv(1, ks)) + 1j * jv(1, ks)
    return np.where(k > 0, S, 1.0 + 0j)


def strip_gaf_table(y_nodes, w_modes, th_modes, chord, x_ea_frac, kvals, mach=0.0,
                    names=None, nstrip=200, bref=None, y_tip=None, lift_slope_factor=None,
                    x_le=0.0) -> GAFTable:
    """Strip-theory GAF table.

    ``w_modes``, ``th_modes``: (Nn, nm) bending deflection at the elastic
    axis and nose-up twist at the beam nodes ``y_nodes``.  ``chord`` and
    ``x_ea_frac`` (elastic axis, fraction of chord from LE) may be scalars
    or callables of ``y``.  Gust column (Sears, gust reference at LE x_le).
    """
    y_nodes = np.asarray(y_nodes, float)
    y_tip = y_nodes[-1] if y_tip is None else y_tip
    edges = np.linspace(y_nodes[0], y_tip, nstrip + 1)
    ys = 0.5 * (edges[1:] + edges[:-1])
    dy = np.diff(edges)
    ch = np.array([chord(y) if callable(chord) else chord for y in ys])
    xf = np.array([x_ea_frac(y) if callable(x_ea_frac) else x_ea_frac for y in ys])
    b = 0.5 * ch
    a = 2 * xf - 1.0
    bref = float(np.mean(b)) if bref is None else bref
    W = np.array([np.interp(ys, y_nodes, w_modes[:, j]) for j in range(w_modes.shape[1])]).T
    T = np.array([np.interp(ys, y_nodes, th_modes[:, j]) for j in range(th_modes.shape[1])]).T
    nm = W.shape[1]
    fac = (1.0 / np.sqrt(1 - mach ** 2)) if lift_slope_factor is None else lift_slope_factor
    kvals = np.atleast_1d(np.asarray(kvals, float))
    Q = np.zeros((kvals.size, nm, nm), complex)
    Qg = np.zeros((kvals.size, nm), complex)
    for n, kr in enumerate(kvals):
        kl = kr * b / bref                 # local reduced frequency
        C = theodorsen(kl) * fac
        S = sears(kl) * fac
        wj, tj = W, T
        Lnc = 2 * np.pi * b[:, None] * (kl[:, None] ** 2 * wj / b[:, None] + 1j * kl[:, None] * tj
                                        + a[:, None] * kl[:, None] ** 2 * tj)
        circ = (-1j * kl[:, None] * wj / b[:, None] + tj + (0.5 - a[:, None]) * 1j * kl[:, None] * tj)
        L = Lnc + 4 * np.pi * b[:, None] * C[:, None] * circ
        Mnc = 2 * np.pi * b[:, None] ** 2 * (a[:, None] * kl[:, None] ** 2 * wj / b[:, None]
                                             - (0.5 - a[:, None]) * 1j * kl[:, None] * tj
                                             + (0.125 + a[:, None] ** 2) * kl[:, None] ** 2 * tj)
        M = Mnc + 4 * np.pi * b[:, None] ** 2 * (a[:, None] + 0.5) * C[:, None] * circ
        Q[n] = (W * dy[:, None]).T @ L + (T * dy[:, None]).T @ M
        # gust: unit wg/U, phase referenced to the gust front at x_le (mid-chord at x_le+b)
        ph = np.exp(-1j * (kr / bref) * b)   # mid-chord lies b behind the gust reference (LE)
        Lg = 4 * np.pi * b * S * ph
        Mg = 4 * np.pi * b ** 2 * (a + 0.5) * S * ph
        Qg[n] = (W * dy[:, None]).T @ Lg + (T * dy[:, None]).T @ Mg
    names = names or [f"mode{i + 1}" for i in range(nm)]
    return GAFTable(kvals, Q, Qg, mach, bref, list(names), sectional=True)


# W. P. Jones (1945) two-term approximation of Theodorsen's C(k): b0, b1, beta1, b2, beta2 of
# C(k) = b0 + sum_n b_n k / (k - i beta_n) (MSC Nastran Aeroelastic Analysis User's Guide 2023.1, example HA145A,
# PDF p.425 and example HA145D AEFACT 2: 1, -.165, .041, -.335, .32)
JONES = (1.0, -0.165, 0.041, -0.335, 0.32)
CIRCULATION_KINDS = ("exact", "jones")


def circulation(k, kind="exact"):
    """Circulation (lift-deficiency) function C(k), C(0) = b0 (1 for both named kinds).  ``kind``: ``exact``
    (Theodorsen, :func:`theodorsen`), ``jones`` (:data:`JONES`) or a coefficient sequence ``(b0, b1, beta1, b2,
    beta2, ...)`` of ``C(k) = b0 + sum_n b_n k / (k - i beta_n)`` (MSC Nastran PAERO4 CIRC = n, LCIRC AEFACT;
    time dependence e^{i omega t}, so Im C < 0 for k > 0 as Theodorsen's)."""
    if isinstance(kind, str):
        kind = kind.strip().lower()
        if kind == "exact":
            return theodorsen(k)
        if kind != "jones":
            raise ValueError(f"circulation function {kind!r}: exact, jones or a coefficient list (b0, b1, beta1, ...)")
        kind = JONES
    c = np.asarray(kind, float).ravel()
    if c.size < 1 or c.size % 2 != 1:
        raise ValueError("circulation coefficients: b0, then pairs b_n, beta_n")
    k = np.asarray(k, float)
    ks = np.where(k > 0, k, 1.0)
    out = np.full(ks.shape, c[0], complex)
    for bn, beta in zip(c[1::2], c[2::2]):
        out = out + bn * ks / (ks - 1j * beta)
    return np.where(k > 0, out, c[0] + 0j)                     # k -> 0: b0 (k -> infinity: b0 + sum b_n)


def _section_loads(kl, b, a, W, T, C):
    """Theodorsen lift ``L/q`` (up) and moment ``M/q`` (nose up, about the axis at ``a`` semichords aft of mid-chord)
    per unit span of every strip for heave ``W`` (up) and pitch ``T`` (nose up) at that axis; ``kl``, ``b``, ``a``,
    ``C`` (n,), ``W``, ``T`` (n, nm)."""
    kl, b, a, C = kl[:, None], b[:, None], a[:, None], C[:, None]
    circ = -1j * kl * W / b + T + (0.5 - a) * 1j * kl * T
    L = 2 * np.pi * b * (kl ** 2 * W / b + 1j * kl * T + a * kl ** 2 * T) + 4 * np.pi * b * C * circ
    M = (2 * np.pi * b ** 2 * (a * kl ** 2 * W / b - (0.5 - a) * 1j * kl * T + (0.125 + a ** 2) * kl ** 2 * T)
         + 4 * np.pi * b ** 2 * (a + 0.5) * C * circ)
    return L, M


def flap_constants(c):
    """Theodorsen's flap functions ``T1, T3, T4, T5, T7, T8, T10, T11, T12`` (NACA Report 496) of the hinge ``c``
    (semichords aft of mid-chord), as a dict of arrays."""
    c = np.asarray(c, float)
    s, p = np.sqrt(np.maximum(1.0 - c ** 2, 0.0)), np.arccos(np.clip(c, -1.0, 1.0))
    return {"T1": -s * (2.0 + c ** 2) / 3.0 + c * p,
            "T3": (-(0.125 + c ** 2) * p ** 2 + 0.25 * c * s * p * (7.0 + 2.0 * c ** 2)
                   - 0.125 * (1.0 - c ** 2) * (5.0 * c ** 2 + 4.0)),
            "T4": -p + c * s, "T5": -(1.0 - c ** 2) - p ** 2 + 2.0 * c * s * p,
            "T7": -(0.125 + c ** 2) * p + 0.125 * c * s * (7.0 + 2.0 * c ** 2),
            "T8": -s * (2.0 * c ** 2 + 1.0) / 3.0 + c * p, "T10": s + p,
            "T11": p * (1.0 - 2.0 * c) + s * (2.0 - c), "T12": s * (2.0 + c) - p * (2.0 * c + 1.0)}


def _flap_loads(kl, b, c, W, T, D, C):
    """Trailing-edge flap hinged at ``c`` (semichords aft of mid-chord): ``(L, M, H)`` per unit span and ``q``.
    ``L`` (up) and ``M`` (nose up, about mid-chord) are the loads due to the flap angle ``D`` (trailing edge down,
    relative to the chord); ``H`` is the whole hinge moment (trailing edge down) due to the heave ``W`` and the pitch
    ``T`` at mid-chord and to ``D``.  Theodorsen's equations with ``a = 0``; ``C`` as in :func:`_section_loads`."""
    t = {n: x[:, None] for n, x in flap_constants(c).items()}
    kl, b, c, C = kl[:, None], b[:, None], np.asarray(c, float)[:, None], C[:, None]
    ik = 1j * kl
    T9 = (1.0 - c ** 2) ** 1.5 / 6.0
    T13 = -0.5 * (t["T7"] + c * t["T1"])
    circ_d = (t["T10"] + 0.5 * ik * t["T11"]) * D / np.pi
    circ = -ik * W / b + T + 0.5 * ik * T + circ_d
    L = 2 * b * (-ik * t["T4"] + kl ** 2 * t["T1"]) * D + 4 * np.pi * b * C * circ_d
    M = (-2 * b ** 2 * (t["T4"] + t["T10"] + ik * (t["T1"] - t["T8"] - c * t["T4"] + 0.5 * t["T11"])
                        + kl ** 2 * (t["T7"] + c * t["T1"])) * D + 2 * np.pi * b ** 2 * C * circ_d)
    H = (-2 * b ** 2 * (-(2 * T9 + t["T1"] + 0.5 * t["T4"]) * ik * T - 2 * T13 * kl ** 2 * T
                        - t["T1"] * kl ** 2 * W / b
                        + (t["T5"] - t["T4"] * t["T10"] - 0.5 * ik * t["T4"] * t["T11"] + kl ** 2 * t["T3"]) * D / np.pi)
         - 2 * b ** 2 * t["T12"] * C * circ)
    return L, M, H


def flap_gust_hinge(b, c, S):
    """Hinge moment (trailing edge down, per unit span, ``q`` and ``w_g / U``) of a sinusoidal gust: the load of the
    Sears problem has the chordwise shape ``sqrt((1 - x) / (1 + x))`` at every frequency, so it is the hinge moment
    of the circulatory part with the Sears function ``S``."""
    return -2 * b ** 2 * flap_constants(c)["T12"] * S


def joined_rows(mesh, tol: float = 0.05):
    """Box rows of the strips: the rows of surfaces that follow each other along the chord (a wing and a flap given as
    two surfaces that meet at the hinge line) are one section.  Two rows join when their side edges are the same
    lines and the gap between them is at most ``tol`` of the smaller chord.

    Returns ``(rows, starts, apart)``: box indices per strip (LE -> TE), the positions in each row at which a further
    surface begins, and the pairs of surface numbers that meet although their span divisions differ (not joined)."""
    rows = [np.asarray(idx) for _, idx in mesh.strips()]
    c = np.asarray(mesh.corners, float)
    le = np.array([c[i[0], [0, 1]] for i in rows])            # inboard and outboard point of the leading edge
    te = np.array([c[i[-1], [3, 2]] for i in rows])
    chord = (te - le)[:, :, 0].mean(axis=1)
    sid = np.array([int(mesh.surface_id[i[0]]) for i in rows])
    wid = np.linalg.norm((le[:, 1] - le[:, 0])[:, 1:], axis=1)
    after, before, apart = {}, {}, set()
    for a in range(len(rows)):
        d = le - te[a]                                        # rows whose leading edge lies on this trailing edge
        near = ((sid != sid[a]) & (np.abs(d[:, :, 0]).max(axis=1) <= tol * np.minimum(chord, chord[a])))
        side = np.linalg.norm(d[:, :, 1:], axis=2).max(axis=1)
        same = np.flatnonzero(near & (side <= 0.01 * wid[a]))
        if same.size:
            b = int(same[np.argmin(side[same])])
            if b not in before:
                after[a], before[b] = b, a
            continue
        for b in np.flatnonzero((sid != sid[a]) & (np.abs(le[:, :, 0].mean(axis=1) - te[a, :, 0].mean())
                                                   <= tol * np.minimum(chord, chord[a]))):
            u = le[b, 1, 1:] - le[b, 0, 1:]                   # same plane and a common piece of span
            s = [float((te[a, j, 1:] - le[b, 0, 1:]) @ u) / wid[b] ** 2 for j in (0, 1)]
            off = max(float(np.linalg.norm(te[a, j, 1:] - le[b, 0, 1:] - s[j] * u)) for j in (0, 1))
            if off <= 0.01 * wid[a] and min(max(s), 1.0) - max(min(s), 0.0) > 0.05:
                apart.add((int(sid[a]), int(sid[b])))
    out, starts = [], []
    for a in range(len(rows)):
        if a in before:
            continue
        chain = [a]
        while chain[-1] in after:
            chain.append(after[chain[-1]])
        out.append(np.concatenate([rows[i] for i in chain]))
        starts.append([int(x) for x in np.cumsum([len(rows[i]) for i in chain[:-1]])])
    return out, starts, sorted(apart)


def mesh_strips(mesh, modes, hinge=None, join=True, parts=None):
    """Strips of an aero mesh (one per spanwise row of boxes, :meth:`flaap.geometry.AeroMesh.strips`) with the
    mode shape of each reduced to a rigid chord: ``dict`` of arrays over the strips - ``boxes`` (list of box
    indices, LE -> TE), ``x_le``, ``chord`` (streamwise, mean of the inboard and outboard edges), ``width``
    (in the plane of the boxes), ``x_mid`` (mid-chord), ``W`` / ``T`` (n, nm): heave along the box normal at
    mid-chord and nose-up pitch, area-weighted over the boxes from the splined displacement ``h_c`` and slope
    ``hx_c`` at the collocation points (exact for a mode that moves the chord rigidly), ``bend`` (n,): the largest
    relative chordwise bending of the modes on the strip, ``|h_c - (rigid chord)| / (|W| + chord (|T| + |D|))``
    (``mode_bend`` (nm,): the largest of each mode).

    A column without displacement (``h_c`` = 0) prescribes the flow angle of the boxes (:func:`~flaap.aero.gaf.
    rigid_aero_modes`, the jig shape): ``given`` (nm,) marks it, its ``W`` is 0 and ``camber`` (N, nm) holds what the
    rigid chord leaves of the angle, nose-up positive.

    ``hinge`` (N,): hinge line x of every control-surface box, nan elsewhere (default: the ``controlN`` surfaces of
    the mesh).  On a strip with a control the chord ahead of the hinge gives ``W`` and ``T``, the boxes behind it
    the control rotation ``D`` (n, nm; trailing edge down, relative to the chord); ``x_hinge`` (n,) is nan on a
    strip without control.  A surface that moves as a whole (control on every box of the strip) is a rigid chord:
    its rotation is part of ``W`` and ``T``.

    ``join``: rows of surfaces that meet along the chord are one strip (:func:`joined_rows`).  ``parts`` (N,): number of
    the structural part each box follows.  On a strip without a control the hinge is the place where a new surface or
    part begins; with several such places, the one where the slopes of the modes jump most."""
    if join:
        rows, starts, apart = joined_rows(mesh)
    else:
        rows, apart = [np.asarray(idx) for _, idx in mesh.strips()], []
        starts = [[] for _ in rows]
    rows = list(enumerate(rows))
    if hinge is None:
        hinge = np.full(len(mesh.area), np.nan)
        for x in (getattr(mesh, "control", None) or {}).values():
            x = np.asarray(x, float)
            on = np.isfinite(x)
            for _, idx in rows:
                if on[idx].all():                              # all-movable surface: the whole chord rotates
                    on[idx] = False
            if np.any(on & np.isfinite(hinge) & (np.abs(hinge - x) > 1e-9)):
                raise ValueError("strip theory: two control surfaces with different hinge lines lie on the same "
                                 "boxes (one trailing-edge control per strip)")
            hinge = np.where(on, x, hinge)
    c = mesh.corners
    n, nm = len(rows), modes.h_c.shape[1]
    given = ~np.any(modes.h_c, axis=0) & np.any(modes.hx_c, axis=0)        # flow angle on the boxes, no motion
    out = {"apart": apart, "mode_bend": np.zeros(nm), "given": given, "camber": np.zeros((len(mesh.area), nm), modes.h_c.dtype), "boxes": [], "x_le": np.zeros(n), "chord": np.zeros(n), "width": np.zeros(n), "x_mid": np.zeros(n),
           "W": np.zeros((n, nm), modes.h_c.dtype), "T": np.zeros((n, nm), modes.h_c.dtype), "bend": np.zeros(n),
           "D": np.zeros((n, nm), modes.h_c.dtype), "x_hinge": np.full(n, np.nan)}
    for s, (_, idx) in enumerate(rows):
        i0, i1 = idx[0], idx[-1]
        x_le = 0.5 * (c[i0, 0, 0] + c[i0, 1, 0])
        x_te = 0.5 * (c[i1, 3, 0] + c[i1, 2, 0])
        chord = x_te - x_le
        x_mid = x_le + 0.5 * chord
        A = mesh.area[idx][:, None]
        xc = mesh.colloc[idx, 0][:, None]
        hc, hx = modes.h_c[idx], modes.hx_c[idx]
        xh = np.asarray(hinge, float)[idx]
        fl = np.isfinite(xh)
        if fl.all():                                           # all-movable surface: a rigid chord
            fl = np.zeros_like(fl)
        if not fl.any():
            at = set(starts[s])
            if parts is not None:
                at |= {int(i) + 1 for i in np.flatnonzero(np.diff(np.asarray(parts)[idx]))}
            jump = {}
            for i in at:
                d = (np.average(hx[i:], axis=0, weights=A[i:, 0]) - np.average(hx[:i], axis=0, weights=A[:i, 0]))
                jump[i] = float(np.abs(np.where(given, 0.0, d)).max(initial=0.0))
            i = max(jump, key=jump.get, default=None)
            if i is not None and jump[i] > 1e-9 * max(float(np.abs(hx).max(initial=0.0)), 1e-300):
                fl = np.arange(len(idx)) >= i
                xh = np.where(fl, 0.5 * (c[idx[i], 0, 0] + c[idx[i], 1, 0]), np.nan)
        if fl.any() and (np.ptp(xh[fl]) > 1e-6 * chord or not fl[np.argmax(fl):].all()):
            raise ValueError("strip theory: one trailing-edge control surface per strip")
        F = A * ~fl[:, None]                                   # the chord ahead of the hinge
        T = -(F * hx).sum(axis=0) / F.sum()                    # nose-up pitch: h falls aft
        T = np.where(given, -(A * hx).sum(axis=0) / A.sum(), T)                  # one mean line, no hinge in it
        W = (F * (hc + hx * (x_mid - xc))).sum(axis=0) / F.sum()
        rigid = W[None, :] - T[None, :] * (xc - x_mid)
        if fl.any():
            R = A[fl]
            D = np.where(given, 0.0, -(R * hx[fl]).sum(axis=0) / R.sum() - T)
            out["D"][s], out["x_hinge"][s] = D, xh[fl][0]
            rigid = rigid - D[None, :] * np.where(fl, xc[:, 0] - xh[fl][0], 0.0)[:, None]
        if given.any():
            W = np.where(given, 0.0, W)
            out["camber"][idx] = np.where(given, -hx - T, 0.0)
        scale = np.maximum(np.abs(W) + chord * (np.abs(T) + np.abs(out["D"][s])), 1e-300)
        out["boxes"].append(idx)
        out["x_le"][s], out["chord"][s], out["x_mid"][s] = x_le, chord, x_mid
        out["width"][s] = 2.0 * float(mesh.e[i0])
        out["W"][s], out["T"][s] = W, T
        big = (scale > 1e-9 * max(float(scale.max()), 1e-300)) & ~given
        ratio = np.where(big, np.abs(hc - rigid).max(axis=0) / scale, 0.0)
        out["bend"][s] = float(ratio.max(initial=0.0))
        out["mode_bend"] = np.maximum(out["mode_bend"], ratio)
    return out


def strip_pressure_bases(mesh, st) -> list[np.ndarray]:
    """Per strip the matrix ``P`` (boxes, 2 or 3) with ``dCp = P [L, M, H]``: the box pressures that carry the section
    lift, the nose-up moment about mid-chord and (strips with a control) the hinge moment, all per unit span and unit
    dynamic pressure, exactly.  Shapes: flat-plate loading (centre at the quarter chord), the elliptic loading of
    apparent mass (centre at mid-chord), and a flat-plate loading on the control alone.  Raises when a strip has too
    few boxes."""
    c, xf = mesh.corners, 0.5 * (mesh.A[:, 0] + mesh.B[:, 0])
    out = []
    for s, idx in enumerate(st["boxes"]):
        idx = np.asarray(idx, int)
        xh = float(st["x_hinge"][s]) if "x_hinge" in st else np.nan
        need = 3 if np.isfinite(xh) else 2
        if idx.size < need:
            raise ValueError(f"strip theory: the box loads need at least {need} boxes along the chord"
                             + (" of a strip with a control surface" if need == 3 else ""))
        le = (0.5 * (c[idx, 0, 0] + c[idx, 1, 0]) - st["x_le"][s]) / st["chord"][s]
        te = (0.5 * (c[idx, 3, 0] + c[idx, 2, 0]) - st["x_le"][s]) / st["chord"][s]
        th0, th1 = (np.arccos(np.clip(1 - 2 * x, -1, 1)) for x in (le, te))
        shapes = [(th1 + np.sin(th1) - th0 - np.sin(th0)) / (te - le),
                  (th1 - 0.5 * np.sin(2 * th1) - th0 + 0.5 * np.sin(2 * th0)) / (te - le)]
        F = mesh.area[idx] / st["width"][s]                              # force per unit span of dCp = 1
        rows = [F, -F * (xf[idx] - st["x_mid"][s])]
        if need == 3:
            on = 0.5 * (le + te) * st["chord"][s] + st["x_le"][s] > xh
            z = np.clip((np.stack([le, te]) * st["chord"][s] + st["x_le"][s] - xh)
                        / (st["x_le"][s] + st["chord"][s] - xh), 0, 1)
            t0, t1 = np.arccos(1 - 2 * z)
            shapes.append(np.where(on, (t1 + np.sin(t1) - t0 - np.sin(t0)) / (te - le), 0.0))
            rows.append(np.where(on, -F * (xf[idx] - xh), 0.0))
        B = np.array(shapes).T
        out.append(B @ np.linalg.inv(np.array(rows) @ B))
    return out


def _chordwise_loads(mesh, st, s):
    """Steady thin-aerofoil loads of a flow angle that varies along the chord of strip ``s`` (camber, pitch rate):
    ``(P, B, R)`` with ``dCp = P angle`` on its boxes, ``B angle`` the ``[L, M, H]`` which these box pressures carry
    and ``R angle`` the section loads to use (per unit span and dynamic pressure; nose-up moment about mid-chord,
    hinge moment behind ``x_hinge``).  ``P``: two-dimensional lumped vortices on the box quarter chords with the
    condition at the three-quarter chords.  Lift and moment come from the integrals of thin-aerofoil theory over the
    angle, linear between the collocation points: exact for a parabolic mean line and a pitch rate from two boxes up."""
    idx = np.asarray(st["boxes"][s], int)
    c = mesh.corners
    le, te = 0.5 * (c[idx, 0, 0] + c[idx, 1, 0]), 0.5 * (c[idx, 3, 0] + c[idx, 2, 0])
    dx = te - le
    xv, xc = le + 0.25 * dx, le + 0.75 * dx
    P = np.linalg.inv(dx[None, :] / (4.0 * np.pi * (xc[:, None] - xv[None, :])))
    xh = float(st["x_hinge"][s]) if "x_hinge" in st else np.nan
    on = 0.5 * (le + te) > xh if np.isfinite(xh) else np.zeros(idx.size, bool)
    B = np.array([dx, -dx * (xv - st["x_mid"][s]), np.where(on, -dx * (xv - xh), 0.0)]) @ P
    R = B.copy()
    if idx.size > 1:
        chord = float(st["chord"][s])
        th = np.pi * (np.arange(720) + 0.5) / 720
        x = st["x_le"][s] + 0.5 * chord * (1.0 - np.cos(th))
        i = np.clip(np.searchsorted(xc, x) - 1, 0, idx.size - 2)
        f = (x - xc[i]) / (xc[i + 1] - xc[i])
        G = np.zeros((th.size, idx.size))                       # angle at x from the angles of the boxes
        G[np.arange(th.size), i], G[np.arange(th.size), i + 1] = 1.0 - f, f
        dth = np.pi / th.size
        R[0] = 2.0 * chord * dth * (1.0 - np.cos(th)) @ G
        R[1] = 0.5 * chord ** 2 * dth * (np.cos(th) - np.cos(2 * th)) @ G + 0.25 * chord * R[0]
    return P, B, R


def strip_mesh_table(mesh, modes, mach, bref, kvals, circulation_kind="exact", lift_slope_factor=None,
                     gust=True, x_gust0=None, names=None, strips=None, pressures=False) -> GAFTable:
    """Strip-theory GAF table on the boxes of an aero mesh (``aero_method strip``).

    Every spanwise box row is a strip (:func:`mesh_strips`); its loads per unit span are Theodorsen's
    (:func:`_section_loads`, reference axis at mid-chord) with the local reduced frequency ``k b / bref`` and the
    circulation function ``circulation_kind`` (:func:`circulation`), times the strip width:
    ``Q_ij = sum_s width_s (L_sj W_si + M_sj T_si)``.  ``lift_slope_factor``: factor on the circulatory part
    (default the Prandtl-Glauert ``1 / sqrt(1 - M^2)``; 1 for Nastran PAERO4 CLA = 0).  Gust column (``gust``):
    Sears function at mid-chord, phase ``exp(-i k (x_mid - x_gust0) / bref)`` (``x_gust0`` default: the most
    upstream leading edge).  Strip theory gives section loads, so ``cp`` is None unless ``pressures``: then the boxes
    of each strip carry them (:func:`strip_pressure_bases`), for span loads, stations and nodal loads.
    ``lift_slope_factor`` may be an array (one per strip).
    ``strips``: a precomputed :func:`mesh_strips` result.  Optional entries of it: ``factor`` (n,) on all loads of a
    strip (Nastran: cosine of the quarter-chord sweep) and ``weights`` (n, 3), the correction factors of the force,
    the moment about the strip quarter-chord and the hinge moment."""
    st = mesh_strips(mesh, modes) if strips is None else strips
    kvals = np.atleast_1d(np.asarray(kvals, float))
    b = 0.5 * st["chord"]
    a = np.zeros_like(b)                                       # reference axis: mid-chord
    if lift_slope_factor is None:
        lift_slope_factor = 1.0 / np.sqrt(1.0 - float(mach) ** 2) if float(mach) < 1.0 else np.nan
    if not np.all(np.isfinite(lift_slope_factor)):
        raise ValueError("strip theory is subsonic: mach must be below 1")
    x0 = float(np.min(st["x_le"])) if x_gust0 is None else float(x_gust0)
    W, T, wd = st["W"], st["T"], st["width"][:, None]
    nm = W.shape[1]
    D = st.get("D", np.zeros_like(W))
    xh = np.asarray(st.get("x_hinge", np.full(len(b), np.nan)), float)
    fl = np.isfinite(xh)
    ch = (xh[fl] - st["x_mid"][fl]) / b[fl]
    given = np.asarray(st.get("given", np.zeros(nm, bool)), bool)
    Wr, Tr, Dr = (np.where(given, 0.0, x) for x in (W, T, D))        # a given flow angle takes no work of the loads
    bent = given & (np.abs(st["camber"]).max(axis=0) > 1e-12) if given.any() else given
    curve = [_chordwise_loads(mesh, st, s) for s in range(len(b))] if bent.any() else []
    fac = np.asarray(st.get("factor", np.ones(len(b))), float)
    wt = np.asarray(st.get("weights", np.ones((len(b), 3))), float)
    wl, wm, wh = (wt * fac[:, None]).T

    def weigh(L, M):
        # moment about mid-chord = moment about the quarter-chord + lift x half semichord
        arm = 0.5 * (b if L.ndim == 1 else b[:, None])
        fl_, fm_ = (wl, wm) if L.ndim == 1 else (wl[:, None], wm[:, None])
        return fl_ * L, fm_ * (M - L * arm) + fl_ * L * arm

    Q = np.zeros((kvals.size, nm, nm), complex)
    Qg = np.zeros((kvals.size, nm), complex) if gust else None
    P = strip_pressure_bases(mesh, st) if pressures else []
    cp = np.zeros((kvals.size, mesh.n, nm), complex) if pressures else None
    cpg = np.zeros((kvals.size, mesh.n), complex) if pressures and gust else None

    def along_the_chord(C):
        """Section loads and box pressures of the part of a given flow angle that is no rigid chord."""
        LMH, box = np.zeros((3, len(b), nm), complex), np.zeros((mesh.n, nm), complex)
        for s, (p, q, r) in enumerate(curve):
            idx = np.asarray(st["boxes"][s], int)
            ang = np.where(bent, st["camber"][idx], 0.0) * C[s]
            LMH[:, s] = r @ ang
            if pressures:                                      # its own shape along the chord: no net section loads
                box[idx] = (p @ ang - P[s] @ (q @ ang)[: P[s].shape[1]]) * fac[s]
        return LMH, box

    def spread(to, L, M, H):
        for s, (idx, p) in enumerate(zip(st["boxes"], P)):
            to[np.asarray(idx, int)] = p @ np.array([L[s], M[s], H[s]][: p.shape[1]])

    for n, kr in enumerate(kvals):
        Hs, Hgs = np.zeros(W.shape, complex), np.zeros(len(b), complex)
        kl = kr * b / bref
        C = circulation(kl, circulation_kind) * lift_slope_factor
        # a uniform flow angle is a heave velocity (no pitch rate): W = i b angle / k
        plunge = np.asarray(given)[None, :] & (kl > 0)[:, None]
        We = np.where(plunge, 1j * T * (b / np.where(kl > 0, kl, 1.0))[:, None], W)
        Te = np.where(plunge, 0.0, T)
        L, M = _section_loads(kl, b, a, We, Te, C)
        if fl.any():
            Lf, Mf, H = _flap_loads(kl[fl], b[fl], ch, We[fl], Te[fl], D[fl], C[fl])
            L[fl], M[fl] = L[fl] + Lf, M[fl] + Mf
            Hs[fl] = wh[fl, None] * H
        box = 0.0
        if curve:
            (Lc, Mc, Hc), box = along_the_chord(C)
            L, M, Hs = L + Lc, M + Mc, Hs + wh[:, None] * Hc
        Q[n] += (Dr * wd).T @ Hs
        L, M = weigh(L, M)
        Q[n] += (Wr * wd).T @ L + (Tr * wd).T @ M
        if pressures:
            spread(cp[n], L, M, Hs)
            cp[n] += box
        if gust:
            S = sears(kl) * lift_slope_factor
            ph = np.exp(-1j * kr * (st["x_mid"] - x0) / bref)
            Lg = 4 * np.pi * b * S * ph
            Mg = 4 * np.pi * b ** 2 * (a + 0.5) * S * ph
            if fl.any():
                Hg = flap_gust_hinge(b[fl], ch, S[fl] * ph[fl]) * wh[fl]
                Hgs[fl] = Hg
                Qg[n] += (Dr[fl] * wd[fl]).T @ Hg
            Lg, Mg = weigh(Lg, Mg)
            Qg[n] += (Wr * wd).T @ Lg + (Tr * wd).T @ Mg
            if pressures:
                spread(cpg[n], Lg, Mg, Hgs)
    names = list(names) if names else (list(modes.names) if getattr(modes, "names", None) else
                                       [f"mode{i + 1}" for i in range(nm)])
    return GAFTable(kvals, Q, Qg, float(mach), float(bref), names, cp, cpg, sectional=True)
