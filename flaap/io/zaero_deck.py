"""ZAERO bulk data as ``aero_deck``: AEROZ, CAERO7, BODY7, SPLINE0-3, ATTACH, AESURFZ, AESLINK, TRIM -> ``DeckAero``.

:func:`flaap.io.nastran_aero.read_aero_deck` hands a deck with AEROZ / CAERO7 / BODY7 cards to
:func:`read_zaero_deck`; everything behind it (surfaces, controls, splines, bodies, trim keys) is the code of the
Nastran aero decks.

The ZAERO manual is not in this repository.  The card fields follow the public pyNastran reader of the ZAERO cards
(https://github.com/SteveDoyle2/pyNastran, ``bdf/cards/aero/zaero_cards``) and the CROP deck of the validation
folder.  What neither of them states is an assumption, said in ``DeckAero.notes``, or is not mapped at all:

* the coordinates of ACOORD, CAERO7 and BODY7 are in the aero frame (AEROZ ACSID), coordinate systems (CORD2R)
  are in the frame of the structure;
* the sign of ACOORD DELTA (the incidence that ZAERO puts into the boundary condition) is not stated: it is not
  applied, and a static route stops on it.

TRIM values (ZAERO 9.2 Applications Manual Vol. 1, chapter 4, the forward-swept-wing trim example: units in table 4.3,
signs from its printed stability derivatives beside those of MSC Nastran for the same aircraft):

* ALPHA, BETA and the controls in degrees; ALPHA nose up, BETA wind from the right, a control turns by the right-hand
  rule about the y axis of its CID;
* QRATE = q c / 2V, PRATE = p b / 2V, RRATE = r b / 2V.  PRATE and RRATE turn about +x (aft) and +z (up): positive right
  wing up and nose left, the opposite of FLAAP's roll_rate and yaw_rate;
* TRIMLNK: dependent = COEFF x independent, each in its own unit above (p. 4-36: COEFF times the derivatives of the
  dependent variable are added to those of the independent one), so a control that follows PRATE turns COEFF degrees
  per unit of p b / 2V.  TRIMVAR LOWER / UPPER are in the unit of the variable too;
* PDOT, QDOT, RDOT in rad/s^2 (flag TRUE) or multiples of g in deck length units (flag G).  Their signs are taken
  about the same axes; the example has only zeros there;
* THKCAM 1 / 0: wing camber on / off (FLAAP: the constant normalwash of PAFOIL7);
* PAFOIL7: the mean lines are always used (jig slope); the half thickness and the leading-edge radius only on request
  (``thickness_section deck``, ``tsd_sections deck``: ``DeckAero.sections``), on panels that cover the whole chord;
* a half model (XZSYM YES) carries REFS of the whole aircraft.  ZAERO adds the symmetric and the antisymmetric solution
  of one TRIM card; FLAAP solves the one of the key ``symmetry`` and names the variables of the other one.

Data index ``d[k]`` = field ``k + 2`` of the card; continuation lines start at 8, 16, 24.
"""
from __future__ import annotations

import re

import numpy as np

from ..errors import number_list as _number_list
from .nastran import frame_fault

M_FLIP = np.diag([1.0, -1.0, 1.0])

READ_CARDS = frozenset("AEROZ ACOORD CAERO7 PAFOIL7 AEFACT BODY7 SEGMESH PBODY7 PANLST1 PANLST2 PANLST3 SET1 SETADD "
                       "SPLINE0 SPLINE1 SPLINE2 SPLINE3 ATTACH AESURFZ AESLINK TRIM TRIMVAR TRIMLNK TRIMOBJ TRIMCON TRIMFNC MKAEROZ FLUTTER "
                       "PARAM".split())
#: structural / case cards that may stand in the same file and say nothing about the aero model
_STRUCTURE = ("GRID", "GRDSET", "CORD", "SPC", "MPC", "SUPORT", "MAT", "PSHELL", "PCOMP", "PBAR", "PBEAM", "PROD",
              "PELAS", "PSOLID", "PSHEAR", "PBUSH", "CQUAD", "CTRIA", "CBAR", "CBEAM", "CROD", "CONROD", "CELAS",
              "CHEXA", "CPENTA", "CTETRA", "CSHEAR", "CBUSH", "CONM", "CMASS", "RBE", "RBAR", "EIGR", "ASET", "OMIT",
              "FORCE", "MOMENT", "PLOAD", "GRAV", "LOAD", "ENDDATA", "INCLUDE", "?")
#: aero cards that would change the model when left out
STOP_CARDS = frozenset("CAEROZ BODY7Z PCHFILE AEFACTZ PAFOIL8 CPFACT WT1AJJ WT2AJJ WT1FRC WTUCP".split())
UNIT_M = {"IN": 0.0254, "FT": 0.3048, "M": 1.0, "CM": 0.01, "MM": 0.001}
_VAR = {"ALPHA": "alpha", "BETA": "beta", "PRATE": "roll_rate", "QRATE": "pitch_rate", "RRATE": "yaw_rate"}
_ACC = ("nx", "ny", "nz", "pdot", "qdot", "rdot")
#: variables and equations of the antisymmetric solution of a half model (the others: symmetric)
_ANTI = frozenset(("BETA", "PRATE", "RRATE", "NY", "PDOT", "RDOT"))
#: rates: reference length, sign of FLAAP's rate; angular accelerations: FLAAP key, sign
_RATE = {"QRATE": ("refc", 1.0), "PRATE": ("refb", -1.0), "RRATE": ("refb", -1.0)}
_ANGACC = {"pdot": ("roll_accel", -1.0), "qdot": ("pitch_accel", 1.0), "rdot": ("yaw_accel", -1.0)}


def _err(msg):
    from .nastran_aero import AeroDeckError
    return AeroDeckError(msg)


def _pad(d, n):
    return list(d) + [""] * max(0, n - len(d))


def _num(s, default=0.0):
    from .nastran import _f
    s = str(s).strip()
    return _f(s) if s else default


def _int(s, default=0):
    s = str(s).strip()
    if not s:
        return default
    try:
        return int(s)
    except ValueError:
        x = _num(s)
        if x != int(x):
            raise
        return int(x)


def _yes(s):
    return str(s).strip().upper().startswith("Y")


def _rot_x(deg):
    c, s = np.cos(np.radians(deg)), np.sin(np.radians(deg))
    return np.array([[1.0, 0.0, 0.0], [0.0, c, -s], [0.0, s, c]])


# ------------------------------------------------------------------------------------------------ frames
def aeroz_map(d, frames):
    """``(Q, o, flip)`` of the AEROZ card: aero coordinates ``x_a = Q (x_b - o)``, then y -> -y when FLIP is YES (the
    structure is modelled on the left side, the aero model on the right)."""
    d = _pad(d, 3)
    acsid = _int(d[0])
    if acsid and acsid not in frames:
        raise _err(f"AEROZ ACSID {acsid}: coordinate system not defined")
    if not acsid:
        return np.eye(3), np.zeros(3), _yes(d[2])
    f = frames[acsid]
    if f.kind != "R":
        raise _err(f"AEROZ ACSID {acsid}: the aerodynamic frame must be rectangular (CORD2R / CORD1R)")
    return np.array(f.R, float), np.array(f.origin, float), _yes(d[2])


def frame_in(f, Q, o, flip):
    """Frame ``f`` (basic) in the aero coordinates of :func:`aeroz_map`.  Under the mirror the y axis - a rotation axis
    (hinge line, spline axis) - is reflected as a pseudo-vector, so the frame stays right-handed and a positive rotation
    stays the mirror image of the positive rotation of the deck."""
    from .nastran import Frame
    R = np.asarray(f.R, float) @ Q.T
    org = Q @ (np.asarray(f.origin, float) - o)
    if flip:
        R = R @ M_FLIP
        R[1] *= -1.0
        org = M_FLIP @ org
    return Frame(f.kind, org, R)


def structure_transform(d, frames, ls):
    """The map basic -> aero frame of the structure as a :class:`flaap.structures.transform.Transform` (SI), ``None``
    when the two are the same."""
    from ..structures.transform import Transform, transform_from_matrix
    Q, o, flip = aeroz_map(d, frames)
    if not flip:
        if np.abs(Q - np.eye(3)).max() <= 1e-6 and np.abs(o).max() <= 1e-12:
            return None
        return transform_from_matrix(Q, tuple(-ls * (Q @ o)))
    T = transform_from_matrix(M_FLIP @ Q @ M_FLIP, tuple(-ls * (M_FLIP @ Q @ o)))
    return Transform("y", T.rotations, T.translate)


# ------------------------------------------------------------------------------------------------ geometry
def _acoords(by):
    """``{id: (origin, DELTA, THETA)}``."""
    out = {0: (np.zeros(3), 0.0, 0.0)}
    for d in by.get("ACOORD", []):
        d = _pad(d, 6)
        out[_int(d[0])] = (np.array([_num(x) for x in d[1:4]]), _num(d[4]), _num(d[5]))
    return out


def _divisions(aefact, aid, what):
    """AEFACT division points in percent -> fractions through the CAERO1 rule (sub-ranges allowed)."""
    from .nastran_aero import _division_list
    if aid not in aefact:
        raise _err(f"{what}: AEFACT {aid} not found")
    return _division_list([x / 100.0 for x in aefact[aid]], f"{what} AEFACT {aid} (percent)")


def _camber_line(aefact, pid, itax, icam, what):
    """``(x fraction, z fraction, linear)`` of one camber line of a PAFOIL7 (None without camber)."""
    if not icam:
        return None
    ax, ac = abs(itax), abs(icam)
    for a in (ax, ac):
        if a not in aefact:
            raise _err(f"PAFOIL7 {pid}: {what} AEFACT {a} not found")
    x, z = np.asarray(aefact[ax], float) / 100.0, np.asarray(aefact[ac], float) / 100.0
    if x.size != z.size or x.size < 2 or np.any(np.diff(x) <= 0):
        raise _err(f"PAFOIL7 {pid}: the {what} AEFACT {ac} needs one value per chord station of AEFACT {ax} "
                   f"({z.size} and {x.size}), with increasing stations")
    return x, z, itax < 0


def _foil_line(line, radius=0.0, scale=1.0):
    """Callable ``f(xi)`` with ``f.slope`` (d of half the total thickness, or of the camber: ``scale`` 1/2 or 1) of a
    PAFOIL7 table.  Cubic tables carry the round leading edge as ``sqrt(2 r x)`` (``radius`` r in chords) and the spline
    takes the rest; linear tables (ITAX < 0) are joined by straight lines and have no use for the radius."""
    x, z, linear = line
    total = 1.0 / scale
    if linear or x.size < 4:
        def f(xi):
            return total * np.interp(np.asarray(xi, float), x, z)

        def df(xi):
            return camber_slope(line, np.asarray(xi, float))
    else:
        from scipy.interpolate import CubicSpline
        r = max(float(radius), 0.0)
        S = CubicSpline(x, z - np.sqrt(2.0 * r * x))
        dS = S.derivative()

        def f(xi):
            q = np.clip(np.asarray(xi, float), x[0], x[-1])
            return total * (S(q) + np.sqrt(2.0 * r * q))

        def df(xi):
            q = np.clip(np.asarray(xi, float), max(x[0], 1e-8), x[-1])
            return dS(q) + np.sqrt(0.5 * r / q)
    f.slope = df
    return f


def _mix(f, g, w):
    """``(1 - w) f + w g`` of two lines of :func:`_foil_line` (None = zero)."""
    parts = [(c, h) for c, h in ((1.0 - w, f), (w, g)) if h is not None and c != 0.0]
    if not parts:
        return None
    if len(parts) == 1 and parts[0][0] == 1.0:
        return parts[0][1]

    def m(xi):
        return sum(c * h(xi) for c, h in parts)
    m.slope = lambda xi: sum(c * h.slope(xi) for c, h in parts)
    return m


def _foil_sections(aefact, pid, f, camber, eta, up, notes):
    """Root and tip :class:`flaap.aero.sections.Section` of a panel that covers the span fractions ``eta`` of its
    CAERO7.  ``f`` = fields of the PAFOIL7 card (the half thickness is doubled); ``camber`` = its two mean lines, ``up``
    = +1 when their positive side is the one FLAAP calls the upper side of the surface, else -1."""
    from ..aero.sections import Section
    thick = []
    for k, r, end in ((2, 4, "root"), (5, 7, "tip")):
        line = _camber_line(aefact, pid, _int(f[1]), _int(f[k]), f"{end} half thickness")
        if line is None:
            thick.append(None)
            continue
        if float(line[1].min()) < 0:
            raise _err(f"PAFOIL7 {pid}: a {end} half thickness of AEFACT {abs(_int(f[k]))} is negative")
        t = _foil_line(line, _num(f[r]), 0.5)
        q = np.linspace(line[0][0], line[0][-1], 401)
        nose = 0.0 if line[2] or line[0].size < 4 else np.sqrt(2.0 * max(_num(f[r]), 0.0) * line[0][1])
        if nose > 2.0 * line[1][1] or float(t(q).min()) < -2e-3:
            notes.append(f"PAFOIL7 {pid}: the {end} leading-edge radius {_num(f[r]):g} (chords) does not fit the "
                         "half-thickness table; the curve between its points leaves the table. Check the radius")
        thick.append(t)
    mean = [None if c is None else _foil_line((c[0], up * c[1], c[2])) for c in camber]
    if all(x is None for x in (*thick, *mean)):
        return None
    return tuple(Section(f"pafoil7_{pid}_" + {0.0: "root", 1.0: "tip"}.get(w, f"at_{w:.3g}"),
                         _mix(*thick, w), _mix(*mean, w), source=f"PAFOIL7 {pid}", is_file=True) for w in eta)


def camber_slope(line, xc):
    """d(z/c)/d(x/c) of a camber line at the chord fractions ``xc``."""
    if line is None:
        return np.zeros(np.shape(xc))
    x, z, linear = line
    if linear or x.size < 4:
        k = np.clip(np.searchsorted(x, xc, side="right") - 1, 0, x.size - 2)
        return (z[k + 1] - z[k]) / (x[k + 1] - x[k])
    from scipy.interpolate import CubicSpline
    return CubicSpline(x, z)(np.clip(xc, x[0], x[-1]), 1)


def _wings(by, aefact, acoord, body_ids, half, one_side, notes, static_only):
    """CAERO7 cards -> ``(surfaces, caero records, box_index, camber, attached body ids, left panels, sections)``."""
    from ..geometry import Surface
    foils = {_int(d[0]): _pad(d, 8) for d in by.get("PAFOIL7", []) if d and d[0]}
    surfaces, caero, index, camber, attached = [], [], {}, {}, set()
    left, thick, part, ztaic, first, sections = [], [], [], [], 0, {}
    for d in sorted(by.get("CAERO7", []), key=lambda d: _int(d[0])):
        d = _pad(d, 24)
        wid, label, ac = _int(d[0]), d[1].strip(), _int(d[2])
        what = f"CAERO7 {wid}"
        if ac not in acoord:
            raise _err(f"{what}: ACOORD {ac} not found")
        org, delta, theta = acoord[ac]
        R = _rot_x(theta)
        p1 = org + R @ np.array([_num(x) for x in d[8:11]])
        p4 = org + R @ np.array([_num(x) for x in d[16:19]])
        c1, c4 = _num(d[11]), _num(d[19])
        tol = 1e-6 * max(float(np.abs([p1, p4]).max()), c1, c4, 1e-30)
        if min(p1[1], p4[1]) < -tol and (half or one_side):
            if half:
                raise _err(f"{what}: the panel lies at y < 0, but AEROZ XZSYM says that only the right half is modelled")
            left.append((wid, p1, p4, c1, c4))
            continue
        if _int(d[6]):
            ztaic.append(wid)
        ns, nc = _int(d[3]) - 1, _int(d[4]) - 1
        span, chord, chord_tip = "linear", "linear", None
        q1, q4, qc1, qc4, eta, whole = p1, p4, c1, c4, (0.0, 1.0), True
        if _int(d[5]):
            span, (a, b) = _divisions(aefact, abs(_int(d[5])), f"{what} LSPAN")
            ns = len(span) - 1
            if (a, b) != (0.0, 1.0):
                q1, q4 = p1 + a * (p4 - p1), p1 + b * (p4 - p1)
                qc1, qc4 = c1 + a * (c4 - c1), c1 + b * (c4 - c1)
                eta = (a, b)
        lr, lt = abs(_int(d[12])), abs(_int(d[20]))
        if lr or lt:
            chord, (a, b) = _divisions(aefact, lr or lt, f"{what} LRCHD")
            nc = len(chord) - 1
            at, bt = a, b
            if lr and lt and lt != lr:
                chord_tip, (at, bt) = _divisions(aefact, lt, f"{what} LTCHD")
                if len(chord_tip) != len(chord):
                    raise _err(f"{what}: LRCHD AEFACT {lr} and LTCHD AEFACT {lt} have a different number of "
                               f"division points ({len(chord)} and {len(chord_tip)})")
                if eta != (0.0, 1.0):
                    cr, ct = np.asarray(chord), np.asarray(chord_tip)
                    chord = [float(x) for x in cr + eta[0] * (ct - cr)]
                    chord_tip = [float(x) for x in cr + eta[1] * (ct - cr)]
            if (a, b) != (0.0, 1.0) or (at, bt) != (0.0, 1.0):
                whole = False
                q1, qc1 = q1 + np.array([a * qc1, 0, 0]), (b - a) * qc1
                q4, qc4 = q4 + np.array([at * qc4, 0, 0]), (bt - at) * qc4
        if ns < 1 or nc < 1:
            raise _err(f"{what}: NSPAN and NCHORD count the division points; at least 2 are needed for one box")
        name = re.sub(r"[^a-z0-9]+", "_", f"{label or 'wing'}_{wid}".lower()).strip("_")
        kw = dict(nchord=nc, nspan=ns, chord_spacing=chord, span_spacing=span)
        if chord_tip is not None and list(chord_tip) != list(chord):
            from ..launcher.builder import TaperedSpacingSurface
            sf = TaperedSpacingSurface(name, tuple(q1), qc1, tuple(q4), qc4, **kw, chord_spacing_tip=chord_tip)
        else:
            sf = Surface(name, tuple(q1), qc1, tuple(q4), qc4, **kw)
        surfaces.append(sf)
        for j in range(ns):
            for i in range(nc):
                bid = wid + j * nc + i
                if bid in index:
                    raise _err(f"{what}: box {bid} is already a box of another CAERO7 (the box ids run from WID)")
                index[bid] = first + j * nc + i
        caero.append({"eid": wid, "nspan": ns, "nchord": nc, "first": first, "nbox": ns * nc, "card": "CAERO7",
                      "label": label})
        attached |= {_int(d[k]) for k in (13, 21) if _int(d[k]) in body_ids}
        pf = _int(d[7])
        if pf:
            if pf not in foils:
                raise _err(f"{what}: PAFOIL7 {pf} not found")
            f = foils[pf]
            zr = _camber_line(aefact, pf, _int(f[1]), _int(f[3]), "root camber")
            zt = _camber_line(aefact, pf, _int(f[1]), _int(f[6]), "tip camber")
            if zr is not None or zt is not None:
                camber[wid] = {"root": zr, "tip": zt, "p1": p1, "p4": p4, "c1": c1, "c4": c4,
                               "up": R @ np.array([0.0, 0.0, 1.0]), "first": first, "nbox": ns * nc}
            if whole:
                e = np.subtract(sf.tip_le, sf.root_le)
                side = float((R @ np.array([0.0, 0.0, 1.0])) @ np.array([0.0, -e[2], e[1]])) * sf.jig_sign
                pair = _foil_sections(aefact, pf, f, (zr, zt), eta, 1.0 if side >= 0 else -1.0, notes)
                if pair is not None:
                    sections[name] = pair
            if _int(f[2]) or _int(f[5]):
                (thick if whole else part).append(wid)
        if delta:
            static_only[f"ACOORD {ac} DELTA (incidence of {what})"] = 1
            notes.append(f"ACOORD {ac} DELTA {delta:g} deg ({what}): ZAERO applies it in the boundary condition, not in "
                         "the geometry; its sign is not known here, so it is not applied. It does not change flutter "
                         "or gust results; for a static route set it to 0 and give the incidence as a straight PAFOIL7 "
                         "mean line (0 at the leading edge, -100 tan(angle) percent of the chord at the trailing edge = "
                         "nose up)")
        first += ns * nc
    if thick:
        notes.append(f"PAFOIL7 thickness of CAERO7 {_number_list(thick)} is used only on request: thickness_section deck "
                     "(zona7, piston order 3) or tsd_sections deck (transonic flow)")
    if part:
        notes.append(f"PAFOIL7 thickness of CAERO7 {_number_list(part)} is not used: the panel covers only a part of the "
                     "chord (LRCHD / LTCHD)")
    if ztaic:
        notes.append(f"CAERO7 {_number_list(ztaic)}: the ZTAIC transonic method is not read; the panels use the "
                     "aero_method of the config (aic_correction or model tsd for transonic flow)")
    for wid, p1, p4, c1, c4 in left:                       # aero full, structure half: the right half stands for both
        ok = any(np.allclose(M_FLIP @ p4, s.root_le, atol=1e-4 * max(c1, c4, 1e-30))
                 and np.allclose(M_FLIP @ p1, s.tip_le, atol=1e-4 * max(c1, c4, 1e-30)) for s in surfaces) \
            or any(np.allclose(M_FLIP @ p1, s.root_le, atol=1e-4 * max(c1, c4, 1e-30))
                   and np.allclose(M_FLIP @ p4, s.tip_le, atol=1e-4 * max(c1, c4, 1e-30)) for s in surfaces)
        if not ok:
            raise _err(f"CAERO7 {wid}: AEROZ XZSYM H2F needs an aero model that is the same on both sides; this panel at "
                       "y < 0 has no mirror image at y > 0")
    if left:
        notes.append(f"AEROZ XZSYM H2F: the left panels CAERO7 {_number_list([x[0] for x in left])} are the mirror "
                     "images of the right ones and are left out (half model with a symmetry plane)")
    return surfaces, caero, index, camber, attached, {x[0] for x in left}, sections


def _bodies(by, aefact, acoord, half, one_side, notes, static_only):
    """BODY7 / SEGMESH cards -> body records with ready section tables (deck units)."""
    seg = {_int(d[0]): d for d in by.get("SEGMESH", []) if d and d[0]}
    out, wake, left = [], [], []
    for d in sorted(by.get("BODY7", []), key=lambda d: _int(d[0])):
        d = _pad(d, 6)
        bid, label, ac = _int(d[0]), d[1].strip(), _int(d[3])
        what = f"BODY7 {bid}"
        if ac not in acoord:
            raise _err(f"{what}: ACOORD {ac} not found")
        org, delta, theta = acoord[ac]
        ids = [_int(x) for x in d[5:] if str(x).strip()]
        ids = ids[:_int(d[4])] if _int(d[4]) else ids
        if not ids:
            raise _err(f"{what}: no SEGMESH given")
        if _int(d[2]):
            wake.append((bid, _int(d[2])))
        tol = 1e-6 * max(float(np.abs(org).max()), 1.0)
        centred = abs(org[1]) <= tol
        if org[1] < -tol and (half or one_side):
            left.append(bid)
            continue
        half_section = centred and (half or one_side)
        R = _rot_x(theta)
        rows, n_rad, n_ax = [], 0, 0                       # rows: (x, type, dy, dz, ry, rz, Y, Z)
        for sid in ids:
            if sid not in seg:
                raise _err(f"{what}: SEGMESH {sid} not found")
            s = _pad(seg[sid], 8)
            na, nr = _int(s[1]), _int(s[2])
            s = _pad(s, 8 + 8 * na)
            n_rad, n_ax = max(n_rad, nr), n_ax + na - 1
            for k in range(na):
                t = s[8 + 8 * k:16 + 8 * k]
                typ, x, cam, yr, zr = _int(t[0], 1), _num(t[1]), _num(t[2]), _num(t[3]), _num(t[4])
                if rows and abs(x - rows[-1][0]) <= tol:
                    continue                               # the first station of a segment repeats the last one
                if rows and x < rows[-1][0]:
                    raise _err(f"{what} SEGMESH {sid}: the stations x must increase ({x:g} after {rows[-1][0]:g})")
                off = R @ np.array([0.0, 0.0, cam])
                if typ == 1:
                    rows.append((x, 1, off[1], off[2], yr, yr, None, None))
                elif typ == 2:
                    if abs(theta) > 1e-9 and abs(yr - zr) > 1e-9 * max(abs(yr), abs(zr)):
                        raise _err(f"{what}: elliptic sections with ACOORD THETA {theta:g} are not modelled")
                    if cam:
                        notes.append(f"SEGMESH {sid}: the camber of an elliptic section (x {x:g}) is taken as the "
                                     "height of its centre")
                    rows.append((x, 2, off[1], off[2], yr, zr, None, None))
                elif typ == 3:
                    iy, iz = _int(t[5]), _int(t[6])
                    if iy not in aefact or iz not in aefact:
                        raise _err(f"{what} SEGMESH {sid}: AEFACT {iy if iy not in aefact else iz} not found")
                    Y, Z = np.asarray(aefact[iy], float), np.asarray(aefact[iz], float)
                    if Y.size != Z.size or Y.size < 3:
                        raise _err(f"{what} SEGMESH {sid}: AEFACT {iy} and {iz} need the same number of points (3 or "
                                   "more)")
                    P = R @ np.stack([np.zeros(Y.size), Y, Z])
                    rows.append((x, 3, 0.0, 0.0, 0.0, 0.0, P[1], P[2]))
                else:
                    raise _err(f"{what} SEGMESH {sid}: section type {typ} (1 revolution, 2 elliptical, 3 points)")
        if len(rows) < 2:
            raise _err(f"{what}: at least two stations are needed")
        x0 = rows[0][0]
        xs = np.array([r[0] - x0 for r in rows])
        types = {r[1] for r in rows}
        n_c = max(2, n_rad - 1)
        if 3 in types:
            pts = []
            npt = next(r[6].size for r in rows if r[1] == 3)
            for r in rows:
                if r[1] == 3:
                    if r[6].size != npt:
                        raise _err(f"{what}: every section needs the same number of points ({r[6].size} and {npt})")
                    y, z = r[6], r[7]
                    if half_section and z[0] > z[-1]:
                        y, z = y[::-1], z[::-1]            # bottom to top
                else:
                    a = np.linspace(-0.5 * np.pi, 0.5 * np.pi if half_section else 1.5 * np.pi, npt)
                    y, z = r[2] + r[4] * np.cos(a), r[3] + r[5] * np.sin(a)
                pts.append((y, z))
            Y, Z = np.array([p[0] for p in pts]), np.array([p[1] for p in pts])
            if half_section:
                if Y.min() < -1e-6 * max(1e-30, np.abs(Y).max()):
                    raise _err(f"{what}: section points at y < 0 on a half model")
                Y = np.maximum(Y, 0.0)
            elif np.allclose(Y[:, 0], Y[:, -1], atol=1e-6 * np.abs(Y).max()) and np.allclose(
                    Z[:, 0], Z[:, -1], atol=1e-6 * np.abs(Z).max()):
                Y, Z = Y[:, :-1], Z[:, :-1]                # closed polygon: the last point repeats the first
            kind, table = "points", np.column_stack([xs, Y, Z])
            rmax = float(np.hypot(Y, Z).max())
        else:
            A = np.array([r[2:6] for r in rows], float)
            if np.all(A[:, :2] == 0.0) and np.allclose(A[:, 2], A[:, 3]):
                kind, table = "circle", np.column_stack([xs, A[:, 2]])
            else:
                kind, table = "ellipse", np.column_stack([xs, A])
            rmax = float(A[:, 2:].max())
        if rmax <= 0.0:
            raise _err(f"{what}: all sections have zero size")
        if delta:
            static_only[f"ACOORD {ac} DELTA (incidence of {what})"] = 1
            notes.append(f"ACOORD {ac} DELTA {delta:g} deg ({what}) is not applied (its sign is not known here)")
        out.append({"eid": bid, "card": "BODY7", "label": label or f"body7_{bid}", "grids": [], "rest": False,
                    "nose": org + np.array([x0, 0.0, 0.0]), "length": float(xs[-1]), "rmax": rmax,
                    "sections": (kind, table), "n_circ": 2 * n_c if half_section else n_c, "n_axial": n_ax})
    if wake:                                    # PBODY7 PID WAKE CPBASE XSWAKE XDWAKE YOFF ZOFF INLET
        prop = {_int(p[0]): _pad(p, 8) for p in by.get("PBODY7", []) if p and p[0]}
        tube = [b for b, pid in wake if pid not in prop or _int(prop[pid][1])]
        inlet = [b for b, pid in wake if pid in prop and _int(prop[pid][7])]
        if tube:
            notes.append(f"BODY7 {_number_list(tube)}: PBODY7 asks for a wake behind the base; add 'body_wake tube' "
                         "for it (below Mach 1). The base pressure CPBASE is not taken over: give it as base_cp= in "
                         "body_flowN")
        if inlet:
            notes.append(f"BODY7 {_number_list(inlet)}: the inlet flow of PBODY7 is not taken over: give the mass-flow "
                         "ratio, the capture area and the inlet station as body_flowN inlet=, area=, x=")
    if left:
        if half:
            raise _err(f"BODY7 {_number_list(left)}: the body lies at y < 0, but AEROZ XZSYM says that only the right "
                       "half is modelled")
        notes.append(f"AEROZ XZSYM H2F: the left bodies BODY7 {_number_list(left)} are left out (their mirror images "
                     "are on the right)")
    return out, set(left)


# ------------------------------------------------------------------------------------------------ box / grid sets
def _panel_sets(by, caero, bodies, dropped):
    """``{set id: [(macro id, [box ids])]}`` of PANLST1 / 2 / 3 (several cards of one id add up)."""
    wing = {c["eid"]: c for c in caero}
    macros = set(wing) | {b["eid"] for b in bodies} | dropped
    label = {}
    for m in [*caero, *bodies]:
        label.setdefault(str(m.get("label", "")).upper(), []).append(m["eid"])
    out = {}

    def add(sid, macro, ids, card):
        if macro not in macros:
            raise _err(f"{card} {sid}: {macro} is neither a CAERO7 nor a BODY7")
        out.setdefault(sid, []).append((macro, ids))

    def every(m):
        c = wing.get(m)
        return list(range(m, m + c["nbox"])) if c else []

    for d in by.get("PANLST1", []):
        d = _pad(d, 4)
        sid, m, b1, b2 = (_int(x) for x in d[:4])
        if m not in wing:
            add(sid, m, [], "PANLST1")
            continue
        nc, nb = wing[m]["nchord"], wing[m]["nbox"]
        if not (m <= b1 < m + nb and m <= b2 < m + nb):
            raise _err(f"PANLST1 {sid}: boxes {b1} and {b2} must be boxes of CAERO7 {m} ({m} to {m + nb - 1})")
        (j1, i1), (j2, i2) = divmod(b1 - m, nc), divmod(b2 - m, nc)
        add(sid, m, [m + j * nc + i for j in range(min(j1, j2), max(j1, j2) + 1)
                     for i in range(min(i1, i2), max(i1, i2) + 1)], "PANLST1")
    from .nastran_aero import _expand
    for d in by.get("PANLST2", []):
        sid, m = _int(d[0]), _int(_pad(d, 2)[1])
        ids = _expand(d[2:]) if m in wing else []
        bad = [b for b in ids if not m <= b < m + wing[m]["nbox"]] if m in wing else []
        if bad:
            raise _err(f"PANLST2 {sid}: {_number_list(bad[:6])} not on CAERO7 {m} (boxes {m} to "
                       f"{m + wing[m]['nbox'] - 1})")
        add(sid, m, ids, "PANLST2")
    for d in by.get("PANLST3", []):
        sid = _int(d[0])
        for lab in (t.strip() for t in d[1:] if t.strip()):
            if lab.upper() not in label:
                raise _err(f"PANLST3 {sid}: no CAERO7 or BODY7 has the label {lab}")
            for m in label[lab.upper()]:
                add(sid, m, every(m), "PANLST3")
    return out


def _grid_sets(by, unsupported):
    """SET1 (cards of one id add up) and SETADD (union) -> ``{id: [grid ids]}``."""
    from .nastran_aero import _expand
    out = {}
    for d in by.get("SET1", []):
        if d and d[0]:
            ids = _expand(d[1:])
            if any(g < 0 for g in ids):
                unsupported["SET1 with negative grid ids"] = unsupported.get("SET1 with negative grid ids", 0) + 1
            cur = out.setdefault(_int(d[0]), [])
            cur += [g for g in ids if g > 0 and g not in cur]
    add = {_int(d[0]): [abs(g) for g in _expand(d[1:])] for d in by.get("SETADD", []) if d and d[0]}

    def union(sid, seen=()):
        if sid in seen:
            raise _err(f"SETADD {sid}: the set refers to itself")
        got = list(out.get(sid, []))
        for s in add.get(sid, []):
            if s not in out and s not in add:
                raise _err(f"SETADD {sid}: SET1 {s} not found")
            got += [g for g in union(s, (*seen, sid)) if g not in got]
        return got
    return {sid: union(sid) for sid in {*out, *add}}


# ------------------------------------------------------------------------------------------------ splines
def _splines(by, frames, box_index, bodies, panels, grids, dropped, notes):
    recs = []
    body = {b["eid"]: b for b in bodies}

    def boxes_of(card, eid, setk):
        if setk not in panels:
            raise _err(f"{card} {eid}: SETK {setk} (PANLST1 / PANLST2 / PANLST3) not found")
        merged = {}
        for m, ids in panels[setk]:
            if m not in dropped:
                cur = merged.setdefault(m, [])
                cur += [i for i in ids if i not in cur]
        return merged

    def put(card, kind, eid, setk, gr, **kw):
        for m, ids in boxes_of(card, eid, setk).items():
            if m in body:
                if kind == "rest":
                    body[m]["rest"] = True
                elif kind == "rigid" and body[m]["grids"]:
                    raise _err(f"{card} {eid}: BODY7 {m} already has a spline")
                else:
                    body[m]["grids"] += [g for g in gr if g not in body[m]["grids"]]
                continue
            if ids:
                recs.append({"type": card, "kind": kind, "eid": eid, "caero": m, "boxes": [box_index[i] for i in ids],
                             "grids": list(gr), "dz": 0.0, "setg": kw.get("setg"), **kw})

    def setg_of(card, eid, sid):
        if sid not in grids or not grids[sid]:
            raise _err(f"{card} {eid}: SETG {sid} (SET1 / SETADD) not found")
        return grids[sid]

    for card, method in (("SPLINE1", "ips"), ("SPLINE3", "tps")):
        for d in by.get(card, []):
            d = _pad(d, 7)
            eid, setk, sg = _int(d[0]), _int(d[3]), _int(d[4])
            put(card, "surface", eid, setk, setg_of(card, eid, sg), method=method, dz=_num(d[5]), setg=sg)
    axis_note = False
    for d in by.get("SPLINE2", []):
        d = _pad(d, 8)
        eid, setk, sg, cp = _int(d[0]), _int(d[2]), _int(d[3]), _int(d[6])
        fr = None
        if cp:
            if cp not in frames or frames[cp].kind != "R":
                raise _err(f"SPLINE2 {eid}: {frame_fault(cp, frames)}")
            fr = frames[cp]
        axis_note = True
        put("SPLINE2", "beam", eid, setk, setg_of("SPLINE2", eid, sg), dz=_num(d[4]), dtor=1.0, dthx=0.0, dthy=0.0,
            frame=fr, cid=cp if cp else "of the grids", setg=sg)
    if axis_note:
        notes.append("SPLINE2: the beam spline of the Nastran SPLINE2 along the y axis of CP (without CP the line "
                     "through its grids), with the bending slope and twist of the grids attached")
    if any(r.get("dz") for r in recs):
        notes.append("DZ of SPLINE1 / SPLINE2 is read like the DZ of the Nastran cards (attachment flexibility: the "
                     "spline is smoothed and does not pass through every grid)")
    for d in by.get("ATTACH", []):
        d = _pad(d, 4)
        t = [x.strip() for x in d[:4]]
        three = [x for x in t if x]
        eid, setk, g = (_int(t[0]), _int(t[2]), _int(t[3])) if t[3] else tuple(_int(x) for x in _pad(three, 3)[:3])
        if g <= 0:
            raise _err(f"ATTACH {eid}: REFGRID {g} is not a grid id")
        put("ATTACH", "rigid", eid, setk, [g])
    for d in by.get("SPLINE0", []):
        d = _pad(d, 4)
        put("SPLINE0", "rest", _int(d[0]), _int(d[3]), [])
    for b in bodies:
        if b["rest"] and b["grids"]:
            raise _err(f"BODY7 {b['eid']}: SPLINE0 (at rest) and another spline are both given")
    return recs


# ------------------------------------------------------------------------------------------------ controls, trim
def _motion(text):
    """TYPE of AESURFZ / AESLINK: ``symmetric``, ``antisymmetric``, ``asymmetric`` or '' (not given)."""
    t = str(text).strip().upper()
    return ("antisymmetric" if t.startswith("ANTI") else "asymmetric" if t.startswith("ASYM")
            else "symmetric" if t.startswith("SYM") else "")


def _controls(by, frames, box_index, bodies, panels, dropped, unsupported):
    controls, types, body = {}, {}, {b["eid"] for b in bodies}
    for d in by.get("AESURFZ", []):
        d = _pad(d, 6)
        lab, cid, setk = d[0].strip(), _int(d[2]), _int(d[3])
        if cid not in frames or frames[cid].kind != "R":
            raise _err(f"AESURFZ {lab}: {frame_fault(cid, frames)} (its y axis is the hinge line)")
        if setk not in panels:
            raise _err(f"AESURFZ {lab}: SETK {setk} (PANLST1 / PANLST2 / PANLST3) not found")
        boxes = []
        for m, ids in panels[setk]:
            if m in body:
                unsupported[f"AESURFZ {lab} on a BODY7"] = 1
            elif m not in dropped:
                boxes += [box_index[i] for i in ids if box_index[i] not in boxes]
        if boxes:
            controls[lab] = [(boxes, frames[cid])]
            types[lab.upper()] = _motion(d[1])
    combined = []
    low = {c.lower(): c for c in controls}
    for d in by.get("AESLINK", []):
        d = _pad(d, 10)
        lab = d[0].strip()
        toks = [t.strip() for t in d[8:]]
        pairs = []
        for k in range(0, len(toks) - 1, 2):
            if toks[k + 1]:
                if toks[k + 1].lower() not in low:
                    raise _err(f"AESLINK {lab}: {toks[k + 1]} is not an AESURFZ label")
                pairs.append((_num(toks[k], 1.0), low[toks[k + 1].lower()]))
        if not pairs:
            raise _err(f"AESLINK {lab}: no AESURFZ label given")
        if lab.lower() in low:
            raise _err(f"AESLINK {lab}: the label is also an AESURFZ label")
        combined.append((lab, pairs))
        types[lab.upper()] = _motion(d[1]) or types.get(pairs[0][1].upper(), "")
    return controls, combined, types


def _links(by, var) -> dict:
    """``{IDLINK: [(COEFF, dependent label), ...]}`` of the TRIMLNK cards (IDLINK, SYM, COEFF1, IDVAR1, ...)."""
    res = {}
    for d in by.get("TRIMLNK", []):
        d = _pad(d, 4)
        pairs = []
        for k in range(2, len(d) - 1, 2):
            if not d[k + 1].strip():
                continue
            iv = _int(d[k + 1])
            if iv not in var:
                raise _err(f"TRIMLNK {d[0]}: TRIMVAR {iv} not found")
            pairs.append((_num(d[k], 1.0), var[iv][1].strip().upper()))
        if not pairs:
            raise _err(f"TRIMLNK {d[0]}: no dependent TRIMVAR given")
        res[_int(d[0])] = pairs
    return res


def _objective(by, idobj, idcons):
    """What the TRIMOBJ / TRIMCON cards of a TRIM card minimise and bound: ``(objective, rest)``.

    TRIMOBJ: sum of ((C1 F - S1)^E1 + (C2 F - S2)^E2)^E, one line per trim function F (TRIMFNC).  A term that is the
    drag coefficient CDL itself becomes ``objective`` = pressure_drag; the other trim functions (hinge moments of box
    sets, modal stresses of a DMI) have no name FLAAP could take from the deck and are listed in ``rest``."""
    fnc = {_int(d[0]): _pad(d, 6) for d in by.get("TRIMFNC", []) if d and d[0]}

    def lines(card, cid):
        d = next((d for d in by.get(card, []) if d and _int(d[0]) == cid), None)
        if d is None:
            raise _err(f"TRIM: {card} {cid} not found")
        return [r for r in (_pad(d[k:k + 8], 8) for k in range(8, len(d), 8)) if r[0].strip()]

    def words(r):
        f = fnc.get(_int(r[0]))
        return f"TRIMFNC {_int(r[0])}" + (f" ({' '.join(x.strip() for x in f[1:] if x.strip())})" if f else "")
    objective, rest = None, []
    for r in lines("TRIMOBJ", idobj) if idobj else ():
        f = fnc.get(_int(r[0]))
        c1, s1, e1, c2, s2, e2, e = (_num(x, z) for x, z in zip(r[1:8], (1.0, 0.0, 1.0, 0.0, 0.0, 0.0, 1.0)))
        if f and f[2].strip().upper() == "CDL" and (c1, s1, e1, c2, s2, e) == (1.0, 0.0, 1.0, 0.0, 0.0, 1.0):
            objective = "pressure_drag"
        else:
            rest.append(f"TRIMOBJ {idobj}: {words(r)} (keys trim_objective, trim_load_weights)")
    for r in lines("TRIMCON", idcons) if idcons else ():
        rest.append(f"TRIMCON {idcons}: {words(r)} (key trim_constraints)")
    return objective, rest


def _trims(by, mach):
    var = {_int(d[0]): _pad(d, 14) for d in by.get("TRIMVAR", []) if d and d[0]}
    cards = _links(by, var)
    out = {}
    for d in by.get("TRIM", []):
        d = _pad(d, 24)
        tid, mk = _int(d[0]), _int(d[1])
        if mk not in mach:
            raise _err(f"TRIM {tid}: MKAEROZ {mk} not found")
        acc = {}
        for k, nm in enumerate(_ACC, 17):
            t = d[k].strip().upper()
            if t and t != "NONE":
                acc[nm] = None if t == "FREE" else _num(t)
        vs, links, limits, given = {}, {}, {}, {}
        for k in range(24, len(d) - 1, 2):
            if not d[k].strip():
                continue
            iv = _int(d[k])
            if iv not in var:
                raise _err(f"TRIM {tid}: TRIMVAR {iv} not found")
            lab, t = var[iv][1].strip().upper(), d[k + 1].strip().upper()
            vs[lab] = None if t == "FREE" else _num(t)
            dc = {n: x.strip().upper() for n, x in zip(("DCD", "DCY", "DCL", "DCR", "DCM", "DCN"), var[iv][8:14])}
            dc = {n: _num(x) for n, x in dc.items() if x and x != "NONE"}      # blank / NONE: the program's own value
            if dc:
                given[lab] = dc
            if t == "FREE" and (var[iv][2].strip() or var[iv][3].strip()):
                limits[lab] = (_num(var[iv][2], -1e6), _num(var[iv][3], 1e6))
            il = _int(var[iv][4])
            if il:
                if il not in cards:
                    raise _err(f"TRIMVAR {iv}: TRIMLNK {il} not found")
                links[lab] = cards[il]
        objective, rest = _objective(by, _int(d[3]), _int(d[4]))
        out[tid] = {"given": given, "limits": limits, "objective": objective, "rest": rest, "mach": mach[mk], "q": _num(d[2]), "aeqr": 1.0, "fixed": {}, "acc": acc, "vars": vs, "links": links,
                    "in_g": d[16].strip().upper() == "G"}
    return out


HALF_TRIM = "half model: "
# TRIMVAR derivative -> field of aero_derivativeN and the sign.  ZAERO's axes are x aft, y right, z up (applications
# manual p. 4-40 and Table 4.4, where Cl and Cn of BETA have the signs of these axes); FLAAP counts right wing down and
# nose right positive.
_DC = {"DCY": ("side", 1.0), "DCL": ("lift", 1.0), "DCR": ("roll", -1.0), "DCM": ("pitch", 1.0), "DCN": ("yaw", -1.0)}


def _given_derivatives(tr, name, known, path=False) -> tuple:
    """``(aero_derivative rows, unmapped, notes)`` of the derivatives on the TRIMVAR cards of one trim; ``name(label)`` =
    the FLAAP variable, or None for one that this half model does not solve; ``path``: the trim has the force equation
    along the flight path, so DCD counts.  A variable that the user made up with DCD alone and a given value (a thrust:
    DCD 0.0625 with the value -1) is a constant part of the drag."""
    rows, un, notes = [], [], []
    base, constant = {}, None
    for lab, dc in tr["given"].items():
        val, nm = tr["vars"][lab], name(lab)
        cd = dc.get("DCD") if path else None
        if dc.get("DCD") and not path:
            notes.append(f"TRIMVAR {lab}: DCD = {dc['DCD']:g} not used: this trim has no force equation along the flight "
                         "path (surge in rigid_body_axes adds it)")
        rest = {k: x for k, x in dc.items() if k != "DCD"}
        if lab not in known and lab not in _VAR and lab != "THKCAM":           # a variable the user made up (thrust ...)
            if any(rest.values()) and val != 0.0:
                loads = ", ".join(f"{k} {x:g}" for k, x in rest.items() if x)
                un.append(f"{lab} (user-defined variable with {loads}: an applied force of that size, key applied_forceN)")
            elif cd and val is None:
                un.append(f"{lab} free (user-defined variable with DCD {cd:g}: a thrust or drag to solve for, an "
                          "applied_forceN with its name in trim_free)")
            elif cd and val:
                constant = (constant or 0.0) + cd * val
                notes.append(f"TRIMVAR {lab}: DCD {cd:g} x {val:g} counts as a constant drag coefficient"
                             + (" (a thrust)" if cd * val < 0.0 else ""))
            continue
        if lab == "THKCAM":                                        # loads per unit of THKCAM, usually 1
            rest = {k: x * val for k, x in rest.items()} if val else {}
            constant = (constant or 0.0) + cd * val if cd is not None and val else constant
            base = rest
            continue
        if nm is None or not (rest or cd is not None):
            continue
        s = _RATE[lab][1] if lab in _RATE else 1.0                 # derivative by a rate counted the other way
        rows.append(", ".join([f"variable={nm}", *(f"{_DC[k][0]}={s * _DC[k][1] * x:.8g}" for k, x in rest.items())]
                              + ([] if cd is None else [f"drag={s * cd:.8g}"]) + ([] if lab in _RATE else ["per=deg"])))
        notes.append(f"TRIMVAR {lab}: the derivatives {', '.join([*rest, *([] if cd is None else ['DCD'])])} of the card "
                     "replace the computed ones")
    if base or constant is not None:
        rows.append(", ".join(["variable=zero", *(f"{_DC[k][0]}={_DC[k][1] * x:.8g}" for k, x in base.items())]
                              + ([] if constant is None else [f"drag={constant:.8g}"])))
        if base:
            notes.append(f"TRIMVAR THKCAM: the loads {', '.join(base)} of the card replace the computed ones")
    return rows, un, notes


def trim_equivalents_z(deck, ls=1.0, ms=1.0, velocity=None, path=False) -> list:
    """The FLAAP trim keys of the ZAERO TRIM cards, in the form of :func:`flaap.io.nastran_aero.trim_equivalents`."""
    out = []
    known = {c.upper(): c.lower() for c in [*deck.controls, *(c for c, _ in deck.combined)]}
    half = deck.symmetry if deck.symmetry in ("symmetric", "antisymmetric") else ""

    def per_deg_s(lab):
        """Value of the ZAERO rate ``lab`` (p b / 2V ...) at 1 deg/s of FLAAP's rate; None without speed or length."""
        ref, sign = _RATE[lab]
        if not (velocity and deck.refs.get(ref)):
            return None
        return sign * float(np.radians(1.0)) * ls * deck.refs[ref] / (2.0 * velocity)

    def other(lab):
        """True for a variable of the solution that this half model does not solve."""
        t = deck.control_type.get(lab, "") if lab in known else "antisymmetric" if lab in _ANTI else "symmetric"
        return bool(half) and t in ("symmetric", "antisymmetric") and t != half
    for tid, tr in sorted(deck.trims.items()):
        keys, free, fixed, un, notes = {"mach": tr["mach"], "q_pa": tr["q"] * ms / ls}, [], [], [], []
        away, camber, follow = [], None, []
        for nm, val in tr["acc"].items():
            if other(nm.upper()):
                if val != 0.0:
                    away.append(nm.upper() + (" free" if val is None else f" = {val:g}"))
            elif nm == "nx" and not path:
                if val is None:
                    notes.append("NX free dropped: this trim has no force equation along the flight path (surge in "
                                 "rigid_body_axes adds it)")
                elif val:
                    un.append(f"NX = {val:g} (needs the force equation along the flight path: add surge to "
                              "rigid_body_axes)")
            elif nm in ("nx", "ny", "nz"):
                if val is None:
                    free.append(nm)
                else:                                    # ZAERO's x is aft: thrust acts along -NX (manual p. 4-9)
                    keys[nm] = (val if tr["in_g"] else val * ls / 9.80665) * (-1.0 if nm == "nx" and val else 1.0)
            else:
                key, sign = _ANGACC[nm]
                if val is None:
                    free.append(key)
                elif val == 0.0:
                    keys[key] = 0.0
                else:
                    keys[key] = sign * float(np.degrees(val * 9.80665 / ls if tr["in_g"] else val))
                    notes.append(f"{nm.upper()} = {val:g} -> {key} {keys[key]:.6g} deg/s^2, the sign of the matching rate "
                                 "(the ZAERO example prints only zeros here)")
        for lab, val in tr["vars"].items():
            nm = _VAR.get(lab) or known.get(lab)
            for coef, dep in () if other(lab) else tr["links"].get(lab, ()):
                target = known.get(dep)
                if dep in tr["vars"]:
                    un.append(f"{dep} (it follows {lab} by a TRIMLNK card and is on the TRIM card too)")
                elif target is None or nm is None or (half and "asymmetric" in (
                        deck.control_type.get(dep), deck.control_type.get(lab))):
                    un.append(f"{dep} = {coef:g} x {lab} (TRIMLNK: FLAAP links a control to ALPHA, BETA, a rate or "
                              "another control; key trim_links)")
                elif other(dep):
                    away.append(f"{dep} = {coef:g} x {lab}")
                elif lab in _RATE:
                    unit = per_deg_s(lab)
                    if unit is None:
                        un.append(f"{dep} = {coef:g} x {lab} (TRIMLNK: needs the speed and {_RATE[lab][0].upper()} of "
                                  "the AEROZ card; key trim_links, deg per deg/s)")
                    else:
                        follow += [target, nm, coef * unit]
                        notes.append(f"TRIMLNK: {target} = {coef:g} deg x {lab} -> {coef * unit:.6g} deg per deg/s of {nm}")
                else:
                    follow += [target, nm, coef]
                    notes.append(f"TRIMLNK: {target} follows {nm} (ratio {coef:g})")
            if other(lab):
                if val != 0.0:
                    away.append(lab + (" free" if val is None else f" = {val:g}"))
            elif lab == "THKCAM" and val is not None:
                camber = val
            elif half and lab in known and deck.control_type.get(lab) == "asymmetric":
                un.append(f"{lab} (AESURFZ TYPE ASYM moves one side only: it needs a full model, XZSYM NO)")
            elif nm is None and lab in tr["given"]:
                pass                                         # user-defined variable: _given_derivatives
            elif nm is None:
                un.append(f"{lab}{' free' if val is None else f' = {val:g}'} (no such variable in FLAAP)")
            elif val is None:
                free.append(nm)
            elif val == 0.0:
                fixed.append(f"{nm} 0")
            elif lab in _RATE:
                ref, sign = _RATE[lab]
                if per_deg_s(lab):
                    fixed.append(f"{nm} {val / per_deg_s(lab):.8g}")
                else:
                    un.append(f"{lab} = {val:g} ({nm} [deg/s] = {sign:+g} x {lab} x 2V / {ref.upper()} x 180/pi)")
            else:                                        # ALPHA, BETA, controls: degrees, the same sign
                fixed.append(f"{nm} {val:.8g}")
        if away:
            rest = "antisymmetric" if half == "symmetric" else "symmetric"
            notes.append(f"{HALF_TRIM}{', '.join(away)} belong to the {rest} solution, not solved in this {half} run; "
                         f"run the case again with symmetry {rest} and add the two (right side: sum, left side: difference)")
        rows, un2, notes2 = _given_derivatives(
            tr, lambda x: None if other(x) else "zero" if x == "THKCAM" else _VAR.get(x) or known.get(x), known, path)
        un += un2
        notes += notes2
        keys["trim_free"], keys["trim_fixed"] = ", ".join(free), ", ".join(fixed)
        # more free variables than equations: the side constraints (TRIMVAR LOWER, UPPER) and the objective count
        limits, rest = [], []
        if len(free) > sum((path or nm != "nx") and not other(nm.upper()) for nm in tr["acc"]):
            for lab, (lo, hi) in tr["limits"].items():
                nm = _VAR.get(lab) or known.get(lab)
                if nm not in free:
                    continue
                if lab in _RATE:
                    if per_deg_s(lab) is None:
                        rest.append(f"limits of {lab} (key control_limits, deg/s)")
                        continue
                    a, b = sorted(x / per_deg_s(lab) for x in (lo, hi))
                    limits += [nm, a, b]
                    notes.append(f"TRIMVAR: {lo:g} <= {lab} <= {hi:g}, that is {a:.6g} <= {nm} <= {b:.6g} deg/s")
                else:
                    limits += [nm, lo, hi]
                    notes.append(f"TRIMVAR: {lo:g} <= {nm} <= {hi:g} deg")
            if tr["objective"]:
                keys["trim_objective"] = tr["objective"]
                notes.append("TRIMOBJ: the drag CDL is trim_objective pressure_drag (box pressures on the surface slopes)")
            rest += tr["rest"]
            if rest:
                notes.append("not taken from the deck, give the keys: " + "; ".join(rest))
        out.append({"trim": tid, "keys": keys, "unmapped": un, "notes": notes, "camber": camber, "away": away,
                    "links": follow, "limits": limits, "rest": rest, "derivatives": rows})
    return out


# ------------------------------------------------------------------------------------------------ the reader
def _boundary(case_lines, by):
    """``antisymmetric`` when the case control (ASSIGN FEM=..., BOUND=ANTI) or every FLUTTER card says so."""
    text = " ".join(str(x).split("$", 1)[0] for x in case_lines).upper()
    b = re.findall(r"BOUND(?:ARY)?\s*=\s*([A-Z]+)", text)
    if b:
        return "antisymmetric" if all(x.startswith("ANTI") for x in b) else "symmetric"
    s = [_pad(d, 2)[1].strip().upper() for d in by.get("FLUTTER", [])]
    s = [x for x in s if x]
    return "antisymmetric" if s and all(x.startswith("ANTI") for x in s) else "symmetric"


def read_zaero_deck(path, by, frames, case_lines=()):
    """``DeckAero`` of a ZAERO input deck; ``by`` = ``{card name: [data lists]}``, ``frames`` = the coordinate systems
    of the deck in basic, ``case_lines`` = the lines above BEGIN BULK."""
    from .nastran_aero import DeckAero
    d = _pad((by.get("AEROZ") or [[]])[0], 11)
    Q, o, flip = aeroz_map(d, frames)
    frames = {c: frame_in(f, Q, o, flip) for c, f in frames.items()}
    notes, skipped, unsupported, static_only = [], {}, {}, {}
    xz = d[1].strip().upper()
    half, one_side = xz.startswith("Y"), xz.startswith("H")
    sym = _boundary(case_lines, by) if (half or one_side) else "none"
    if not by.get("AEROZ"):
        notes.append("no AEROZ card: basic frame, full model, no reference lengths")
    if flip:
        notes.append("AEROZ FLIP YES: the structure (left side) is mirrored to the right side of the aero model; a "
                     "positive control rotation is the mirror image of the one in the deck")
    refs = {"refc": _num(d[5], None), "refb": _num(d[6], None), "refs": _num(d[7], None), "acsid": _int(d[0]),
            "rcsid": 0, "ref_point": np.array([_num(x) for x in d[8:11]]), "rcsid_axes": np.eye(3), "rcsid_kind": "R"}
    for name, ds in by.items():
        if name in STOP_CARDS:
            unsupported[name] = len(ds)
        elif name not in READ_CARDS and not name.startswith(_STRUCTURE):
            skipped[name] = len(ds)
    aefact = {}
    for a in by.get("AEFACT", []):
        if a and a[0]:
            aefact[_int(a[0])] = [_num(x) for x in a[1:] if x.strip()]
    acoord = _acoords(by)
    bodies, dropped_b = _bodies(by, aefact, acoord, half, one_side, notes, static_only)
    surfaces, caero, index, camber, attached, dropped_w, sections = _wings(
        by, aefact, acoord, {b["eid"] for b in bodies}, half, one_side, notes, static_only)
    if not surfaces and not bodies:
        raise _err("the ZAERO deck has no CAERO7 and no BODY7 card")
    dropped = dropped_w | dropped_b
    panels = _panel_sets(by, caero, bodies, dropped)
    grids = _grid_sets(by, unsupported)
    splines = _splines(by, frames, index, bodies, panels, grids, dropped, notes)
    controls, combined, types = _controls(by, frames, index, bodies, panels, dropped, unsupported)
    mach = {_int(m[0]): _num(_pad(m, 2)[1]) for m in by.get("MKAEROZ", []) if m and m[0]}
    deck = DeckAero(path=str(path), surfaces=surfaces, caero=caero, box_index=index, symmetry=sym, refs=refs,
                    controls=controls, links=[], splines=splines, w2gj=None, aestat={}, trims=_trims(by, mach),
                    params={}, skipped=skipped, unsupported=unsupported, notes=notes, bodies=bodies)
    deck.zaero, deck.combined, deck.camber, deck.control_type = True, combined, camber, types
    deck.sections = sections
    deck.mach_list, deck.body_carry = sorted(set(mach.values())), bool(attached)
    deck.length_unit, deck.static_only = d[4].strip().upper(), static_only
    return deck


def prepare_z(deck, v, ls, log, warn):
    """The ZAERO part of :func:`flaap.io.nastran_aero.prepare_deck`: unit and Mach checks, the symmetry rule."""
    unit = UNIT_M.get(deck.length_unit)
    if deck.length_unit and not unit:
        warn(f"aero_deck: the length unit {deck.length_unit} of the AEROZ card is not one FLAAP knows "
             f"({', '.join(UNIT_M)}); length_scale {ls:g} of the config is used")
    if unit and abs(ls / unit - 1.0) > 1e-3:
        msg = (f"aero_deck: AEROZ says that lengths are in {deck.length_unit} (length_scale {unit:g}), the config has "
               f"length_scale {ls:g}")
        log("  WARNING " + msg)
        warn(msg)
    m = v.get("mach")
    if deck.mach_list and isinstance(m, (int, float)) and min(abs(m - x) for x in deck.mach_list) > 1e-6:
        msg = (f"aero_deck: Mach {m:g} of the config is not in the MKAEROZ cards of the deck "
               f"({_number_list([f'{x:g}' for x in deck.mach_list])}); the config value is used")
        log("  NOTE " + msg)
        warn(msg, notice=True)
    if deck.symmetry != "none" and v.get("symmetry") in ("symmetric", "antisymmetric"):
        deck.symmetry = v["symmetry"]                     # half model: the config chooses the motion
    if str(v.get("model", "")).lower() in ("trim", "maneuver", "aero"):
        deck.unsupported.update(deck.static_only)


def apply_controls_and_camber(deck, mesh, ls, log=print):
    """AESLINK combined controls and the PAFOIL7 camber on the mesh (after the AESURFZ controls)."""
    for lab0, parts in deck.combined:
        lab = lab0.lower()
        xh, g = np.full(mesh.n, np.nan), np.zeros(mesh.n)
        for cf, comp in parts:
            c = comp.lower()
            on = np.isfinite(mesh.control[c])
            if np.isfinite(xh[on]).any():
                raise _err(f"AESLINK {lab0}: a box is in more than one of its AESURFZ surfaces")
            xh[on], g[on] = mesh.control[c][on], cf * mesh.control_gain[c][on]
        mesh.control[lab], mesh.control_gain[lab] = xh, g
        mesh.control_cos_sweep[lab] = np.isfinite(xh).astype(float)
        log(f"  aero_deck: control {lab} = " + " + ".join(f"{cf:g} x {c.lower()}" for cf, c in parts) + " (AESLINK)")
    if not deck.camber:
        return
    jig = np.zeros(mesh.n) if getattr(mesh, "jig_slope", None) is None else np.array(mesh.jig_slope, float)
    for wid, c in deck.camber.items():
        b = np.arange(c["first"], c["first"] + c["nbox"])
        p1, p4 = ls * c["p1"], ls * c["p4"]
        t = (p4 - p1)[1:]
        eta = (mesh.colloc[b][:, 1:] - p1[1:]) @ t / (t @ t)
        ch = ls * (c["c1"] + eta * (c["c4"] - c["c1"]))
        xc = (mesh.colloc[b, 0] - (p1[0] + eta * (p4[0] - p1[0]))) / ch
        slope = (1.0 - eta) * camber_slope(c["root"], xc) + eta * camber_slope(c["tip"], xc)
        jig[b] -= slope * (mesh.normal[b] @ c["up"])       # nose-up local incidence = -dz/dx
        log(f"  aero_deck: camber of PAFOIL7 on CAERO7 {wid}: slope {slope.min():.4g} .. {slope.max():.4g} -> jig slope")
    mesh.jig_slope = jig


def grid_axis_frame(points, normal):
    """Right-handed beam frame through ``points``: y along their principal direction made normal to ``normal`` (towards
    +y), z along ``normal``; the origin is their centre."""
    from .nastran import Frame
    P = np.asarray(points, float)
    z = np.asarray(normal, float) / np.linalg.norm(normal)
    if len(P) < 2:
        raise _err("SPLINE2: a beam spline without CP needs two or more grids")
    c = P.mean(0)
    y = np.linalg.svd(P - c)[2][0]
    y = y - (y @ z) * z
    if np.linalg.norm(y) < 1e-6:
        raise _err("SPLINE2: the grids lie on a line normal to the panel")
    y /= np.linalg.norm(y)
    y = y if y[1] > 1e-9 or (abs(y[1]) <= 1e-9 and y[2] > 0) else -y
    return Frame("R", c, np.array([np.cross(y, z), y, z]))
