"""Aerodynamic model of a Nastran SOL 144 bulk deck (key ``aero_deck``): lifting surfaces, splines, controls,
reference geometry, jig downwash, support and trim cards.

Read cards (MSC Nastran Quick Reference Guide formats; the HA144A / HA144B decks of the Aeroelastic Analysis
User's Guide are the shipped examples)
=========================  ==========================================================================================
AEROS (AERO)               ACSID (rectangular; x along the flow), RCSID (moment reference point), REFC, REFB, REFS,
                           SYMXZ (1 symmetric, -1 antisymmetric, 0 none); AERO: REFC only.  A rotated ACSID (e.g.
                           HA146A: basic x forward, z down) puts the whole case in the aero frame: the frames here
                           are re-expressed in it and the structure is moved by :func:`acsid_transform`.
CAERO1 / PAERO1 / AEFACT   one FLAAP surface per CAERO1 (points in its CP frame, LSPAN / LCHORD AEFACT divisions);
                           Nastran box ids EID + strip * NCHORD + chord index map to FLAAP box indices.  PAERO1
                           with bodies (B1..) is not supported.  An AEFACT list a .. b that does not cover 0 .. 1
                           puts the boxes on that part of the panel only (NASTRAN-95 D11-03 decks); end values
                           within 1e-6 of 0 / 1 are 0 / 1.
SPLINE1 / SPLINE2 + SET1   one spline per card on its box range: SPLINE1 = surface spline (FLAAP ``ips``) on the
                           SETG grids; SPLINE2 = beam spline along the y axis of CID (bending EI = 1, torsion
                           GJ = 1 / DTOR, attachment flexibilities DZ / DTHX / DTHY, negative = not attached),
                           :class:`BeamSpline`.  A box outside every spline does not move (warning).
SPLINE4 + AELIST + SET1    surface spline on the boxes of its AELIST (any boxes of its CAERO1) and the SETG grids;
                           METH IPS -> FLAAP ``ips``, TPS -> ``tps``, FPS -> ``fps`` (finite plate of NELEM x MELEM
                           elements; also for SPLINE1).  RIS -> ``wf0`` / ``wf2`` (FTYPE, support radius RCORE).
                           DZ of SPLINE1 / SPLINE4 smooths ``ips``, ``tps`` and ``fps`` (attachment springs); all of
                           them work in the plane of the boxes.
SPLINE5 + AELIST + SET1    beam spline on the AELIST boxes along the y axis of CID (DZ, DTOR, DTHX, DTHY as for
                           SPLINE2).  APPROXIMATION: modelled as the SPLINE2 beam spline; the MSC SPLINE5
                           formulation is not in the repository (notice).  METH other than BEAM: stop.
SPLINE6 / SPLINE7          finite surface / finite beam spline on the boxes of an AELIST (CAERO may be blank: boxes of
                           several panels).  SPLINE6 = the finite plate ``fps`` through the grid displacements and,
                           with FPS6, the grid rotations; SPLINE7 = the SPLINE2 beam spline along the y axis of CID
                           (DZ, DTOR; grid rotations with FBS6, flexibility DZR, none with FBS3).  Both are fixed to
                           the grids themselves: the averages over neighbours (RBE3) and the virtual surface of
                           Nastran are not modelled (notice).
SPLINE3                    constraint equations of single boxes: the normal displacement (COMP 3) or the pitch angle
                           (COMP 5) at the box centre = sum A_i u_i of grid components (in each grid's CD frame).  All
                           cards of one box make one spline.  On a CAERO3 each card gives the normal displacement
                           (COMP 3) of one interpolation point; a surface spline through all points of the wing or of
                           the control carries them to the boxes.
CAERO2 / PAERO2 / AEFACT   slender body -> a FLAAP ``bodyN`` (ZONA6-type source panels on the half-widths of PAERO2,
                           ellipse for AR other than 1); the grids of the SPLINE cards on the CAERO2 become its
                           ``body_gridsN``.  Nastran's slender-body / interference-tube method itself is not
                           modelled (notice); ``body_method slender`` gives the bodies slender-body-theory
                           forces (no interference elements).
AESURF / AELIST / CORD2R  control = rigid rotation of the AELIST boxes about the y axis of CIDi (positive by the
                           right-hand rule, i.e. trailing edge down for a hinge frame with z up); CID2 / ALID2 as a
                           second part of the same control (none when ALID2 is blank or 0).
AELINK                     u_D + sum C_i u_Ii = 0, i.e. dependent = -C x independent (the sign the NX and MSC f06
                           of the pyNastran freedlm deck print).  One independent control with other boxes: the
                           boxes are merged into it.  Several independents, or ANGLEA / SIDES / ROLL / PITCH / YAW:
                           a trim link (``trim_links``) of the static trim with aero_deck_trim (:func:`is_merged_link`).
                           Cards with ID = the TRIM id of aero_deck_trim or ID = ALWAYS act (:func:`select_links`).
GUST                       X0 (and WG, V) are read; ``gust_x0 deck`` puts the gust time origin at X0.
DMI W2GJ / WKK / FA2J      W2GJ (initial downwash, j-set order = CAERO1 id order) -> jig slope of the boxes;
                           WKK must be identity and FA2J zero (else not supported).  On CAERO4 strips the diagonal
                           of WKK (or WTFACT) multiplies the force, moment and hinge moment of every strip.
AESTAT / TRIM / SUPORT     trim variables and trim cases (:func:`trim_equivalents` prints the FLAAP keys); SUPORT
                           is read by :mod:`flaap.restrained` (support-held restrained derivatives).  URDD2 .. URDD6
                           and ROLL / PITCH / YAW act along the axes of AEROS RCSID (``refs['rcsid_axes']``): the
                           sign of each FLAAP key is that of RCSID axis . FLAAP direction (aerobeam / HA144:
                           x forward, z down -> nz = -URDD3; N2A BWB: RCSID = basic, z up -> nz = +URDD3).  An
                           RCSID axis that is not parallel to an aero axis leaves its variables unmapped.
=========================  ==========================================================================================

CAERO4 / PAERO4 (``aero_method strip``), CAERO5 / PAERO5 (``piston``) and CAERO3 / PAERO3 (``machbox``, ``zona7``,
``sonic``, ``auto`` from Mach 1 up) are read when the aerodynamic method can use them (:func:`_strip_panels`,
:mod:`flaap.io.nastran_supersonic`).

Cards that change the aerodynamic model but are not modelled (CAERO3-5 with another method, SPLINEX, AEPARM, AEDW,
AEPRESS, AEFORCE, TRIM2, CSSCHD ...) stop the run (the message names the FLAAP keys that do the same) unless ``unsupported_cards ignore``; output / monitor cards
(MONPNT1, MONSUM, AECOMP, ...) and flutter / dynamic cards (MKAERO1, FLUTTER, FLFACT: the flutter route takes
Mach, density and velocities from the config) are listed in ``skipped_cards``.

The structure is ``structure nastran``: the bulk / run deck itself (FLAAP solves its modes), or an .f06 of the
eigenvalue run (with ``bulk_file`` for the GRIDs when the .f06 has no bulk data echo).  The SET1 grids of the
splines are looked up by id in that modal model.
"""
from __future__ import annotations

import functools
import os
from dataclasses import dataclass, field

import numpy as np
from ..errors import InputError, id_phrase as _id_phrase, number_list as _number_list
from .nastran import frame_fault

# aero-model cards FLAAP reads
READ_CARDS = frozenset("AEROS AERO CAERO1 PAERO1 CAERO2 PAERO2 AEFACT SPLINE1 SPLINE2 SPLINE3 SPLINE4 SPLINE5 SPLINE6 "
                       "SPLINE7 SET1 "
                       "AESURF AELIST AELINK "
                       "AESTAT TRIM DMI SUPORT SUPORT1 GUST".split())
# SPLINE1 / SPLINE4 METH -> FLAAP surface-spline kind (flaap.structures.spline.surface_spline)
_SPLINE_METH = {"IPS": "ips", "TPS": "tps", "FPS": "fps"}
# spline cards read as another FLAAP spline (notice in prepare_deck)
APPROX_SPLINES = ("SPLINE5", "SPLINE6", "SPLINE7")
# CAERO cards that are read when the aerodynamic method can use them -> the method that stands for the card
PANEL_METHOD = {"CAERO3": "machbox", "CAERO4": "strip", "CAERO5": "piston"}
# cards that would change the aero model or the trim equations but are not modelled: stop
STOP_CARDS = frozenset("CAERO3 CAERO4 CAERO5 CAERO7 PAERO3 PAERO4 PAERO5 "
                       "SPLRELX AEPARM AEDW AEPRESS AEFORCE TRIM2 CSSCHD AESURFS DMIJ DMIJI DMIK "
                       "AELINK2 AEROZ AEROSG2D SPLINEX".split())
# FLAAP keys that model what a stop card stands for (added to the stop message)
_INSTEAD = {"CAERO4": "strip theory: aero_method strip (then the CAERO4 / PAERO4 strips of the deck are read)",
            "CAERO5": "piston theory: aero_method piston (then the CAERO5 / PAERO5 strips of the deck are read)",
            "CAERO3": "supersonic lifting surfaces: aero_method machbox or zona7 (then the CAERO3 / PAERO3 panels of "
                      "the deck are read)",
            "AEFORCE": "applied loads: applied_forceN (trim static / survey)",
            "AEPARM": "applied loads: applied_forceN (trim static / survey)",
            "CSSCHD": "control schedules: control_scheduleN (trim static / survey)",
            "PAFOIL8": "give the section as a PAFOIL7 card",
            **dict.fromkeys(("CPFACT", "WT1AJJ", "WT2AJJ", "WT1FRC", "WTUCP"),
                            "correction of the influence matrix: aic_correction with aic_correction_file (target "
                            "pressures or section loads), aic_correction_motion (rigid pitch or a mode) and "
                            "aic_correction_modes (the modes it is used for)")}


def _instead(name: str):
    """What replaces the stop card ``name`` in FLAAP, or None."""
    if name.startswith("ACOORD ") and "CAERO7" in name:
        return ("set DELTA to 0 and give the incidence as a straight PAFOIL7 mean line: camber 0 at the leading edge "
                "and -100 tan(angle) percent of the chord at the trailing edge for nose up (added to the camber the "
                "panel already has)")
    return _INSTEAD.get(name)


# output requests, monitor points, flutter / dynamic aero: not part of the static aero model
SKIP_PREFIX = ("MON", "AECOMP", "MKAERO", "FLFACT", "FLUTTER", "GUST", "DIVERG", "UXVEC", "AEUXREF", "AEDB")
_AESTAT_FLAAP = {"ANGLEA": "alpha", "SIDES": "beta", "ROLL": "roll_rate", "PITCH": "pitch_rate", "YAW": "yaw_rate"}
# non-dimensional rate labels -> (FLAAP key, reference length of the rate)
_RATE_FLAAP = {"ROLL": ("roll_rate", "REFB"), "PITCH": ("pitch_rate", "REFC"), "YAW": ("yaw_rate", "REFB")}
# accelerations of the reference point: label -> (FLAAP key, linear)
_ACCEL_FLAAP = {"URDD1": ("nx", True), "URDD2": ("ny", True), "URDD3": ("nz", True),
                "URDD4": ("roll_accel", False),
                "URDD5": ("pitch_accel", False), "URDD6": ("yaw_accel", False)}
# Nastran gives the rigid-body trim variables along the axes of AEROS RCSID (MSC QRG AESTAT remark 1: "rigid body
# motion in the reference coordinate system"; the f06 prints "TRANSFORMATION FROM BASIC TO REFERENCE COORDINATES").
# label -> (RCSID axis index, FLAAP positive direction in the aero frame x aft / y right / z up): the translation
# direction of nz (up) / ny (right), the rotation axis (right-hand rule) of FLAAP's roll right wing down (-x), pitch
# nose up (+y), yaw nose right (-z).  The FLAAP value is sign(RCSID axis . direction) x the Nastran value; for
# x forward, y right, z down (HA144A / HA144D / aerobeam) this is nz = -URDD3 and +1 for all the others.
_RIGID_DIR = {"URDD1": (0, (-1.0, 0.0, 0.0)), "URDD2": (1, (0.0, 1.0, 0.0)), "URDD3": (2, (0.0, 0.0, 1.0)), "URDD4": (0, (-1.0, 0.0, 0.0)),
              "URDD5": (1, (0.0, 1.0, 0.0)), "URDD6": (2, (0.0, 0.0, -1.0)),
              "ROLL": (0, (-1.0, 0.0, 0.0)), "PITCH": (1, (0.0, 1.0, 0.0)), "YAW": (2, (0.0, 0.0, -1.0))}
# ANGLEA (rotation about the RCSID y axis, nose up) and SIDES (wind from the right) are mapped without a sign when
# the RCSID y axis is the aero +y axis (the BWB f06, RCSID z up, gives ANGLEA nose up like HA144A, RCSID z down)
_ANGLE_LABELS = ("ANGLEA", "SIDES")
_RCS_STANDARD = np.diag([-1.0, 1.0, -1.0])          # x forward, y right, z down in the aero frame
_RCS_AXIS_TOL = 1e-4                                 # |cos| of a parallel axis >= 1 - tol


class AeroDeckError(InputError):
    """A deck whose aero cards cannot be used; the setting to change is ``aero_deck`` unless another is named."""

    def __init__(self, message, *, field_name="aero_deck", hint=None, caused_by=None):
        super().__init__(message, field_name=field_name, hint=hint, caused_by=caused_by)


@dataclass
class DeckAero:
    """Aerodynamic model read from a Nastran deck (coordinates in deck units; basic frame, or the ACSID frame
    when that one is rotated - ``refs['acsid_map']``)."""
    path: str
    surfaces: list                          # flaap.geometry.Surface per CAERO1 (deck units), ascending EID
    caero: list                             # [{eid, nspan, nchord, first (FLAAP index), nbox}]
    box_index: dict                         # Nastran box id -> FLAAP box index
    symmetry: str
    refs: dict                              # refc, refb, refs, ref_point (deck units), acsid, rcsid, acsid_map,
                                            # rcsid_axes (rows: RCSID x, y, z in the aero frame)
    controls: dict                          # label -> [(boxes (FLAAP idx), frame (Frame))]
    links: list                             # [(dependent, [(independent, coeff)])] applied (select_links)
    splines: list                           # [{type, eid, boxes, grids, dz, dtor, frame, dthx, dthy}]
    w2gj: np.ndarray | None
    aestat: dict                            # id -> label
    trims: dict                             # id -> {mach, q, aeqr, fixed {label: value}}
    params: dict                            # PARAM name -> value (AUNITS, WTMASS)
    skipped: dict = field(default_factory=dict)       # card -> count (listed, not used)
    unsupported: dict = field(default_factory=dict)   # card -> count (would change the model)
    notes: list = field(default_factory=list)
    link_cards: list = field(default_factory=list)    # every AELINK: (ID int | "ALWAYS", dependent, [(indep, C)])
    trim_id: int = 0                                  # aero_deck_trim of the run (set by prepare_deck)
    run_deck: bool = False                            # the file has executive control (CEND): a complete run deck
    gusts: dict = field(default_factory=dict)         # GUST SID -> {dload, wg, x0, v} (deck units)
    bodies: list = field(default_factory=list)        # CAERO2: [{eid, nose, length, x, r, ar, orient, grids}] (deck units)
    ignore_unsupported: bool = False                  # unsupported_cards ignore (set by prepare_deck)
    strips: list = field(default_factory=list)        # CAERO4 (read_aero_deck strip=True): [{eid, first, nbox,
                                                      # circulation, mach_table, lift_slope_factor, text}]
    piston: list = field(default_factory=list)        # CAERO5 (method piston): flaap.io.nastran_supersonic
    machbox: list = field(default_factory=list)       # CAERO3 (method machbox / zona7 / sonic): the same module
    # ZAERO input deck (flaap.io.zaero_deck)
    zaero: bool = False
    combined: list = field(default_factory=list)      # AESLINK: [(label, [(coefficient, AESURFZ label)])]
    camber: dict = field(default_factory=dict)        # CAERO7 id -> PAFOIL7 mean lines and the panel corners
    sections: dict = field(default_factory=dict)      # surface name -> (root, tip) flaap.aero.sections.Section of PAFOIL7
    mach_list: list = field(default_factory=list)     # Mach numbers of the MKAEROZ cards
    body_carry: bool = False                          # a CAERO7 end is attached to a BODY7
    length_unit: str = ""                             # AEROZ FMLUNIT
    static_only: dict = field(default_factory=dict)   # what only a static route must stop on


def _named_fields(read):
    """A field of the deck that is no number: say the line instead of Python's conversion error."""
    @functools.wraps(read)
    def wrapped(path, *args, **kw):
        try:
            return read(path, *args, **kw)
        except InputError:
            raise
        except ValueError as exc:
            from .bad_fields import explain
            said = explain(path, exc) or str(exc).strip().rstrip(".")
            raise AeroDeckError(f"The aero cards of {os.path.basename(str(path))} cannot be read: {said}.") from exc
    return wrapped


def _i(s, default=0):
    s = str(s).strip()
    return int(s) if s else default


def _expand(tokens) -> list:
    """SET1 / AELIST ids with THRU."""
    out, toks, k = [], [str(t).strip() for t in tokens if str(t).strip()], 0
    while k < len(toks):
        if k + 2 < len(toks) and toks[k + 1].upper() == "THRU":
            out += list(range(int(toks[k]), int(toks[k + 2]) + 1))
            k += 3
        else:
            if toks[k].upper() != "THRU":
                out.append(int(toks[k]))
            k += 1
    return out


def _division_list(vals, what) -> tuple:
    """``(divisions renormalised to 0 .. 1, (a, b))`` of a CAERO1 LSPAN / LCHORD AEFACT list.

    The AEFACT values are division points as fractions of the panel span (chord).  A list that does not start
    at 0 or end at 1 puts boxes on the part a .. b of the panel only (NASTRAN-95 demo decks D11-03-1A / 2A:
    three CAERO1 with the same corners and the span lists 0 .. .74, .74 .. .974, .974 .. 1).  End values
    within :data:`flaap.geometry.SPACING_END_TOL` of 0 / 1 count as 0 / 1 (a printed .9999999 is 1)."""
    from ..geometry import SPACING_END_TOL
    s = np.asarray(vals, float)
    if s.size < 2:
        raise AeroDeckError(f"{what}: {s.size} division value(s); at least two (one box) are needed")
    if np.any(np.diff(s) <= 0.0):
        raise AeroDeckError(f"{what}: the division values must increase ({_number_list([f'{x:g}' for x in s])})")
    a, b = float(s[0]), float(s[-1])
    a = 0.0 if abs(a) <= SPACING_END_TOL else a
    b = 1.0 if abs(b - 1.0) <= SPACING_END_TOL else b
    if a < 0.0 or b > 1.0:
        raise AeroDeckError(f"{what}: division values {a:g} .. {b:g} lie outside 0 .. 1 (fractions of the panel)")
    t = s.copy() if (a, b) == (0.0, 1.0) else (s - a) / (b - a)
    t[0], t[-1] = 0.0, 1.0
    return [float(x) for x in t], (a, b)


def _dmi(cards) -> dict:
    """``{name: (M, N, dense array)}`` of the DMI cards (real, column-by-column with THRU)."""
    from .nastran import _f
    head, data = {}, {}
    for name, d in cards:
        if name != "DMI" or len(d) < 3:
            continue
        nm = d[0].upper()
        if d[1].strip() == "0":
            d2 = d + [""] * 9
            head[nm] = (_i(d2[6]), _i(d2[7]))
            if min(head[nm]) < 1:
                raise ValueError(f"DMI {nm}: the header card gives a matrix of {head[nm][0]} x {head[nm][1]}")
            continue
        j = _i(d[1])
        row, last, k = None, None, 0
        toks = [t.strip() for t in d[2:]]
        while k < len(toks):
            t = toks[k]
            if not t:
                k += 1
                continue
            if t.upper() == "THRU":                   # the last value repeated through row toks[k+1]
                end = int(toks[k + 1])
                for r in range(row, end + 1):
                    data.setdefault(nm, {})[(r, j)] = last
                row, k = end + 1, k + 2
                continue
            if row is None:
                row, k = int(t), k + 1
                continue
            if "." not in t and not any(c in t.upper() for c in "ED") and "+" not in t[1:] and "-" not in t[1:]:
                row, k = int(t), k + 1          # an integer field starts a new row position
                continue
            last = _f(t)
            data.setdefault(nm, {})[(row, j)] = last
            row, k = row + 1, k + 1
    out = {}
    for nm, (m, n) in head.items():
        a = np.zeros((m, n))
        for (r, j), x in data.get(nm, {}).items():
            if 1 <= r <= m and 1 <= j <= n:
                a[r - 1, j - 1] = x
        out[nm] = a
    return out


def _acsid_map(frames, acsid):
    """``(Q, o)`` of a rotated rectangular ACSID (aero coordinates ``x_a = Q (x_b - o)``), ``None`` when its axes
    are the basic axes (then the basic coordinates are used as they are)."""
    ac = frames[acsid]
    if ac.kind != "R":
        raise AeroDeckError(f"AEROS ACSID {acsid}: the aerodynamic frame must be rectangular (CORD2R / CORD1R)")
    if np.abs(ac.R - np.eye(3)).max() <= 1e-6:
        return None
    return np.array(ac.R, float), np.array(ac.origin, float)


def _frame_in(f, Q, o):
    """Frame ``f`` (basic) expressed in the aero coordinates ``x_a = Q (x_b - o)``."""
    from .nastran import Frame
    return Frame(f.kind, Q @ (np.asarray(f.origin, float) - o), np.asarray(f.R, float) @ Q.T)


@_named_fields
def acsid_transform(path, ls: float = 1.0):
    """Structure transform of a deck whose AERO / AEROS ACSID is rotated (``None`` otherwise): the map
    ``x_a = Q (x_b - o)`` from basic to the aero frame as a :class:`flaap.structures.transform.Transform` on SI
    coordinates (``ls`` = length scale).  :func:`flaap.launcher.builder.build_structure` applies it, so the modal
    model, the CAERO1 panels and the spline frames (:func:`read_aero_deck`) are all in the aero frame."""
    from ..structures.transform import transform_from_matrix
    from .nastran import read_bulk
    from .nastran_fe import _deck_lines, _tokenize
    acsid = 0
    for name, d, _ in _tokenize(_deck_lines(str(path), [])[1]):
        if name == "AEROZ":                                # ZAERO deck
            from .zaero_deck import structure_transform
            return structure_transform(d, read_bulk(str(path)).frames, ls)
        if name in ("AEROS", "AERO") and d and str(d[0]).strip():
            acsid = _i(d[0])
            if name == "AEROS":
                break
    if not acsid:
        return None
    frames = read_bulk(str(path)).frames
    if acsid not in frames:
        raise AeroDeckError(f"AEROS ACSID {acsid}: coordinate system not defined")
    amap = _acsid_map(frames, acsid)
    if amap is None:
        return None
    Q, o = amap
    return transform_from_matrix(Q, tuple(-ls * (Q @ o)))


def _slender_bodies(by, frames, aefact) -> list:
    """CAERO2 / PAERO2 cards -> body records in deck units: ``nose`` (3,), ``length``, stations ``x`` from the nose and
    the half-widths ``r`` there (PAERO2 LRSB at the ends of the slender elements, else the constant WIDTH), the
    height / width ratio ``ar``."""
    from .nastran import _f
    prop = {_i(d[0]): d + [""] * (8 - len(d)) for d in by.get("PAERO2", []) if d and d[0]}
    out = []
    for d in sorted(by.get("CAERO2", []), key=lambda d: _i(d[0])):
        d = d + [""] * (16 - len(d))
        eid, pid, cp, nsb, lsb = _i(d[0]), _i(d[1]), _i(d[2]), _i(d[3]), _i(d[5])
        if cp not in frames:
            raise AeroDeckError(f"CAERO2 {eid}: CP {cp} not defined")
        if pid not in prop:
            raise AeroDeckError(f"CAERO2 {eid}: PAERO2 {pid} not found")
        p = prop[pid]
        x12 = _f(d[11]) if d[11].strip() else 0.0
        if x12 <= 0.0:
            raise AeroDeckError(f"CAERO2 {eid}: the body length X12 must be positive (got {x12:g})")
        if nsb:
            xi = np.linspace(0.0, 1.0, nsb + 1)
        elif lsb:
            if lsb not in aefact:
                raise AeroDeckError(f"CAERO2 {eid}: LSB AEFACT {lsb} not found")
            xi = np.asarray(aefact[lsb], float)
            if xi.size < 2 or np.any(np.diff(xi) <= 0.0):
                raise AeroDeckError(f"CAERO2 {eid}: the LSB AEFACT {lsb} divisions must increase (2 or more values)")
        else:
            xi = np.array([0.0, 1.0])                      # interference elements only: the WIDTH tube
        width, ar, lrsb = (_f(p[2]) if p[2].strip() else 0.0), (_f(p[3]) if p[3].strip() else 1.0), _i(p[4])
        if lrsb:
            if lrsb not in aefact:
                raise AeroDeckError(f"PAERO2 {pid}: LRSB AEFACT {lrsb} not found")
            r = np.asarray(aefact[lrsb], float)
            if r.size != xi.size:
                raise AeroDeckError(f"PAERO2 {pid}: LRSB AEFACT {lrsb} has {r.size} half-widths, the {xi.size - 1} "
                                    f"slender elements of CAERO2 {eid} have {xi.size} ends")
        else:
            r = np.full(xi.size, width)
        if np.any(r < 0.0) or r.max() <= 0.0 or ar <= 0.0:
            raise AeroDeckError(f"PAERO2 {pid}: the half-widths and AR must be positive")
        out.append({"eid": eid, "pid": pid, "orient": p[1].strip().upper() or "ZY", "grids": [], "ar": ar,
                    "nose": np.asarray(frames[cp].to_basic([_f(x) if x.strip() else 0.0 for x in d[8:11]]), float),
                    "length": x12, "x": x12 * xi, "r": r})
    return out


def _plate_mesh(card, d):
    """(NELEM, MELEM) of METH FPS on SPLINE1 / SPLINE4 (fields 9 and 10; 10 elements each when blank)."""
    n = tuple(_i(x) if x.strip() else 10 for x in d[8:10])
    if min(n) < 1:
        raise AeroDeckError(f"{card}: NELEM {n[0]}, MELEM {n[1]} (METH FPS): each must be 1 or more")
    return n


def _constraint_splines(cards, box_index, caero, body_of, cds, frames, unsupported) -> list:
    """SPLINE3 ``EID CAERO BOXID COMP G1 C1 A1 USAGE / G2 C2 A2 - G3 C3 A3 - ...``: one spline record per box (or
    strip), ``eqs = {3 | 5 | 6: [(grid, component, coefficient, CD frame)]}``.  COMP 6, the control rotation of a
    CAERO4 / CAERO5 strip, is a record of its own (``control``) on the boxes behind the hinge.  On a CAERO3 one record
    holds all points of the wing or of a control (``points``, ``xyz``) and ``eqs`` goes by point id."""
    from .nastran import _f
    from .nastran_supersonic import box_ids
    recs = {}
    for d in cards:
        d = d + [""] * (8 - len(d))
        eid, cae, bid, comp = _i(d[0]), _i(d[1]), _i(d[2]), _i(d[3])
        if cae in body_of:
            unsupported["SPLINE3 on a CAERO2"] = unsupported.get("SPLINE3 on a CAERO2", 0) + 1
            continue
        if cae not in {c["eid"] for c in caero}:
            raise AeroDeckError(f"SPLINE3 {eid}: CAERO {cae} is not a panel of this run")
        if bid not in box_index:
            raise AeroDeckError(f"SPLINE3 {eid}: {bid} is not a box of any panel")
        rec = next(c for c in caero if c["eid"] == cae)
        card = rec.get("card", "CAERO1")
        if card == "CAERO3" and comp != 3:
            raise AeroDeckError(f"SPLINE3 {eid}: COMP {comp} on CAERO3 {cae}: a Mach-box point has only COMP 3, the "
                                "transverse displacement")
        if comp == 6 and card != "CAERO1" and bid not in rec.get("flap", {}):
            raise AeroDeckError(f"SPLINE3 {eid}: COMP 6 is the control rotation, and strip {bid} of {card} {cae} has no "
                                f"control surface (P{card[1:]} CAOC)")
        if comp not in ((3, 5) if card == "CAERO1" else (3, 5, 6)):
            unsupported[f"SPLINE3 COMP {comp}"] = unsupported.get(f"SPLINE3 COMP {comp}", 0) + 1
            continue
        toks = [t.strip() for t in d[4:7]] + [t.strip() for t in d[8:] if t.strip()]
        if len(toks) % 3 or not all(toks):
            raise AeroDeckError(f"SPLINE3 {eid}: grid, component and coefficient must come in threes (got "
                                f"{' '.join(toks)})")
        terms = []
        for k in range(0, len(toks), 3):
            g, c, a = int(toks[k]), int(toks[k + 1]), _f(toks[k + 2])
            if not 1 <= c <= 6:
                raise AeroDeckError(f"SPLINE3 {eid}: component {c} of grid {g} must be 1 .. 6")
            terms.append((g, c, a, frames[cds.get(g, 0)]))
        if card == "CAERO3":                               # one record per wing / control: its points together
            grp = next(g for g in rec["groups"] if bid in g["ids"])
            r = recs.setdefault((grp["ids"][0], False), {
                "type": "SPLINE3", "eid": eid, "caero": cae, "grids": [], "dz": 0.0, "eqs": {}, "card": card,
                "boxes": list(grp["boxes"]), "control": False, "points": grp["ids"], "xyz": grp["xyz"]})
            comp = bid                                      # equations by point id
        else:
            r = None
        # COMP 6 only adds the control rotation to the motion that the other splines give the strip
        r = r or recs.setdefault((bid, comp == 6), {
            "type": "SPLINE3", "eid": eid, "caero": cae, "grids": [], "dz": 0.0, "eqs": {}, "card": card,
            "strip": box_ids(box_index, bid), "boxes": list(rec["flap"][bid]) if comp == 6 else box_ids(box_index, bid),
            "control": comp == 6})
        if comp in r["eqs"]:
            raise AeroDeckError(f"SPLINE3 {eid}: component {_i(d[3])} of box {bid} is already given by another SPLINE3")
        r["eqs"][comp] = terms
        r["grids"] += [t[0] for t in terms if t[0] not in r["grids"]]
        usage = d[7].strip().upper()
        if usage and usage != "BOTH":
            r["usage"] = usage
    return [recs[b] for b in sorted(recs)]


def body_keys(deck: DeckAero, ls: float, start: int = 1, n_axial: int = 16) -> dict:
    """The ``bodyN`` / ``body_sectionsN`` / ``body_gridsN`` values (SI) of the CAERO2 bodies of the deck.  The sections
    are elliptic (circular for AR 1), linear between the Nastran stations and split to at most length / ``n_axial``."""
    out = {}
    for n, b in enumerate(deck.bodies, start):
        if "sections" in b:                                # ZAERO BODY7: the section table of its SEGMESH cards
            kind, rows = b["sections"]
            out[f"body{n}"] = [b["label"], *(float(ls * c) for c in b["nose"]), float(ls * b["length"]),
                               float(ls * b["rmax"])]
            out[f"body_sections{n}"] = [kind, *(float(t) for t in (ls * np.asarray(rows, float)).ravel())]
            if b["rest"] or b["grids"]:
                out[f"body_grids{n}"] = ["none"] if b["rest"] else list(b["grids"])
            continue
        x, L = np.asarray(b["x"], float), float(b["length"])
        xs = [x[0]]
        for a, c in zip(x[:-1], x[1:]):
            m = max(1, int(np.ceil((c - a) / (L / n_axial) - 1e-9)))
            xs += list(a + (c - a) * np.arange(1, m + 1) / m)
        xs = np.array(xs)
        r, ar = np.interp(xs, x, b["r"]), b["ar"]
        out[f"body{n}"] = [f"caero{b['eid']}", *(float(ls * c) for c in b["nose"]), float(ls * L),
                           float(ls * max(b["r"].max(), ar * b["r"].max()))]
        if abs(ar - 1.0) <= 1e-9:
            rows = np.column_stack([xs, r])
            out[f"body_sections{n}"] = ["circle", *(float(t) for t in (ls * rows).ravel())]
        else:
            rows = np.column_stack([xs, 0 * r, 0 * r, r, ar * r])
            out[f"body_sections{n}"] = ["ellipse", *(float(t) for t in (ls * rows).ravel())]
        if b["grids"]:
            out[f"body_grids{n}"] = list(b["grids"])
    return out


def deck_aero_cards(path: str) -> dict:
    """Cheap text scan of a Nastran bulk / run deck (``INCLUDE`` followed) for its aero model, without reading it:
    ``{"cards": {"CAERO1": 2, "SPLINE2": 2, ...}, "panels": n CAERO1 + CAERO2 (what aero_deck reads),
    "unread": ["CAERO4", ...] (CAERO cards aero_deck reads only with the aero_method that can use them),
    "method": that aero_method when the deck has one such kind of card and no CAERO1 / CAERO2 (CAERO4 strip,
    CAERO5 piston, CAERO3 machbox), else None, "refc": REFC of AERO / AEROS or None, "half": SYMXZ is not 0}``.
    Used by the preflight (CFG-DEFAULT-004 / -005) and Studio to say whether the deck brings its own panels."""
    from .nastran import _bulk_lines, _f
    from .nastran_fe import _tokenize
    cards: dict = {}
    refc, half = None, False
    for ln in _bulk_lines(str(path)):
        head = ln.split(",", 1)[0] if "," in ln else ln[:8]
        name = head.strip().upper().rstrip("*")
        if not name.startswith(("CAERO", "PAERO", "SPLINE", "AESURF", "AERO", "BODY7", "ATTACH", "PAFOIL7")):
            continue
        cards[name] = cards.get(name, 0) + 1
        if name in ("AERO", "AEROS"):                       # SYMXZ: field 5 of AERO, 6 of AEROS
            try:
                d, k = _tokenize([ln])[0][1], 4 if name == "AERO" else 5
                half = half or (len(d) > k and bool(d[k]) and _i(d[k]) != 0)
            except (ValueError, IndexError):
                pass
        if name in ("AERO", "AEROS", "AEROZ") and refc is None:
            try:
                d = _tokenize([ln])[0][1]
                k = 5 if name == "AEROZ" else 2
                refc = _f(d[k]) if len(d) > k and d[k] else None
            except (ValueError, IndexError):
                refc = None
    zaero = any(c in cards for c in ("AEROZ", "CAERO7", "BODY7"))
    panels = sum(cards.get(c, 0) for c in ("CAERO1", "CAERO2", "CAERO7", "BODY7"))
    unread = sorted(c for c in cards if c.startswith("CAERO") and c in STOP_CARDS and c != "CAERO7")
    return {"cards": cards, "panels": panels, "unread": unread,
            "method": PANEL_METHOD.get(unread[0]) if len(unread) == 1 and not panels else None,
            "refc": refc, "zaero": zaero, "half": half}


def _strip_panels(by, frames, aefact, surfaces, caero, box_index, first, unsupported) -> list:
    """CAERO4 EID PID CP NSPAN LSPAN / X1 Y1 Z1 X12 X4 Y4 Z4 X43 -> NSPAN strips (one box per strip, two with the
    box edge on the hinge line for a strip with a control surface; box ids EID + strip index, so SPLINE1 / SPLINE2 /
    SPLINE3 find them) appended to ``surfaces`` / ``caero`` / ``box_index``, one FLAAP surface per run of strips with
    the same control chord; PAERO4 PID CLA LCLA CIRC LCIRC DOC1 CAOC1 GAPOC1 ... -> the strip-theory options of
    the panel: CLA 0 lift slope 2 pi, -1 Prandtl-Glauert (LCLA: lift slopes per strip at one Mach number), 1 the lift
    slopes of LCLA at each Mach number; CIRC 0 Theodorsen, n > 0 the AEFACT LCIRC list ``M, b0, b1, beta1, ...,
    bn, betan`` per Mach number; CAOC the control chord / strip chord.  Not modelled (``unsupported``): a control
    with aerodynamic balance (hinge behind its leading edge, DOC + 1/4 > 1 - CAOC) or an open gap (GAPOC > 0)."""
    from ..geometry import Surface
    from .nastran import _f
    paero4 = {_i(d[0]): d for d in by.get("PAERO4", [])}
    out = []
    for d in sorted(by.get("CAERO4", []), key=lambda d: _i(d[0])):
        d = d + [""] * (16 - len(d))
        eid, pid, cp, ns, lspan = _i(d[0]), _i(d[1]), _i(d[2]), _i(d[3]), _i(d[4])
        if cp not in frames:
            raise AeroDeckError(f"CAERO4 {eid}: CP {cp} not defined")
        if pid not in paero4:
            raise AeroDeckError(f"CAERO4 {eid}: PAERO4 {pid} not found")
        fr = frames[cp]
        p1 = np.asarray(fr.to_basic([_f(x) for x in d[8:11]]), float)
        p4 = np.asarray(fr.to_basic([_f(x) for x in d[12:15]]), float)
        c12, c43 = _f(d[11]), _f(d[15])
        span_sp = "linear"
        if not ns:
            if lspan not in aefact:
                raise AeroDeckError(f"CAERO4 {eid}: LSPAN AEFACT {lspan} not found")
            span_sp, (a, b) = _division_list(aefact[lspan], f"CAERO4 {eid} LSPAN AEFACT {lspan}")
            ns = len(span_sp) - 1
            if (a, b) != (0.0, 1.0):
                p1, p4 = p1 + a * (p4 - p1), p1 + b * (p4 - p1)
                c12, c43 = c12 + a * (c43 - c12), c12 + b * (c43 - c12)
        pa = paero4[pid] + [""] * 8
        cla, lcla, circ, lcirc = _i(pa[1]), _i(pa[2]), _i(pa[3]), _i(pa[4])
        trip = [_f(x) if x.strip() else 0.0 for x in pa[5:]]
        trip = np.reshape((trip + [0.0] * (3 * ns))[:3 * ns], (ns, 3))          # DOC, CAOC, GAPOC per strip
        caoc = np.abs(trip[:, 1])
        for j in np.flatnonzero(caoc > 0):
            if caoc[j] >= 1.0:
                raise AeroDeckError(f"PAERO4 {pid}: CAOC {caoc[j]:g} of strip {j + 1} must be below 1")
            if trip[j, 2] > 0.0:
                unsupported[f"PAERO4 {pid} GAPOC {trip[j, 2]:g} (open control gap; only GAPOC 0)"] = 1
            if abs(trip[j, 0] + 0.25 - (1.0 - caoc[j])) > 2e-3:
                unsupported[f"PAERO4 {pid} DOC {trip[j, 0]:g} with CAOC {caoc[j]:g} (aerodynamic balance; the hinge "
                            "must be the leading edge of the control, DOC = 0.75 - CAOC)"] = 1
        eta = np.linspace(0.0, 1.0, ns + 1) if isinstance(span_sp, str) else np.asarray(span_sp, float)
        cut = [0] + [j for j in range(1, ns) if abs(caoc[j] - caoc[j - 1]) > 1e-9] + [ns]
        start, flap = first, {}
        for k, (i, j) in enumerate(zip(cut[:-1], cut[1:])):
            a, b = (0.0, 1.0) if len(cut) == 2 else (eta[i], eta[j])
            surfaces.append(Surface(
                f"caero{eid}" + (f"_{k + 1}" if len(cut) > 2 else ""), tuple(p1 + a * (p4 - p1)), c12 + a * (c43 - c12),
                tuple(p1 + b * (p4 - p1)), c12 + b * (c43 - c12), nchord=2 if caoc[i] else 1, nspan=j - i,
                span_spacing=span_sp if isinstance(span_sp, str) else [float(x) for x in (eta[i:j + 1] - a) / (b - a)],
                **({"chord_spacing": [0.0, 1.0 - float(caoc[i]), 1.0]} if caoc[i] else {})))
            for s in range(i, j):
                if caoc[s]:
                    box_index[eid + s], flap[eid + s] = [first, first + 1], [first + 1]
                    first += 2
                else:
                    box_index[eid + s] = first
                    first += 1
        caero.append({"eid": eid, "nspan": ns, "nchord": 1, "first": start, "nbox": first - start, "card": "CAERO4",
                      "flap": flap})
        # lift slope / 2 pi: a number, None (Prandtl-Glauert) or a table (kind, [(Mach, slopes / 2 pi per strip)])
        if cla not in (-1, 0, 1):
            raise AeroDeckError(f"PAERO4 {pid}: CLA {cla} must be -1, 0 or 1")
        fac, how = 1.0, "lift slope 2 pi (CLA 0)"
        if cla and (lcla or cla == 1):
            if lcla not in aefact:
                raise AeroDeckError(f"PAERO4 {pid}: LCLA AEFACT {lcla} not found")
            v = list(aefact[lcla])
            if not v or len(v) % (ns + 1) or (cla == -1 and len(v) != ns + 1):
                raise AeroDeckError(f"PAERO4 {pid}: AEFACT {lcla} (LCLA) needs "
                                    + ("" if cla == -1 else "groups of ") + f"a Mach number and {ns} lift slopes "
                                    f"(got {len(v)} numbers)")
            g = np.reshape(v, (-1, ns + 1))
            if cla == -1 and not 0.0 <= g[0, 0] < 1.0:
                raise AeroDeckError(f"PAERO4 {pid}: the Mach number {g[0, 0]:g} of AEFACT {lcla} must be below 1")
            fac = ("pg" if cla == -1 else "table", [(float(r[0]), r[1:] / (2 * np.pi)) for r in g[np.argsort(g[:, 0])]])
            how = (f"lift slopes of AEFACT {lcla} (CLA {cla}" + (f", Prandtl-Glauert from M {g[0, 0]:g})" if cla == -1 else ")"))
        elif cla:
            fac, how = None, "Prandtl-Glauert (CLA -1)"
        dy = float(np.hypot(p4[1] - p1[1], p4[2] - p1[2]))
        cos = dy / float(np.hypot(dy, p4[0] + 0.25 * c43 - p1[0] - 0.25 * c12))
        text = f"CAERO4 {eid} / PAERO4 {pid}: " + how
        if flap:
            text += f", control surface on {len(flap)} strip(s)"
        if circ == 0:
            table, text, label = None, text + ", Theodorsen C(k) (CIRC 0)", "exact (PAERO4 CIRC 0)"
        else:
            if lcirc not in aefact:
                raise AeroDeckError(f"PAERO4 {pid}: LCIRC AEFACT {lcirc} not found")
            vals, n = list(aefact[lcirc]), 2 * circ + 2
            if len(vals) < n or len(vals) % n:
                raise AeroDeckError(f"PAERO4 {pid}: AEFACT {lcirc} needs groups of M, b0, b1, beta1, ... "
                                    f"({n} numbers per Mach number for CIRC {circ})")
            table = [(vals[k], tuple(vals[k + 1:k + n])) for k in range(0, len(vals), n)]
            text += f", C(k) approximation of AEFACT {lcirc} (CIRC {circ})"
            label = f"PAERO4 CIRC {circ} (AEFACT {lcirc})"
        if cos < 0.99995:
            text += f", loads x {cos:.4f} (cosine of the quarter-chord sweep)"
        out.append({"eid": eid, "first": start, "nbox": first - start, "circulation": "exact" if table is None else None,
                    "mach_table": table, "lift_slope_factor": fac, "text": text, "circ_label": label, "factor": cos,
                    "flap": flap, "nspan": ns, "weights": np.ones((ns, 3))})
    return out


def _strip_weights(name, a, strips) -> str:
    """DMI WKK / WTFACT on CAERO4 strips: diagonal factors in k-set order (per strip the force, the moment about the
    strip quarter-chord and, with a control surface, the hinge moment) into ``strips[..]["weights"]``.  Returns what
    is wrong with the matrix, or an empty string."""
    square = a.shape[0] == a.shape[1]
    if square and np.abs(a - np.diag(np.diag(a))).max() > 0.0:
        return "not diagonal"
    diag = np.diag(a) if square else a[:, 0]
    if not square and a.shape[1] > 1:
        return "several columns"
    nk = sum(2 * g["nspan"] + len(g["flap"]) for g in strips)
    if diag.size != nk:
        return f"{diag.size} rows, the CAERO4 strips have {nk} (force, moment and hinge moment)"
    k = 0
    for g in strips:
        for j in range(g["nspan"]):
            n = 3 if g["eid"] + j in g["flap"] else 2
            g["weights"][j, :n] = diag[k:k + n]
            k += n
    return ""


@_named_fields
def read_aero_deck(path: str, strip: bool = False, method: str = "") -> DeckAero:
    """Read the aero cards of a Nastran bulk / run deck (``INCLUDE`` followed).  ``method`` (the aero_method of the
    run) decides which panel cards other than CAERO1 are read: ``strip`` (or ``strip=True``) CAERO4 / PAERO4
    (:func:`_strip_panels`), ``piston`` CAERO5 / PAERO5, ``machbox`` / ``zona7`` / ``sonic`` CAERO3 / PAERO3
    (:mod:`flaap.io.nastran_supersonic`).  The others are listed as unsupported."""
    from .nastran_supersonic import box_ids, caero3_panels, caero5_panels
    strip = strip or method == "strip"
    use = ("CAERO4" if strip else "CAERO5" if method == "piston" else
           "CAERO3" if method in ("machbox", "zona7", "sonic") else "")
    from ..geometry import Surface
    from .nastran import AERO_ONE_PER_ID, AERO_SAME_PER_ID, _f, read_bulk, repeated_card
    from .nastran_fe import _deck_lines, _tokenize
    # bulk data only (a run deck's case control - SUBCASE, TRIM = n ... - is not read as cards); free-field
    # lines padded to 8 fields, so continuation fields keep their positions
    control, bulk = _deck_lines(str(path), [])[:2]
    cards = [(name, d) for name, d, _ in _tokenize(bulk)]
    zaero = any(name in ("AEROZ", "CAERO7", "BODY7") for name, _ in cards)
    again = repeated_card(cards, AERO_ONE_PER_ID, AERO_SAME_PER_ID - ({"SET1"} if zaero else set()))  # ZAERO: SET1 add up
    if again:
        raise AeroDeckError(f"{os.path.basename(str(path))}: {again}")
    bm = read_bulk(path)
    frames = bm.frames
    by = {}
    for name, d in cards:
        by.setdefault(name, []).append(d)
    if zaero:
        from .zaero_deck import read_zaero_deck
        return read_zaero_deck(str(path), by, frames, control)
    skipped, unsupported = {}, {}
    for name, ds in by.items():
        if name in STOP_CARDS:
            unsupported[name] = len(ds)
        elif name.startswith(SKIP_PREFIX):
            skipped[name] = len(ds)
    if use:
        for name in (use, "P" + use[1:]):
            unsupported.pop(name, None)
    params = {}
    for d in by.get("PARAM", []):
        if d and d[0]:
            try:
                params[d[0].upper()] = _f(d[1])
            except (ValueError, IndexError):
                params[d[0].upper()] = d[1] if len(d) > 1 else ""
    sets = {_i(d[0]): _expand(d[1:]) for d in by.get("SET1", []) if d and d[0]}
    aelist = {}
    for d in by.get("AELIST", []):
        aelist.setdefault(_i(d[0]), []).extend(_expand(d[1:]))
    aefact = {_i(d[0]): [_f(x) for x in d[1:] if x.strip()] for d in by.get("AEFACT", []) if d and d[0]}
    paero = {_i(d[0]): d for d in by.get("PAERO1", [])}
    # reference geometry
    refs = {"refc": None, "refb": None, "refs": None, "acsid": 0, "rcsid": 0}
    sym = "none"
    if by.get("AEROS"):
        d = by["AEROS"][0] + [""] * 8
        refs.update(acsid=_i(d[0]), rcsid=_i(d[1]), refc=_f(d[2]) if d[2] else None,
                    refb=_f(d[3]) if d[3] else None, refs=_f(d[4]) if d[4] else None)
        sym = {1: "symmetric", -1: "antisymmetric"}.get(_i(d[5]), "none")
        refs["symxy"] = _i(d[6])
    elif by.get("AERO"):
        d = by["AERO"][0] + [""] * 6
        refs.update(acsid=_i(d[0]), refc=_f(d[2]) if d[2] else None)
        sym = {1: "symmetric", -1: "antisymmetric"}.get(_i(d[4]), "none")
        refs["symxy"] = _i(d[5])
    for key in ("acsid", "rcsid"):
        if refs[key] and refs[key] not in frames:
            raise AeroDeckError(f"AEROS {key.upper()} {refs[key]}: coordinate system not defined")
    amap = _acsid_map(frames, refs["acsid"])
    if amap is not None:                   # rotated ACSID: every frame re-expressed in aero coordinates
        frames = {c: _frame_in(f, *amap) for c, f in frames.items()}
        refs["acsid_map"] = amap
    refs["ref_point"] = frames[refs["rcsid"]].origin.copy()
    # rows = RCSID x, y, z axes in the aero frame: the directions of URDDi and ROLL / PITCH / YAW (trim_equivalents;
    # Nastran wants a rectangular RCSID, refs['rcsid_kind'] is checked there)
    refs["rcsid_axes"] = np.array(frames[refs["rcsid"]].R, float)
    refs["rcsid_kind"] = frames[refs["rcsid"]].kind
    # lifting surfaces
    surfaces, caero, box_index, partial = [], [], {}, []
    first = 0
    for d in sorted(by.get("CAERO1", []), key=lambda d: _i(d[0])):
        d = d + [""] * (16 - len(d))
        eid, pid, cp = _i(d[0]), _i(d[1]), _i(d[2])
        if cp not in frames:
            raise AeroDeckError(f"CAERO1 {eid}: CP {cp} not defined")
        if pid not in paero:
            raise AeroDeckError(f"CAERO1 {eid}: PAERO1 {pid} not found")
        fr = frames[cp]
        p1 = np.asarray(fr.to_basic([_f(x) for x in d[8:11]]), float)
        p4 = np.asarray(fr.to_basic([_f(x) for x in d[12:15]]), float)
        c12, c43 = _f(d[11]), _f(d[15])
        ns, nc = _i(d[3]), _i(d[4])
        lspan, lchord = _i(d[5]), _i(d[6])
        span_sp, chord_sp = "linear", "linear"
        if not ns:
            if lspan not in aefact:
                raise AeroDeckError(f"CAERO1 {eid}: LSPAN AEFACT {lspan} not found")
            span_sp, (a, b) = _division_list(aefact[lspan], f"CAERO1 {eid} LSPAN AEFACT {lspan}")
            ns = len(span_sp) - 1
            if (a, b) != (0.0, 1.0):      # boxes over span fractions a..b only: the sub-trapezoid of the panel
                p1, p4 = p1 + a * (p4 - p1), p1 + b * (p4 - p1)
                c12, c43 = c12 + a * (c43 - c12), c12 + b * (c43 - c12)
                partial.append(f"CAERO1 {eid} LSPAN AEFACT {lspan}: span fractions {a:g} .. {b:g}")
        if not nc:
            if lchord not in aefact:
                raise AeroDeckError(f"CAERO1 {eid}: LCHORD AEFACT {lchord} not found")
            chord_sp, (a, b) = _division_list(aefact[lchord], f"CAERO1 {eid} LCHORD AEFACT {lchord}")
            nc = len(chord_sp) - 1
            if (a, b) != (0.0, 1.0):      # boxes over chord fractions a..b only (on every strip)
                p1, p4 = p1 + np.array([a * c12, 0.0, 0.0]), p4 + np.array([a * c43, 0.0, 0.0])
                c12, c43 = (b - a) * c12, (b - a) * c43
                partial.append(f"CAERO1 {eid} LCHORD AEFACT {lchord}: chord fractions {a:g} .. {b:g}")
        # X12 / X43 are along x of the aero frame ACSID (the coordinates here are in that frame)
        sf = Surface(f"caero{eid}", tuple(p1), c12, tuple(p4), c43, nchord=nc, nspan=ns,
                     chord_spacing=chord_sp, span_spacing=span_sp)
        surfaces.append(sf)
        for j in range(ns):
            for i in range(nc):
                box_index[eid + j * nc + i] = first + j * nc + i
        caero.append({"eid": eid, "nspan": ns, "nchord": nc, "first": first, "nbox": ns * nc})
        first += ns * nc
    strips = _strip_panels(by, frames, aefact, surfaces, caero, box_index, first, unsupported) if strip else []
    piston = caero5_panels(by, frames, aefact, surfaces, caero, box_index, first, unsupported) \
        if use == "CAERO5" else []
    machbox = caero3_panels(by, frames, aefact, surfaces, caero, box_index, first, unsupported) \
        if use == "CAERO3" else []
    if not surfaces:
        have = [f"{c} ({_INSTEAD[c]})" for c in ("CAERO3", "CAERO4", "CAERO5") if c in by and c != use]
        raise AeroDeckError(f"{path}: no CAERO1 card (the aero model of a deck needs CAERO1 panels"
                            + (", or CAERO4 strips with aero_method strip)" if not strip else " or CAERO4 strips)")
                            + (f". The deck has {'; '.join(have)}" if have else ""),
                            field_name="aero_method" if have else "aero_deck")
    cards_read = " / ".join(sorted({c.get("card", "CAERO1") for c in caero}))
    bodies = _slender_bodies(by, frames, aefact)
    body_of = {b["eid"]: b for b in bodies}
    lost = sorted({_i(x) for c in by.get("CAERO1", []) if _i(c[1]) in paero for x in paero[_i(c[1])][1:]
                   if x.strip()} - set(body_of))
    if lost:
        raise AeroDeckError(f"PAERO1: {_id_phrase('body', lost)} {'has' if len(lost) == 1 else 'have'} no CAERO2 card")

    def body_spline(name, eid, cae, setg) -> bool:
        """A spline on a CAERO2: its grids move the body (True), else the card belongs to a CAERO1."""
        if cae not in body_of:
            return False
        if setg not in sets:
            raise AeroDeckError(f"{name} {eid}: SETG {setg} (SET1) not found")
        g = body_of[cae]["grids"]
        g += [i for i in sets[setg] if i not in g]
        return True

    def boxes(ids, what):
        bad = [b for b in ids if b not in box_index]
        if bad:
            raise AeroDeckError(f"{what}: {_id_phrase('aero box id', bad)} "
                                f"{'is not a box' if len(bad) == 1 else 'are not boxes'} of any {cards_read}")
        return [i for b in ids for i in box_ids(box_index, b)]

    # splines
    splines = []
    for name in ("SPLINE1", "SPLINE2"):
        for d in by.get(name, []):
            d = d + [""] * (16 - len(d))
            eid, cae, b1, b2, setg = _i(d[0]), _i(d[1]), _i(d[2]), _i(d[3]), _i(d[4])
            if body_spline(name, eid, cae, setg):
                continue
            if setg not in sets:
                raise AeroDeckError(f"{name} {eid}: SETG {setg} (SET1) not found")
            if cae not in {c["eid"] for c in caero}:
                raise AeroDeckError(f"{name} {eid}: CAERO {cae} is not a {cards_read}")
            if not d[2].strip() or not d[3].strip():
                raise AeroDeckError(f"{name} {eid}: BOX{1 if not d[2].strip() else 2} is empty; the card needs the "
                                    "first and the last aero box of the spline")
            if b2 < b1:
                raise AeroDeckError(f"{name} {eid}: the last box {b2} is before the first box {b1}")
            sp = {"type": name, "eid": eid, "caero": cae, "boxes": boxes(range(b1, b2 + 1), f"{name} {eid}"),
                  "grids": sets[setg], "dz": _f(d[5]) if d[5].strip() else 0.0, "range": (b1, b2)}
            if name == "SPLINE1":
                meth = d[6].strip().upper() or "IPS"
                sp["meth"] = meth
                if meth == "FPS":
                    sp.update(method="fps", plate_mesh=_plate_mesh(f"SPLINE1 {eid}", d))
                if meth not in ("IPS", "FPS"):
                    unsupported[f"SPLINE1 METH {meth}"] = unsupported.get(f"SPLINE1 METH {meth}", 0) + 1
            else:
                cid = _i(d[7])
                if cid not in frames or frames[cid].kind != "R":
                    raise AeroDeckError(f"SPLINE2 {eid}: {frame_fault(cid, frames)}")
                sp.update(dtor=_f(d[6]) if d[6].strip() else 1.0, frame=frames[cid], cid=cid,
                          dthx=_f(d[8]) if d[8].strip() else -1.0, dthy=_f(d[9]) if d[9].strip() else -1.0)
            usage = (d[7] if name == "SPLINE1" else d[11]).strip().upper()
            if usage and usage != "BOTH":
                sp["usage"] = usage
            splines.append(sp)
    # SPLINE4 EID CAERO AELIST - SETG DZ METH USAGE / NELEM MELEM FTYPE RCORE: surface spline on an AELIST
    for d in by.get("SPLINE4", []):
        d = d + [""] * (16 - len(d))
        eid, cae, alid, setg = _i(d[0]), _i(d[1]), _i(d[2]), _i(d[4])
        if body_spline("SPLINE4", eid, cae, setg):
            continue
        if setg not in sets:
            raise AeroDeckError(f"SPLINE4 {eid}: SETG {setg} (SET1) not found")
        if cae not in {c["eid"] for c in caero}:
            raise AeroDeckError(f"SPLINE4 {eid}: CAERO {cae} is not a {cards_read}")
        if alid not in aelist:
            raise AeroDeckError(f"SPLINE4 {eid}: AELIST {alid} not found")
        meth = d[6].strip().upper() or "IPS"
        if meth not in _SPLINE_METH and meth != "RIS":
            unsupported[f"SPLINE4 METH {meth}"] = unsupported.get(f"SPLINE4 METH {meth}", 0) + 1
        sp = {"type": "SPLINE4", "eid": eid, "caero": cae, "boxes": boxes(aelist[alid], f"SPLINE4 {eid} AELIST {alid}"),
              "grids": sets[setg], "dz": _f(d[5]) if d[5].strip() else 0.0, "method": _SPLINE_METH.get(meth, "ips"),
              "aelist": alid, "setg": setg, "meth": meth}
        if meth == "RIS":
            ftype, rc = d[10].strip().upper() or "WF2", _f(d[11]) if d[11].strip() else 0.0
            if ftype not in ("WF0", "WF2"):
                raise AeroDeckError(f"SPLINE4 {eid}: FTYPE {ftype} is not WF0 or WF2")
            if rc <= 0.0:
                raise AeroDeckError(f"SPLINE4 {eid}: METH RIS needs RCORE, the radius of support of its interpolation "
                                    "function (above zero, no default)")
            sp.update(method=ftype.lower(), rcore=rc)
        if meth == "FPS":
            sp["plate_mesh"] = _plate_mesh(f"SPLINE4 {eid}", d)
        usage = d[7].strip().upper()
        if usage and usage != "BOTH":
            sp["usage"] = usage
        splines.append(sp)
    # SPLINE5 EID CAERO AELIST - SETG DZ DTOR CID / DTHX DTHY - USAGE METH - FTYPE RCORE: beam spline on the boxes
    # of an AELIST along the y axis of CID.  Modelled as the SPLINE2 beam spline (BeamSpline) - an approximation
    # of MSC SPLINE5, whose own formulation is not in the repository (notice in prepare_deck)
    for d in by.get("SPLINE5", []):
        d = d + [""] * (16 - len(d))
        eid, cae, alid, setg, cid = _i(d[0]), _i(d[1]), _i(d[2]), _i(d[4]), _i(d[7])
        if body_spline("SPLINE5", eid, cae, setg):
            continue
        if setg not in sets:
            raise AeroDeckError(f"SPLINE5 {eid}: SETG {setg} (SET1) not found")
        if cae not in {c["eid"] for c in caero}:
            raise AeroDeckError(f"SPLINE5 {eid}: CAERO {cae} is not a {cards_read}")
        if alid not in aelist:
            raise AeroDeckError(f"SPLINE5 {eid}: AELIST {alid} not found")
        if cid not in frames or frames[cid].kind != "R":
            raise AeroDeckError(f"SPLINE5 {eid}: {frame_fault(cid, frames)}")
        meth = d[12].strip().upper()
        if meth and meth != "BEAM":
            unsupported[f"SPLINE5 METH {meth}"] = unsupported.get(f"SPLINE5 METH {meth}", 0) + 1
        sp = {"type": "SPLINE5", "eid": eid, "caero": cae, "boxes": boxes(aelist[alid], f"SPLINE5 {eid} AELIST {alid}"),
              "grids": sets[setg], "dz": _f(d[5]) if d[5].strip() else 0.0,
              "dtor": _f(d[6]) if d[6].strip() else 1.0, "frame": frames[cid], "cid": cid,
              "dthx": _f(d[8]) if d[8].strip() else -1.0, "dthy": _f(d[9]) if d[9].strip() else -1.0,
              "aelist": alid, "setg": setg}
        usage = d[11].strip().upper()
        if usage and usage != "BOTH":
            sp["usage"] = usage
        splines.append(sp)
    # SPLINE6 EID CAERO AELIST - SETG DZ METHOD USAGE / VSTYPE ... and SPLINE7 EID CAERO AELIST - SETG DZ DTOR CID /
    # - - - USAGE METHOD DZR IA2 EPSBM (MSC QRG): the finite surface / beam splines, modelled as a finite plate that
    # follows the grid displacements (FPS3) and rotations (FPS6) and the SPLINE2 beam spline (notice in prepare_deck)
    for name in ("SPLINE6", "SPLINE7"):
        for d in by.get(name, []):
            d = d + [""] * (16 - len(d))
            eid, alid, setg = _i(d[0]), _i(d[2]), _i(d[4])
            cae = _i(d[1]) if d[1].strip() else None
            if cae is not None and body_spline(name, eid, cae, setg):
                continue
            if setg not in sets:
                raise AeroDeckError(f"{name} {eid}: SETG {setg} (SET1) not found")
            if cae is not None and cae not in {c["eid"] for c in caero}:
                raise AeroDeckError(f"{name} {eid}: CAERO {cae} is not a {cards_read}")
            if alid not in aelist:
                raise AeroDeckError(f"{name} {eid}: AELIST {alid} not found")
            sp = {"type": name, "eid": eid, "caero": cae, "boxes": boxes(aelist[alid], f"{name} {eid} AELIST {alid}"),
                  "grids": sets[setg], "dz": _f(d[5]) if d[5].strip() else 0.0, "aelist": alid, "setg": setg}
            known = ("FPS3", "FPS6") if name == "SPLINE6" else ("FBS3", "FBS6")
            meth = d[6 if name == "SPLINE6" else 12].strip().upper() or known[1]
            if meth not in known:
                raise AeroDeckError(f"{name} {eid}: METHOD {meth} is not {known[0]} or {known[1]}")
            sp["meth"] = meth
            if name == "SPLINE6":
                sp["method"] = "fps"
            else:
                cid = _i(d[7]) if d[7].strip() else 0
                if cid not in frames or frames[cid].kind != "R":
                    raise AeroDeckError(f"SPLINE7 {eid}: {frame_fault(cid, frames)}")
                rot = (_f(d[13]) if d[13].strip() else 0.0) if meth == "FBS6" else -1.0     # FBS3: translations only
                sp.update(dtor=_f(d[6]) if d[6].strip() else 1.0, frame=frames[cid], cid=cid, dthx=rot, dthy=rot)
            usage = d[7 if name == "SPLINE6" else 11].strip().upper()
            if usage and usage != "BOTH":
                sp["usage"] = usage
            splines.append(sp)
    con = _constraint_splines(by.get("SPLINE3", []), box_index, caero, body_of, bm.cd, frames, unsupported)
    for r in con:
        if "points" in r:                                   # points of the same part that another spline moves
            r["others"] = {}
            for n, sp in enumerate(splines):
                ids = set(range(sp["range"][0], sp["range"][1] + 1) if "range" in sp else aelist[sp["aelist"]])
                for p in r["points"]:
                    if p in ids and p not in r["eqs"]:
                        r["others"].setdefault(p, n)
    splines += con
    # controls
    controls = {}
    for d in by.get("AESURF", []):
        d = d + [""] * (16 - len(d))
        label = d[1].strip()
        parts = []
        for k, (cid, alid) in enumerate(((d[2], d[3]), (d[4], d[5]))):
            if not cid.strip() or (k == 1 and not _i(alid)):
                continue      # no second part: CID2 blank, or ALID2 blank / 0 (CID2 "0" with ALID2 blank; CID 0 = basic)
            cid, alid = _i(cid), _i(alid)
            if cid not in frames or frames[cid].kind != "R":
                raise AeroDeckError(f"AESURF {label}: {frame_fault(cid, frames)}")
            if alid not in aelist:
                raise AeroDeckError(f"AESURF {label}: AELIST {alid} not found")
            parts.append((boxes(aelist[alid], f"AESURF {label} AELIST {alid}"), frames[cid]))
        eff = _f(d[6]) if d[6].strip() else 1.0
        if eff != 1.0 or d[7].strip().upper() not in ("", "LDW"):
            unsupported[f"AESURF {label} EFF / LDW"] = 1
        controls[label] = parts
    link_cards = []                       # (ID: int or "ALWAYS", dependent, [(independent, C)])
    for d in by.get("AELINK", []):
        toks = [t.strip() for t in d if t.strip()]
        lid = toks[0].upper()
        lid = "ALWAYS" if lid == "ALWAYS" else _i(lid)
        dep, rest = toks[1], toks[2:]
        link_cards.append((lid, dep, [(rest[k], _f(rest[k + 1])) for k in range(0, len(rest) - 1, 2)]))
    # GUST SID DLOAD WG X0 V (X0 / V in deck units, X0 along x of the aero frame); used by gust_x0 deck
    gusts = {}
    for d in by.get("GUST", []):
        d = d + [""] * (5 - len(d))
        try:
            gusts[_i(d[0])] = {"dload": _i(d[1]), "wg": _f(d[2]) if d[2].strip() else 0.0,
                               "x0": _f(d[3]) if d[3].strip() else 0.0, "v": _f(d[4]) if d[4].strip() else None}
        except ValueError:
            continue
    # jig downwash and DMI checks
    dmi = _dmi(cards)
    nbox = first
    w2gj = None
    for nm, a in dmi.items():
        if nm == "W2GJ" and (piston or machbox):
            unsupported[f"DMI W2GJ with {use} panels"] = 1
        elif nm == "W2GJ":
            if a.shape[0] != nbox:
                raise AeroDeckError(f"DMI W2GJ has {a.shape[0]} rows, the CAERO1 panels {nbox} boxes")
            if a.shape[1] > 1:
                unsupported["DMI W2GJ with several columns"] = 1
            w2gj = a[:, 0].copy()
        elif strips and nm in ("WKK", "WTFACT"):
            why = _strip_weights(nm, a, strips) if len(strips) == len(caero) else "CAERO1 and CAERO4 panels"
            if why:
                unsupported[f"DMI {nm} ({why})"] = 1
            elif np.abs(a[a != 0.0] - 1.0).max(initial=0.0) > 1e-9:
                for g in strips:
                    if np.abs(g["weights"] - 1.0).max() > 0.0:
                        g["text"] += f", load factors of DMI {nm}"
        elif nm == "WKK":
            diag = np.diag(a) if a.shape[0] == a.shape[1] else a[:, 0]
            if np.abs(diag - 1.0).max() > 1e-9:
                unsupported["DMI WKK (not identity)"] = 1
        elif nm == "FA2J":
            if np.abs(a).max() > 0:
                unsupported["DMI FA2J (non-zero)"] = 1
        else:
            skipped[f"DMI {nm}"] = 1
    aestat = {_i(d[0]): d[1].strip().upper() for d in by.get("AESTAT", []) if d and d[0]}
    trims = {}
    for d in by.get("TRIM", []):
        toks = d + [""] * (8 - len(d))
        fixed = {}
        pairs = [(toks[3], toks[4]), (toks[5], toks[6])] + [(toks[k], toks[k + 1])
                                                             for k in range(8, len(toks) - 1, 2)]
        for lab, val in pairs:
            if lab.strip():
                fixed[lab.strip().upper()] = _f(val)
        trims[_i(d[0])] = {"mach": _f(toks[1]), "q": _f(toks[2]),
                           "aeqr": _f(toks[7]) if toks[7].strip() else 1.0, "fixed": fixed}
    if gusts:
        skipped.pop("GUST", None)          # read (gust_x0 deck), not skipped
    deck = DeckAero(path=str(path), surfaces=surfaces, caero=caero, box_index=box_index, symmetry=sym, refs=refs,
                    controls=controls, links=[], splines=splines, w2gj=w2gj, aestat=aestat, trims=trims,
                    params=params, skipped=skipped, unsupported=unsupported, link_cards=link_cards, gusts=gusts,
                    bodies=bodies, strips=strips, piston=piston, machbox=machbox,
                    run_deck=any(str(x).strip().upper().startswith("CEND") for x in control))
    deck.notes += [f"{p} -> boxes on that part of the panel only (division points as fractions of the panel; "
                   "renormalised to 0 .. 1 on the sub-panel)" for p in partial]
    deck.links, why = select_links(deck, None)
    if why:
        deck.notes.append(why)
    return deck


def links_for_trim(deck: DeckAero, tid) -> list:
    """AELINK cards that act in TRIM ``tid`` (Nastran: AELINK ID = the TRIM id, or ID = ALWAYS for every trim):
    ``[(dependent, [(independent, C)])]``."""
    return [(dep, ind) for lid, dep, ind in deck.link_cards if lid == "ALWAYS" or (tid is not None and lid == tid)]


def select_links(deck: DeckAero, tid) -> tuple:
    """``(links, note)``: the AELINK cards to apply on the mesh.  With a TRIM id (``aero_deck_trim``): ID = ALWAYS
    and ID = that id.  Without one: ALWAYS, plus the numbered cards when the deck has a single TRIM card, or when
    every numbered id holds the same links (one copy); otherwise only ALWAYS, and ``note`` says so."""
    numbered = sorted({lid for lid, _, _ in deck.link_cards if lid != "ALWAYS"})
    if tid is not None or not numbered:
        return links_for_trim(deck, tid), ""
    if len(deck.trims) == 1:
        t = next(iter(deck.trims))
        return links_for_trim(deck, t), (f"AELINK: the cards of the deck's only TRIM card {t} (and ALWAYS) are applied"
                                         if t in numbered else "")

    def sig(i):
        return sorted((dep.upper(), tuple((c.upper(), cf) for c, cf in ind))
                      for lid, dep, ind in deck.link_cards if lid == i)
    if all(sig(i) == sig(numbered[0]) for i in numbered[1:]):
        return links_for_trim(deck, numbered[0]), (
            f"AELINK ids {', '.join(map(str, numbered))} hold the same links: applied once" if len(numbered) > 1 else "")
    return links_for_trim(deck, None), (
        f"AELINK ids {', '.join(map(str, numbered))} differ and no TRIM id selects one (aero_deck_trim): only the "
        "ALWAYS links are applied")


def is_merged_link(deck: DeckAero, dep: str, ind: list) -> bool:
    """An AELINK that moves the boxes of ``dep`` with one other control: merged into it on the mesh.  Any other link
    (several independents, a rigid-body variable, shared boxes) is a relation between trim variables."""
    boxes = {c.upper(): {int(b) for bx, _ in parts for b in np.atleast_1d(bx)} for c, parts in deck.controls.items()}
    return len(ind) == 1 and ind[0][0].upper() in boxes and not boxes[ind[0][0].upper()] & boxes.get(dep.upper(), set())


def _trim_links(links: list, deck: DeckAero, ls: float, velocity, signs: dict, why_y: str) -> tuple:
    """``(trim_links, unmapped)`` of the AELINK cards that are not merged: u_D = -sum C u_I in FLAAP's variables
    (degrees; deg/s for the rates, whose Nastran form is p b / 2V, q c / 2V, r b / 2V)."""
    out, un = [], []
    controls, dependent = {c.upper() for c in deck.controls}, {d.upper() for d, _ in links}
    for dep, ind in links:
        if is_merged_link(deck, dep, ind):
            continue
        for lab0, c in ind:
            lab, why, nm, k = lab0.upper(), "", lab0.lower(), 1.0
            if dep.upper() not in controls:
                why = f"{dep} is not a control surface (AESURF)"
            elif lab in dependent:
                why = f"{lab} is the dependent variable of another AELINK"
            elif lab in controls:
                pass
            elif lab in _ANGLE_LABELS:
                nm, why = _AESTAT_FLAAP[lab], why_y
            elif lab in _RATE_FLAAP:
                nm, ref = _RATE_FLAAP[lab]
                sign, why = signs[lab]
                if not why and not velocity:
                    why = f"{nm} in deg/s needs the velocity"
                if not why:
                    k = sign * ls * deck.refs["refc" if ref == "REFC" else "refb"] / (2.0 * velocity)
            else:
                why = "only controls, ANGLEA, SIDES, ROLL, PITCH and YAW can be followed"
            if why:
                un.append(f"AELINK {dep} -> {lab0} ({why})")
            else:
                out += [dep.lower(), nm, float(f"{-c * k:.10g}")]
    return out, un


def prepare_deck(v: dict, path, log=print) -> DeckAero:
    """Read ``aero_deck`` for :func:`flaap.launcher.builder.build_case`: stop on cards that would change the
    model (unless ``unsupported_cards ignore``), list the skipped ones, and set the values the deck defines
    (``symmetry`` from SYMXZ; ``rigid_body_ref`` = RCSID origin and ``bref`` = REFC / 2 unless given)."""
    from ..notices import warn
    if str(v.get("structure", "")).lower() != "nastran":
        raise AeroDeckError("aero_deck needs structure nastran (the SET1 grids of the splines are deck GRIDs)")
    for k in ("struct_mirror", "struct_rotate", "struct_translate"):
        if v.get(k) not in (None, "", "none", []):
            raise AeroDeckError(f"aero_deck: {k} moves the structure away from the deck's aero panels; remove it")
    method, mach = str(v.get("aero_method", "auto")).lower(), float(v.get("mach", 0.0))
    if method == "auto" and mach >= 1.0:
        method = "sonic" if mach == 1.0 else "zona7"
    deck = read_aero_deck(str(path), method=method)
    ls = float(v.get("length_scale", 1.0))
    deck.ignore_unsupported = str(v.get("unsupported_cards", "error")).lower() == "ignore"
    if deck.zaero:
        from .zaero_deck import prepare_z
        prepare_z(deck, v, ls, log, warn)
    tid = v.get("aero_deck_trim")
    if tid not in (None, "", "none") and deck.link_cards:
        try:
            deck.links, why = select_links(deck, int(tid))
            deck.trim_id = int(tid)
        except (TypeError, ValueError):
            why = ""
        deck.notes = [n for n in deck.notes if not n.startswith("AELINK")] + ([why] if why else [])
    for n in deck.notes:
        log(f"  aero_deck: {n}")
        warn(f"aero_deck: {n}", notice=True)
    n5 = sum(1 for sp in deck.splines if sp["type"] == "SPLINE5")
    if n5:
        msg = (f"aero_deck: SPLINE5 x{n5} modelled as the SPLINE2 beam spline along the y axis of CID (DZ, DTOR, "
               "DTHX, DTHY) - an approximation of MSC SPLINE5, whose own formulation FLAAP does not have")
        log("  NOTE " + msg)
        warn(msg, notice=True)
    for cond, what, how in (
            (lambda sp: sp["type"] == "SPLINE6", "SPLINE6", "a finite plate fixed to the grids themselves (displacements, "
             "with FPS6 also rotations); Nastran joins grids and plate through averages over a few neighbours (RBE3) "
             "and builds the plate from the elements of VSLIST, which FLAAP does not do (I2VNUM, D2VNUM, DZ, DZR are "
             "not used)"),
            (lambda sp: sp["type"] == "SPLINE7", "SPLINE7", "the SPLINE2 beam spline along the y axis of CID (DZ, DTOR, "
             "DZR), the same beam through the grids; Nastran joins them through averages over a few neighbours (RBE3), "
             "which FLAAP does not do (IA2 and EPSBM are not used)")):
        n = sum(1 for sp in deck.splines if cond(sp))
        if n:
            msg = f"aero_deck: {what} x{n} modelled as {how}"
            log("  NOTE " + msg)
            warn(msg, notice=True)
    from .nastran_supersonic import prepare_machbox, prepare_piston
    prepare_piston(deck, v, log, warn)
    prepare_machbox(deck, v, log, warn)
    if len({c.get("card", "CAERO1") for c in deck.caero}) > 1 and (deck.piston or deck.machbox):
        msg = (f"aero_deck: the deck has {' and '.join(sorted({c.get('card', 'CAERO1') for c in deck.caero}))} panels: "
               f"aero_method {method} is used for all of them (Nastran uses one theory per card)")
        log("  WARNING " + msg)
        warn(msg)
    if deck.gusts:
        lst = "; ".join(f"GUST {s}: WG {g['wg']:g}, X0 {g['x0']:g}, V {g['v'] if g['v'] is None else format(g['v'], 'g')}"
                        for s, g in sorted(deck.gusts.items()))
        log(f"  aero_deck: {lst} (deck units; gust_x0 deck uses X0; the gust shape and amplitude come from "
            "gust_shape / gust_velocity)")
    if deck.unsupported:
        lst = ", ".join(f"{n} x{c}" for n, c in sorted(deck.unsupported.items()))
        if not deck.ignore_unsupported:
            alt = "; ".join(f"{n}: {_instead(n)}" for n in sorted(deck.unsupported) if _instead(n))
            raise AeroDeckError(f"aero_deck {path}: aero cards that FLAAP does not model: {lst} (unsupported_cards "
                                "ignore runs without them - not the deck's aero model)"
                                + (f". Instead: {alt}" if alt else ""))
        msg = f"aero_deck: unsupported_cards ignore - these aero cards are NOT modelled: {lst}"
        log("  WARNING " + msg)
        warn(msg)
    if deck.bodies:
        eids = _number_list([b["eid"] for b in deck.bodies])
        if str(v.get("aero_method", "auto")).lower() in (
                ("auto", "zona6") if float(v.get("mach", 0.0)) < 1.0 else ("auto", "zona7", "sonic")):
            used = [int(k[4:]) for k in v if k[:4] == "body" and k[4:].isdigit()]
            new = body_keys(deck, ls, max(used, default=0) + 1, int(v.get("body_n_axial", 16)))
            v.update(new)
            deck.body_keys = list(new)                   # aero_db.mach_case builds the case again from the deck
            what = ("the source-panel bodies of aero_method zona6" if float(v.get("mach", 0.0)) < 1.0 else
                    "line doublets on the body axis (linear theory from Mach 1 up)")
            rows = ", ".join(k for k in new if k[4:].isdigit())
            msg = (f"aero_deck: CAERO2 {eids} modelled with {what} "
                   f"({rows}; half-widths of PAERO2) - Nastran's slender-body "
                   "and interference-tube method is not used, so the body loads differ somewhat from a Nastran run "
                   "(body_method slender: slender-body-theory forces on the same bodies, still without interference elements)")
            if deck.zaero:
                msg = f"aero_deck: BODY7 {eids} modelled with {what} ({rows}; sections of SEGMESH)"
                v.setdefault("body_n_circ", max(b["n_circ"] for b in deck.bodies))
                v.setdefault("body_caps", "no")
                if deck.body_carry:
                    v.setdefault("body_carry", "auto")
            log("  NOTE " + msg)
            warn(msg, notice=True)
            free = [b["eid"] for b in deck.bodies if not b["grids"] and not b.get("rest")]
            if free:
                log(f"  aero_deck: {'BODY7' if deck.zaero else 'CAERO2'} {_number_list(free)} without a SPLINE card: moves with the structural grids "
                    "found inside the body, if any")
        else:
            msg = (f"aero_deck: {'BODY7' if deck.zaero else 'CAERO2'} {eids} left out - bodies need aero_method auto, zona6 (Mach below 1), sonic (Mach 1) or zona7 (above) "
                   f"(aero_method {v.get('aero_method')}, mach {v.get('mach', 0.0)})")
            log("  WARNING " + msg)
            warn(msg)
    if v.get("aero_deck_flutter"):                 # these cards were read (flaap.io.deck_flutter)
        from .deck_flutter import CARDS
        for n in CARDS & set(deck.skipped):
            deck.skipped.pop(n)
    if v.get("aero_deck_ase") or v.get("aero_deck_gloads"):    # read by flaap.io.deck_ase
        from .deck_ase import CARDS as ASE_CARDS
        from .deck_flutter import CARDS
        for n in (ASE_CARDS | CARDS) & set(deck.skipped):
            deck.skipped.pop(n)
    if deck.skipped:
        lst = ", ".join(f"{n} x{c}" for n, c in sorted(deck.skipped.items()))
        log(f"  aero_deck: skipped_cards (output / monitor / dynamic, not used by the static aero model): {lst}")
        warn(f"aero_deck skipped_cards: {lst}", notice=True)
    if not deck.zaero and deck.symmetry != "none" and v.get("symmetry") in ("symmetric", "antisymmetric"):
        if v["symmetry"] != deck.symmetry:       # half model: the config chooses the motion (case control AESYMXZ)
            log(f"  aero_deck: the half model moves {v['symmetry']} (config) instead of {deck.symmetry} (AEROS SYMXZ)")
        deck.symmetry = v["symmetry"]
    if v.get("symmetry", "none") != deck.symmetry:
        log(f"  aero_deck: symmetry {deck.symmetry} ({'AEROZ XZSYM' if deck.zaero else 'AEROS SYMXZ'}) replaces symmetry "
            f"{v.get('symmetry', 'none')}")
    v["symmetry"] = deck.symmetry
    r = deck.refs
    if r.get("symxy") == -1 and v.get("ground_height") in (None, "", "none"):     # x-y plane of the aero frame = ground
        v["ground_height"] = 0.0
        log("  aero_deck: AEROS / AERO SYMXY -1 -> ground effect, ground plane z = 0 of the aero frame (ground_height 0)")
    elif r.get("symxy") == 1:
        msg = "aero_deck: SYMXY +1 (antisymmetry about the x-y plane) is not available; free air is used"
        log("  WARNING " + msg)
        warn(msg)
    if v.get("rigid_body_ref") in (None, "", []):
        v["rigid_body_ref"] = [float(x) for x in ls * r["ref_point"]]
        log(f"  aero_deck: rigid_body_ref = {'AEROZ REFX, REFY, REFZ' if deck.zaero else 'RCSID %s origin' % r['rcsid']} "
            f"({', '.join(f'{x:.6g}' for x in r['ref_point'])}) deck units")
    if "bref" not in v and r["refc"]:
        v["bref"] = 0.5 * ls * r["refc"]
    extra_cards = ((deck.strips, "CAERO4 (strip theory)"), (deck.piston, "CAERO5 (piston theory)"),
                   (deck.machbox, "CAERO3 (supersonic panels)"))
    n1 = len(deck.surfaces) if deck.zaero else sum(1 for c in deck.caero if c.get("card", "CAERO1") == "CAERO1")
    log(f"  aero_deck {os.path.basename(str(path))}: {n1} {'CAERO7' if deck.zaero else 'CAERO1'} "
        + "".join(f"+ {len(r)} {t} " for r, t in extra_cards if r)
        + f"({sum(c['nbox'] for c in deck.caero)} boxes), "
        + (f"{len(deck.bodies)} {'BODY7' if deck.zaero else 'CAERO2'}, " if deck.bodies else "")
        + f"{len(deck.splines)} spline(s), {len(deck.controls)} {'AESURFZ' if deck.zaero else 'AESURF'}, reference c {r['refc']}, b {r['refb']}, S {r['refs']} (deck units), "
        f"{'XZSYM' if deck.zaero else 'SYMXZ'} -> {deck.symmetry}")
    speed = v.get("velocity")
    speed = float(speed) if isinstance(speed, (int, float)) and not isinstance(speed, bool) and speed > 0 else None
    from ..launcher.measured_spec import path_equation
    for t in trim_equivalents(deck, ls, float(v.get("mass_scale", 1.0)), speed, path_equation(v)):
        k = t["keys"]
        line = "; ".join(f"{a} {b:.6g}" if isinstance(b, float) else f"{a} {b}" for a, b in k.items() if b != "")
        log(f"  aero_deck TRIM {t['trim']} -> FLAAP keys: {line}"
            + (f"  (not mapped: {'; '.join(t['unmapped'])})" if t["unmapped"] else "")
            + (f"  ({'; '.join(t['notes'])})" if t.get("notes") else ""))
        chosen = tid not in (None, "", "none") and str(t["trim"]) == str(tid).strip()
        if chosen and t.get("derivatives"):                 # ZAERO TRIMVAR DCY ... DCN: rows of the config win
            from ..launcher.measured_spec import add_rows
            add_rows(v, t["derivatives"])
        elif t.get("derivatives") and tid in (None, "", "none") and str(v.get("model", "")) == "trim":
            warn(f"aero_deck TRIM {t['trim']}: the TRIMVAR derivatives of this card are not used; "
                 f"aero_deck_trim {t['trim']} takes them", notice=True)
        if t.get("notes") and chosen:
            for n in t["notes"]:
                warn(f"aero_deck TRIM {t['trim']}: {n}", notice=True)
    return deck


def deck_reference(deck: DeckAero, ls: float) -> dict:
    """AEROS reference values in SI: ``sref`` (REFS), ``cref`` (REFC), ``span`` (REFB), ``x_ref`` (RCSID)."""
    r = deck.refs
    out = {"x_ref": float(ls * r["ref_point"][0])}
    if r["refs"]:
        # a ZAERO half model (AEROZ XZSYM YES) carries the area of the whole aircraft, its forces are those of one side
        out["sref"] = ls * ls * r["refs"] * (0.5 if deck.zaero and deck.symmetry != "none" else 1.0)
    if r["refc"]:
        out["cref"] = ls * r["refc"]
    if r["refb"]:
        out["span"] = ls * r["refb"]
    return out


def scaled_surfaces(deck: DeckAero, ls: float) -> list:
    """The CAERO1 surfaces in SI (coordinates x ``ls``)."""
    import dataclasses
    out = []
    for sf in deck.surfaces:
        out.append(dataclasses.replace(sf, root_le=tuple(ls * np.asarray(sf.root_le, float)),
                                       tip_le=tuple(ls * np.asarray(sf.tip_le, float)),
                                       root_chord=ls * sf.root_chord, tip_chord=ls * sf.tip_chord,
                                       control_surfaces=[]))
    return out


def apply_to_mesh(deck: DeckAero, mesh, ls: float, log=print):
    """AESURF controls, AELINK and the W2GJ jig on the FLAAP mesh built from :func:`scaled_surfaces`."""
    from .nastran_supersonic import machbox_mesh
    N = mesh.n
    machbox_mesh(deck, mesh)
    for label0, parts in deck.controls.items():
        label = label0.lower()             # config values (trim_free, trim_fixed, control) are read lower case
        xh, g = np.full(N, np.nan), np.zeros(N)
        for bx, fr in parts:
            bx = np.asarray(bx, int)
            if np.isfinite(xh[bx]).any():
                raise AeroDeckError(f"AESURF {label}: a box is listed twice")
            o, ey = ls * fr.origin, fr.R[1]
            for b in bx:
                a = np.cross(mesh.normal[b], ey)               # normal displacement per unit rotation: a . r
                if abs(a[0]) < 1e-9:
                    raise AeroDeckError(f"AESURF {label}: hinge axis along the flow at box {b}")
                c = mesh.center[b]
                xh[b] = o[0] - (a[1] * (c[1] - o[1]) + a[2] * (c[2] - o[2])) / a[0]
                g[b] = -a[0]
        mesh.control[label] = xh
        mesh.control_gain[label] = g
        mesh.control_cos_sweep[label] = np.isfinite(xh).astype(float)
        log(f"  aero_deck: control {label} on {int(np.isfinite(xh).sum())} boxes (AESURF, rotation about the y "
            f"axis of the hinge frame{'s' if len(parts) > 1 else ''}; streamwise slope gain "
            f"{', '.join(f'{x:.4g}' for x in sorted(set(np.round(g[np.isfinite(xh)], 6))))})")
    deps = [d.lower() for d, _ in deck.links]
    twice = sorted({d for d in deps if deps.count(d) > 1})
    if twice:
        raise AeroDeckError(f"AELINK: {', '.join(twice)} is the dependent variable of more than one applied AELINK "
                            "card (cards of different TRIM ids are selected by aero_deck_trim)")
    for dep0, ind0 in deck.links:
        dep, ind = dep0.lower(), [(c.lower(), cf) for c, cf in ind0]
        if dep not in mesh.control:
            raise AeroDeckError(f"AELINK {dep}: only control surfaces (AESURF labels) can be linked")
        if not ind:
            raise AeroDeckError(f"AELINK {dep}: no independent variable on the card")
        if not is_merged_link(deck, dep, ind):
            msg = (f"AELINK {dep} = {' '.join(f'{-cf:+g} x {c}' for c, cf in ind)}: {dep} stays a control of its own on "
                   "the mesh; the link holds in the static trim of aero_deck_trim (key trim_links)")
            log(f"  aero_deck: {msg}")
            if not deck.trim_id:
                from ..notices import warn
                warn(f"aero_deck: {msg}; this run has no aero_deck_trim, so {dep} does not follow", notice=True)
            continue
        on = np.isfinite(mesh.control[dep])
        tgt, cf = ind[0]
        if tgt not in mesh.control:
            raise AeroDeckError(f"AELINK {dep} -> {tgt}: {tgt} is the dependent control of another AELINK")
        # Nastran: u_D + sum C_i u_Ii = 0, i.e. u_D = -C u_I.  The NX and MSC f06 of the pyNastran freedlm deck
        # (AELINK elev_l elev_r 1., ailr_l ailr_r -1.) print ELEV_L = -ELEV_R and AILR_L = +AILR_R
        mesh.control[tgt][on] = mesh.control[dep][on]
        mesh.control_gain[tgt][on] = -cf * mesh.control_gain[dep][on]
        mesh.control_cos_sweep[tgt][on] = 1.0
        for dct in (mesh.control, mesh.control_gain, mesh.control_cos_sweep):
            dct.pop(dep, None)
        log(f"  aero_deck: AELINK {dep} = {-cf:g} x {tgt} (u_D + C u_I = 0, C = {cf:g}): its boxes move with {tgt}")
    if deck.w2gj is not None:
        mesh.jig_slope = np.asarray(deck.w2gj, float).copy()          # FLAAP w/U = -jig_slope = -W2GJ
        log(f"  aero_deck: DMI W2GJ initial downwash on {int(np.count_nonzero(deck.w2gj))} boxes "
            f"(max {float(np.abs(deck.w2gj).max()):.5g} rad) -> jig slope")
    if deck.zaero:
        from .zaero_deck import apply_controls_and_camber
        apply_controls_and_camber(deck, mesh, ls, log)


# ------------------------------------------------------------------------------------------------ splines
class BeamSpline:
    """Nastran SPLINE2 beam spline in the frame ``R`` (rows x, y, z; y = beam axis) with origin ``o``.

    Infinite beam with bending stiffness EI = 1 and torsional stiffness GJ = 1 / ``dtor``, loaded at the
    attachment points ``pts`` by forces P_j (always), bending couples M_j about x (``dthx`` >= 0) and torques
    T_j about y (``dthy`` >= 0) through attachment flexibilities ``dz`` / ``dthx`` / ``dthy``.  With
    d = y - y_j the beam deflection, slope and twist (nose up about +y) are::

        w  = a0 + a1 y + sum P_j |d|^3 / 12 - M_j d |d| / 4
        w' = a1 + sum P_j d |d| / 4 - M_j |d| / 2
        th = c + dtor sum (x_j P_j - T_j) |d| / 2

    a point (x, y) moves h = w - x th along z; the attachment equations h_i + dz P_i = z_i,
    w'_i + dthx M_i = rx_i, th_i + dthy T_i = ry_i with the equilibrium of (P, M, T) give a symmetric system.
    """

    def __init__(self, R, origin, pts, dtor=1.0, dz=0.0, dthx=-1.0, dthy=-1.0):
        self.R, self.o = np.asarray(R, float), np.asarray(origin, float)
        self.dtor, self.dz = float(dtor), float(dz)
        self.useM, self.useT = dthx >= 0.0, dthy >= 0.0
        loc = (np.atleast_2d(pts) - self.o) @ self.R.T
        self.xs, self.ys = loc[:, 0], loc[:, 1]
        n = self.xs.size
        x, y, t = self.xs, self.ys, self.dtor
        d = y[:, None] - y[None, :]
        ad = np.abs(d)
        kinds = ["h"]
        if self.useM:
            kinds.append("s")
        if self.useT:
            kinds.append("t")

        def blk(r, c):
            if r == "h" and c == "h":
                return ad ** 3 / 12.0 - t * np.outer(x, x) * ad / 2.0 + self.dz * np.eye(n)
            if r == "h" and c == "s":
                return -d * ad / 4.0
            if r == "h" and c == "t":
                return t * x[:, None] * ad / 2.0
            if r == "s" and c == "h":
                return d * ad / 4.0
            if r == "s" and c == "s":
                return -ad / 2.0 + float(dthx) * np.eye(n)
            if r == "s" and c == "t":
                return np.zeros((n, n))
            if r == "t" and c == "h":
                return t * x[None, :] * ad / 2.0
            if r == "t" and c == "s":
                return np.zeros((n, n))
            return -t * ad / 2.0 + float(dthy) * np.eye(n)

        rig = {"h": np.column_stack([np.ones(n), y, -x]),
               "s": np.column_stack([np.zeros(n), np.ones(n), np.zeros(n)]),
               "t": np.column_stack([np.zeros(n), np.zeros(n), np.ones(n)])}
        F = np.block([[blk(r, c) for c in kinds] for r in kinds])
        B = np.vstack([rig[r] for r in kinds])
        m = F.shape[0]
        S = np.block([[F, B], [B.T, np.zeros((3, 3))]])
        try:
            sol = np.linalg.solve(S, np.vstack([np.eye(m), np.zeros((3, m))]))
        except np.linalg.LinAlgError:
            raise AeroDeckError("SPLINE2: singular beam spline (the attachment points do not fix bending and "
                                "torsion: e.g. all at one spanwise station without DTHX)") from None
        self.kinds, self.n = kinds, n
        self.U, self.a = sol[:m], sol[m:]                  # loads and (a0, a1, c) per unit attachment DOF

    def attach(self, shapes):
        """Attachment DOF vectors (len(kinds) n, nm) from nodal shapes (n, 6, nm) in basic: z, rx, ry."""
        ex, ey, ez = self.R
        parts = [np.einsum("j,njm->nm", ez, shapes[:, :3])]
        if self.useM:
            parts.append(np.einsum("j,njm->nm", ex, shapes[:, 3:6]))
        if self.useT:
            parts.append(np.einsum("j,njm->nm", ey, shapes[:, 3:6]))
        return np.vstack(parts)

    def operators(self, pts, normals):
        """(H, HX): normal displacement (along ``normals``) and streamwise slope at ``pts`` per unit attachment
        DOF."""
        loc = (np.atleast_2d(pts) - self.o) @ self.R.T
        xp, yp = loc[:, 0], loc[:, 1]
        n, t = self.n, self.dtor
        d = yp[:, None] - self.ys[None, :]
        ad = np.abs(d)
        P = self.U[:n]
        k = n
        M = T = None
        if self.useM:
            M, k = self.U[k:k + n], k + n
        if self.useT:
            T = self.U[k:k + n]
        a0, a1, c = self.a
        w = (ad ** 3 / 12.0) @ P + a0[None, :] + yp[:, None] * a1[None, :]
        wp = (d * ad / 4.0) @ P + a1[None, :]
        th = (t * self.xs[None, :] * ad / 2.0) @ P + c[None, :]
        if M is not None:
            w = w - (d * ad / 4.0) @ M
            wp = wp - (ad / 2.0) @ M
        if T is not None:
            th = th - (t * ad / 2.0) @ T
        h = w - xp[:, None] * th
        ex, ey, ez = self.R
        nrm = np.atleast_2d(normals)
        H = (nrm @ ez)[:, None] * h
        # rotation vector wp ex + th ey; streamwise slope of the normal displacement: phi . (x_hat x n)
        xn = np.cross(np.array([1.0, 0.0, 0.0])[None, :], nrm)
        HX = (xn @ ex)[:, None] * wp + (xn @ ey)[:, None] * th
        return H, HX


def _spline_owner(deck: DeckAero, n_box: int, log=print):
    """Which spline drives each box when the box lists of several splines overlap (``None`` without overlap).

    The Nastran guide does not state how overlapping SPLINE ranges are combined.  Rule used here: a box of a control
    surface (AESURF AELIST) goes to the spline with the fewest structural grids (the dedicated control-surface
    spline; ties: the higher EID), any other overlapped box to the spline with the most grids (ties: the lower EID).
    Example HA144B: SPLINE2 102 (grids 1 .. 11, boxes 2001 .. 2016) and SPLINE1 104 (grids 8, 10, 12, boxes 2005 .. 2018
    of which 6 are aileron boxes): with this rule the printed derivatives and all 58 box pressures are reproduced to
    5 digits; with 'the later spline wins' the aileron effectiveness is 3.8 % high (validation/30_maneuver_simple_ha146b)."""
    claims = {}
    for i, sp in enumerate(deck.splines):
        if sp.get("control"):                               # adds a control rotation, drives no box alone
            continue
        for b in np.asarray(sp["boxes"], int):
            claims.setdefault(int(b), []).append(i)
    # points of a CAERO3 with SPLINE3: their record carries the points of the other splines too (point_spline_modes)
    pts = {b: [i for i in c if "points" in deck.splines[i]] for b, c in claims.items()}
    claims = {b: pts[b][:1] or c for b, c in claims.items()}
    multi = {b: c for b, c in claims.items() if len(c) > 1}
    if not multi and not any(pts.values()):
        return None
    ctrl = {int(b) for lst in deck.controls.values() for boxes, _ in lst for b in np.asarray(boxes, int)}
    owner = np.full(n_box, -1, int)
    for b, c in claims.items():
        owner[b] = c[0]
    for b, c in multi.items():
        ng = {i: len(deck.splines[i]["grids"]) for i in c}
        if b in ctrl:
            owner[b] = min(c, key=lambda i: (ng[i], -int(deck.splines[i]["eid"])))
        else:
            owner[b] = min(c, key=lambda i: (-ng[i], int(deck.splines[i]["eid"])))
    used = sorted({(tuple(sorted(deck.splines[i]["eid"] for i in c)), int(deck.splines[owner[b]]["eid"]), b in ctrl)
                   for b, c in multi.items()})
    for eids, win, isc in used:
        log(f"  aero_deck: splines {', '.join(map(str, eids))} overlap on {'control-surface' if isc else 'other'} boxes: "
            f"spline {win} drives them ({'fewest grids' if isc else 'most grids'}; "
            f"{sum(1 for b, c in multi.items() if (b in ctrl) == isc and tuple(sorted(deck.splines[i]['eid'] for i in c)) == eids)} boxes)")
    return owner


def point_spline_modes(mesh, modal, deck: DeckAero, sp: dict, bx, ls: float, extra, log):
    """``(h_c, hx_c, h_f)`` on the boxes ``bx`` of one CAERO3 part (wing or control) with SPLINE3 equations.

    Each point of the part (AEFACT x, y pairs) has one normal displacement: from its SPLINE3 equation, from the other
    spline card that names it, or zero when no card names it (as in Nastran).  A surface spline through all points of
    the part then gives the boxes, which is how the Mach-box method of Nastran uses these points."""
    from dataclasses import replace
    from types import SimpleNamespace
    from ..structures.spline import COLLINEAR_TOL, node_line, surface_spline
    pos = {int(g): i for i, g in enumerate(modal.node_ids)}
    shapes, xyz = np.asarray(modal.shapes), ls * np.asarray(sp["xyz"], float)
    mask = np.zeros(mesh.n, bool)
    mask[bx] = True
    nrm = mesh.normal[bx].mean(0)
    nrm = nrm / np.linalg.norm(nrm)
    H = np.zeros((len(xyz), shapes.shape[2]), shapes.dtype)
    for k, p in enumerate(sp["points"]):
        for g, c, a, fr in sp["eqs"].get(p, ()):
            j = pos[g]
            e = fr.axes_at(np.asarray(modal.nodes[j], float) / ls)[(c - 1) % 3]
            # the deck equation holds in deck lengths: a rotation gives deck lengths per radian
            H[k] = H[k] + a * (e @ (shapes[j, :3] if c <= 3 else ls * shapes[j, 3:6]))
    rest = [k for k, p in enumerate(sp["points"]) if p in sp.get("others", {})]
    if rest:
        use = [sp["others"][sp["points"][k]] for k in rest]
        proxy = SimpleNamespace(n=len(rest), colloc=xyz[rest], force_point=xyz[rest], center=xyz[rest], surfaces=[],
                                normal=np.tile(nrm, (len(rest), 1)), gamma=np.full(len(rest), np.median(mesh.gamma[bx])),
                                chord=np.full(len(rest), max(float(np.ptp(xyz[:, 0])), 1e-9)),
                                strip_id=np.arange(len(rest)), surface_id=np.zeros(len(rest), int))
        part = [{**deck.splines[n], "boxes": [i for i, u in enumerate(use) if u == n]} for n in sorted(set(use))]
        H[rest] = deck_spline_modes(proxy, modal, replace(deck, splines=part), [str(i) for i in range(H.shape[1])], ls,
                                    extra, log=lambda *a, **k: None).h_c
    s = np.median(mesh.gamma[bx])
    if node_line(np.stack([xyz[:, 0], xyz[:, 1] * np.cos(s) + xyz[:, 2] * np.sin(s)], 1)).ratio < COLLINEAR_TOL:
        raise AeroDeckError(f"SPLINE3 {sp['eid']}: the points {sp['points'][0]} .. {sp['points'][-1]} of CAERO3 "
                            f"{sp['caero']} lie on one line; a surface spline through them needs points off that line")
    U = np.zeros((len(xyz), 6, H.shape[1]), H.dtype)
    U[:, :3] = nrm[None, :, None] * H[:, None, :]
    c, x, f = surface_spline(mesh, xyz, "ips", mask).modal(U)
    n_eq, n_all = len(sp["eqs"]), len(sp["points"])
    log(f"  aero_deck: SPLINE3 on CAERO3 {sp['caero']}: {n_eq} of the {n_all} points {sp['points'][0]} .. "
        f"{sp['points'][-1]} by constraint equations"
        + (f", {len(rest)} by {', '.join(sorted({deck.splines[n]['type'] + ' ' + str(deck.splines[n]['eid']) for n in use}))}"
           if rest else "")
        + (f", {n_all - n_eq - len(rest)} at rest (no spline names them)" if n_all > n_eq + len(rest) else "")
        + f"; a surface spline through them moves {len(bx)} boxes")
    return c[bx], x[bx], f[bx]


def deck_spline_modes(mesh, modal, deck: DeckAero, names, ls: float, extra=None, log=print):
    """AeroModes of ``modal`` (SI) on ``mesh`` (SI) through the SPLINE1 .. SPLINE7 cards of the deck."""
    from ..aero.gaf import AeroModes
    ids = getattr(modal, "node_ids", None)
    if ids is None:
        raise AeroDeckError("aero_deck splines need a structure with grid ids (structure nastran)")
    pos = {int(g): i for i, g in enumerate(ids)}
    shapes = np.asarray(modal.shapes)
    N, nm = mesh.n, shapes.shape[2]
    hc, hx, hf = (np.zeros((N, nm), dtype=shapes.dtype) for _ in range(3))
    covered = np.zeros(N, bool)
    owner = _spline_owner(deck, N, log)
    carry = []                                              # body_carry: boxes inside a body, not in the deck
    for k, sf in enumerate(mesh.surfaces):
        if getattr(sf, "carry_of", None) is None:
            continue
        cb = np.nonzero(mesh.surface_id == k)[0]
        if getattr(sf, "body_at_rest", False):
            covered[cb] = True
            log(f"  aero_deck: {sf.name}: {cb.size} boxes at rest with their body")
            continue
        kp = next(i for i, o in enumerate(mesh.surfaces) if o.name == sf.carry_of)
        pb = np.nonzero(mesh.surface_id == kp)[0]
        near = pb[np.argmin(np.linalg.norm(mesh.colloc[pb] - mesh.colloc[cb].mean(0), axis=1))]
        carry.append((int(near), cb, sf.name))              # moves with the spline of the nearest wing box
    n3 = nc3 = 0
    for isp, sp in sorted(enumerate(deck.splines), key=lambda s: bool(s[1].get("control"))):
        bx = np.asarray(sp["boxes"], int)
        if owner is not None and not sp.get("control"):
            bx = bx[owner[bx] == isp]                       # overlapped boxes: only those this spline owns
        if sp["type"] != "SPLINE3" or sp.get("kind"):
            for near, cb, cname in carry:
                if near in bx:
                    bx = np.concatenate([bx, cb])
                    log(f"  aero_deck: {cname}: {cb.size} boxes move with {sp['type']} {sp['eid']}")
        miss = [g for g in sp["grids"] if g not in pos]
        if miss:
            raise AeroDeckError(f"{sp['type']} {sp['eid']}: {_id_phrase('grid', miss, 6)} of its SET1 "
                                f"{'is' if len(miss) == 1 else 'are'} not in the modal model "
                                "(a deck structure keeps every GRID with mass or stiffness; an .f06 structure has "
                                "the grids of its eigenvector output: DISPLACEMENT = ALL in the eigenvalue run)")
        sel = np.array([pos[g] for g in sp["grids"]], int)
        if owner is None and covered[bx].any() and not sp.get("control"):   # unreachable: owner is None only without overlap
            log(f"  aero_deck: WARNING {sp['type']} {sp['eid']} overlaps boxes of another spline (the later wins)")
        if "points" in sp:                                  # CAERO3 points
            hc[bx], hx[bx], hf[bx] = point_spline_modes(mesh, modal, deck, sp, bx, ls, extra, log)
            covered[bx] = True
            continue
        if bx.size == 0 and len(sp["boxes"]) and owner is not None and any("points" in s for s in deck.splines):
            continue                                        # all its points went to a SPLINE3 record
        kind = sp.get("kind")                               # ZAERO records (flaap.io.zaero_deck)
        if kind == "rest":                                  # SPLINE0: no motion
            covered[bx] = True
            log(f"  aero_deck: SPLINE0 {sp['eid']} on CAERO7 {sp['caero']}: {len(bx)} boxes at rest")
            continue
        if kind == "rigid":                                 # ATTACH: the rigid motion of one grid
            g, n = np.asarray(modal.nodes, float)[sel[0]], mesh.normal[bx]
            u, ph = shapes[sel[0], :3], shapes[sel[0], 3:6]
            for arr, pts in ((hc, mesh.colloc), (hf, mesh.force_point)):
                arr[bx] = n @ u + np.cross(pts[bx] - g, n) @ ph
            hx[bx] = np.cross([1.0, 0.0, 0.0], n) @ ph
            covered[bx] = True
            log(f"  aero_deck: ATTACH {sp['eid']} on CAERO7 {sp['caero']}: {len(bx)} boxes move rigidly with grid "
                f"{sp['grids'][0]}")
            continue
        if kind == "beam" and sp["frame"] is None:
            from .zaero_deck import grid_axis_frame
            sp["frame"] = grid_axis_frame(np.asarray(modal.nodes, float)[sel] / ls, mesh.normal[bx].mean(0))
        if kind == "surface" or sp["type"] in ("SPLINE1", "SPLINE4", "SPLINE6"):
            from ..launcher.builder import _note_spline_rotations, _plate_spline
            if sp["type"] in ("SPLINE4", "SPLINE6"):
                # as the per-surface spline of surfaceN + spline_bulk: collinear SET1 grids with rotations
                # switch to a line beam spline instead of a plate spline that loses the torsion
                _note_spline_rotations(modal, extra)
            mask = np.zeros(N, bool)
            mask[bx] = True
            if len(sel) < 3:
                raise AeroDeckError(f"{sp['type']} {sp['eid']}: {len(sel)} grids (a surface spline needs 3 or more)")
            meth, opt, dz = sp.get("method", "ips"), {}, float(sp["dz"])
            if "rcore" in sp:
                opt["radius"] = sp["rcore"] * ls
            if "plate_mesh" in sp:
                opt["plate_mesh"] = sp["plate_mesh"]
            if sp.get("meth") == "FPS6":                    # grids that carry a rotation (solid elements have none)
                opt["slopes"] = np.any(np.abs(shapes[sel, 3:6]) > 1e-9 * max(np.abs(shapes[sel]).max(), 1e-300), (1, 2))
            if dz and (sp["type"] == "SPLINE6" or meth not in ("ips", "tps", "fps")):
                log(f"  aero_deck: {sp['type']} {sp['eid']} DZ {dz:g} is not used (its scale is not given for "
                    + ("the bushings of the finite spline)" if sp["type"] == "SPLINE6" else "METH RIS)"))
            elif dz:
                opt["dz"] = dz * ls ** 2                    # an area
                log(f"  aero_deck: {sp['type']} {sp['eid']} DZ {dz:g}: smoothing surface spline (it does not pass "
                    "through every grid)")
            op = _plate_spline(mesh, np.asarray(modal.nodes, float)[sel], meth, extra, log, mask,
                               f"{sp['type']} {sp['eid']}", **opt)
            c, xx, f = op.modal(shapes[sel])
            hc[mask], hx[mask], hf[mask] = c[mask], xx[mask], f[mask]
        elif sp["type"] == "SPLINE3":
            if bx.size == 0:
                continue
            val = {c: np.zeros(nm, shapes.dtype) for c in (3, 5, 6)}
            for comp, terms in sp["eqs"].items():
                for g, c, a, fr in terms:
                    j = pos[g]
                    e = fr.axes_at(np.asarray(modal.nodes[j], float) / ls)[(c - 1) % 3]
                    u = e @ (shapes[j, :3] if c <= 3 else shapes[j, 3:6])
                    # the deck equation holds in deck lengths: SI translation = ls x deck translation
                    val[comp] = val[comp] + a * u * ((1.0 if c <= 3 else ls) if comp == 3 else (1.0 / ls if c <= 3 else 1.0))
            le = lambda b: 0.5 * (mesh.corners[b, 0, 0] + mesh.corners[b, 1, 0])        # noqa: E731
            if sp.get("control"):                            # rotation behind the hinge, trailing edge down
                xr, turn = le(int(bx[0])), val[6]
                nc3 += 1
            else:                                            # pitch nose up: h falls downstream of the reference
                st = np.asarray(sp.get("strip", bx), int)
                xr, turn = float(mesh.center[bx[0], 0]), val[5]
                if sp.get("card", "CAERO1") != "CAERO1":     # a strip: its quarter-chord
                    b1 = int(st[-1])
                    xr = 0.75 * le(int(st[0])) + 0.25 * 0.5 * (mesh.corners[b1, 3, 0] + mesh.corners[b1, 2, 0])
                hx[bx] = hc[bx] = hf[bx] = 0.0
                covered[bx] = True
                n3 += 1
            hx[bx] -= turn
            hc[bx] += val[3] - np.outer(mesh.colloc[bx, 0] - xr, turn)
            hf[bx] += val[3] - np.outer(mesh.force_point[bx, 0] - xr, turn)
            continue
        else:
            fr = sp["frame"]
            nd = np.asarray(modal.nodes, float)[sel] / ls                 # deck units: DZ / DTHX are in them
            bs = BeamSpline(fr.R, fr.origin, nd, sp["dtor"], sp["dz"], sp["dthx"], sp["dthy"])
            sh = shapes[sel].copy()
            sh[:, :3] = sh[:, :3] / ls
            att = bs.attach(sh)
            for arr_h, arr_x, pts in ((hc, hx, mesh.colloc), (hf, None, mesh.force_point)):
                H, HX = bs.operators(pts[bx] / ls, mesh.normal[bx])
                arr_h[bx] = ls * (H @ att)
                if arr_x is not None:
                    arr_x[bx] = HX @ att
        covered[bx] = True
        _cd = next((c.get("card", "CAERO1") for c in deck.caero if c["eid"] == sp["caero"]), "CAERO1")
        _on = f"{_cd} {sp['caero']}" if sp["caero"] is not None else f"AELIST {sp['aelist']}"
        log(f"  aero_deck: {sp['type']} {sp['eid']} on {_on}: {len(bx)} boxes, {len(sel)} grids"
            + (f" (beam axis = y of CID {sp['cid']}, DTOR {sp['dtor']:g}, DTHX {sp['dthx']:g}, DTHY "
               f"{sp['dthy']:g})" if sp["type"] in ("SPLINE2", "SPLINE5", "SPLINE7")
               else f" (surface spline {sp.get('method', 'ips')}"
               + (", {} x {} elements)".format(*sp["plate_mesh"]) if "plate_mesh" in sp else ")"))
            + (" - SPLINE5 as the SPLINE2 beam spline (approximation)" if sp["type"] == "SPLINE5" else ""))
    if n3:
        log(f"  aero_deck: SPLINE3 constraint equations on {n3} box(es) (normal displacement and pitch at the box "
            "centre, at the quarter-chord of a CAERO4 / CAERO5 strip)")
    if nc3:
        log(f"  aero_deck: SPLINE3 COMP 6: the control surface of {nc3} strip(s) turns with the structure")
    if not covered.all():
        from ..notices import warn
        nb = int((~covered).sum())
        idx = np.nonzero(~covered)[0]
        hit = [c for c in deck.caero if np.any((idx >= c["first"]) & (idx < c["first"] + c["nbox"]))]
        cards = sorted({c.get("card", "CAERO1") for c in hit}) or ["CAERO1"]
        pan = [c["eid"] for c in hit]
        msg = (f"aero_deck: {nb} of {N} boxes (on {' / '.join(cards)} {_number_list(pan)}) are in no "
               + ("SPLINE0 / SPLINE1 / SPLINE2 / SPLINE3 / ATTACH" if deck.zaero else "SPLINE1 .. SPLINE7")
               + " box list: they do not move with the structure (no elastic or rigid-body motion and no load "
               "transfer to the structure there)")
        if nb == N and not getattr(deck, "ignore_unsupported", False):
            raise AeroDeckError(msg + ". No box is splined, so the aerodynamics never sees the structure; a spline "
                                "card of the deck is not modelled? (unsupported_cards ignore runs it anyway)")
        log("  WARNING " + msg + (" - ALL boxes: the result has no aeroelastic coupling" if nb == N else ""))
        warn(msg + (" - ALL boxes: no aeroelastic coupling" if nb == N else ""))
    return AeroModes(hc, hx, hf, list(names))


# ------------------------------------------------------------------------------------------------ trim cards
_FLAAP_OF = {"URDD1": "nx", "URDD2": "ny", "URDD3": "nz", "URDD4": "roll_accel", "URDD5": "pitch_accel", "URDD6": "yaw_accel",
             "ROLL": "roll_rate", "PITCH": "pitch_rate", "YAW": "yaw_rate"}
_AXIS_NAME = ("x", "y", "z")


def _mapping_text(lab: str, sign: float) -> str:
    return f"{_FLAAP_OF[lab]} = {'+' if sign > 0 else '-'}{lab}"


def rcsid_signs(deck: DeckAero) -> tuple:
    """``(signs, why_y, standard, text)`` of the deck's AEROS RCSID (rows of ``refs['rcsid_axes']`` = its axes in the
    aero frame x aft / y right / z up).  ``signs[label] = (sign, '')`` for URDD2 .. URDD6 and ROLL / PITCH / YAW
    (FLAAP value = sign x Nastran value, sign = RCSID axis . FLAAP direction, :data:`_RIGID_DIR`), ``(None, why)``
    when that RCSID axis is not parallel to an aero axis.  ``why_y`` is non-empty when the RCSID y axis is not the
    aero +y axis (ANGLEA / SIDES then not mapped); ``standard`` = RCSID x forward, y right, z down (the HA144A /
    aerobeam frame, for which the mapping is nz = -URDD3 and +1 for the rest)."""
    refs = deck.refs or {}
    rc = refs.get("rcsid", 0) or 0
    R = np.asarray(refs.get("rcsid_axes", np.eye(3)), float)
    kind = refs.get("rcsid_kind", "R")
    text = f"AEROS RCSID {rc} (axes in the aero frame x aft / y right / z up: {np.round(R, 4).tolist()})"
    signs = {}
    for lab, (ax, d) in _RIGID_DIR.items():
        c = float(R[ax] @ np.asarray(d, float))
        if kind != "R":
            signs[lab] = (None, f"{text} is not rectangular (CORD2R / CORD1R); Nastran needs a rectangular RCSID")
        elif abs(abs(c) - 1.0) > _RCS_AXIS_TOL:
            signs[lab] = (None, f"{lab} acts along the RCSID {_AXIS_NAME[ax]} axis {np.round(R[ax], 4).tolist()}, "
                                f"which is not parallel to the aero axis of FLAAP's {_FLAAP_OF[lab]}; {text} - "
                                "set the FLAAP keys by hand")
        else:
            signs[lab] = (1.0 if c > 0.0 else -1.0, "")
    why_y = ""
    if kind != "R" or float(R[1] @ np.array([0.0, 1.0, 0.0])) < 1.0 - _RCS_AXIS_TOL:
        why_y = (f"{text}: the RCSID y axis is not the aero +y axis; the ANGLEA / SIDES sign for such a frame is not "
                 "checked against a reference run - set alpha / beta by hand")
    standard = kind == "R" and np.abs(R - _RCS_STANDARD).max() <= _RCS_AXIS_TOL
    return signs, why_y, bool(standard), text


_G_VALUE_MAX = 9.0       # |URDD3| above this cannot be a load factor (_accel_units)


def _accel_units(deck: DeckAero, fixed: dict, path: bool = False) -> tuple:
    """``(g, aunits, note)`` of the prescribed URDD2 / URDD3 of one TRIM card: ``g`` True when the values are load
    factors.

    Nastran divides the TRIM accelerations by PARAM AUNITS (default 1.0, MSC Quick Reference Guide, PARAM AUNITS):
    AUNITS = 1/g for values in g, 1.0 for length / s^2.  With AUNITS = WTMASS (both 1/g) the values are taken as g
    exactly.  A file of aero cards alone (no CEND) without PARAM AUNITS does not say which it is, the PARAM being in
    the run deck: up to 9 the value is read as g, above that as an acceleration, and a note says so."""
    try:
        wtm = float(deck.params.get("WTMASS", 1.0) or 1.0)
    except ValueError:
        raise AeroDeckError(f"PARAM WTMASS of {os.path.basename(str(deck.path))} is {deck.params['WTMASS']!r}, "
                            "not a number.") from None
    vals = {k: fixed[k] for k in ("URDD2", "URDD3", *(("URDD1",) if path else ())) if fixed.get(k)}
    if deck.params.get("AUNITS"):
        try:
            aunits = float(deck.params["AUNITS"])
        except ValueError:
            raise AeroDeckError(f"PARAM AUNITS of {os.path.basename(str(deck.path))} is {deck.params['AUNITS']!r}, "
                                "not a number.") from None
        return aunits != 1.0 and abs(aunits - wtm) <= 1e-9 * abs(wtm), aunits, ""
    if not vals:
        return False, 1.0, ""
    text = ", ".join(f"{k} = {v:g}" for k, v in vals.items())
    if deck.run_deck:
        return False, 1.0, (f"{text}: the deck has no PARAM AUNITS, so Nastran's default 1.0 applies and the value is "
                            "an acceleration in deck length units / s^2, not a load factor (AUNITS = 1/g makes it g)")
    g = max(abs(v) for v in vals.values()) <= _G_VALUE_MAX
    return g, 1.0, (f"{text}: these aero cards come without PARAM AUNITS; read as "
                    + ("a load factor [g]" if g else "an acceleration in deck length units / s^2")
                    + ".  Add PARAM AUNITS to state the unit (1/g: values in g, 1.0: length / s^2)")


def trim_equivalents(deck: DeckAero, ls: float = 1.0, ms: float = 1.0, velocity: float | None = None,
                     path: bool = False) -> list:
    """One ``{'trim': id, 'keys': {FLAAP key: value}, 'unmapped': [...], 'notes': [...]}`` per TRIM card: the FLAAP
    trim keys of the same case (q in Pa from the deck's q with the unit scales).  ``velocity`` [m/s] turns a
    non-zero prescribed ROLL / PITCH / YAW (p b / 2V, q c / 2V, r b / 2V) into FLAAP's deg/s.  URDDi and
    ROLL / PITCH / YAW are taken along the AEROS RCSID axes (:func:`rcsid_signs`); for an RCSID other than
    x forward / y right / z down a note states the mapping used.  ``path``: the run solves the force equation along
    the flight path (surge in rigid_body_axes), so URDD1 / NX and the drag of the ZAERO TRIMVAR cards count."""
    if deck.zaero:
        from .zaero_deck import trim_equivalents_z
        return trim_equivalents_z(deck, ls, ms, velocity, path)
    signs, why_y, standard, rcs_text = rcsid_signs(deck)
    out = []
    controls = {c.upper() for c in deck.controls}       # TRIM labels are compared upper case (freedlm: ailr_r)
    for tid, tr in sorted(deck.trims.items()):
        keys, free, fixed, un, notes = {"mach": tr["mach"], "q_pa": tr["q"] * ms / ls}, [], [], [], []
        g_units, aunits, unit_note = _accel_units(deck, tr["fixed"], path)
        if unit_note:
            notes.append(unit_note)
        # AELINK dependent controls of this TRIM (ID = tid or ALWAYS) follow their independent control: not trim
        # variables of their own (FLAAP removes them from the mesh controls)
        links, lost = _trim_links(links_for_trim(deck, tid), deck, ls, velocity, signs, why_y)
        un += lost
        linked = {dep.upper() for dep, _ in links_for_trim(deck, tid)}
        labels = set(deck.aestat.values()) | controls
        for lab in sorted(labels):
            val = tr["fixed"].get(lab)
            if lab in linked and lab in controls:
                if val is not None:
                    un.append(f"{lab} = {val:g} (an AELINK dependent control cannot be prescribed)")
                continue
            if lab == "URDD1" and not path:
                # the lifting-surface boxes carry no x force (their normals have no x part): without the balance of
                # thrust and drag a free URDD1 is ~0 (NX / MSC print ~1e-11 for freedlm) -> dropped with a note
                if val is None:
                    notes.append("URDD1 free dropped: this trim has no force equation along the flight path and the "
                                 "boxes carry no x force, so URDD1 = 0 (surge in rigid_body_axes adds the equation)")
                elif val != 0.0:
                    un.append(f"URDD1 = {val:g} (needs the force equation along the flight path: add surge to "
                              "rigid_body_axes)")
                continue
            if lab in _ANGLE_LABELS and lab not in controls and why_y:
                un.append(f"{lab}{'' if val is None else f' = {val:g}'} ({why_y})")
            elif lab in _ANGLE_LABELS or lab in controls:
                nm = _AESTAT_FLAAP.get(lab, lab.lower())
                if val is None:
                    free.append(nm)
                else:
                    fixed.append(f"{nm} {np.degrees(val):.8g}")
            elif lab in _RIGID_DIR and signs[lab][0] is None:
                un.append(f"{lab}{'' if val is None else f' = {val:g}'} ({signs[lab][1]})")
            elif lab in _RATE_FLAAP:
                # non-dimensional rates p b / 2V (ROLL, YAW), q c / 2V (PITCH) about the RCSID axes: FLAAP's are in
                # deg/s, positive right wing down / nose up / nose right
                nm, ref = _RATE_FLAAP[lab]
                sign = signs[lab][0]
                if val is None:
                    free.append(nm)
                elif val == 0.0:
                    fixed.append(f"{nm} 0")
                elif velocity:
                    length = ls * deck.refs["refc" if ref == "REFC" else "refb"]
                    fixed.append(f"{nm} {np.degrees(sign * val * 2.0 * velocity / length):.8g}")
                else:
                    un.append(f"{lab} = {val:g} ({nm} [deg/s] = {sign:+g} x {lab} x 2V / {ref} x 180/pi)")
            elif lab in _ACCEL_FLAAP:
                nm, linear = _ACCEL_FLAAP[lab]
                sign = signs[lab][0]                     # along the RCSID axis (HA144A, z down: nz = -URDD3)
                if val is None:
                    free.append(nm)
                elif linear and g_units:
                    keys[nm] = sign * val                # URDD3 = -1 with RCSID z down: level 1 g flight (HA144A)
                else:
                    a = val / aunits                      # deck length / s^2 (linear) or rad / s^2 (angular)
                    if linear:
                        keys[nm] = sign * a * ls / 9.80665          # g
                    else:
                        keys[nm] = sign * float(np.degrees(a))      # deg / s^2
            else:
                un.append(lab + (" free" if val is None else f" = {val:g}"))
        unknown = [lab for lab in tr["fixed"] if lab not in labels]
        un += [f"{lab} (not an AESTAT / AESURF label)" for lab in unknown]
        used = [lab for lab in sorted(labels) if lab in _RIGID_DIR and signs[lab][0] is not None
                and (path or lab != "URDD1")
                and lab not in controls]
        if not standard and used:
            notes.append(f"{rcs_text}: URDDi / ROLL / PITCH / YAW act along its axes, so "
                         + ", ".join(_mapping_text(lab, signs[lab][0]) for lab in used))
        if not standard and "SIDES" in labels and "SIDES" not in controls and not why_y:
            notes.append("SIDES is taken as FLAAP beta (wind from the right) without a sign change; Nastran's "
                         "SIDES sign for an RCSID other than x forward / z down is not checked against a "
                         "reference run")
        if tr["aeqr"] != 1.0:
            un.append(f"AEQR {tr['aeqr']:g} (only the fully elastic trim, AEQR 1.0, is modelled)")
        keys["trim_free"] = ", ".join(free)
        keys["trim_fixed"] = ", ".join(fixed)
        out.append({"trim": tid, "keys": keys, "unmapped": un, "notes": notes, "links": links})
    return out
