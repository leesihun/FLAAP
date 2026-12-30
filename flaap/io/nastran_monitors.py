"""Nastran monitor points of a bulk deck as FLAAP outputs: MONPNT1 + AECOMP / AECOMPL (+ SET1 / AELIST).

Cards (MSC Nastran Quick Reference Guide formats)
==================  =================================================================================================
MONPNT1             ``NAME LABEL / AXES COMP CP X Y Z CD``: integrated loads of the component ``COMP`` (an AECOMP or
                    AECOMPL name) about the point (X, Y, Z) of frame CP, components ``AXES`` (digits 1-6 = Fx Fy Fz
                    Mx My Mz) in the output frame CD (blank = CP).
AECOMP              ``NAME LISTTYPE LISTID1 ...``: LISTTYPE SET1 = structural grids (the aero forces splined onto
                    those grids, plus - in a dynamic or trim run - the inertia of those grids); CAERO = every box of
                    the listed CAERO1 panels; AELIST = the listed aero boxes (their box forces).
AECOMPL             ``NAME LABEL1 LABEL2 ...``: union of AECOMP / AECOMPL components.
==================  =================================================================================================

FLAAP computes each MONPNT1 from its own analysis (:class:`flaap.loads.MonitorPoint`): the box forces
``q dCp A n`` of the set boxes, or of all boxes moved onto the set grids by FLAAP's spline transpose
``G_f^T`` (:func:`flaap.nodal_loads.force_transfer`), and the nodal inertia ``-M Phi eta''`` of the set grids.
The values therefore follow FLAAP's spline and aerodynamics; with the deck's own spline cards (``aero_deck``)
the grid distribution is that of the deck's SPLINE1 .. SPLINE7 cards (SPLINE5 is an approximation, see nastran_aero).

Structural MONPNT3 (explicit sets, SMAD) and MONDSP1 are recovered in structural_recovery.
Other MONPNT3 variants, MONPNT2, MONSUM*, MONGRP and MONCNCM are reported as unsupported.
"""
from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path

import numpy as np

UNSUPPORTED = {
    "MONPNT2": "element internal-load monitor (stress-recovery of one element)",
    "MONPNT3": "internal loads summed over a grid / element set (GPFORCE-type monitor)",
    "MONDSP1": "displacement monitor",
    "MONSUM": "monitor sum", "MONSUM1": "monitor sum", "MONSUMT": "monitor sum",
    "MONGRP": "monitor group", "MONCNCM": "monitor combination",
}
_COMP = ("Fx", "Fy", "Fz", "Mx", "My", "Mz")


@dataclass
class MonitorCard:
    name: str
    label: str
    axes: str
    comp: str
    cp: int
    xyz: tuple
    cd: int
    path: str = ""


@dataclass
class MonitorDeck:
    """Monitor cards of one or more decks (ids as in the deck)."""
    paths: list = field(default_factory=list)
    monitors: list = field(default_factory=list)          # MonitorCard (MONPNT1)
    aecomp: dict = field(default_factory=dict)            # NAME -> (LISTTYPE, [ids])
    aecompl: dict = field(default_factory=dict)           # NAME -> [component names]
    sets: dict = field(default_factory=dict)              # SET1 id -> [grid ids]
    aelists: dict = field(default_factory=dict)           # AELIST id -> [box ids]
    other: dict = field(default_factory=dict)             # unsupported monitor card -> [names]
    cuts: list = field(default_factory=list)
    displacements: list = field(default_factory=list)
    frames: dict | None = None


def _i(s, default=0) -> int:
    s = str(s).strip()
    return int(float(s)) if s else default


def _f(s) -> float:
    from .nastran import _f as nf
    return nf(s) if str(s).strip() else 0.0


def _expand(tokens) -> list:
    """SET1 / AELIST ids with THRU."""
    out, toks, k = [], [str(t).strip() for t in tokens if str(t).strip()], 0
    while k < len(toks):
        if k + 2 < len(toks) and toks[k + 1].upper() == "THRU":
            out += list(range(int(toks[k]), int(toks[k + 2]) + 1))
            k += 3
        else:
            if toks[k].upper() != "THRU":
                out.append(int(float(toks[k])))
            k += 1
    return out


def read_monitor_cards(path, deck: MonitorDeck | None = None) -> MonitorDeck:
    """Read MONPNT1 / AECOMP / AECOMPL / SET1 / AELIST (and list the unsupported monitor cards) of a bulk deck
    (``INCLUDE`` followed).  ``deck``: add to an existing :class:`MonitorDeck` (several deck files)."""
    from .nastran_fe import _deck_lines, _tokenize
    deck = deck or MonitorDeck()
    path = str(path)
    deck.paths.append(path)
    sets, aelists = {}, {}
    for name, d, _ in _tokenize(_deck_lines(path, [])[1]):
        if not d:
            continue
        d = list(d) + [""] * max(0, 16 - len(d))
        if name == "MONPNT1":
            # field 2 NAME, 3-9 LABEL (56 characters), continuation: (1) AXES COMP CP X Y Z CD
            nm = d[0].strip()
            label = "".join(x for x in d[1:8]).strip()
            c = d[8:16]
            deck.monitors.append(MonitorCard(nm, label, c[0].strip(), c[1].strip().upper(), _i(c[2]),
                                             (_f(c[3]), _f(c[4]), _f(c[5])),
                                             _i(c[6], _i(c[2])), path))
        elif name == "MONPNT3" and d[10].strip() and set(d[15].upper()) >= set("SMAD"):
            c = d[8:] + [""]
            deck.cuts.append(dict(name=d[0].strip(), axes=c[0], grids=_i(c[1]), elements=_i(c[2]),
                                  cp=_i(c[3]), xyz=tuple(map(_f,c[4:7])), cd=_i(c[8],_i(c[3]))))
        elif name == "MONDSP1":
            c = d[8:]
            deck.displacements.append(dict(name=d[0].strip(), axes=c[0], comp=c[1].upper(), cp=_i(c[2]),
                                           xyz=tuple(map(_f,c[3:6])), cd=_i(c[6],_i(c[2])), dof=c[7] or "123"))
        elif name == "AECOMP":
            deck.aecomp[d[0].strip().upper()] = (d[1].strip().upper(), _expand(d[2:]))
        elif name == "AECOMPL":
            deck.aecompl[d[0].strip().upper()] = [x.strip().upper() for x in d[1:] if x.strip()]
        elif name == "SET1":
            ids = [t for t in d[1:] if str(t).strip()]
            if ids and str(ids[0]).upper() == "SKIN":
                ids = ids[1:]
            try:
                sets.setdefault(_i(d[0]), []).extend(_expand(ids))
            except ValueError:
                pass
        elif name == "AELIST":
            try:
                aelists.setdefault(_i(d[0]), []).extend(_expand(d[1:]))
            except ValueError:
                pass
        elif name in UNSUPPORTED:
            deck.other.setdefault(name, []).append(d[0].strip())
    deck.sets.update(sets)
    deck.aelists.update(aelists)
    if any(m.cp or m.cd for m in deck.monitors) or any(r["cp"] or r["cd"] for r in deck.cuts + deck.displacements):
        from .nastran import read_bulk
        fr = dict(deck.frames or {})
        fr.update(read_bulk(path).frames)
        deck.frames = fr
    return deck


def resolve_component(deck: MonitorDeck, name: str, _seen=None) -> list:
    """``[(LISTTYPE, ids), ...]`` of an AECOMP / AECOMPL name (AECOMPL expanded, recursion guarded)."""
    name = name.upper()
    _seen = set() if _seen is None else _seen
    if name in _seen:
        raise ValueError(f"AECOMPL {name}: refers to itself")
    _seen.add(name)
    if name in deck.aecomp:
        return [deck.aecomp[name]]
    if name in deck.aecompl:
        out = []
        for sub in deck.aecompl[name]:
            out += resolve_component(deck, sub, _seen)
        return out
    raise ValueError(f"component {name} is neither an AECOMP nor an AECOMPL of the deck")


def _paths(v: dict, base) -> list:
    from ..launcher.builder import NASTRAN_DECK_SUFFIXES, _path
    out = []
    for key in ("aero_deck", "structure_file", "bulk_file"):
        if not v.get(key):
            continue
        p = Path(_path(v, key, Path(base)))
        if key != "aero_deck" and p.suffix.lower() not in NASTRAN_DECK_SUFFIXES:
            continue
        if p.is_file() and p.resolve() not in [q.resolve() for q in out]:
            out.append(p)
    return out


def _node_T6(nodes, point) -> np.ndarray:
    """(6, 6 n) resultant (F, M about ``point``) of nodal loads (Fx Fy Fz Mx My Mz per node)."""
    n = nodes.shape[0]
    T = np.zeros((6, 6 * n))
    for j in range(n):
        dx, dy, dz = nodes[j] - point
        b = 6 * j
        T[0:3, b:b + 3] = np.eye(3)
        T[3:6, b:b + 3] = np.array([[0.0, -dz, dy], [dz, 0.0, -dx], [-dy, dx, 0.0]])
        T[3:6, b + 3:b + 6] = np.eye(3)
    return T


def case_monitors(case, v: dict, base, log=print) -> list:
    """:class:`flaap.loads.MonitorPoint` list of the MONPNT1 cards of the case's Nastran deck(s) (``aero_deck``,
    a bulk-deck ``structure_file``, ``bulk_file``), resolved against ``case`` (its nodes, aero boxes and spline).
    Monitors that cannot be built are reported in the log and as a warning, never stop the run."""
    from ..loads import MonitorPoint
    from ..notices import warn
    from ..nodal_loads import force_transfer, node_ids
    paths = _paths(v, base)
    if not paths or str(v.get("structure", "")).lower() != "nastran":
        return []
    deck = MonitorDeck()
    for p in paths:
        try:
            read_monitor_cards(p, deck)
        except Exception as exc:                                       # noqa: BLE001
            log(f"  monitor points: {p.name} not read ({exc})")
    for card, names in sorted(deck.other.items()):
        msg = (f"monitor points: {card} {', '.join(dict.fromkeys(names))} not computed - {UNSUPPORTED[card]} is not "
               f"supported (aero monitors use MONPNT1. Structural recovery supports a subset of MONPNT3 and MONDSP1)")
        log("  " + msg)
        warn(msg, notice=True)
    if not deck.monitors:
        return []
    # unique names (a deck read twice, aero_deck = structure_file)
    seen, cards = set(), []
    for m in deck.monitors:
        if m.name.upper() not in seen:
            seen.add(m.name.upper())
            cards.append(m)
    mesh = case.mesh
    nodes = np.asarray(case.modal.nodes, float) if hasattr(case.modal, "nodes") else np.zeros((0, 3))
    ids = node_ids(case) if nodes.size else np.zeros(0, int)
    pos = {int(g): j for j, g in enumerate(ids)}
    ls = float(v.get("length_scale", 1.0))
    T = case.extra.get("transform")
    Q = np.eye(3) if T is None or T.identity else np.asarray(T.matrix, float)
    t0 = np.zeros(3) if T is None or T.identity else np.asarray(T.translate, float)
    det = 1.0 if T is None or T.identity else float(T.det)
    adeck = case.extra.get("aero_deck")
    G, gerr = None, None
    out = []
    for c in cards:
        why = None
        try:
            parts = resolve_component(deck, c.comp)
        except ValueError as exc:
            parts, why = [], str(exc)
        grids, boxes = [], []
        for typ, lst in parts:
            if typ == "SET1":
                for sid in lst:
                    if sid not in deck.sets:
                        why = f"SET1 {sid} not found"
                    grids += deck.sets.get(sid, [])
            elif typ in ("AELIST", "CAERO", "CAERO1"):
                if adeck is None:
                    why = (f"AECOMP {typ} needs the aero boxes of the deck (aero_deck): the aero mesh of this case "
                           "does not come from CAERO1 cards")
                    continue
                for lid in lst:
                    if typ == "AELIST":
                        if lid not in deck.aelists:
                            why = f"AELIST {lid} not found"
                            continue
                        bad = [b for b in deck.aelists[lid] if b not in adeck.box_index]
                        if bad:
                            why = f"AELIST {lid}: box ids {bad[:5]} are not boxes of any CAERO1"
                        from .nastran_supersonic import box_ids
                        boxes += [i for b in deck.aelists[lid] if b in adeck.box_index
                                  for i in box_ids(adeck.box_index, b)]
                    else:
                        ca = [x for x in adeck.caero if x["eid"] == lid]
                        if not ca:
                            why = f"CAERO {lid} is not a CAERO1 of the aero deck"
                            continue
                        boxes += list(range(ca[0]["first"], ca[0]["first"] + ca[0]["nbox"]))
            else:
                why = f"AECOMP list type {typ} not supported (SET1, AELIST or CAERO)"
        if why:
            msg = f"monitor point {c.name}: not computed - {why}"
            log("  " + msg)
            warn(msg)
            continue
        grids = list(dict.fromkeys(int(g) for g in grids))
        boxes = sorted(set(boxes))
        missing = [g for g in grids if g not in pos]
        idx = np.array([pos[g] for g in grids if g in pos], int)
        if grids and not idx.size:
            msg = f"monitor point {c.name}: none of its {len(grids)} grids is a node of the FLAAP model; not computed"
            log("  " + msg)
            warn(msg)
            continue
        # point and output axes: deck frame -> basic -> SI -> case axes (structure transform, e.g. rotated ACSID)
        fr = deck.frames or {}
        try:
            pb = fr[c.cp].to_basic(c.xyz) if c.cp else np.asarray(c.xyz, float)
            if c.cd:
                ax = fr[c.cd].axes_at(pb)
            else:
                ax = np.eye(3)
        except KeyError as exc:
            msg = f"monitor point {c.name}: coordinate system {exc} not defined; not computed"
            log("  " + msg)
            warn(msg)
            continue
        point = Q @ (ls * np.asarray(pb, float)) + t0
        axes = np.asarray(ax, float) @ Q.T
        comps = tuple(_COMP[int(ch) - 1] for ch in dict.fromkeys(c.axes) if ch in "123456")
        if not comps:
            comps = _COMP
        a6 = np.zeros((6, mesh.n))
        if idx.size:
            if G is None and gerr is None:
                try:
                    G = force_transfer(case)
                except ValueError as exc:
                    gerr = str(exc)
            if G is None:
                msg = f"monitor point {c.name}: no spline transpose for its SET1 grids ({gerr}); not computed"
                log("  " + msg)
                warn(msg)
                continue
            rows = (6 * idx[:, None] + np.arange(6)[None, :]).ravel()
            Gs = G[rows]                                                   # (6 ng, N) box normal force -> set DOFs
            a6 += np.asarray((Gs.T @ _node_T6(nodes[idx], point).T).T) * mesh.area[None, :]
        if boxes:
            b = np.asarray(boxes, int)
            F = mesh.area[b, None] * mesh.normal[b]
            M = np.cross(mesh.force_point[b] - point, F)
            a6[:3, b] += F.T
            a6[3:, b] += M.T
        kind = "+".join(dict.fromkeys(t for t, _ in parts))
        info = {"card": "MONPNT1", "aecomp": c.comp, "kind": kind, "cp": c.cp, "cd": c.cd, "n_boxes": len(boxes),
                "missing": missing, "grids": grids, "path": c.path}
        out.append(MonitorPoint(c.name, point, axes, comps, a6, nodes[idx] if idx.size else np.zeros((0, 3)), idx,
                                n_nodes=nodes.shape[0], label=c.label, info=info, mdet=det,
                                grid_ids=np.array([g for g in grids if g in pos], int)))
        if missing:
            msg = (f"monitor point {c.name}: {len(missing)} of its {len(grids)} grids are not nodes of the FLAAP "
                   f"model ({', '.join(map(str, missing[:8]))}{' ...' if len(missing) > 8 else ''}); they are left out")
            log("  " + msg)
            warn(msg)
    if out:
        log(f"  monitor points: {len(out)} MONPNT1 ({', '.join(m.name for m in out)}) from "
            f"{', '.join(p.name for p in paths)}; outputs <name>.<comp>.aero / .inertia / .total")
    return out
