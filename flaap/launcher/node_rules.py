"""Preflight: structural node ids that the model does not have (CFG-NODE-001).

A node id is named by the force rows and the store rows of the transient route, ``store_node``,
``response_nodes``, the node elements of the nonlinear routes (``nonlinearN node= node2=``) and the rotor rows of
the whirl route (``rotorN node=``).  Where the model is built from the config alone (``goland``, ``goland_ctrl``,
``beam``: ``nelem`` + 1 nodes numbered from 1; ``plate``: (``plate_nchord`` + 1) (``plate_nspan`` + 1) nodes) the ids
are checked here, before the run.  A structure that is read from a file, solved from a mesh or built-in with its own
FE has its ids only after it is built: the run then refuses with the same sentence
(:func:`flaap.errors.missing_node_sentence`, field = the row).
"""
from __future__ import annotations

from ..errors import missing_node_sentence, node_hint
from .diagnostics import Severity
from . import words_spec as W


def node_count(vals: dict) -> int | None:
    """Number of structural nodes (ids 1 .. N) of a structure that the config alone defines; ``None`` if unknown."""
    s = str(vals.get("structure") or "goland").lower()
    try:
        if s in ("goland", "goland_ctrl", "beam"):
            n = vals.get("nelem", 20)
            n = int(n) if isinstance(n, (int, float)) and not isinstance(n, bool) and int(n) == n else None
            return n + 1 if n and n >= 1 else None
        if s == "plate":
            nc, ns = vals.get("plate_nchord", 8), vals.get("plate_nspan", 12)
            if all(isinstance(x, (int, float)) and not isinstance(x, bool) and int(x) == x and x >= 1 for x in (nc, ns)):
                return (int(nc) + 1) * (int(ns) + 1)
    except (TypeError, ValueError, OverflowError):
        return None
    return None


def _refs(vals: dict):
    """(field, node id, whether ``at=x,y,z`` is an alternative) of every node id the case names."""
    import re
    model, mode = vals.get("model"), vals.get("mode")
    out = []

    def rows(prefix):
        rx = re.compile(rf"^{prefix}(\d+)$")
        return sorted((k for k in vals if rx.match(k)), key=lambda k: int(rx.match(k).group(1)))

    if model == "transient" or (model == "ase" and mode == "force"):
        from .transient_spec import load_spec, store_spec
        for k in rows("load"):
            try:
                d = load_spec(vals[k], k)
            except (ValueError, TypeError, KeyError, IndexError):
                continue
            if d.get("node") is not None:
                out.append((k, d["node"], True))
        if mode == "eject" or model == "ase":
            for k in rows("store"):
                try:
                    d = store_spec(vals[k], k, vals)
                except (ValueError, TypeError, KeyError, IndexError):
                    continue
                if d.get("node") is not None:
                    out.append((k, d["node"], True))
            sn = vals.get("store_node")
            if isinstance(sn, (int, float)) and not isinstance(sn, bool):
                out.append(("store_node", sn, True))
        rn = vals.get("response_nodes")
        for x in ([] if rn is None else rn if isinstance(rn, list) else [rn]):
            if isinstance(x, (int, float)) and not isinstance(x, bool):
                out.append(("response_nodes", x, False))
    elif model == "trim":
        from .trim_ext_spec import force_spec
        for k in rows("applied_force"):
            try:
                d = force_spec(vals[k], k)
            except (ValueError, TypeError, KeyError, IndexError):
                continue
            if d.get("node") is not None:
                out.append((k, d["node"], True))
    if model == "ase":
        from .ase_spec import effector_row
        for k in rows("effector"):
            try:
                d = effector_row(vals[k], k)
            except (ValueError, TypeError, KeyError, IndexError):
                continue
            if d.get("node") is not None:
                out.append((k, d["node"], True))
    if model in ("freeplay", "ase", "transient", "gust"):
        from .nonlinear_spec import element_spec
        for k in rows("nonlinear"):
            try:
                d = element_spec(vals[k], k)
            except (ValueError, TypeError, KeyError, IndexError):
                continue
            for f in ("node", "node2"):
                if d.get(f) is not None:
                    out.append((k, d[f], False))
    elif model == "whirl" and mode == "airframe":
        from .whirl_spec import rotor_spec
        for k in rows("rotor"):
            try:
                d = rotor_spec(vals[k], k, vals)
            except (ValueError, TypeError, KeyError, IndexError):
                continue
            if d.get("node") is not None:
                out.append((k, d["node"], True))
    return out


def named_grids(vals: dict, path=None) -> set:
    """Structural grids that the case names: loads, stores, sensors (:func:`_refs`), attached surfaces and bodies, and
    the SET1 / constraint grids of the splines of ``aero_deck`` / ``spline_bulk`` (``path``: key -> file).  The FE
    model of a Nastran deck keeps them in the modal model, whatever element (or none) they belong to."""
    import re
    import warnings
    out = set()

    def add(x):
        try:
            if not isinstance(x, bool) and float(x) == int(float(x)):
                out.add(int(float(x)))
        except (TypeError, ValueError, OverflowError):
            pass                                             # nearest, none, a name

    for _, g, _ in _refs(vals):
        add(g)
    for k in vals:
        row = vals[k] if isinstance(vals[k], list) else [vals[k]]
        if re.match(r"^attach\d+$", str(k)):
            add(row[0])
        elif re.match(r"^body\d+$", str(k)) and len(row) > 7:
            add(row[7])
        elif re.match(r"^body_grids\d+$", str(k)):
            from .builder import body_grid_ids
            try:
                out.update(int(g) for g in body_grid_ids(vals, "body" + k[10:]) or ())
            except (ValueError, TypeError):
                pass
    if path is None:
        return out
    with warnings.catch_warnings():                          # an unreadable file is reported where it is used
        warnings.simplefilter("ignore")
        try:
            if vals.get("aero_deck"):
                from ..io.nastran_aero import read_aero_deck
                method, mach = str(vals.get("aero_method", "auto")).lower(), float(vals.get("mach", 0.0))
                if method == "auto" and mach >= 1.0:
                    method = "sonic" if mach == 1.0 else "zona7"
                for sp in read_aero_deck(str(path("aero_deck")), method=method).splines:
                    out.update(int(g) for g in sp.get("grids", ()))
                    for terms in (sp.get("eqs") or {}).values():
                        out.update(int(t[0]) for t in terms)
            if vals.get("spline_bulk"):
                from ..io.nastran import read_spline_sets
                for g in read_spline_sets(str(path("spline_bulk"))).values():
                    out.update(int(x) for x in g)
        except Exception:  # noqa: BLE001
            pass
    return out


def node_rules(pc, vals, rep):
    """CFG-NODE-001: a named node id outside 1 .. N of a model that the config alone defines."""
    if not any(k.startswith(("load", "store", "response_nodes", "nonlinear", "rotor", "applied_force", "effector")) for k in vals):
        return
    n = node_count(vals)
    if n is None:
        return
    import numpy as np
    ids = np.arange(1, n + 1)
    seen = set()
    for field, node, at_ok in _refs(vals):
        try:
            node = int(node)
        except (TypeError, ValueError, OverflowError):
            continue
        if 1 <= node <= n or (field, node) in seen:
            continue
        seen.add((field, node))
        hint = node_hint(ids) + (", or give a point with at=x,y,z for the nearest node" if at_ok else "")
        rep.add("CFG-NODE-001", Severity.ERROR, f"{W.row_label(field)}: {missing_node_sentence(node, ids)}",
                field_name=field, location=pc.location(field), hint=hint)
