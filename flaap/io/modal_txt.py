"""FLAAP's neutral plain-text modal file (``structure modal_txt``).

The file is exactly the ``modes.txt`` that every FLAAP run writes (kind ``modes`` of the result grammar,
``docs/OUTPUT_FORMAT.md``), so ``model modal`` -> ``modes.txt`` -> ``structure modal_txt`` is a round trip, and
it is the recommended way to hand modes to FLAAP from another tool: write it with :func:`write_modal_txt` or by
hand (a ``modes`` table, a ``nodes`` table and one ``shape.N`` table per mode).

What is read
    ``table modes``   ``mode label freq_hz omega_rad_s gen_mass [shape_scale]``  (``freq_hz`` required;
                      ``gen_mass`` nan / missing -> the generalized-mass rule of :mod:`flaap.io.modal_import`)
    ``table nodes``   ``node x y z [id]``  (``id`` = node id of the source FE model, optional)
    ``table shape.N`` ``node ux uy uz [rx ry rz]``  (3 or 6 DOF; multiplied by ``shape_scale`` of mode N)
    ``table quads | tris | edges``  1-based node numbers, display only (optional)
    ``units <name>``  unit system of the file (``si`` default; ``mm_tonne_s``, ``in_lbf_s``, ...), optional
``aero_h.N`` tables (aerodynamic box shapes of the run that wrote the file) are ignored.
"""
from __future__ import annotations

import os

import numpy as np

from ..structures.modal import ModalModel
from .modal_import import BadRowError, ImportFormatError, assemble, pick_modes, resolve_gen_mass, unit_scales
from .results_txt import parse_txt, read_result, write_result

__all__ = ["read_modal_txt", "write_modal_txt", "probe_modal_txt"]


_NUMERIC = {"x", "y", "z", "ux", "uy", "uz", "rx", "ry", "rz"}


def _check_node_column(path: str, tables: dict) -> None:
    """The rows of a shape table stand in the order of the nodes table: a node number that says something else (a
    damaged number, a row lost or moved) is an error.  Plain counting numbers are always accepted."""
    nodes = tables.get("nodes")
    if not nodes or not nodes["rows"] or nodes["columns"][:1] != ["node"]:
        return
    lists = [[r[0] for r in nodes["rows"]]]
    if "id" in nodes["columns"]:
        c = nodes["columns"].index("id")
        lists.append([r[c] if len(r) > c else None for r in nodes["rows"]])
    for name, tab in tables.items():
        if not name.startswith(("shape.", "shape_")) or tab["columns"][:1] != ["node"]:
            continue
        got = [r[0] for r in tab["rows"]]
        if len(got) != len(lists[0]) or any(got == want for want in lists):
            continue                                              # another length has its own message
        if isinstance(got[0], int) and got == list(range(got[0], got[0] + len(got))):
            continue
        want = max(lists, key=lambda w: sum(a == b for a, b in zip(got, w)))
        i = next(k for k, (a, b) in enumerate(zip(got, want)) if a != b)
        raise BadRowError(f"{path}: table {name}, row {i + 1} is for node {got[i]}, but row {i + 1} of table nodes is "
                          f"node {want[i]} (the rows of both tables must be in the same order)")


def _load(path: str) -> dict:
    try:
        with open(path, "rb") as fh:
            raw = fh.read()
    except OSError as exc:
        raise ImportFormatError(f"{path}: cannot be read ({exc})") from None
    if b"\x00" in raw[:4096]:
        raise ImportFormatError(f"{path}: binary file, not a FLAAP modal text file (modes.txt)")
    try:
        p = parse_txt(raw.decode("utf-8", errors="replace"))
    except Exception as exc:                                   # grammar errors of a hand-written file
        raise ImportFormatError(f"{path}: not in the FLAAP result grammar ({exc})") from None
    kind = p["values"].get("kind")
    if kind not in (None, "modes"):
        raise ImportFormatError(f"{path}: result file of kind {kind!r}; structure modal_txt needs a modes.txt "
                                "(kind modes)")
    for name, tab in p["tables"].items():                       # a word in a number column
        if name != "nodes" and not name.startswith(("shape.", "shape_")):
            continue
        for n, row in enumerate(tab["rows"], 1):
            if len(row) != len(tab["columns"]):
                raise BadRowError(f"{path}: table {name}, row {n} has {len(row)} values, but the first line of the table "
                                  f"names {len(tab['columns'])} columns ({' '.join(tab['columns'])})")
            for col, cell in zip(tab["columns"], row):
                if isinstance(cell, str) and col in _NUMERIC:
                    raise BadRowError(f"{path}: table {name}, row {n} ({tab['columns'][0]} {row[0]}): {col} is "
                                            f"{cell!r}, not a number")
    _check_node_column(path, p["tables"])
    if "modes" not in p["tables"]:
        raise ImportFormatError(f"{path}: it has no 'table modes' with the columns mode, label, freq_hz and gen_mass")
    try:
        d = read_result(path, "modes")
    except Exception as exc:
        raise ImportFormatError(f"{path}: cannot be read as a modes.txt ({exc})") from None
    return d


def probe_modal_txt(path: str) -> dict:
    """Cheap inventory for the preflight: ``{"nmodes", "nnodes", "units", "gen_mass_missing", "rotations"}``."""
    d = _load(path)
    gm = np.array([np.nan if x is None else float(x) for x in d.get("gen_mass", [])], float)
    return {"nmodes": len(d.get("shapes", [])), "nnodes": len(d.get("nodes", [])), "units": d.get("units"),
            "gen_mass_missing": int(np.sum(~(gm > 0))) + max(0, len(d.get("shapes", [])) - gm.size),
            "rotations": "rotations" in d, "freq_hz": [x for x in d.get("freq_hz", [])]}


def read_modal_txt(path: str, nmodes: int | None = None, *, length_scale: float | None = None,
                   mass_scale: float | None = None, transform=None, origin=(0.0, 0.0, 0.0), modal_mass=None,
                   rigid: bool = False, skip_below_hz: float = 1e-3, log=None) -> ModalModel:
    """Modal model from a FLAAP ``modes.txt`` (see the module docstring).

    ``length_scale`` / ``mass_scale`` (to SI) override the ``units`` line of the file; with neither, the file is
    SI.  ``rigid=True`` keeps modes below ``skip_below_hz`` (as zero-frequency modes) in front of the elastic
    ones; ``nmodes`` counts the elastic modes.
    """
    say = log if log is not None else (lambda s: None)
    d = _load(path)
    tag = "modal_txt"
    nodes = np.asarray(d.get("nodes", []), float).reshape(-1, 3)
    nn = nodes.shape[0]
    if nn == 0:
        raise ImportFormatError(f"{path}: no 'table nodes' (node x y z)")
    if not d.get("shapes"):
        raise ImportFormatError(f"{path}: no mode shapes ('table shape.1' ... with columns node ux uy uz [rx ry rz])")
    try:
        u = np.asarray(d["shapes"], float)
        r = np.asarray(d["rotations"], float) if "rotations" in d else np.zeros_like(u)
    except ValueError:
        raise ImportFormatError(f"{path}: the shape tables do not all have the same number of rows") from None
    if u.ndim != 3 or u.shape[1:] != (nn, 3) or r.shape != u.shape:
        raise ImportFormatError(f"{path}: shape tables have {u.shape[1] if u.ndim == 3 else '?'} rows but the nodes "
                                f"table has {nn} (one row per node, in the order of the nodes table)")
    nm = u.shape[0]
    f = np.array([np.nan if x is None else float(x) for x in d.get("freq_hz", [])], float)
    if f.size < nm or not np.isfinite(f[:nm]).all():
        raise ImportFormatError(f"{path}: 'table modes' gives {int(np.isfinite(f).sum())} frequencies (freq_hz) for "
                                f"{nm} shape tables")
    scale = np.ones(nm)
    if d.get("shape_scale") is not None and len(d["shape_scale"]) >= nm:
        scale = np.array([1.0 if x is None else float(x) for x in d["shape_scale"][:nm]], float)
    sh = np.zeros((nn, 6, nm))
    sh[:, :3] = np.transpose(u, (1, 2, 0)) * scale
    sh[:, 3:] = np.transpose(r, (1, 2, 0)) * scale
    gm_file = np.array([np.nan if x is None else float(x) for x in d.get("gen_mass", [])], float)
    keep = pick_modes(f[:nm], nmodes, rigid, skip_below_hz, say, tag)
    nrig = sum(1 for i in keep if abs(f[i]) < skip_below_hz)
    gm = resolve_gen_mass(None if gm_file.size == 0 else np.pad(gm_file, (0, max(0, nm - gm_file.size)),
                                                              constant_values=np.nan)[keep],
                          modal_mass, len(keep), say, tag, modes=[i + 1 for i in keep])
    file_units = d.get("units")
    if length_scale is None and mass_scale is None:
        ls, ms = unit_scales(file_units) if file_units else (1.0, 1.0)
        if file_units and (ls, ms) != (1.0, 1.0):
            say(f"  {tag}: file units {file_units} -> SI (length x {ls:g}, mass x {ms:g})")
    else:
        ls, ms = float(length_scale or 1.0), float(mass_scale or 1.0)
        if file_units:
            say(f"  {tag}: the units line of the file ({file_units}) is overridden by the config "
                f"(length x {ls:g}, mass x {ms:g})")
    ids = np.asarray(d["node_ids"], int) if d.get("node_ids") is not None else np.arange(1, nn + 1)
    if len(set(ids.tolist())) != nn:
        raise ImportFormatError(f"{path}: duplicate node ids in the id column of the nodes table")
    labels = [str(x) for x in d.get("labels", [])]
    labels = [labels[i] if i < len(labels) and labels[i] else f"mode{i + 1}" for i in keep]
    mm = assemble(ids, nodes, sh[:, :, keep], f[keep], gm, length_scale=ls, mass_scale=ms, transform=transform,
                  origin=origin, labels=labels, name=str(d.get("name") or "modal_txt"), rigid_count=nrig)
    mm.file_modes = [int(i) + 1 for i in keep]
    el = {}
    for k in ("quads", "tris", "edges"):
        v = [e for e in d.get(k, []) if all(0 <= int(i) < nn for i in e)]
        if v:
            el[k] = [[int(i) for i in e] for e in v]
    mm.elements = el
    say(f"  {tag}: {os.path.basename(path)}: {nn} nodes, {len(keep)} of {nm} modes, "
        f"{'6' if 'rotations' in d else '3'} DOF per node")
    return mm


def write_modal_txt(modal: ModalModel, path: str, elements: dict | None = None, *, sig: int = 17,
                    units: str | None = None, structure: str | None = None, normalise: bool = False) -> str:
    """Write ``modal`` as a FLAAP ``modes.txt`` that :func:`read_modal_txt` reads back.

    ``sig=17`` round-trips float64 exactly.  ``elements``: ``{"quads" | "tris" | "edges": node-index lists}``
    (default ``modal.elements`` when present).  ``units``: name written to the ``units`` line when the arrays of
    ``modal`` are not SI.  ``normalise=True`` writes each shape scaled to max |u| = 1 with its ``shape_scale``
    (what the launcher does; costs one rounding), the default writes the shapes as they are.
    """
    sh = np.asarray(modal.shapes, float)
    nm = sh.shape[2]
    u = np.transpose(sh[:, :3], (2, 0, 1)).copy()
    r = np.transpose(sh[:, 3:], (2, 0, 1)).copy()
    us = np.ones(nm)
    if normalise:
        for i in range(nm):
            s = np.abs(u[i]).max()
            if s > 0:
                u[i] /= s
                r[i] /= s
                us[i] = s
    data = {"name": modal.name, "structure": structure, "sig": int(sig),
            "labels": list(modal.labels or [f"mode{i + 1}" for i in range(nm)]),
            "freq_hz": np.asarray(modal.omega, float) / (2 * np.pi), "gen_mass": np.asarray(modal.gen_mass, float),
            "nodes": np.asarray(modal.nodes, float), "shapes": u, "shape_scale": us,
            "shape_scaling": ("each mode normalised to max |u| = 1 (physical shape = table x shape_scale)" if normalise
                              else "shapes as given (not normalised; shape_scale 1)")}
    if np.any(r != 0.0):
        data["rotations"] = r
    if modal.node_ids is not None:
        data["node_ids"] = np.asarray(modal.node_ids, int)
    if units:
        data["units"] = str(units)
    el = elements if elements is not None else getattr(modal, "elements", None) or {}
    for k in ("quads", "tris", "edges"):
        if k in el and len(el[k]):
            data[k] = [list(map(int, e)) for e in el[k]]
    write_result(path, "modes", data, "Mode shapes and frequencies")
    return str(path)
