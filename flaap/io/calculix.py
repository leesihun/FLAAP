"""CalculiX ``*FREQUENCY`` results (``.frd`` + optional ``.dat``) -> :class:`ModalModel`.

CalculiX (``ccx``) writes nodal results of a ``*FREQUENCY`` step to the
``.frd`` file when the step holds ``*NODE FILE`` with ``U``.  This module
reads that file (ASCII; short or long node format), keeps the ``DISP`` blocks
of the eigenmodes and builds a modal model like the other importers.

What the ``.frd`` file holds (cgx manual "Result Format" [1], ccx ``frd.c``
and ``arpack.c`` [2])
-----------------------------------------------------------------------------
* ``1C`` model header, ``1U`` user lines, ``1P`` parameter lines.
* ``2C`` node block ``(1X,'   2','C',18X,I12,37X,I1)``: the last field is
  the format (0 short, 1 long, 2/3 binary; ``ccx`` writes 1 for ASCII).  Node
  records ``(1X,'-1',I5|I10,3E12.5)``, ``-3`` ends the block.
* ``3C`` element block, same header.  ``-1`` record: element, type, group,
  material; ``-2`` records: connectivity (15I5 short, 10I10 long).  Types:
  1 he8, 2 pe6, 3 te4, 4 he20, 5 pe15, 6 te10, 7 tr3, 8 tr6, 9 qu4, 10 qu8,
  11 be2, 12 be3.  Shell and beam elements appear *expanded* to solids.
* ``100C`` result block ``(1X,' 100','C',6A1,E12.5,I12,20A1,I2,I5,10A1,I2)``:
  set name, VALUE, number of nodes, text, ICTYPE (2 = frequency), step
  number, analysis name, format.  For a ``*FREQUENCY`` step VALUE is the
  eigenfrequency in cycles per time unit (``sqrt(lambda)/2 pi``).  Then
  ``-4  DISP  4  1`` and four ``-5`` component lines (D1 D2 D3 ALL; ALL is
  computed) and the data records ``(1X,I2,I5|I10,6E12.5)``; ``-3`` ends.
* ``9999`` ends the file.
* Eigenvectors are normalised to *unit generalised mass* (``arpack.c``
  rescales them so that phi^T M phi = 1); the ``1PGM`` parameter line in
  front of each mode block repeats that generalised mass and is used when
  present.  Cyclic-symmetry runs also write ``DISPI`` (imaginary part); it
  is ignored.
* The ``.dat`` file holds the table ``E I G E N V A L U E   O U T P U T``
  (mode, eigenvalue, rad/time, cycles/time, imaginary); it gives the
  frequencies with more digits than the ``.frd`` header (E12.5).  Its
  participation factors / effective modal masses are not used (for shell
  models ccx computes them on the expanded 3-D mesh, about 3x / 9x too large).

Shell and beam models: ``ccx`` expands S3/S4/S6/S8 shells (and B31/B32
beams) into 3-D solids and by default writes the ``.frd`` on the *expanded*
nodes (new node numbers, offset +-t/2 from the midsurface); the node numbers
of the input deck are absent.  ``*NODE FILE, OUTPUT=2D`` writes the results
on the deck nodes instead (recommended).  For a default (3-D) ``.frd`` pass
the input deck (``deck=``, launcher key ``bulk_file``): every expanded node
is then assigned to the nearest deck node and the displacements averaged,
which gives the midsurface translation (checked against ``OUTPUT=2D`` to
1e-6).  Without a deck a warning is issued.  Rotations are never written by
``ccx`` (``U`` holds translations); FLAAP splines use translations only.

Units are the solver's consistent units: ``length_scale`` converts lengths
to m, ``mass_scale`` masses to kg (unit generalised mass in solver units
becomes ``mass_scale * length_scale**2`` in SI).

Sources: [1] G. Dhondt, K. Wittig, CalculiX GraphiX manual, "Result Format"
(http://www.dhondt.de/cgx_2.21.pdf, section 11).  [2] CalculiX CrunchiX
source ``frd.c``, ``arpack.c`` (http://www.dhondt.de, GPL).  The sample
writers below produce files in that layout; they are not ccx output.
"""
from __future__ import annotations

import math
import os

import numpy as np

from ..notices import warn
from ..structures.modal import ModalModel
from .ansys import _finish
from .modal_import import missing_rows

FRD_TYPES = {1: "he8", 2: "pe6", 3: "te4", 4: "he20", 5: "pe15", 6: "te10", 7: "tr3", 8: "tr6",
             9: "qu4", 10: "qu8", 11: "be2", 12: "be3"}
_NNODE = {1: 8, 2: 6, 3: 4, 4: 20, 5: 15, 6: 10, 7: 3, 8: 6, 9: 4, 10: 8, 11: 2, 12: 3}


def _f(s: str) -> float:
    s = s.strip()
    if not s:
        return 0.0
    try:
        return float(s)
    except ValueError:                      # Fortran "1.0-100" without E
        for i in range(len(s) - 1, 0, -1):
            if s[i] in "+-" and s[i - 1].isdigit():
                return float(s[:i] + "E" + s[i:])
        raise


def _floats12(s: str, n: int | None = None) -> list[float]:
    out = []
    for i in range(0, len(s.rstrip()), 12):
        out.append(_f(s[i:i + 12]))
    return out if n is None else out[:n]


def _id_width(line: str, nval: int | None, fmt: int | None) -> int:
    if fmt == 0:
        return 5
    if fmt == 1:
        return 10
    body = len(line.rstrip()) - 3
    for w in (10, 5):
        if (body - w) > 0 and (body - w) % 12 == 0 and (nval is None or (body - w) // 12 == nval):
            return w
    return 10


def _open_text(path: str) -> list[str]:
    with open(path, "rb") as fh:
        raw = fh.read()
    try:
        txt = raw.decode("ascii")
    except UnicodeDecodeError:
        txt = raw.decode("latin-1")
    return txt.splitlines()


def _bad_record(path, i, rec, block):
    return ValueError(f"{path}: line {i + 1} of the {block} block does not start with -1 .. -5: '{rec.strip()[:60]}'")


def read_frd(path: str) -> dict:
    """Parse an ASCII ``.frd`` file.

    Returns ``{"nodes": {id: xyz}, "elements": {id: (type, conn)},
    "blocks": [{"name", "value", "ictype", "numstp", "analysis", "text",
    "components", "data": {id: array}}], "header": [lines]}``.
    """
    lines = _open_text(path)
    nodes: dict[int, np.ndarray] = {}
    elements: dict[int, tuple[int, np.ndarray]] = {}
    blocks: list[dict] = []
    header: list[str] = []
    pending_gm = None                    # 1PGM (generalised mass) of the next result block
    i, n = 0, len(lines)
    while i < n:
        line = lines[i]
        key = line[:6].strip()
        if key.startswith("9999"):
            break
        if line[4:8] == "1PGM":
            try:
                pending_gm = _f(line[8:].split()[0])
            except (ValueError, IndexError):
                pending_gm = None
        if key in ("1C", "1U") or key.startswith("1P") or key.startswith("1U"):
            header.append(line[5:].rstrip() if not key.startswith("1C") else line.rstrip())
            i += 1
            continue
        if key.startswith("2C"):
            fmt = int(line[73:75] or 1) if len(line) > 73 and line[73:75].strip() else None
            if fmt in (2, 3):
                raise ValueError(f"{path}: binary .frd (format {fmt}) is not supported; "
                                 "write the .frd in ASCII (or convert it with cgx)")
            i += 1
            while i < n and not lines[i].startswith(" -3"):
                rec = lines[i]
                if rec.startswith(" -1"):
                    w = _id_width(rec, 3, fmt)
                    nid = int(rec[3:3 + w])
                    nodes[nid] = np.array(_floats12(rec[3 + w:], 3), float)
                elif rec.strip():
                    raise _bad_record(path, i, rec, "node")
                i += 1
            i += 1
            continue
        if key.startswith("3C"):
            fmt = int(line[73:75]) if len(line) > 74 and line[73:75].strip() else None
            if fmt in (2, 3):
                raise ValueError(f"{path}: binary .frd element block is not supported")
            i += 1
            cur, typ, conn = None, 0, []
            while i < n and not lines[i].startswith(" -3"):
                rec = lines[i]
                if rec.startswith(" -1"):
                    if cur is not None:
                        elements[cur] = (typ, np.array(conn, int))
                    parts = rec[3:].split()
                    cur, typ, conn = int(parts[0]), int(parts[1]), []
                elif rec.startswith(" -2"):
                    body = rec[3:]
                    w = 5 if fmt == 0 else 10
                    if fmt is None:
                        conn.extend(int(x) for x in body.split())
                    else:
                        conn.extend(int(body[j:j + w]) for j in range(0, len(body.rstrip()), w))
                elif rec.strip():
                    raise _bad_record(path, i, rec, "element")
                i += 1
            if cur is not None:
                elements[cur] = (typ, np.array(conn, int))
            i += 1
            continue
        if key.startswith("100C"):
            s = line.ljust(80)
            blk = {"setname": s[6:12].strip(), "value": _f(s[12:24]), "numnod": int(s[24:36] or 0),
                   "text": s[36:56].strip(), "ictype": int(s[56:58] or 0) if s[56:58].strip() else 0,
                   "numstp": int(s[58:63]) if s[58:63].strip() else 0,
                   "analysis": s[63:73].strip(), "format": int(s[73:75]) if s[73:75].strip() else None,
                   "name": "", "components": [], "data": {}, "gen_mass": pending_gm}
            pending_gm = None
            if blk["format"] in (2, 3):
                raise ValueError(f"{path}: binary result block is not supported")
            i += 1
            last = None
            while i < n and not lines[i].startswith(" -3"):
                rec = lines[i]
                tag = rec[:3]
                if tag == " -4":
                    parts = rec[3:].split()
                    blk["name"] = parts[0] if parts else ""
                elif tag == " -5":
                    parts = rec[3:].split()
                    if parts:
                        blk["components"].append(parts[0])
                elif tag == " -1":
                    ncomp = sum(1 for c in blk["components"] if c.upper() != "ALL") or None
                    w = _id_width(rec, None, blk["format"])
                    nid = int(rec[3:3 + w])
                    vals = _floats12(rec[3 + w:])
                    if any(not rec[j:j + 12].strip() for j in range(3 + w, len(rec.rstrip()), 12)):
                        raise ValueError(f"{path}: line {i + 1}: a value of node {nid} is blank")
                    blk["data"][nid] = vals[:ncomp] if ncomp and len(vals) > ncomp else vals
                    last = nid
                elif tag == " -2" and last is not None:
                    w = _id_width(rec, None, blk["format"])
                    blk["data"][last] = blk["data"][last] + _floats12(rec[3 + w:])
                elif rec.strip():
                    raise _bad_record(path, i, rec, "result")
                i += 1
            full = max((len(v) for v in blk["data"].values()), default=0)
            cut = [k for k, v in blk["data"].items() if len(v) < full]
            if cut:
                raise ValueError(f"{path}: node {cut[0]} of a {blk['name']} result block has {len(blk['data'][cut[0]])} "
                                 f"of {full} values (the line is cut)")
            blk["data"] = {k: np.asarray(v, float) for k, v in blk["data"].items()}
            blocks.append(blk)
            i += 1
            continue
        i += 1
    return {"nodes": nodes, "elements": elements, "blocks": blocks, "header": header}


def read_calculix_dat_frequencies(path: str) -> np.ndarray:
    """Frequencies [Hz] of the last ``E I G E N V A L U E   O U T P U T`` table of a ``.dat``."""
    lines = _open_text(path)
    tables, cur = [], None
    for line in lines:
        up = line.upper()
        if "E I G E N V A L U E" in up and "O U T P U T" in up:
            cur = []
            tables.append(cur)
            continue
        if cur is None:
            continue
        parts = line.split()
        if not parts:
            if cur:
                cur = None               # blank line after the rows ends the table
            continue
        if parts[0].isdigit() and len(parts) >= 2:
            try:
                lam = _f(parts[1])
            except ValueError:
                continue
            cur.append(math.sqrt(max(lam, 0.0)) / (2 * math.pi))
        elif cur:
            cur = None
    tables = [t for t in tables if t]
    if not tables:
        raise ValueError(f"{path}: no 'E I G E N V A L U E   O U T P U T' table")
    return np.asarray(tables[-1], float)


def _mode_blocks(frd: dict, step: int | None) -> list[dict]:
    disp = [b for b in frd["blocks"] if b["name"].upper() == "DISP"]
    if not disp:
        raise ValueError("no DISP result blocks in the .frd (add *NODE FILE / U to the *FREQUENCY step)")
    freq = [b for b in disp if b["ictype"] == 2] or disp
    groups, cur = [], []
    for b in freq:                       # a new *FREQUENCY step restarts at a lower frequency
        if cur and b["value"] < cur[-1]["value"] * (1 - 1e-6) - 1e-12:
            groups.append(cur)
            cur = []
        cur.append(b)
    if cur:
        groups.append(cur)
    return groups[-1 if step is None else step]


# ----------------------------------------------------------------- input deck (.inp)
SHELL_TYPES = ("S3", "S4", "S4R", "S6", "S8", "S8R", "M3D3", "M3D4", "M3D4R", "M3D6", "M3D8", "M3D8R",
               "CPS3", "CPS4", "CPS4R", "CPS6", "CPS8", "CPS8R", "CPE3", "CPE4", "CPE4R", "CPE6", "CPE8",
               "CPE8R", "CAX3", "CAX4", "CAX4R", "CAX6", "CAX8", "CAX8R")
BEAM_TYPES = ("B31", "B31R", "B32", "B32R", "T3D2", "T3D3")
_NODES_PER_TYPE = {"S3": 3, "S4": 4, "S4R": 4, "S6": 6, "S8": 8, "S8R": 8, "M3D3": 3, "M3D4": 4, "M3D4R": 4,
                   "M3D6": 6, "M3D8": 8, "M3D8R": 8, "B31": 2, "B31R": 2, "B32": 3, "B32R": 3, "T3D2": 2,
                   "T3D3": 3, "C3D4": 4, "C3D6": 6, "C3D8": 8, "C3D8R": 8, "C3D8I": 8, "C3D10": 10,
                   "C3D15": 15, "C3D20": 20, "C3D20R": 20}


def _kw(line: str) -> tuple[str, dict]:
    parts = [p.strip() for p in line.split(",")]
    opts = {}
    for p in parts[1:]:
        if "=" in p:
            a, b = p.split("=", 1)
            opts[a.strip().upper()] = b.strip()
        elif p:
            opts[p.upper()] = ""
    return parts[0].upper(), opts


def _deck_lines(path: str, depth: int = 0):
    """Lines of an ``.inp`` with ``*INCLUDE, INPUT=`` expanded (comments dropped)."""
    if depth > 10:
        raise ValueError(f"{path}: *INCLUDE nested too deep")
    base = os.path.dirname(os.path.abspath(path))
    for raw in _open_text(path):
        s = raw.strip()
        if not s or s.startswith("**"):
            continue
        if s.upper().startswith("*INCLUDE"):
            _, o = _kw(s)
            inc = o.get("INPUT", "").strip('"')
            yield from _deck_lines(inc if os.path.isabs(inc) else os.path.join(base, inc), depth + 1)
            continue
        yield s


def read_calculix_inp(path: str) -> dict:
    """Mesh data of a ``ccx`` input deck needed next to its ``.frd``.

    Reads ``*NODE``, ``*ELEMENT`` (``TYPE``, ``ELSET``), ``*NSET`` / ``*ELSET``
    (also ``GENERATE``), ``*SHELL SECTION`` (thickness per ELSET),
    ``*BEAM SECTION`` (ELSET only) and ``*BOUNDARY`` (node or NSET, first and
    last DOF); ``*INCLUDE`` is followed.  Everything else is ignored.

    Returns ``{"nodes": {id: xyz}, "elements": {id: (TYPE, conn)},
    "elsets": {name: [eid]}, "nsets": {name: [nid]}, "thickness": {elset: t},
    "fixed": {nid: set(dofs)}, "clamped": [nid with dofs 1-3 fixed]}``
    (set names upper case, as ``ccx`` treats them).
    """
    nodes: dict[int, np.ndarray] = {}
    elements: dict[int, tuple[str, list[int]]] = {}
    elsets: dict[str, list[int]] = {}
    nsets: dict[str, list[int]] = {}
    thickness: dict[str, float] = {}
    fixed: dict[int, set] = {}
    mode, opts, pend, cont = None, {}, [], False

    def flush_element():
        nonlocal pend
        if pend:
            eid, conn = int(pend[0]), [int(x) for x in pend[1:]]
            elements[eid] = (opts.get("TYPE", "").upper(), conn)
            for name in {opts.get("ELSET", "").upper(), "EALL"} - {""}:
                elsets.setdefault(name, []).append(eid)
            pend = []

    for s in _deck_lines(path):
        if s.startswith("*"):
            flush_element()
            cont = False
            mode, opts = _kw(s)
            if mode == "*NSET":
                nsets.setdefault(opts.get("NSET", "").upper(), [])
            elif mode == "*ELSET":
                elsets.setdefault(opts.get("ELSET", "").upper(), [])
            elif mode == "*NODE" and opts.get("NSET"):
                nsets.setdefault(opts["NSET"].upper(), [])
            elif mode in ("*SHELL SECTION", "*BEAM SECTION", "*MEMBRANE SECTION"):
                opts["_first"] = True
            continue
        p = [x.strip() for x in s.split(",")]
        if mode == "*NODE":
            nid = int(p[0])
            xyz = [float(x) if x else 0.0 for x in (p[1:4] + ["0", "0", "0"])[:3]]
            nodes[nid] = np.array(xyz, float)
            if opts.get("NSET"):
                nsets[opts["NSET"].upper()].append(nid)
        elif mode == "*ELEMENT":
            vals = [x for x in p if x]
            if pend and cont:
                pend += vals                               # continuation line (previous ended with ',')
            else:
                flush_element()
                pend = vals
            cont = s.endswith(",")
        elif mode in ("*NSET", "*ELSET"):
            tgt = nsets[opts.get("NSET", "").upper()] if mode == "*NSET" else elsets[opts.get("ELSET", "").upper()]
            pool = nsets if mode == "*NSET" else elsets
            vals = [x for x in p if x]
            if "GENERATE" in opts and len(vals) >= 2:
                a, b = int(vals[0]), int(vals[1])
                tgt.extend(range(a, b + 1, int(vals[2]) if len(vals) > 2 else 1))
            else:
                for x in vals:
                    try:
                        tgt.append(int(x))
                    except ValueError:
                        tgt.extend(pool.get(x.upper(), []))
        elif mode == "*SHELL SECTION" and opts.pop("_first", False):
            try:
                thickness[opts.get("ELSET", "").upper()] = float(p[0])
            except ValueError:
                pass
        elif mode == "*BOUNDARY" and len(p) >= 2:
            try:
                d1 = int(p[1])
                d2 = int(p[2]) if len(p) > 2 and p[2] else d1
            except ValueError:
                continue
            try:
                targets = [int(p[0])]
            except ValueError:
                targets = nsets.get(p[0].upper(), [])
            val = float(p[3]) if len(p) > 3 and p[3] else 0.0
            if val == 0.0:
                for nid in targets:
                    fixed.setdefault(nid, set()).update(range(d1, d2 + 1))
    flush_element()
    _drop_broken_elements(path, nodes, elements)
    clamped = sorted(k for k, d in fixed.items() if {1, 2, 3} <= d)
    return {"nodes": nodes, "elements": elements, "elsets": elsets, "nsets": nsets,
            "thickness": thickness, "fixed": fixed, "clamped": clamped}


def _drop_broken_elements(path: str, nodes: dict, elements: dict) -> None:
    """Leave out shell and beam elements with a corner node that is not there, with one warning."""
    broken = {}
    for eid, (typ, conn) in elements.items():
        if typ not in SHELL_TYPES and typ not in BEAM_TYPES:
            continue
        corners = 2 if typ in BEAM_TYPES else 3 if typ.rstrip("R")[-1] in "36" else 4
        gone = [k for k in conn[:corners] if k not in nodes]
        if len(conn) < corners:
            broken[eid] = f"has {len(conn)} of {corners} nodes"
        elif gone:
            broken[eid] = f"names node {gone[0]}, which is not in the deck"
    if not broken:
        return
    eid = next(iter(broken))
    more = f" ({len(broken)} such elements in all)" if len(broken) > 1 else ""
    warn(f"{os.path.basename(str(path))}: element {eid} ({elements[eid][0]}) {broken[eid]}{more}; left out of the picture and of the "
                  "node matching", stacklevel=3)
    for k in broken:
        del elements[k]


def deck_surface(deck: dict, node_ids) -> dict:
    """Display mesh ``{"tris", "quads", "edges"}`` (0-based into ``node_ids``)
    of the shell and beam elements of a deck (corner nodes)."""
    index = {int(k): i for i, k in enumerate(node_ids)}
    tris, quads, edges = [], [], []
    for typ, conn in deck["elements"].values():
        c = [index.get(int(x)) for x in conn]
        if typ in SHELL_TYPES:
            nc = 3 if typ.rstrip("R")[-1] in "36" else 4
            if all(x is not None for x in c[:nc]):
                (tris if nc == 3 else quads).append(c[:nc])
        elif typ in BEAM_TYPES and c[0] is not None and c[1] is not None:
            edges.append([c[0], c[1]])
    return {"tris": np.asarray(tris, int).reshape(-1, 3), "quads": np.asarray(quads, int).reshape(-1, 4),
            "edges": np.asarray(edges, int).reshape(-1, 2)}


def frd_is_expanded(frd: dict, ratio: float = 0.25) -> bool:
    """True when the ``.frd`` elements look like ``ccx``-expanded shells: one
    layer of he8/he20 elements whose thickness (distance of the two corner
    faces) is below ``ratio`` times their in-plane size."""
    th = []
    for typ, conn in frd["elements"].values():
        if typ not in (1, 4) or len(conn) < 8:
            continue
        try:
            x = np.array([frd["nodes"][int(k)] for k in conn[:8]])
        except KeyError:
            continue
        a, b = x[:4].mean(0), x[4:8].mean(0)
        size = max(np.linalg.norm(x[2] - x[0]), np.linalg.norm(x[3] - x[1]), 1e-300)
        th.append(np.linalg.norm(b - a) / size)
        if len(th) >= 200:
            break
    return bool(th) and float(np.median(th)) < ratio


def collapse_expanded(frd_nodes: dict, deck: dict, max_dist: float | None = None):
    """Map the nodes of a 3-D-expanded ``.frd`` onto the deck nodes.

    Deck nodes present in the ``.frd`` with the same coordinates (solid
    elements, ``OUTPUT=2D``) map to themselves; every other ``.frd`` node is
    assigned to the nearest deck node of a shell/beam element.  Returns
    ``(deck_ids, groups, dmax)``: ``groups[i]`` lists the ``.frd`` ids averaged
    for ``deck_ids[i]``; ``dmax`` the largest assignment distance.
    """
    from scipy.spatial import cKDTree

    dn = deck["nodes"]
    struct = sorted({int(k) for typ, conn in deck["elements"].values()
                     if typ in SHELL_TYPES or typ in BEAM_TYPES for k in conn if int(k) in dn})
    direct, rest = {}, [int(k) for k in frd_nodes if int(k) not in dn]
    both = [int(k) for k in frd_nodes if int(k) in dn]
    if both:
        xa = np.array([frd_nodes[k] for k in both])
        xb = np.array([dn[k] for k in both])
        same = np.abs(xa - xb).max(1) <= 1e-6 * (1 + np.abs(xb).max(1))
        for k, ok in zip(both, same):
            if ok:
                direct[k] = [k]
            else:
                rest.append(k)
    dmax = 0.0
    groups = dict(direct)
    if rest:
        targets = [k for k in struct if k not in direct] or struct
        if not targets:
            raise ValueError("the .frd holds expanded nodes but the deck has no shell/beam elements")
        tree = cKDTree(np.array([dn[k] for k in targets]))
        d, j = tree.query(np.array([frd_nodes[k] for k in rest]))
        dmax = float(d.max())
        for k, jj in zip(rest, j):
            groups.setdefault(targets[int(jj)], []).append(k)
        if max_dist is not None and dmax > max_dist:
            warn(f"expanded .frd node lies {dmax:.4g} from the nearest deck node "
                          f"(limit {max_dist:.4g}); check that the deck matches the .frd", stacklevel=3)
    missing = [k for k in struct if k not in groups]
    if missing:
        warn(f"{len(missing)} shell/beam deck nodes have no .frd node; they are dropped",
                      stacklevel=3)
    ids = sorted(groups)
    return ids, [groups[k] for k in ids], dmax


def read_calculix_modal(path: str, nmodes: int | None = None, frequency_file: str | None = None,
                        skip_below_hz: float = 1e-3, gen_mass=None, length_scale: float = 1.0,
                        mass_scale: float = 1.0, damping=0.0, transform=None, origin=(0.0, 0.0, 0.0),
                        step: int | None = None, frequencies=None, frd: dict | None = None,
                        deck=None) -> ModalModel:
    """Modal model from a CalculiX ``.frd`` (+ optional ``.dat`` frequencies).

    ``step``: index of the eigenmode group (default: the last ``*FREQUENCY``
    step).  ``frequency_file``: a ``.dat`` whose eigenvalue table overrides
    the E12.5 header frequencies (matched by mode order); default: the
    ``.dat`` next to the ``.frd`` if it exists.  Modes below
    ``skip_below_hz`` (rigid-body modes) are skipped.  Only nodes with
    results are kept; rotations are zero (``ccx`` writes translations).
    ``gen_mass``: generalised masses in solver units; default the ``1PGM``
    values of the ``.frd`` (1.0 when absent).
    ``frd``: the already parsed :func:`read_frd` dictionary of ``path``.
    ``deck``: the input deck (path or :func:`read_calculix_inp` dict); when
    the ``.frd`` holds 3-D-expanded shell/beam nodes they are collapsed onto
    the deck nodes (see module notes) and the model carries ``node_ids`` of
    the deck.
    """
    frd = read_frd(path) if frd is None else frd
    if isinstance(deck, (str, os.PathLike)):
        deck = read_calculix_inp(str(deck))
    blocks = _mode_blocks(frd, step)
    f_frd = np.array([b["value"] for b in blocks], float)
    if frequencies is not None:
        f_all = np.asarray(frequencies, float)
    else:
        if frequency_file is None:
            cand = os.path.splitext(path)[0] + ".dat"
            frequency_file = cand if os.path.exists(cand) else None
        f_all = f_frd
        if frequency_file:
            fd = read_calculix_dat_frequencies(frequency_file)
            n = len(f_frd)
            for lo in (0, len(fd) - n):            # same modes first, else the last n of the table
                if len(fd) >= n and lo >= 0 and np.allclose(fd[lo:lo + n], f_frd, rtol=2e-4, atol=1e-6):
                    f_all = fd[lo:lo + n]
                    break
            else:
                warn(f"{os.path.basename(str(frequency_file))}: eigenvalue table does not match the .frd frequencies; "
                              "the .frd values are used", stacklevel=2)
    keep = [j for j in range(len(blocks)) if f_all[j] >= skip_below_hz]
    if nmodes is not None:
        keep = keep[:int(nmodes)]
    if not keep:
        raise ValueError(f"{path}: no elastic modes above {skip_below_hz} Hz")
    ids = sorted(set().union(*(blocks[j]["data"] for j in keep)) & set(frd["nodes"]))
    note = missing_rows({j + 1: set(blocks[j]["data"]) & set(ids) for j in keep}, "displacements of node")
    if note:
        warn(f"{os.path.basename(str(path))}: {note}", stacklevel=2)
    if not ids:
        raise ValueError(f"{path}: the DISP blocks hold no node of the node block")
    groups = None
    if deck is not None:
        dn = deck["nodes"]
        if any(k not in dn for k in ids):                 # expanded nodes present
            t = max(deck["thickness"].values()) if deck["thickness"] else None
            lim = 0.75 * t if t else None
            ids, groups, _ = collapse_expanded({k: frd["nodes"][k] for k in ids}, deck, lim)
    elif frd_is_expanded(frd):
        warn(f"{os.path.basename(str(path))}: the .frd looks like 3-D-expanded shells (ccx default output); "
                      "the modal model uses the expanded nodes, not the deck nodes.  Write the "
                      "results with '*NODE FILE, OUTPUT=2D' or pass the input deck "
                      "(deck= / bulk_file deck.inp)", stacklevel=2)
    if groups is None:
        coords = np.array([frd["nodes"][k] for k in ids])
        sh = np.zeros((len(ids), 6, len(keep)))
        for m, j in enumerate(keep):
            d = blocks[j]["data"]
            for r, k in enumerate(ids):
                v = d.get(k)
                if v is not None:
                    nv = min(len(v), 6)
                    sh[r, :nv, m] = v[:nv]
    else:
        coords = np.array([deck["nodes"][k] for k in ids])
        sh = np.zeros((len(ids), 6, len(keep)))
        for m, j in enumerate(keep):
            d = blocks[j]["data"]
            for r, g in enumerate(groups):
                vs = [d[k][:3] for k in g if k in d]
                if vs:
                    sh[r, :3, m] = np.mean(vs, axis=0)
    if gen_mass is None:
        pg = [blocks[j].get("gen_mass") for j in keep]
        gm = np.array([1.0 if g is None else g for g in pg], float)
    else:
        gm = np.asarray(gen_mass, float)
        if gm.ndim and gm.size == len(blocks):
            gm = gm[keep]
    labels = [f"ccx mode {j + 1}" for j in keep]
    mm = _finish(np.asarray(ids), coords, sh, f_all[keep], gm, damping, length_scale, mass_scale,
                 transform, origin, labels, os.path.basename(path))
    mm.node_ids = np.asarray(ids)
    return mm


# ----------------------------------------------------------------- visualisation
_SOLID_FACES = {
    "he": ([(0, 1, 2, 3), (4, 5, 6, 7), (0, 1, 5, 4), (1, 2, 6, 5), (2, 3, 7, 6), (3, 0, 4, 7)], []),
    "te": ([], [(0, 1, 2), (0, 1, 3), (1, 2, 3), (0, 2, 3)]),
    "pe": ([(0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5)], [(0, 1, 2), (3, 4, 5)]),
}


def frd_surface(frd: dict, node_ids) -> dict:
    """Display mesh ``{"tris", "edges"}`` (0-based into ``node_ids``) of the
    element block: boundary faces of solids, corners of 2-D elements, beams
    as edges.  Elements referring to nodes outside ``node_ids`` are dropped."""
    index = {int(k): i for i, k in enumerate(node_ids)}
    faces: dict[tuple, tuple] = {}
    tris, edges = [], []
    for typ, conn in frd["elements"].values():
        name = FRD_TYPES.get(typ, "")
        c = [index.get(int(x)) for x in conn[:_NNODE.get(typ, len(conn))]]
        if name[:2] in _SOLID_FACES:
            quads, trs = _SOLID_FACES[name[:2]]
            for f in quads + trs:
                if all(c[q] is not None for q in f):
                    key = tuple(sorted(c[q] for q in f))
                    if key in faces:
                        faces[key] = None
                    else:
                        faces[key] = tuple(c[q] for q in f)
        elif name in ("tr3", "tr6") and all(x is not None for x in c[:3]):
            tris.append(c[:3])
        elif name in ("qu4", "qu8") and all(x is not None for x in c[:4]):
            tris += [[c[0], c[1], c[2]], [c[0], c[2], c[3]]]
        elif name in ("be2", "be3") and c[0] is not None and c[1] is not None:
            edges.append([c[0], c[1]])
    for f in faces.values():
        if f is None:
            continue
        if len(f) == 3:
            tris.append(list(f))
        else:
            tris += [[f[0], f[1], f[2]], [f[0], f[2], f[3]]]
    return {"tris": np.asarray(tris, int).reshape(-1, 3), "edges": np.asarray(edges, int).reshape(-1, 2)}


# ----------------------------------------------------------------- sample writers
def _e(v: float) -> str:
    s = f"{v:12.5E}"
    return s if len(s) == 12 else f"{v:.4E}".rjust(12)


def write_frd(modal: ModalModel, path: str, elements=None, long: bool = True, node_ids=None,
              unit_length: float = 1.0, unit_mass: float = 1.0, static_step: bool = False,
              rigid_modes: int = 0) -> None:
    """Write ``modal`` as a ccx-style ASCII ``.frd`` (node, element, DISP blocks).

    ``elements``: ``[(type_code, [node ids...]), ...]`` (frd type codes);
    ``unit_length`` / ``unit_mass``: SI value of the solver units (shapes are
    rescaled so that unit generalised mass holds in solver units).
    ``static_step`` adds a preceding static DISP block, ``rigid_modes`` zero-
    frequency modes - both must be filtered by the reader.
    """
    ids = np.arange(1, modal.nodes.shape[0] + 1) if node_ids is None else np.asarray(node_ids, int)
    w = 10 if long else 5
    fmt = 1 if long else 0
    xyz = modal.nodes / unit_length
    gm = modal.gen_mass / (unit_mass * unit_length ** 2)
    sh = modal.shapes[:, :3] / unit_length / np.sqrt(gm)[None, None, :]
    fhz = modal.omega / (2 * np.pi)
    out = ["    1C" + os.path.splitext(os.path.basename(path))[0][:6].ljust(6),
           "    1UDATE              26.november.2026",
           "    1UTIME              12:00:00",
           "    1UHOST",
           "    1UPGM               CalculiX",
           "    1UVERSION           Version 2.21",
           "    1UCOMPILETIME       sample",
           "    1UDIR",
           "    1UDBN",
           "    1UMAT    1          ALUMINIUM"]
    out.append(f"    2C{'':18s}{len(ids):12d}{'':37s}{fmt:1d}")
    for k, p in zip(ids, xyz):
        out.append(f" -1{k:{w}d}" + "".join(_e(x) for x in p))
    out.append(" -3")
    if elements:
        out.append(f"    3C{'':18s}{len(elements):12d}{'':37s}{fmt:1d}")
        for e, (typ, conn) in enumerate(elements, 1):
            out.append(f" -1{e:{w}d}{typ:5d}{0:5d}{1:5d}")
            per = 10 if long else 15
            conn = list(conn)
            for j in range(0, len(conn), per):
                out.append(" -2" + "".join(f"{int(c):{w}d}" for c in conn[j:j + per]))
        out.append(" -3")

    def block(value, numstp, ictype, analysis, data):
        out.append(f"  100CL{100 + numstp:5d}{_e(value)}{len(ids):12d}{'':20s}{ictype:2d}{numstp:5d}"
                   f"{analysis:10s}{fmt:2d}")
        out.append(" -4  DISP        4    1")
        for c in ("D1", "D2", "D3"):
            out.append(f" -5  {c:8s}{1:4d}{2:5d}{c[1]:>5s}{0:5d}")
        out.append(" -5  ALL         1    2    0    0    1ALL")
        for k, v in zip(ids, data):
            out.append(f" -1{k:{w}d}" + "".join(_e(x) for x in v))
        out.append(" -3")

    nstp = 0
    out.append("    1PSTEP" + f"{1:26d}{1:12d}{1:12d}")
    if static_step:
        nstp += 1
        block(1.0, nstp, 0, "", 1e-3 * np.ones((len(ids), 3)))
    rng = np.random.default_rng(1)
    for r in range(rigid_modes):
        nstp += 1
        out.append(f"    1PMODE{nstp:26d}")
        v = np.zeros((len(ids), 3))
        v[:, r % 3] = 1.0 + 0 * rng.random()
        block(0.0, nstp, 2, "MODAL", v)
    for m in range(sh.shape[2]):
        nstp += 1
        out.append(f"    1PGM                {1.0:12.6E}")
        out.append(f"    1PMODE{m + 1 + rigid_modes:26d}")
        block(fhz[m], nstp, 2, "MODAL", sh[:, :, m])
    out.append("9999")
    with open(path, "w", newline="\n") as fh:
        fh.write("\n".join(out) + "\n")


def write_calculix_dat(modal: ModalModel, path: str, rigid_modes: int = 0) -> None:
    """``.dat`` with the ccx eigenvalue table (lambda, rad/time, cycles/time)."""
    w = np.r_[np.zeros(rigid_modes), modal.omega]
    rows = ["", "     E I G E N V A L U E   O U T P U T", "",
            " MODE NO    EIGENVALUE                       FREQUENCY   ",
            "                                     REAL PART            IMAGINARY PART",
            "                             (RAD/TIME)      (CYCLES/TIME     (RAD/TIME)", ""]
    for j, om in enumerate(w, 1):
        rows.append(f"{j:7d}   {om * om:14.7E}   {om:14.7E}   {om / (2 * np.pi):14.7E}   {0.0:14.7E}")
    rows.append("")
    with open(path, "w", newline="\n") as fh:
        fh.write("\n".join(rows) + "\n")


def write_calculix_inp(nodes: np.ndarray, quads, path: str, *, thickness: float, E: float, nu: float,
                       rho: float, clamped_nodes, nmodes: int = 6) -> None:
    """Shell (S4) plate deck for ``ccx`` with a ``*FREQUENCY`` step writing ``U`` to the ``.frd``.

    Written for users who want to run the solver themselves; FLAAP does not
    call ``ccx``.
    """
    L = ["** FLAAP sample: S4 plate, *FREQUENCY -> plate.frd / plate.dat", "*NODE, NSET=NALL"]
    L += [f"{i + 1}, {x:.8g}, {y:.8g}, {z:.8g}" for i, (x, y, z) in enumerate(nodes)]
    L.append("*ELEMENT, TYPE=S4, ELSET=EALL")
    L += [f"{e + 1}, " + ", ".join(str(int(c) + 1) for c in q) for e, q in enumerate(quads)]
    L.append("*NSET, NSET=ROOT")
    cl = [int(c) + 1 for c in clamped_nodes]
    L += [", ".join(str(c) for c in cl[j:j + 8]) for j in range(0, len(cl), 8)]
    L += ["*MATERIAL, NAME=ALU", "*ELASTIC", f"{E:.6g}, {nu:.6g}", "*DENSITY", f"{rho:.6g}",
          "*SHELL SECTION, ELSET=EALL, MATERIAL=ALU", f"{thickness:.6g}",
          "*BOUNDARY", "ROOT, 1, 6",
          "*STEP", "*FREQUENCY", f"{nmodes}", "*NODE FILE, OUTPUT=2D", "U", "*END STEP"]
    with open(path, "w", newline="\n") as fh:
        fh.write("\n".join(L) + "\n")


def write_cload(path, node_ids, forces, *, rel_tol: float = 1e-9, comments=(), sig: int = 9) -> int:
    """Write nodal loads as a ccx ``*CLOAD`` card (for ``*INCLUDE, INPUT=...`` inside a ``*STEP``).

    ``forces``: (Nn, 3) forces or (Nn, 6) forces + moments in the solver's axes and units (DOF 1-3, 4-6;
    ccx applies moments on shell / beam nodes through its knot expansion).  Entries below ``rel_tol`` x the
    largest force (moment) magnitude are left out.  ``comments`` become ``**`` lines.  Returns the number of
    load lines.
    """
    F = np.asarray(forces, float)
    if F.ndim != 2 or F.shape[1] not in (3, 6):
        raise ValueError("forces must be (Nn, 3) or (Nn, 6)")
    ids = np.asarray(node_ids, int)
    if ids.shape[0] != F.shape[0]:
        raise ValueError(f"{ids.shape[0]} node ids for {F.shape[0]} force rows")
    L = [f"** {c}" for c in comments]
    L.append("*CLOAD")
    n = 0
    for blk in ((0, 3), (3, 6)) if F.shape[1] == 6 else ((0, 3),):
        sub = F[:, blk[0]:blk[1]]
        tol = rel_tol * float(np.abs(sub).max(initial=0.0))
        for i, row in enumerate(sub):
            for c, val in enumerate(row):
                if abs(val) > tol and val != 0.0:
                    L.append(f"{ids[i]}, {blk[0] + c + 1}, {val:.{sig}g}")
                    n += 1
    if hasattr(path, "write"):
        path.write("\n".join(L) + "\n")
        return n
    with open(path, "w", newline="\n") as fh:
        fh.write("\n".join(L) + "\n")
    return n
